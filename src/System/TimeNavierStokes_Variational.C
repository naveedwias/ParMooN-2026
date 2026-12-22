#ifdef __2D__
#include "TimeNavierStokes_Variational.h"

#include "AuxParam2D.h"
#include "BaseCell.h"
#include "MainUtilities.h"
#include "BaseFunctions.h"
#include "Collection.h"
#include "Database.h"
#include "FEFunction2D.h"
#include "FESpace2D.h"
#include "FiniteElement.h"
#include "Matrix.h"
#include "MooNMD_Io.h"
#include "NSE_SPG_ErrorEstimator.h"
#include "NSE_local_assembling_routines.h"
#include "QuadratureFormulaDatabase.h"
#include "QuadFormula.h"
#include "SlabKrylov.h"
#include "Vertex.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <sstream>

using SpaceTimeAFC::Csr;

// the semidiscretisation (spaces, assembly of S(U), L(U, t), M(U), Dirichlet data, initial
// value, discrete time derivative, estimator, error columns, output) of TimeNavierStokesSPG
class TimeNavierStokes_Variational::Core : public TimeNavierStokesSPG
{
  public:
    Core(const TDomain& domain, const ParameterDatabase& db, const Example_TimeNSE2D& ex)
     : TimeNavierStokesSPG(domain, db, ex)
    {}
    using TimeNavierStokesSPG::assemble_mass;
    using TimeNavierStokesSPG::set_dirichlet_values;
    using TimeNavierStokesSPG::initial_time_derivative;
    using TimeNavierStokesSPG::set_dirichlet_time_derivative;
    BlockFEMatrix& mass() { return M; }
    BlockVector& derivative() { return ud; }
    const ParameterDatabase& get_db() const { return db; }
    void set_time(double tt)
    {
      t = tt;
      has_est = false;
    }
    void clear_cache() { cached_columns.clear(); }
    /// the divergence matrix of the Galerkin method (spg_delta0 = 0) on the same spaces, as
    /// an Nn x Nn matrix with the blocks B1, B2 in the pressure rows (independent of U; as in
    /// TimeNavierStokesSPG::initial_time_derivative)
    Csr galerkin_divergence()
    {
      ParameterDatabase db0(db);
      db0["spg_delta0"] = 0.;
      NavierStokes<2> ns0(domain, db0, steady_example);
      ns0.get_solution() = ns.get_solution();
      ns0.assemble_linear_terms();
      auto gb = ns0.get_matrix().get_blocks_uniquely();
      const size_t nu = ns.get_velocity_space()->get_n_dof();
      const size_t np = ns.get_pressure_space()->get_n_dof();
      std::vector<int> rr, cc;
      std::vector<double> vv;
      for(size_t comp = 0; comp < 2; ++comp)
      {
        const auto& B = *gb[6 + comp];
        if((size_t)B.get_n_rows() != np || (size_t)B.get_n_columns() != nu)
          ErrThrow("galerkin_divergence: unexpected block size");
        const int* rp = B.get_row_ptr();
        const int* kc = B.get_vector_columns();
        const double* v = B.GetEntries();
        for(size_t r = 0; r < np; ++r)
          for(int k = rp[r]; k < rp[r + 1]; ++k)
          {
            rr.push_back((int)(2 * nu + r));
            cc.push_back((int)(comp * nu + kc[k]));
            vv.push_back(v[k]);
          }
      }
      const int n = (int)(2 * nu + np);
      return Csr::from_triplets(n, n, rr, cc, vv);
    }
    std::vector<std::pair<std::string, double>> columns() { return compute_error_columns(); }
};

namespace
{
Csr to_csr(const TMatrix& A)
{
  Csr C;
  C.nrows = A.get_n_rows();
  C.ncols = A.get_n_columns();
  const int* rp = A.get_row_ptr();
  const int* kc = A.get_vector_columns();
  const double* v = A.GetEntries();
  C.ptr.assign(rp, rp + C.nrows + 1);
  C.col.assign(kc, kc + rp[C.nrows]);
  C.val.assign(v, v + rp[C.nrows]);
  return C;
}
} // namespace

ParameterDatabase TimeNavierStokes_Variational::default_database()
{
  ParameterDatabase db("TimeNavierStokes_Variational database");
  db.add("vtnse_scheme", "dg1", "variational time discretisation: cgp<k> (k >= 1), dg<k>");
  db.add("vtnse_cgp_pressure_rows", "galerkin",
         "cGP: the pressure rows (constraint, PSPG) tested with P_{k-1} like the velocity "
         "rows, with the term of the node t_n (galerkin; consistent: order 2k of the velocity "
         "at the nodes with PSPG) or collocated at the nodes s_1..s_k (collocation; with PSPG "
         "the residual of the PSPG rows then contains the pressure at t_i while the velocity "
         "rows use the polynomial in P_{k-1}: only first order on example 28; consistent only "
         "for spg_delta0 = 0)", {"collocation", "galerkin"});
  db.add("vtnse_cgp_restart_slabs", 3u,
         "cGP with vtnse_cgp_restart dg and vtnse_cgp_restart_rule fixed (or fixed time "
         "steps): number of dG(k) slabs after the initialisation and "
         "after every change of the mesh. The Galerkin pressure rows of cGP carry the "
         "residual of the constraint (with PSPG: of the PSPG rows) from t_n to t_{n+1} with "
         "the factor (-1)^k (cGP(2): r(t_{n+1}) = r(t_n)), so a residual present when cGP takes "
         "over is not damped; it is large if the restart ends in a fast transient (projected "
         "u_0, state transferred to a new mesh). One slab left a plateau of the time indicator "
         "and of the semidiscrete pressure on the layer-switch examples, three removed it",
         1u, 1000u);
  db.add("vtnse_cgp_restart_rule", "indicator",
         "cGP with vtnse_cgp_restart dg: number of dG(k) restart slabs: fixed "
         "(vtnse_cgp_restart_slabs) or indicator: after each restart slab the indicator that "
         "cGP would compute there at the largest step, eta_c = tau_max/2 rms(zhat_cGP) "
         "|d(t_{n+1}) - u_h'(t_{n+1})| (d the semidiscrete derivative, u_h' that of the dG "
         "polynomial, tau_max = vtsupg_tau_max), is compared with vtnse_cgp_restart_theta * "
         "TOLT; cGP takes over when it is below (at least one, at most vtnse_cgp_restart_max "
         "slabs). cGP carries the part of d - u_h' it sees at the hand-over almost undamped "
         "(stability function R_{k,k}) and its indicator is tau/2 rms |a|, so that part becomes "
         "eta_c once the steps have grown to tau_max (with the tau of the restart slab instead "
         "of tau_max the criterion passed at tau = 1e-3 and the cGP indicator then grew in "
         "proportion to tau). Needs adaptive time steps (vtsupg_tolt); with fixed steps the "
         "fixed count is used. Examples 36 / 37 (theta 0.1): the same runs as with three fixed "
         "slabs (70 / 67 steps, identical errors) with 35 instead of 37 dG slabs; theta 0.3: "
         "72 steps, L2(u)(1) 5.1e-3 instead of 4.5e-3", {"fixed", "indicator"});
  db.add("vtnse_cgp_restart_theta", 0.1,
         "vtnse_cgp_restart_rule indicator: cGP takes over when eta_c <= theta TOLT", 0., 1.);
  db.add("vtnse_cgp_restart_max", 10u,
         "vtnse_cgp_restart_rule indicator: maximal number of dG slabs of one restart", 1u, 1000u);
  db.add("vtnse_initial_trial_step", true,
         "initial mesh adaptation (adaptive_initial_mesh): estimate after a trial slab of the "
         "first step size from the projected u_0, which is then discarded (as the backward "
         "Euler trial step of tnse2d_adaptive_spg): the first slab is a dG slab (L-stable) "
         "and damps the part of u_0 inconsistent with the discrete constraint, which "
         "otherwise inflates eta_K everywhere; false: estimate at u_0");
  db.add("vtnse_cgp_pressure_output", "semidiscrete",
         "cGP: pressure at t_{n+1} in the tables, results and snapshots: semidiscrete (the "
         "pressure of the semidiscrete problem for U(t_{n+1}), computed for the time "
         "indicator anyway, also used by the estimator; its time error is that of the "
         "velocity at the node) or slab (the node value of the P_{k-1} pressure of the slab, "
         "which has a time error O(tau^k) with the constant of d_t^k p)",
         {"semidiscrete", "slab"});
  db.add("vtnse_start_projection", "none",
         "start value after the initialisation and after every change of the mesh: none, or "
         "divfree (replaced by its discrete Leray projection: the L2-closest velocity whose "
         "Galerkin divergence vanishes, B U = 0 tested with the pressure space, with the "
         "Dirichlet data at the time; one saddle point solve). With PSPG and an enclosed "
         "flow the semidiscrete pressure solves C pi = L_p - S_p U - M_pu d, C ~ delta "
         "(grad p, grad q), so a divergence defect of the start value reaches pi amplified "
         "by 1/delta. Tested as a replacement of the dG restart slabs on example 36 (cGP(2)) and "
         "rejected: with one restart slab it changes nothing (125 steps against 123, the same "
         "plateau), without restart slabs the steps collapse to ~6e-5 and L2(p) reaches 1; "
         "with dG(1) it creates a pressure spike after a mesh change (7.7e-3 against 2.6e-3). "
         "B U = 0 is not the slow manifold of the PSPG system (there B U = O(delta R), R the "
         "strong residual), and the modes that cGP fails to damp are of moderate stiffness, "
         "not only the divergence; kept for reproduction, not recommended", {"none", "divfree"});
  db.add("vtnse_cgp_restart", "dg",
         "cGP: slab after the initialisation and after every change of the mesh: dg (one slab "
         "of dG(k), which damps the part of the start value inconsistent with the discrete "
         "constraint; cGP propagates it with the factor -betaF_i, -1 for cGP(1), like the "
         "trapezoidal rule) or none", {"dg", "none"});
  db.add("vtnse_nonlin_tol", 1e-10,
         "Picard iteration of a slab: Euclidean norm of the slab defect", 0., 1.);
  db.add("vtnse_nonlin_criterion", "balanced",
         "stopping of the Picard iteration of a slab: defect (Euclidean norm of the slab "
         "defect below vtnse_nonlin_tol) or balanced (also stop when the estimated "
         "nonlinear error rho/(1-rho) |update| (L2 norm of the velocity update, max over the "
         "levels; rho the ratio of the last two updates, after the first solve the update "
         "alone) is below vtnse_nonlin_kappa * TOL, TOL = "
         "vtsupg_tolt with adaptive steps or vtnse_nonlin_update_tol if > 0; with fixed "
         "steps and no vtnse_nonlin_update_tol: defect)", {"defect", "balanced"});
  db.add("vtnse_nonlin_kappa", 0.01,
         "balanced: the nonlinear error of a slab is kept below kappa * TOL", 0., 1.);
  db.add("vtnse_nonlin_update_tol", 0.0,
         "balanced: TOL of the velocity update (L2); 0: vtsupg_tolt with adaptive time "
         "steps", 0., 1e10);
  db.add("vtnse_nonlin_maxit", 30u, "Picard iteration of a slab: maximal iterations", 0u,
         10000u);
  db.add("tnse_initial_value", "l2_projection",
         "initial velocity: l2_projection, consistent_projection or interpolation (see "
         "TimeNavierStokesSPG)", {"l2_projection", "consistent_projection", "interpolation"});
  db.add("vtnse_check_global", false,
         "verification (example with exact solution, fixed steps): L2(0,T;L2) and max over the "
         "Gauss points of the L2 velocity error of u_h and of the post-processed Pi u inside "
         "every slab (k + 2 Gauss points), printed with the statistics");
  db.add("vtnse_slab_solver", "fgmres",
         "linear solver of the slab system in every Picard iteration: direct (UMFPACK on the "
         "coupled q-level system) or fgmres (with vtnse_slab_preconditioner)",
         {"direct", "fgmres"});
  db.add("vtnse_slab_preconditioner", "kron",
         "fgmres: kron (frozen M, S; decoupled by the eigenvectors of the time matrix into q "
         "single-level problems, complex pairs see vtnse_kron_complex) or lu (LU of a whole "
         "slab matrix); built once and reused (vtnse_refactor_*)", {"kron", "lu"});
  db.add("vtnse_kron_complex", "presb",
         "kron, complex pair of eigenvalues a +- ib: presb (PRESB preconditioner, one real LU "
         "of (a + b) M + tau/2 S) or complex (complex LU of (a + ib) M + tau/2 S, exact for "
         "the frozen matrices)", {"presb", "complex"});
  db.add("vtnse_krylov_reltol", 1e-3,
         "fgmres: stop when the residual is below this factor times the Picard defect "
         "(or 0.1 vtnse_nonlin_tol)", 0., 1.);
  db.add("vtnse_krylov_restart", 40u, "fgmres: restart length", 1u, 1000u);
  db.add("vtnse_krylov_maxit", 200u, "fgmres: maximal iterations per solve", 1u, 100000u);
  db.add("vtnse_refactor_iterations", 25u,
         "fgmres: rebuild the preconditioner when the last solve needed more iterations",
         1u, 100000u);
  db.add("vtnse_refactor_tau_ratio", 1.5,
         "fgmres: rebuild the preconditioner when the step differs from the step it was built "
         "with by more than this factor", 1., 1e10);
  db.add("vtnse_derivative_reltol", 1e-12,
         "fgmres: discrete time derivative (time indicator of cGP, estimator), relative "
         "residual of its FGMRES solve (frozen LU of [M_uu B^T; M_pu C])", 0., 1.);
  db.add("tnse_dt_alpha", 0.0,
         "adaptive time steps: lower bound tau >= alpha min_K delta_K (PSPG); 0: off", 0.,
         1e10);
  return db;
}

TimeNavierStokes_Variational::TimeNavierStokes_Variational(
  const TDomain& domain, const ParameterDatabase& param_db, const Example_TimeNSE2D& example,
  const VariationalTimeScheme& scheme, std::shared_ptr<Table> tab)
 : db(default_database()), sch(scheme), table(tab)
{
  db.merge(param_db, true);
  core.reset(new Core(domain, db, example));
  auto& ns = core->get_navier_stokes();
  n_u = ns.get_velocity_space()->get_n_dof();
  n_p = ns.get_pressure_space()->get_n_dof();
  n_active_u = ns.get_velocity_space()->get_n_active();
  Nn = 2 * n_u + n_p;
  enclosed = ns.get_matrix().pressure_projection_enabled();
  cgp_collocate_p = db["vtnse_cgp_pressure_rows"].is("collocation");
  trial_step = db["vtnse_initial_trial_step"];
  cgp_p_semidiscrete = db["vtnse_cgp_pressure_output"].is("semidiscrete");
  nonlin_tol = db["vtnse_nonlin_tol"];
  nonlin_maxit = (int)(size_t)db["vtnse_nonlin_maxit"];
  if(db["vtnse_nonlin_criterion"].is("balanced"))
  {
    const double kappa = db["vtnse_nonlin_kappa"];
    const double tol_u = db["vtnse_nonlin_update_tol"];
    const bool adaptive_time = db.contains("vtsupg_adaptive_time")
                               && (bool)db["vtsupg_adaptive_time"];
    if(tol_u > 0.)
      update_tol = kappa * tol_u;
    else if(adaptive_time && db.contains("vtsupg_tolt"))
      update_tol = kappa * (double)db["vtsupg_tolt"];
  }
  X.assign(Nn, 0.0);
  d.assign(2 * n_u, 0.0);
  pi.assign(n_p, 0.0);
  t = db["time_start"];
  check_global = db["vtnse_check_global"];
  restart_dg = sch.is_cgp() && db["vtnse_cgp_restart"].is("dg");
  restart_slabs = (int)(size_t)db["vtnse_cgp_restart_slabs"];
  start_projection = db["vtnse_start_projection"].is("divfree");
  {
    const bool adaptive_time = db.contains("vtsupg_adaptive_time")
                               && (bool)db["vtsupg_adaptive_time"];
    restart_adaptive = restart_dg && db["vtnse_cgp_restart_rule"].is("indicator")
                       && adaptive_time && db.contains("vtsupg_tolt");
    restart_theta = db["vtnse_cgp_restart_theta"];
    restart_max = (int)(size_t)db["vtnse_cgp_restart_max"];
    if(restart_adaptive)
    {
      restart_tol = restart_theta * (double)db["vtsupg_tolt"];
      restart_tau_max = db.contains("vtsupg_tau_max") ? (double)db["vtsupg_tau_max"] : 0.0;
    }
  }
  if(restart_dg)
    dg_scheme.reset(new VariationalTimeScheme(false, sch.degree()));
  krylov = db["vtnse_slab_solver"].is("fgmres");
  slab_prec = db["vtnse_slab_preconditioner"].get<std::string>();
  kron_pairs = db["vtnse_kron_complex"].get<std::string>();
  krylov_reltol = db["vtnse_krylov_reltol"];
  krylov_restart = (int)(size_t)db["vtnse_krylov_restart"];
  krylov_maxit = (int)(size_t)db["vtnse_krylov_maxit"];
  refactor_its = (int)(size_t)db["vtnse_refactor_iterations"];
  refactor_tau_ratio = db["vtnse_refactor_tau_ratio"];
  derivative_reltol = db["vtnse_derivative_reltol"];
  for(size_t r = 0; r < Nn; ++r)
    if(is_dirichlet(r) || is_fixed(r))
      unit_rows.push_back(r);
}

TimeNavierStokes_Variational::~TimeNavierStokes_Variational() = default;

void TimeNavierStokes_Variational::to_ns(const std::vector<double>& x) const
{
  std::copy(x.begin(), x.end(), core->get_navier_stokes().get_solution().get_entries());
}

void TimeNavierStokes_Variational::from_ns(std::vector<double>& x) const
{
  const double* s = core->get_navier_stokes().get_solution().get_entries();
  x.assign(s, s + Nn);
}

void TimeNavierStokes_Variational::project_pressure(std::vector<double>& x) const
{
  if(!enclosed)
    return;
  TFEFunction2D p(core->get_navier_stokes().get_pressure_space(), "p", x.data() + 2 * n_u);
  p.project_into_L20();
}

double TimeNavierStokes_Variational::l2_velocity(const double* v) const
{
  auto space = core->get_navier_stokes().get_velocity_space();
  double s = 0.0;
  for(int c = 0; c < 2; ++c)
  {
    TFEFunction2D f(space, "e", const_cast<double*>(v) + c * n_u);
    double n = f.get_L2_norm();
    s += n * n;
  }
  return std::sqrt(s);
}

double TimeNavierStokes_Variational::l2_velocity_error(const double* v, double time) const
{
  auto& ns = core->get_navier_stokes();
  const Example_NSE2D& example = ns.get_example();
  if(example.get_exact().size() < 2)
    ErrThrow("vtnse_check_global needs an example with exact solution");
  const double t_save = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = time;
  TAuxParam2D aux;
  MultiIndex2D derivs[3] = {MultiIndex2D::D00, MultiIndex2D::D10, MultiIndex2D::D01};
  const TFESpace2D* vspace = ns.get_velocity_space().get();
  double s2 = 0.0;
  for(int c = 0; c < 2; ++c)
  {
    TFEFunction2D f(ns.get_velocity_space(), "e", const_cast<double*>(v) + c * n_u);
    double e[4] = {0., 0., 0., 0.};
    f.GetErrors(example.get_exact(c), 3, derivs, 2, L2H1Errors, example.get_coeffs(), &aux, 1,
                &vspace, e);
    s2 += e[0] * e[0];
  }
  TDatabase::TimeDB->CURRENTTIME = t_save;
  return std::sqrt(s2);
}

void TimeNavierStokes_Variational::initialize(double time)
{
  core->initialize();   // u_0 (projection), (d, P) from the semidiscrete problem at t_0
  from_ns(X);
  t = time;
  const double* ud = core->derivative().get_entries();
  d.assign(ud, ud + 2 * n_u);
  pi.assign(X.begin() + 2 * n_u, X.end());
  d_time = t;
  restart_pending = true;
  restart_left = restart_slabs;
  restart_done = 0;
  if(start_projection)
  {
    project_divergence_free(t);
    time_derivative(X, t);
  }
}

namespace
{
/// block -> position maps of the combined matrix of a BlockFEMatrix
/// the union of the structures of the blocks (independent of the values: the combined matrix
/// of ParMooN drops entries that are exactly zero, so its structure may change between
/// assemblies) and the position of every block entry in it
void scatter_build(const BlockFEMatrix& B, Csr& pattern, std::vector<std::vector<int>>& map)
{
  const size_t nr = B.get_n_cell_rows(), nc = B.get_n_cell_columns();
  std::vector<size_t> ro(nr + 1, 0), co(nc + 1, 0);
  for(size_t i = 0; i < nr; ++i)
    ro[i + 1] = ro[i] + B.get_n_rows_in_cell(i, 0);
  for(size_t j = 0; j < nc; ++j)
    co[j + 1] = co[j] + B.get_n_columns_in_cell(0, j);
  std::vector<int> rr, cc;
  std::vector<double> vv;
  auto each = [&](const std::function<void(size_t, size_t, int, size_t, size_t)>& f)
  {
    for(size_t i = 0; i < nr; ++i)
      for(size_t j = 0; j < nc; ++j)
      {
        bool tr;
        auto blk = B.get_block(i, j, tr);
        const int* rp = blk->get_row_ptr();
        const int* kc = blk->get_vector_columns();
        const int n = blk->get_n_rows();
        for(int r = 0; r < n; ++r)
          for(int k = rp[r]; k < rp[r + 1]; ++k)
            f(i, j, k, tr ? ro[i] + kc[k] : ro[i] + r, tr ? co[j] + r : co[j] + kc[k]);
      }
  };
  each([&](size_t, size_t, int, size_t R, size_t C)
       {
         rr.push_back((int)R);
         cc.push_back((int)C);
         vv.push_back(0.0);
       });
  pattern = Csr::from_triplets((int)ro[nr], (int)co[nc], rr, cc, vv);
  map.assign(nr * nc, {});
  for(size_t i = 0; i < nr; ++i)
    for(size_t j = 0; j < nc; ++j)
    {
      bool tr;
      auto blk = B.get_block(i, j, tr);
      map[i * nc + j].assign(blk->get_row_ptr()[blk->get_n_rows()], -1);
    }
  each([&](size_t i, size_t j, int k, size_t R, size_t C)
       { map[i * nc + j][k] = pattern.find((int)R, (int)C); });
}

/// the values of the blocks of B scattered into the pattern (no Dirichlet / pressure
/// handling: the rows of those are unit rows of the slab system)
void scatter_fill(const BlockFEMatrix& B, const Csr& pattern,
                  const std::vector<std::vector<int>>& map, Csr& out)
{
  out.nrows = pattern.nrows;
  out.ncols = pattern.ncols;
  out.ptr = pattern.ptr;
  out.col = pattern.col;
  out.val.assign(pattern.val.size(), 0.0);
  const size_t nc = B.get_n_cell_columns();
  for(size_t i = 0; i < B.get_n_cell_rows(); ++i)
    for(size_t j = 0; j < nc; ++j)
    {
      bool tr;
      auto blk = B.get_block(i, j, tr);
      const double* v = blk->GetEntries();
      const auto& m = map[i * nc + j];
      for(size_t k = 0; k < m.size(); ++k)
        if(m[k] >= 0)
          out.val[m[k]] += v[k];
    }
}
} // namespace

std::shared_ptr<const TimeNavierStokes_Variational::Node>
TimeNavierStokes_Variational::get_node(const std::vector<double>& x, double time)
{
  auto& ns = core->get_navier_stokes();
  BlockVector gv(ns.get_solution());
  gv.reset();
  core->set_dirichlet_values(time, gv);
  const double* g = gv.get_entries();
  std::vector<double> u(x.begin(), x.begin() + 2 * n_u);
  for(size_t r = 0; r < 2 * n_u; ++r)
    if(is_dirichlet(r))
      u[r] = g[r];
  auto same = [&](const std::shared_ptr<const Node>& c)
  { return c && std::abs(c->time - time) <= 1e-13 * (1. + std::abs(time)) && c->u == u; };
  if(same(cache_end))
  {
    n_nodes_reused++;
    return cache_end;
  }
  if(same(cache_start))
  {
    n_nodes_reused++;
    return cache_start;
  }
  if(same(cache_last))
  {
    n_nodes_reused++;
    return cache_last;
  }
  auto nd = std::make_shared<Node>();
  nd->time = time;
  nd->u = u;
  nd->g.assign(g, g + Nn);
  std::vector<double> xa(x);
  std::copy(u.begin(), u.end(), xa.begin());
  to_ns(xa);
  TDatabase::TimeDB->CURRENTTIME = time;
  ns.assemble_linear_terms();   // S(U), L(U, t) with b = U
  core->assemble_mass(core->mass(), core->get_db());   // M(U)
  const bool first = !scatter_S.built;
  if(first)
  {
    scatter_build(ns.get_matrix(), scatter_S.pattern, scatter_S.map);
    scatter_build(core->mass(), scatter_M.pattern, scatter_M.map);
    scatter_S.built = scatter_M.built = true;
  }
  scatter_fill(ns.get_matrix(), scatter_S.pattern, scatter_S.map, nd->S);
  scatter_fill(core->mass(), scatter_M.pattern, scatter_M.map, nd->M);
  if(first)
  {
    // check against the combined matrices on the rows that are not unit rows
    auto check = [&](const Csr& C, const Csr& F, const char* name)
    {
      for(size_t r = 0; r < Nn; ++r)
      {
        if(is_dirichlet(r) || is_fixed(r))
          continue;
        for(int k = C.ptr[r]; k < C.ptr[r + 1]; ++k)
        {
          const int pos = F.find((int)r, C.col[k]);
          const double v = pos >= 0 ? F.val[pos] : 0.0;
          if(std::abs(C.val[k] - v) > 1e-12 * (1. + std::abs(C.val[k])))
            ErrThrow("TimeNavierStokes_Variational: scattered ", name,
                     " differs from the combined matrix in (", r, ", ", C.col[k], ")");
        }
      }
    };
    Csr Sc = to_csr(*ns.get_matrix().get_combined_matrix());
    Csr Mc = to_csr(*core->mass().get_combined_matrix());
    check(Sc, nd->S, "S");
    check(Mc, nd->M, "M");
    // and the entries of the scattered matrices that the combined ones do not have are 0
    auto check0 = [&](const Csr& F, const Csr& C, const char* name)
    {
      for(size_t r = 0; r < Nn; ++r)
        if(!is_dirichlet(r) && !is_fixed(r))
          for(int k = F.ptr[r]; k < F.ptr[r + 1]; ++k)
          {
            double v = 0.0;
            for(int kk = C.ptr[r]; kk < C.ptr[r + 1]; ++kk)
              if(C.col[kk] == F.col[k])
                v = C.val[kk];
            if(std::abs(F.val[k] - v) > 1e-12 * (1. + std::abs(v)))
              ErrThrow("TimeNavierStokes_Variational: scattered ", name,
                       " has an entry the combined matrix does not have, (", r, ", ", F.col[k], ")");
          }
    };
    check0(nd->S, Sc, "S");
    check0(nd->M, Mc, "M");
  }
  // drop the exact zeros of this node (e.g. the off-diagonal velocity blocks of the SUPG
  // mass matrix, which are zero for every U); M is used with its velocity columns only
  auto compress = [&](Csr& A, bool velocity_columns_only)
  {
    Csr B;
    B.nrows = A.nrows;
    B.ncols = A.ncols;
    B.ptr.assign(A.nrows + 1, 0);
    B.col.reserve(A.col.size());
    B.val.reserve(A.val.size());
    for(int r = 0; r < A.nrows; ++r)
    {
      for(int k = A.ptr[r]; k < A.ptr[r + 1]; ++k)
        if(A.val[k] != 0.0 && (!velocity_columns_only || (size_t)A.col[k] < 2 * n_u))
        {
          B.col.push_back(A.col[k]);
          B.val.push_back(A.val[k]);
        }
      B.ptr[r + 1] = (int)B.col.size();
    }
    A = std::move(B);
  };
  compress(nd->M, true);
  compress(nd->S, false);
  const double* L = ns.get_rhs().get_entries();
  nd->L.assign(L, L + Nn);
  n_nodes_assembled++;
  cache_last = nd;   // e.g. the node of the time derivative at the end of a slab
  return nd;
}

void TimeNavierStokes_Variational::time_derivative(const std::vector<double>& x, double time)
{
  const double tw = SpaceTimeAFC::wall_time();
  n_derivative++;
  const bool pspg = (double)db["spg_delta0"] > 0.;
  const bool equal_order = (TDatabase::ParamDB->VELOCITY_SPACE
                            == TDatabase::ParamDB->PRESSURE_SPACE);
  // the pressure rows: with PSPG and an enclosed flow those of the semidiscrete problem,
  // otherwise the differentiated constraint B d = 0 (B of the Galerkin method)
  const bool constraint = !pspg || !enclosed;
  if(!krylov || (constraint && pspg && equal_order))
  {
    to_ns(x);
    core->initial_time_derivative(time);   // ud, pressure pi (projected) of the solution
    const double* ud = core->derivative().get_entries();
    d.assign(ud, ud + 2 * n_u);
    const double* s = core->get_navier_stokes().get_solution().get_entries();
    pi.assign(s + 2 * n_u, s + Nn);
    d_time = time;
    to_ns(X);
    tm_derivative += SpaceTimeAFC::wall_time() - tw;
    return;
  }
  // as TimeNavierStokesSPG::initial_time_derivative, with the matrices of the node:
  //   velocity rows: M_uu d + B^T pi = L_u - S_u (U, 0) (B^T: pressure columns of S)
  //   pressure rows: PSPG, enclosed: M_pu d + C pi = L_p - S_p (U, 0);
  //                  otherwise: B d = 0 (no PSPG: B of S; PSPG: the Galerkin divergence)
  //   unit rows: Dirichlet rows the time derivative of the boundary data, fixed row 0
  auto nd = get_node(x, time);
  if(constraint && pspg && !have_bgal)
  {
    bgal = core->galerkin_divergence();
    have_bgal = true;
  }
  const Csr* Bp = !constraint ? nullptr : (pspg ? &bgal : &nd->S);
  const size_t nv = 2 * n_u;
  auto unit = [&](size_t r) { return is_dirichlet(r) || is_fixed(r); };
  BlockVector gd(core->get_navier_stokes().get_solution());
  gd.reset();
  core->set_dirichlet_time_derivative(time, gd);
  std::vector<double> b(Nn), xu(Nn, 0.0), tmp(Nn);
  std::copy(nd->u.begin(), nd->u.end(), xu.begin());
  nd->S.mult(xu.data(), tmp.data());
  for(size_t r = 0; r < Nn; ++r)
    b[r] = unit(r) ? (is_dirichlet(r) ? gd.get_entries()[r] : 0.0)
                   : ((constraint && r >= nv) ? 0.0 : nd->L[r] - tmp[r]);
  auto op = [&](const double* v, double* y)
  {
    std::vector<double> vu(Nn, 0.0), vp(Nn, 0.0), t1(Nn), t2(Nn);
    std::copy(v, v + nv, vu.begin());
    std::copy(v + nv, v + Nn, vp.begin() + nv);
    nd->M.mult(vu.data(), t1.data());
    nd->S.mult(vp.data(), t2.data());
    std::vector<double> t3;
    if(constraint)
    {
      t3.resize(Nn);
      Bp->mult(vu.data(), t3.data());
    }
    for(size_t r = 0; r < Nn; ++r)
      y[r] = unit(r) ? v[r] : ((constraint && r >= nv) ? t3[r] : t1[r] + t2[r]);
  };
  if(!dprec || last_dkrylov > refactor_its)
  {
    std::vector<int> rr, cc;
    std::vector<double> vv;
    auto add_cols = [&](const Csr& A, size_t r, bool velocity_columns)
    {
      for(int k = A.ptr[r]; k < A.ptr[r + 1]; ++k)
        if(((size_t)A.col[k] < nv) == velocity_columns)
        {
          rr.push_back(r);
          cc.push_back(A.col[k]);
          vv.push_back(A.val[k]);
        }
    };
    for(size_t r = 0; r < Nn; ++r)
    {
      if(unit(r))
      {
        rr.push_back(r);
        cc.push_back(r);
        vv.push_back(1.0);
      }
      else if(constraint && r >= nv)
        add_cols(*Bp, r, true);
      else
      {
        add_cols(nd->M, r, true);
        add_cols(nd->S, r, false);
      }
    }
    dprec = SlabKrylov::make_lu(Csr::from_triplets((int)Nn, (int)Nn, rr, cc, vv));
    n_dfactor++;
  }
  std::vector<double> y(Nn, 0.0);
  if(d.size() == 2 * n_u && pi.size() == n_p)
  {
    std::copy(d.begin(), d.end(), y.begin());
    std::copy(pi.begin(), pi.end(), y.begin() + 2 * n_u);
  }
  double bn = 0.0;
  for(double v : b)
    bn += v * v;
  double kres;
  bool conv;
  last_dkrylov = SlabKrylov::fgmres(op, b, y, [&](const double* r, double* z) { dprec->apply(r, z); },
                                    derivative_reltol * std::sqrt(bn), krylov_restart,
                                    krylov_maxit, &kres, &conv);
  n_dkrylov += last_dkrylov;
  if(!conv)
  {
    // rebuild from these matrices and solve again
    dprec.reset();
    last_dkrylov = 0;
    tm_derivative += SpaceTimeAFC::wall_time() - tw;
    n_derivative--;
    time_derivative(x, time);
    return;
  }
  d.assign(y.begin(), y.begin() + 2 * n_u);
  std::vector<double> xe(x);
  std::copy(y.begin() + 2 * n_u, y.end(), xe.begin() + 2 * n_u);
  project_pressure(xe);
  pi.assign(xe.begin() + 2 * n_u, xe.end());
  d_time = time;
  if(getenv("VTNSE_CHECK_DERIVATIVE"))
  {
    // compare with TimeNavierStokesSPG::initial_time_derivative at the same state
    std::vector<double> xo(x);
    std::copy(nd->u.begin(), nd->u.end(), xo.begin());
    to_ns(xo);
    core->initial_time_derivative(time);
    const double* ud = core->derivative().get_entries();
    const double* so = core->get_navier_stokes().get_solution().get_entries();
    double dd = 0, dn = 0, pd = 0, pn = 0;
    for(size_t r = 0; r < 2 * n_u; ++r)
    {
      dd += (ud[r] - d[r]) * (ud[r] - d[r]);
      dn += ud[r] * ud[r];
    }
    for(size_t r = 0; r < n_p; ++r)
    {
      pd += (so[2 * n_u + r] - pi[r]) * (so[2 * n_u + r] - pi[r]);
      pn += so[2 * n_u + r] * so[2 * n_u + r];
    }
    Output::print("derivative check t = ", time, ": |d - d_old|/|d_old| ",
                  std::sqrt(dd / std::max(dn, 1e-300)), ", |pi - pi_old|/|pi_old| ",
                  std::sqrt(pd / std::max(pn, 1e-300)), " (fgmres ", last_dkrylov, ")");
  }
  to_ns(X);
  tm_derivative += SpaceTimeAFC::wall_time() - tw;
}

/// data of one slab for the matrix-free product
struct TimeNavierStokes_Variational::SlabData
{
  int q = 0;
  double h = 0.0;
  bool cgp = false, collocate = false;
  std::vector<std::vector<double>> D1, D0;
  std::vector<double> betaF, psi_m1;
  std::shared_ptr<const Node> n0;
  std::vector<std::shared_ptr<const Node>> nd;   ///< 1..q (0 unused)
  Csr S0p;   ///< cGP: the pressure columns of S(U^0)
};

// y = A x for the slab matrix A of solve_slab (the same rows as the assembled matrix):
// row block i: M(U^i) sum_j D1_ij U^j + M(U^0) sum_j D0_ij U^j (velocity columns)
//   + h S(U^i) X^i + h betaF_i S(U^0)(0, sum_l psi_l(-1) P^l); unit rows: y = x
void TimeNavierStokes_Variational::slab_apply(const SlabData& sd, const double* x,
                                              double* y) const
{
  const int q = sd.q;
  const size_t nv = 2 * n_u;
  // work vectors (pressure parts of v1, v0 and velocity part of pz stay zero)
  auto& v1 = work[0];
  auto& v0 = work[1];
  auto& tmp = work[2];
  auto& pz = work[3];
  for(auto& w : work)
    if(w.size() != Nn)
      w.assign(Nn, 0.0);
  if(sd.cgp)
    for(size_t r = nv; r < Nn; ++r)
    {
      double s = 0.0;
      for(int l = 1; l <= q; ++l)
        s += sd.psi_m1[l - 1] * x[(l - 1) * Nn + r];
      pz[r] = s;
    }
  for(int i = 1; i <= q; ++i)
  {
    double* yi = y + (size_t)(i - 1) * Nn;
    const double* xi = x + (size_t)(i - 1) * Nn;
    bool any0 = false;
    std::fill(v1.begin(), v1.begin() + nv, 0.0);
    std::fill(v0.begin(), v0.begin() + nv, 0.0);
    for(int j = 1; j <= q; ++j)
    {
      const double a1 = sd.D1[i][j], a0 = sd.D0[i][j];
      any0 = any0 || a0 != 0.0;
      const double* xj = x + (size_t)(j - 1) * Nn;
      for(size_t r = 0; r < nv; ++r)
      {
        v1[r] += a1 * xj[r];
        v0[r] += a0 * xj[r];
      }
    }
    const Node& ni = *sd.nd[i];
    const Node& n0 = *sd.n0;
    ni.M.mult(v1.data(), yi);
    // rows with the term of the node t_n (cGP with collocated pressure rows: velocity rows)
    const size_t rows0 = (sd.cgp && sd.collocate) ? nv : Nn;
    if(any0)
    {
      n0.M.mult(v0.data(), tmp.data());
      for(size_t r = 0; r < rows0; ++r)
        yi[r] += tmp[r];
    }
    ni.S.mult(xi, tmp.data());
    for(size_t r = 0; r < Nn; ++r)
      yi[r] += sd.h * tmp[r];
    if(sd.cgp)
    {
      sd.S0p.mult(pz.data(), tmp.data());
      const double hb = sd.h * sd.betaF[i];
      for(size_t r = 0; r < rows0; ++r)
        yi[r] += hb * tmp[r];
    }
    for(size_t r : unit_rows)
      yi[r] = xi[r];
  }
}

void TimeNavierStokes_Variational::solve_slab(double time, double tau)
{
  // cGP: one slab of dG(k) after the initialisation / a change of the mesh
  const bool restart = restart_dg && restart_pending;
  const VariationalTimeScheme& sc = restart ? *dg_scheme : sch;
  last_slab_restart = restart;
  const int q = sc.q();
  const auto& s = sc.nodes();
  // cGP: psi_l(-1), l = 1..q, the Lagrange basis of P_{k-1} on s_1..s_k at s = -1
  std::vector<double> psi_m1(q, 1.0);
  if(sc.is_cgp())
    for(int l = 1; l <= q; ++l)
      for(int m = 1; m <= q; ++m)
        if(m != l)
          psi_m1[l - 1] *= (-1.0 - s[m]) / (s[l] - s[m]);
  t = time;
  tau_last = tau;
  const double h = 0.5 * tau;
  // D1_ij = phi_j'(s_i), D0 = alpha - D1
  std::vector<std::vector<double>> D1(q + 1, std::vector<double>(q + 1, 0.0)), D0 = D1;
  for(int i = 1; i <= q; ++i)
    for(int j = 0; j <= q; ++j)
    {
      D1[i][j] = sc.basis_derivative(j, s[i]);
      D0[i][j] = sc.alpha(i, j) - D1[i][j];
    }
  std::vector<double> ti(q + 1);
  for(int i = 0; i <= q; ++i)
    ti[i] = t + h * (s[i] + 1.0);
  // start: U^j = U^0 + tau (s_j + 1)/2 d(t_n), P^j = P^0
  const bool have_d = d_valid(t);
  XS.assign(q + 1, X);
  for(int j = 1; j <= q && have_d; ++j)
    for(size_t r = 0; r < 2 * n_u; ++r)
      XS[j][r] += (ti[j] - t) * d[r];
  double tw = SpaceTimeAFC::wall_time();
  SlabData sd;
  sd.q = q;
  sd.h = h;
  sd.cgp = sc.is_cgp();
  sd.collocate = cgp_collocate_p;
  sd.D1 = D1;
  sd.D0 = D0;
  sd.psi_m1 = psi_m1;
  sd.betaF.assign(q + 1, 0.0);
  for(int i = 1; i <= q && sd.cgp; ++i)
    sd.betaF[i] = sc.betaF(i);
  sd.n0 = get_node(X, t);
  sd.nd.assign(q + 1, nullptr);
  if(sd.cgp)
  {
    const Csr& S0 = sd.n0->S;
    sd.S0p.nrows = S0.nrows;
    sd.S0p.ncols = S0.ncols;
    sd.S0p.ptr.assign(S0.nrows + 1, 0);
    for(int r = 0; r < S0.nrows; ++r)
    {
      for(int k = S0.ptr[r]; k < S0.ptr[r + 1]; ++k)
        if((size_t)S0.col[k] >= 2 * n_u)
        {
          sd.S0p.col.push_back(S0.col[k]);
          sd.S0p.val.push_back(S0.val[k]);
        }
      sd.S0p.ptr[r + 1] = (int)sd.S0p.col.size();
    }
  }
  tm_assemble += SpaceTimeAFC::wall_time() - tw;
  const Node& n0 = *sd.n0;
  const size_t NS = (size_t)q * Nn;
  const size_t nv = 2 * n_u;
  auto unit = [&](size_t r) { return is_dirichlet(r) || is_fixed(r); };
  // cGP with collocated pressure rows: no term of the node t_n in the pressure rows
  const size_t rows0 = (sd.cgp && sd.collocate) ? nv : Nn;
  std::vector<double> x(NS), b(NS), Ax(NS), xold(update_tol > 0. ? NS : 0);
  double du_prev = 0.0;   // L2 norm of the previous velocity update (balanced stopping)
  last_iterations = 0;
  double res = 0.0;
  // the assembled slab matrix (direct solver, preconditioner lu)
  auto build_csr = [&]()
  {
    std::vector<int> rr, cc;
    std::vector<double> vv;
    rr.reserve(NS * 40);
    cc.reserve(NS * 40);
    vv.reserve(NS * 40);
    auto add = [&](size_t R, size_t C, double v)
    {
      rr.push_back((int)R);
      cc.push_back((int)C);
      vv.push_back(v);
    };
    for(int i = 1; i <= q; ++i)
    {
      const Node& ni = *sd.nd[i];
      for(size_t r = 0; r < Nn; ++r)
      {
        const size_t R = (size_t)(i - 1) * Nn + r;
        if(unit(r))
        {
          add(R, R, 1.0);
          continue;
        }
        const bool node0 = r < rows0;
        for(int pass = 0; pass < 2; ++pass)
        {
          if(pass == 1 && !node0)
            break;
          const Csr& Mx = pass == 0 ? ni.M : n0.M;
          const auto& Dx = pass == 0 ? D1 : D0;
          for(int k = Mx.ptr[r]; k < Mx.ptr[r + 1]; ++k)
          {
            const size_t c = Mx.col[k];
            if(c >= nv || Mx.val[k] == 0.0)
              continue;
            for(int j = 1; j <= q; ++j)
              if(Dx[i][j] != 0.0)
                add(R, (size_t)(j - 1) * Nn + c, Dx[i][j] * Mx.val[k]);
          }
        }
        for(int k = ni.S.ptr[r]; k < ni.S.ptr[r + 1]; ++k)
          add(R, (size_t)(i - 1) * Nn + ni.S.col[k], h * ni.S.val[k]);
        if(sd.cgp && node0)
        {
          const double hb = h * sd.betaF[i];
          for(int k = n0.S.ptr[r]; k < n0.S.ptr[r + 1]; ++k)
          {
            const size_t c = n0.S.col[k];
            if(c >= nv)
              for(int l = 1; l <= q; ++l)
                add(R, (size_t)(l - 1) * Nn + c, hb * psi_m1[l - 1] * n0.S.val[k]);
          }
        }
      }
    }
    return Csr::from_triplets((int)NS, (int)NS, rr, cc, vv);
  };
  auto apply = [&](const double* v, double* y) { slab_apply(sd, v, y); };
  for(int it = 0;; ++it)
  {
    tw = SpaceTimeAFC::wall_time();
    for(int i = 1; i <= q; ++i)
    {
      sd.nd[i] = get_node(XS[i], ti[i]);
      for(size_t r = 0; r < nv; ++r)
        if(is_dirichlet(r))
          XS[i][r] = sd.nd[i]->g[r];
    }
    tm_assemble += SpaceTimeAFC::wall_time() - tw;
    tw = SpaceTimeAFC::wall_time();
    // right-hand side: the terms of U^0 and the loads
    {
      std::vector<double> w(Nn, 0.0), t1(Nn), t0(Nn), ts(Nn);
      std::copy(X.begin(), X.begin() + nv, w.begin());   // (U^0, 0)
      n0.M.mult(w.data(), t0.data());
      if(sd.cgp)
        n0.S.mult(w.data(), ts.data());
      for(int i = 1; i <= q; ++i)
      {
        const Node& ni = *sd.nd[i];
        ni.M.mult(w.data(), t1.data());
        double* bi = b.data() + (size_t)(i - 1) * Nn;
        const double hb = h * sd.betaF[i];
        for(size_t r = 0; r < Nn; ++r)
        {
          if(unit(r))
          {
            bi[r] = is_dirichlet(r) ? ni.g[r] : 0.0;
            continue;
          }
          double v = -D1[i][0] * t1[r] + h * ni.L[r];
          if(r < rows0)
          {
            v -= D0[i][0] * t0[r];
            if(sd.cgp)
              v += hb * (n0.L[r] - ts[r]);
          }
          bi[r] = v;
        }
      }
    }
    for(int i = 1; i <= q; ++i)
      std::copy(XS[i].begin(), XS[i].end(), x.begin() + (size_t)(i - 1) * Nn);
    apply(x.data(), Ax.data());
    double r2 = 0.0;
    for(size_t R = 0; R < NS; ++R)
      if(!unit(R % Nn))
        r2 += (b[R] - Ax[R]) * (b[R] - Ax[R]);
    res = std::sqrt(r2);
    tm_build += SpaceTimeAFC::wall_time() - tw;
    Output::print<3>("  slab Picard ", it, ": defect ", res);
    if(res < nonlin_tol)
    {
      n_stop_defect++;
      break;
    }
    if(it >= nonlin_maxit)
    {
      n_unconverged++;
      Output::warn("TimeNavierStokes_Variational", "Picard iteration of the slab (", t, ", ",
                   t + tau, "] did not converge, defect ", res);
      break;
    }
    if(!krylov)
    {
      tw = SpaceTimeAFC::wall_time();
      Csr A = build_csr();
      tm_build += SpaceTimeAFC::wall_time() - tw;
      tw = SpaceTimeAFC::wall_time();
      SpaceTimeAFC::SparseLU lu(A);
      tm_factor += SpaceTimeAFC::wall_time() - tw;
      tw = SpaceTimeAFC::wall_time();
      if(!lu.ok() || !lu.solve(b.data(), x.data()))
        ErrThrow("TimeNavierStokes_Variational: the slab system could not be solved");
      tm_solve += SpaceTimeAFC::wall_time() - tw;
    }
    else
    {
      // preconditioner: built from the matrices of this iteration (node q for kron)
      bool fresh = false;
      auto build = [&]()
      {
        tw = SpaceTimeAFC::wall_time();
        prec.reset();
        if(slab_prec == "lu")
          prec = SlabKrylov::make_lu(build_csr());
        else
        {
          std::vector<double> Dm(q * q), Em(q * q, 0.0);
          for(int i = 1; i <= q; ++i)
            for(int j = 1; j <= q; ++j)
            {
              Dm[(i - 1) * q + j - 1] = sc.alpha(i, j);
              Em[(i - 1) * q + j - 1] = (i == j ? 1.0 : 0.0)
                                        + (sd.cgp ? sd.betaF[i] * psi_m1[j - 1] : 0.0);
            }
          std::vector<char> um(Nn);
          for(size_t r = 0; r < Nn; ++r)
            um[r] = unit(r);
          prec = SlabKrylov::make_kron(q, Nn, nv, Dm, Em, h, sd.nd[q]->M, sd.nd[q]->S, um,
                                       kron_pairs);
        }
        if(n_factor == 0)
          Output::print<1>("slab preconditioner: ", prec->describe());
        prec_scheme = &sc;
        prec_tau = tau;
        n_factor++;
        fresh = true;
        tm_factor += SpaceTimeAFC::wall_time() - tw;
      };
      if(!prec || prec_scheme != &sc || tau > refactor_tau_ratio * prec_tau
         || prec_tau > refactor_tau_ratio * tau || last_krylov > refactor_its)
        build();
      const double tol = std::max(krylov_reltol * res, 0.1 * nonlin_tol);
      for(int attempt = 0;; ++attempt)
      {
        tw = SpaceTimeAFC::wall_time();
        double kres;
        bool conv;
        last_krylov = SlabKrylov::fgmres(
          apply, b, x, [&](const double* r, double* z) { prec->apply(r, z); }, tol,
          krylov_restart, krylov_maxit, &kres, &conv);
        n_krylov += last_krylov;
        tm_solve += SpaceTimeAFC::wall_time() - tw;
        Output::print<3>("    fgmres: ", last_krylov, " iterations, residual ", kres,
                         fresh ? " (new preconditioner)" : "");
        if(conv)
          break;
        if(fresh || attempt > 0)
        {
          n_krylov_fail++;
          Output::warn("TimeNavierStokes_Variational", "fgmres did not reach ", tol,
                       " (residual ", kres, ") with a new preconditioner");
          break;
        }
        build();
        for(int i = 1; i <= q; ++i)
          std::copy(XS[i].begin(), XS[i].end(), x.begin() + (size_t)(i - 1) * Nn);
      }
    }
    n_solves++;
    if(update_tol > 0.)
      for(int i = 1; i <= q; ++i)
        std::copy(XS[i].begin(), XS[i].end(), xold.begin() + (size_t)(i - 1) * Nn);
    for(int i = 1; i <= q; ++i)
    {
      std::copy(x.begin() + (size_t)(i - 1) * Nn, x.begin() + (size_t)i * Nn, XS[i].begin());
      project_pressure(XS[i]);
    }
    last_iterations++;
    // balanced stopping: for a contraction with factor rho the error of the iterate is at
    // most rho/(1-rho) times the last update (Banach's a posteriori bound); rho is
    // estimated by the ratio of the last two updates (measured 0.006-0.02 on the vortex,
    // where the bound with the update alone is ~1/rho = 100 times too pessimistic); after
    // the first solve, or if the ratio is not below 1, the update itself is used
    if(update_tol > 0.)
    {
      double du = 0.0;
      std::vector<double> diff(Nn, 0.0);
      for(int i = 1; i <= q; ++i)
      {
        for(size_t r = 0; r < nv; ++r)
          diff[r] = XS[i][r] - xold[(size_t)(i - 1) * Nn + r];
        du = std::max(du, l2_velocity(diff.data()));
      }
      double est = du;
      if(du_prev > 0.0 && du < du_prev)
      {
        const double rho = du / du_prev;
        est = rho / (1.0 - rho) * du;
      }
      else if(du_prev > 0.0)
        est = 1e300;   // no contraction observed: do not stop by the update
      Output::print<3>("  slab Picard ", it + 1, ": velocity update ", du,
                       ", estimated nonlinear error ", est);
      du_prev = du;
      if(est <= update_tol)
      {
        n_stop_update++;
        break;
      }
    }
  }
  // the first and the last node of the slab (U^q = X after accept, t + tau): next slab,
  // time derivative, estimator
  cache_start = sd.n0;
  cache_end = sd.nd[q];
  n_picard += last_iterations;
  n_slabs++;
  // time indicator and post-processing (velocity, all dofs: with time-dependent Dirichlet
  // data the boundary values of u_h have a time error of the same order, which Pi u removes;
  // with a = 0 there Pi u keeps the order k + 1 of u_h on example 28)
  std::vector<double> a(2 * n_u, 0.0);
  if(sc.is_cgp())
  {
    // a = d(t_{n+1}) - u_h'(t_{n+1}), u_h' = 2/tau sum_j phi_j'(1) U^j
    time_derivative(XS[q], t + tau);
    for(size_t r = 0; r < 2 * n_u; ++r)
    {
      double up = 0.0;
      for(int j = 0; j <= q; ++j)
        up += sc.basis_derivative(j, 1.0) * XS[j][r];
      a[r] = d[r] - up / h;
    }
  }
  else
  {
    // a = (U^0 - u_h(t_n^+)) / (tau/2 zhat(-1))
    const double z = h * sc.pp_value(-1.0);
    for(size_t r = 0; r < 2 * n_u; ++r)
    {
      double uplus = 0.0;
      for(int j = 1; j <= q; ++j)
        uplus += sc.basis(j, -1.0) * XS[j][r];
      a[r] = (XS[0][r] - uplus) / z;
    }
  }
  eta_t = h * l2_velocity(a.data()) * sc.pp_rms();
  if(restart && restart_adaptive)
  {
    // what cGP would see here: a_c = d(t_{n+1}) - u_h'(t_{n+1}) of the dG polynomial
    time_derivative(XS[q], t + tau);
    std::vector<double> ac(2 * n_u);
    for(size_t r = 0; r < 2 * n_u; ++r)
    {
      double up = 0.0;
      for(int j = 1; j <= q; ++j)
        up += sc.basis_derivative(j, 1.0) * XS[j][r];
      ac[r] = d[r] - up / h;
    }
    eta_c = 0.5 * std::max(tau, restart_tau_max) * l2_velocity(ac.data()) * sch.pp_rms();
    Output::print<2>("  restart slab ", restart_done + 1, ": eta_c ", eta_c, " (switch at ",
                     restart_tol, ")");
  }
  if(check_global)
  {
    // u_h(s) = sum_j phi_j(s) U^j, Pi u(s) = u_h(s) + tau/2 zhat(s) a
    std::vector<double> sg, wg, uh(Nn), pu(Nn);
    VariationalTimeScheme::gauss_legendre(sc.degree() + 2, sg, wg);
    for(size_t g = 0; g < sg.size(); ++g)
    {
      std::fill(uh.begin(), uh.end(), 0.0);
      for(int j = 0; j <= q; ++j)
      {
        const double phi = sc.basis(j, sg[g]);
        for(size_t r = 0; r < 2 * n_u; ++r)
          uh[r] += phi * XS[j][r];
      }
      const double zg = h * sc.pp_value(sg[g]);
      for(size_t r = 0; r < 2 * n_u; ++r)
        pu[r] = uh[r] + zg * a[r];
      const double tg = t + h * (sg[g] + 1.0);
      const double eu = l2_velocity_error(uh.data(), tg), ep = l2_velocity_error(pu.data(), tg);
      gl_uh2 += h * wg[g] * eu * eu;
      gl_pu2 += h * wg[g] * ep * ep;
      gl_uh_max = std::max(gl_uh_max, eu);
      gl_pu_max = std::max(gl_pu_max, ep);
    }
  }
  if(restart)
    Output::print<2>("  slab (", t, ", ", t + tau, "] with ", sc.name(), " (restart of ",
                     sch.name(), ")");
  Output::print<3>("  slab (", t, ", ", t + tau, "]: ", last_iterations, " Picard, defect ",
                   res, ", eta_t ", eta_t);
  to_ns(X);
}

void TimeNavierStokes_Variational::accept()
{
  X = XS.back();
  t += tau_last;
  if(restart_pending && restart_dg)
  {
    restart_done++;
    n_restart_slabs++;
    bool more;
    if(restart_adaptive)
    {
      more = eta_c > restart_tol && restart_done < restart_max;
      if(eta_c > restart_tol && !more)
        n_restart_capped++;
    }
    else
      more = --restart_left > 0;
    if(more)
      return;   // further dG slabs of the restart
    n_restarts++;
    restart_most = std::max(restart_most, restart_done);
    restart_done = 0;
  }
  restart_pending = false;
}

void TimeNavierStokes_Variational::estimate(ErrorEstimator<VT_DIM>& estimator)
{
  if(!d_valid(t))
    time_derivative(X, t);
  // u_h, its discrete time derivative d and the pressure pi of the semidiscrete problem
  std::vector<double> xe = X;
  std::copy(pi.begin(), pi.end(), xe.begin() + 2 * n_u);
  to_ns(xe);
  std::copy(d.begin(), d.end(), core->derivative().get_entries());
  core->set_time(t);
  core->clear_cache();
  core->estimate(estimator);
  last_err_spg = core->exact_error();
  to_ns(X);
}

const TCollection* TimeNavierStokes_Variational::get_collection() const
{
  return core->get_collection();
}

std::vector<SolutionTransfer::Snapshot> TimeNavierStokes_Variational::record_state() const
{
  to_ns(X);
  if(d_valid(t))
    std::copy(d.begin(), d.end(), core->derivative().get_entries());
  return core->record_state();   // u1 u2 p d1 d2 (and the AB2 history, unused)
}

void TimeNavierStokes_Variational::apply_state(
  const std::vector<SolutionTransfer::Snapshot>& maps, double time)
{
  t = time;
  core->set_time(time);
  core->apply_state(maps);   // interpolation, Dirichlet values at time
  from_ns(X);
  project_pressure(X);
  d_time = -1e300;   // the transferred d does not belong to the new mesh's problem
  restart_pending = true;
  restart_left = restart_slabs;
  restart_done = 0;
  if(start_projection)
    project_divergence_free(time);
}

void TimeNavierStokes_Variational::project_divergence_free(double time)
{
  // [M_uu  B^T] [U     ]   [M_uu U_t]
  // [B     0  ] [lambda] = [0       ],  Dirichlet rows U = g(time), fixed pressure row
  // lambda = 0; M_uu the Galerkin mass matrix, B the Galerkin divergence (as for the
  // differentiated constraint of time_derivative)
  const double tw = SpaceTimeAFC::wall_time();
  if(!have_bgal)
  {
    bgal = core->galerkin_divergence();
    have_bgal = true;
  }
  ParameterDatabase db0(core->get_db());
  db0["spg_delta0"] = 0.;
  to_ns(X);
  core->assemble_mass(core->mass(), db0);
  Csr Mg = to_csr(*core->mass().get_combined_matrix());
  auto& ns = core->get_navier_stokes();
  BlockVector gv(ns.get_solution());
  gv.reset();
  core->set_dirichlet_values(time, gv);
  const double* g = gv.get_entries();
  const size_t nv = 2 * n_u;
  std::vector<int> rr, cc;
  std::vector<double> vv;
  std::vector<double> b(Nn, 0.0);
  // B^T: the transpose of the pressure rows of bgal
  std::vector<std::vector<std::pair<int, double>>> bt(nv);
  for(size_t r = nv; r < Nn; ++r)
    for(int k = bgal.ptr[r]; k < bgal.ptr[r + 1]; ++k)
      if((size_t)bgal.col[k] < nv)
        bt[bgal.col[k]].push_back({(int)r, bgal.val[k]});
  for(size_t r = 0; r < Nn; ++r)
  {
    if(is_dirichlet(r) || is_fixed(r))
    {
      rr.push_back((int)r);
      cc.push_back((int)r);
      vv.push_back(1.0);
      b[r] = is_dirichlet(r) ? g[r] : 0.0;
    }
    else if(r < nv)
    {
      double s = 0.0;
      for(int k = Mg.ptr[r]; k < Mg.ptr[r + 1]; ++k)
        if((size_t)Mg.col[k] < nv)
        {
          rr.push_back((int)r);
          cc.push_back(Mg.col[k]);
          vv.push_back(Mg.val[k]);
          s += Mg.val[k] * X[Mg.col[k]];
        }
      b[r] = s;
      for(auto& e : bt[r])
      {
        rr.push_back((int)r);
        cc.push_back(e.first);
        vv.push_back(e.second);
      }
    }
    else
      for(int k = bgal.ptr[r]; k < bgal.ptr[r + 1]; ++k)
        if((size_t)bgal.col[k] < nv)
        {
          rr.push_back((int)r);
          cc.push_back(bgal.col[k]);
          vv.push_back(bgal.val[k]);
        }
  }
  auto lu = SlabKrylov::make_lu(Csr::from_triplets((int)Nn, (int)Nn, rr, cc, vv));
  std::vector<double> y(Nn, 0.0);
  lu->apply(b.data(), y.data());
  // divergence before and after (Euclidean norm of B U over the pressure rows)
  auto div = [&](const double* u)
  {
    std::vector<double> x(Nn, 0.0), z(Nn, 0.0);
    std::copy(u, u + nv, x.begin());
    bgal.mult(x.data(), z.data());
    double s = 0.0;
    for(size_t r = nv; r < Nn; ++r)
      if(!is_fixed(r))
        s += z[r] * z[r];
    return std::sqrt(s);
  };
  const double d0 = div(X.data()), d1 = div(y.data());
  std::vector<double> du(nv);
  for(size_t r = 0; r < nv; ++r)
    du[r] = y[r] - X[r];
  last_projection_change = l2_velocity(du.data());
  std::copy(y.begin(), y.begin() + nv, X.begin());
  to_ns(X);
  d_time = -1e300;
  n_projections++;
  Output::print<2>("  start projection at t = ", time, ": |B U| ", d0, " -> ", d1,
                   ", |U - PU|_L2 ", last_projection_change, " (", SpaceTimeAFC::wall_time() - tw,
                   " s)");
}

void TimeNavierStokes_Variational::copy_from(const AdaptiveVariationalSystem& old)
{
  if(auto* o = dynamic_cast<const TimeNavierStokes_Variational*>(&old))
  {
    n_slabs = o->n_slabs;
    n_picard = o->n_picard;
    n_solves = o->n_solves;
    n_unconverged = o->n_unconverged;
    n_stop_update = o->n_stop_update;
    n_stop_defect = o->n_stop_defect;
    n_krylov = o->n_krylov;
    n_factor = o->n_factor;
    n_krylov_fail = o->n_krylov_fail;
    tm_assemble = o->tm_assemble;
    tm_build = o->tm_build;
    tm_factor = o->tm_factor;
    tm_solve = o->tm_solve;
    n_nodes_assembled = o->n_nodes_assembled;
    n_nodes_reused = o->n_nodes_reused;
    n_derivative = o->n_derivative;
    n_projections += o->n_projections;
    n_restarts += o->n_restarts;
    n_restart_slabs += o->n_restart_slabs;
    n_restart_capped += o->n_restart_capped;
    n_restart_interrupted += o->n_restart_interrupted;
    if(o->restart_pending && o->restart_dg && o->restart_done > 0)
      n_restart_interrupted++;   // the mesh changed during a restart: it starts again
    last_slab_restart = o->last_slab_restart;
    restart_most = std::max(restart_most, o->restart_most);
    n_dkrylov = o->n_dkrylov;
    n_dfactor = o->n_dfactor;
    tm_derivative = o->tm_derivative;
    tau_last = o->tau_last;
    last_err_spg = o->last_err_spg;
    gl_uh2 = o->gl_uh2;
    gl_pu2 = o->gl_pu2;
    gl_uh_max = o->gl_uh_max;
    gl_pu_max = o->gl_pu_max;
  }
}

std::vector<double> TimeNavierStokes_Variational::output_state() const
{
  std::vector<double> x = X;
  if(sch.is_cgp() && cgp_p_semidiscrete && d_valid(t) && pi.size() == n_p)
    std::copy(pi.begin(), pi.end(), x.begin() + 2 * n_u);
  return x;
}

std::vector<std::pair<std::string, double>> TimeNavierStokes_Variational::columns() const
{
  to_ns(output_state());
  core->set_time(t);
  auto cols = core->columns();
  to_ns(X);
  return cols;
}

std::array<double, 6> TimeNavierStokes_Variational::errors() const
{
  auto cols = columns();
  auto get = [&](const std::string& n)
  {
    for(auto& c : cols)
      if(c.first == n)
        return c.second;
    return -1.0;
  };
  // E_kin by quadrature is in the flow quantities (also without an exact solution)
  std::array<double, 6> e = {get("L2(u)"), get("H1(u)"), get("L2(p)"), get("L2(div_u)"),
                             last_err_spg, get("E_kin")};
  if(table && table->os.is_open())
  {
    if(!table->header_written)
    {
      table->os << "# t tau eta_t cells dofs picard";
      for(auto& c : cols)
        table->os << " " << c.first;
      table->os << " err_spg dg_restart\n";
      table->header_written = true;
    }
    table->os << std::scientific << std::setprecision(8) << t << " " << tau_last << " "
              << eta_t << " " << get_collection()->GetN_Cells() << " " << Nn << " "
              << last_iterations;
    for(auto& c : cols)
      table->os << " " << c.second;
    table->os << " " << last_err_spg << " " << (last_slab_restart ? 1 : 0) << "\n" << std::flush;
  }
  return e;
}

void TimeNavierStokes_Variational::write_nodal(const std::string& file) const
{
  std::ofstream os(file);
  auto space = core->get_navier_stokes().get_velocity_space();
  os << std::setprecision(15);
  for(size_t i = 0; i < n_u; ++i)
  {
    double x, y;
    space->GetDOFPosition((int)i, x, y);
    os << x << " " << y << " " << X[i] << " " << X[n_u + i] << " 0\n";
  }
}

void TimeNavierStokes_Variational::print_statistics() const
{
  Output::print("TimeNavierStokes_Variational (", sch.name(), "): ", n_slabs, " slabs solved, ",
                n_picard, " Picard iterations (", n_solves, " slab solves, ",
                n_slabs > 0 ? (double)n_picard / n_slabs : 0.0, " per slab), ", n_unconverged,
                " slabs without convergence");
  Output::print("Picard stopping: ", n_stop_update, " slabs by the velocity update (<= ",
                update_tol, "), ", n_stop_defect, " by the defect (< ", nonlin_tol, ")");
  Output::print("slab solver ", krylov ? "fgmres/" + slab_prec : std::string("direct"),
                ": ", n_factor > 0 ? n_factor : n_solves, " factorisations",
                krylov ? ", " + std::to_string(n_krylov) + " fgmres iterations ("
                           + std::to_string(n_krylov_fail) + " not converged)"
                       : std::string(""),
                "; wall time assembly ", tm_assemble, " s, slab matrix ", tm_build,
                " s, factorisation ", tm_factor, " s, solves ", tm_solve, " s");
  Output::print("node matrices: ", n_nodes_assembled, " assembled, ", n_nodes_reused,
                " reused; time derivative: ", n_derivative, " solves, ", n_dfactor,
                " factorisations, ", n_dkrylov, " fgmres iterations, ", tm_derivative, " s");
  if(restart_dg)
    Output::print("cGP restarts (", restart_adaptive ? "indicator, theta " + std::to_string(restart_theta)
                                                     : std::string("fixed"), "): ", n_restart_slabs,
                  " accepted dG slabs; ", n_restarts, " restarts completed (at most ",
                  restart_most, " slabs), ", n_restart_interrupted,
                  " interrupted by a mesh change (started again), ", n_restart_capped,
                  " stopped by vtnse_cgp_restart_max)");
  if(start_projection)
    Output::print("start projection: ", n_projections, " (last |U - PU|_L2 ",
                  last_projection_change, ")");
  if(check_global)
    Output::print(std::setprecision(10), "global velocity errors: L2L2(u_h) ", std::sqrt(gl_uh2),
                  " L2L2(Pi_u) ", std::sqrt(gl_pu2), " Linf(u_h) ", gl_uh_max, " Linf(Pi_u) ",
                  gl_pu_max);
}

double TimeNavierStokes_Variational::convection_max(double) const
{
  double m = 0.0;
  for(size_t i = 0; i < n_u; ++i)
    m = std::max(m, std::hypot(X[i], X[n_u + i]));
  return m;
}

double TimeNavierStokes_Variational::minimal_step() const
{
  if(!(bool)db["vtsupg_adaptive_time"])
    return 0.0;
  return core->minimal_step();
}

const std::vector<double>& TimeNavierStokes_Variational::solution() const
{
  u1_copy.assign(X.begin(), X.begin() + n_u);
  return u1_copy;
}

const int* TimeNavierStokes_Variational::cell_dofs(int c, int& n_local) const
{
  auto space = core->get_navier_stokes().get_velocity_space();
  n_local = space->get_n_local_dof(c);
  return space->GetGlobalDOF(c);
}

void TimeNavierStokes_Variational::write_snapshot(int index)
{
  to_ns(output_state());
  if(d_valid(t))
    std::copy(d.begin(), d.end(), core->derivative().get_entries());
  core->set_time(t);
  core->output(index);
}

double TimeNavierStokes_Variational::estimator_norm() const
{
  auto& ns = core->get_navier_stokes();
  auto vspace = ns.get_velocity_space();
  auto pspace = ns.get_pressure_space();
  const TCollection* coll = vspace->GetCollection();
  const double nu = 1. / TDatabase::ParamDB->RE_NR;
  const bool equal_order = TDatabase::ParamDB->VELOCITY_SPACE == TDatabase::ParamDB->PRESSURE_SPACE;
  const double delta0 = db["spg_delta0"], mu0 = db["spg_mu0"];
  int n_qp;
  const double *w, *xq, *yq;
  QuadratureFormulaDatabase::qf_from_degree(8, BFRefElements::BFUnitTriangle)
    ->GetFormulaData(n_qp, w, xq, yq);
  double wsum = 0.;
  for(int k = 0; k < n_qp; ++k)
    wsum += w[k];
  std::vector<double> phi(MaxN_BaseFunctions2D), dxi(MaxN_BaseFunctions2D),
    deta(MaxN_BaseFunctions2D), pxi(MaxN_BaseFunctions2D), peta(MaxN_BaseFunctions2D);
  double s = 0.0;
  for(int i = 0; i < coll->GetN_Cells(); ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    if(cell->GetN_Vertices() != 3)
      ErrThrow("estimator_norm: triangles only");
    double v[6];
    for(int k = 0; k < 3; ++k)
      cell->GetVertex(k)->GetCoords(v[2 * k], v[2 * k + 1]);
    const double j11 = v[2] - v[0], j12 = v[4] - v[0], j21 = v[3] - v[1], j22 = v[5] - v[1];
    const double det = j11 * j22 - j12 * j21, area = 0.5 * std::abs(det);
    double dK, mK;
    compute_SPG_parameters(cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE), nu, delta0, mu0,
                           equal_order, dK, mK);
    const BaseFunctions* bu = vspace->get_fe(i).GetBaseFunct();
    const BaseFunctions* bp = pspace->get_fe(i).GetBaseFunct();
    const int nlu = vspace->get_fe(i).GetN_DOF(), nlp = pspace->get_fe(i).GetN_DOF();
    const int* DU = vspace->GetGlobalDOF(i);
    const int* DP = pspace->GetGlobalDOF(i);
    for(int k = 0; k < n_qp; ++k)
    {
      bu->GetDerivatives(MultiIndex2D::D00, xq[k], yq[k], phi.data());
      bu->GetDerivatives(MultiIndex2D::D10, xq[k], yq[k], dxi.data());
      bu->GetDerivatives(MultiIndex2D::D01, xq[k], yq[k], deta.data());
      bp->GetDerivatives(MultiIndex2D::D10, xq[k], yq[k], pxi.data());
      bp->GetDerivatives(MultiIndex2D::D01, xq[k], yq[k], peta.data());
      double u1 = 0, u2 = 0, u1x = 0, u1y = 0, u2x = 0, u2y = 0, px = 0, py = 0;
      for(int l = 0; l < nlu; ++l)
      {
        const double gx = (j22 * dxi[l] - j21 * deta[l]) / det;
        const double gy = (-j12 * dxi[l] + j11 * deta[l]) / det;
        const double a = X[DU[l]], c = X[n_u + DU[l]];
        u1 += a * phi[l];
        u2 += c * phi[l];
        u1x += a * gx;
        u1y += a * gy;
        u2x += c * gx;
        u2y += c * gy;
      }
      for(int l = 0; l < nlp; ++l)
      {
        const double gx = (j22 * pxi[l] - j21 * peta[l]) / det;
        const double gy = (-j12 * pxi[l] + j11 * peta[l]) / det;
        px += X[2 * n_u + DP[l]] * gx;
        py += X[2 * n_u + DP[l]] * gy;
      }
      const double wq = w[k] * area / wsum;
      const double r1 = u1 * u1x + u2 * u1y + px, r2 = u1 * u2x + u2 * u2y + py;
      const double dv = u1x + u2y;
      s += wq * (nu * (u1x * u1x + u1y * u1y + u2x * u2x + u2y * u2y) + mK * dv * dv
                 + dK * (r1 * r1 + r2 * r2));
    }
  }
  return std::sqrt(s);
}
#endif // __2D__
