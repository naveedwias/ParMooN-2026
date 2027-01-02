#include "TimeConvectionDiffusion_VariationalAFC.h"
#include "BaseCell.h"
#include "BlockFEMatrix.h"
#include "Joint.h"
#include "Vertex.h"
#include "BlockVector.h"
#include "ConvDiff.h"
#include "Database.h"
#include "Domain.h"
#include "LocalAssembling.h"
#include "MooNMD_Io.h"
#include "TimeDiscretizations.h"
#ifdef __2D__
#include "Assemble2D.h"
#include "AuxParam2D.h"
#include "SquareMatrix2D.h"
#else
#include "Assemble3D.h"
#include "AuxParam3D.h"
#include "SquareMatrix3D.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>

/* ************************************************************************* */
template <int d>
ParameterDatabase TimeConvectionDiffusion_VariationalAFC<d>::default_database()
{
  ParameterDatabase db("TimeConvectionDiffusion_VariationalAFC database");
  db.add("vtafc_scheme", "dg1",
         "variational time discretisation: cgp<k> (k >= 1), dg<k> (k >= 0), be (= dg0), "
         "cn (= cgp1)");
  db.add("vtafc_stabilisation", "smuas",
         "algebraic stabilisation in space (P1): bjk (AFC, Barrenechea, John & Knobloch 2017), "
         "kuzmin (AFC, Kuzmin 2007), mc (monolithic convex limiting), muas, smuas, bbk, none "
         "(Galerkin)",
         {"bjk", "kuzmin", "mc", "muas", "smuas", "bbk", "none"});
  db.add("vtafc_limiting", "space",
         "space: spatial limiting at every time node (stage 1); spacetime: space-time AFC "
         "(stage 2); low: the high-order slab solution limited towards a low-order one",
         {"space", "spacetime", "low"});
  db.add("vtafc_mass", "lumped",
         "mass matrix: lumped, or consistent (stage 1: M_C; stage 2: the consistent-mass "
         "correction as limited fluxes; low: the high-order slab with M_C)",
         {"lumped", "consistent"});
  db.add("vtafc_gamma_t", 1.0, "stage 2: factor of Q of the time limiter (4 recommended)",
         0.0, 1e10);
  db.add("vtafc_limit_time", true, "stage 2: false gives theta = 1 (the stage-1 scheme)");
  db.add("vtafc_time_theta", "pair",
         "stage 2: one theta per time flux (pair) or per spatial node (node)", {"pair", "node"});
  db.add("vtafc_reg", 0.0, "stage 2: delta of the C^1 regularisation of the limiter, 0: none",
         0.0, 1.0);
  db.add("vtafc_relax", "none",
         "relaxation of the bounds of the time limiter (stage 2, low): none, smooth, smooth1",
         {"none", "smooth", "smooth1"});
  db.add("vtafc_relax_space", "none",
         "relaxation of the bounds of the spatial limiter: none, smooth, smooth1",
         {"none", "smooth", "smooth1"});
  db.add("vtafc_omega", 1.0, "factor omega of the relaxation", 0.0, 1e10);
  db.add("vtafc_indicator", "reflect+lsq",
         "second difference of the smoothness indicator",
         {"graph", "reflect", "lsq", "reflect+lsq"});
  db.add("vtafc_flat", "range", "flat extrema: range (admit the local range) or none",
         {"range", "none"});
  db.add("vtafc_floor_c", 0.0,
         "floor of the relaxation c (max u - min u) (h_a / l)^s, 0: no floor", 0.0, 1e10);
  db.add("vtafc_floor_s", 1.5, "exponent s of the floor (1 < s < 2)", 0.0, 10.0);
  db.add("vtafc_high", "galerkin", "low: high-order slab solution galerkin or afc (stage 1)",
         {"galerkin", "afc"});
  db.add("vtafc_limit", true, "low: false returns the high-order solution");
  db.add("vtafc_bounds_given", false,
         "true: the bounds (vtafc_bound_lo, vtafc_bound_hi) are the global bounds G and the "
         "bounds of the violation statistics; false: the data range of u0 and the Dirichlet "
         "values at t = 0 (G = that range if vtafc_f_zero, else no global bounds)");
  db.add("vtafc_bound_lo", 0.0, "lower bound (vtafc_bounds_given)", -1e300, 1e300);
  db.add("vtafc_bound_hi", 1.0, "upper bound (vtafc_bounds_given)", -1e300, 1e300);
  db.add("vtafc_f_zero", true,
         "the source term and the Neumann data vanish (maximum principle with the data range)");
  db.add("vtafc_solver", "newton",
         "newton, or hybrid (Newton, Anderson acceleration with the low-order slab matrix, "
         "Newton)", {"newton", "hybrid"});
  db.add("vtafc_newton_tol", 1e-10, "Newton tolerance (Euclidean norm of the slab residual)",
         0.0, 1.0);
  db.add("vtafc_newton_maxiter", (size_t)50, "maximal Newton iterations per slab",
         (size_t)0, (size_t)100000);
  db.add("vtafc_newton_min_step", 1e-4, "smallest step of the Armijo line search", 0.0, 1.0);
  db.add("vtafc_jacobian_reuse", 0.0,
         "modified Newton: keep the factorised Jacobian while the full step reduces the residual "
         "by this factor (0: Newton; e.g. 0.9)", 0.0, 1.0);
  db.add("vtafc_newton_stall", (size_t)15, "hybrid: Newton iterations before Anderson",
         (size_t)0, (size_t)100000);
  db.add("vtafc_anderson_maxiter", (size_t)500, "hybrid: Anderson iterations",
         (size_t)0, (size_t)100000);
  db.add("vtafc_transfer", "conservative",
         "adaptive meshes: transfer of the solution, conservative (FCT-constrained L2 "
         "projection) or interpolation", {"conservative", "interpolation"});
  db.add("vtafc_anderson_matrix", "low",
         "hybrid: preconditioner of Anderson: low (low-order slab matrix) or frozen (limiters "
         "frozen at the start, one factorisation per slab)", {"low", "frozen"});
  db.add("vtafc_anderson_depth", (size_t)10, "hybrid: Anderson depth", (size_t)1,
         (size_t)1000);
  db.add("vtafc_jacobian", "exact",
         "Newton's Jacobian: exact (the generalised Jacobian on the current branch of the "
         "limiters, as galerkit) or fd (coloured finite differences)", {"exact", "fd"});
  db.add("vtafc_bbk_p", 10.0, "exponent p of BBK", 0.0, 1e3);
  db.add("vtafc_gamma_scale", 1.0, "factor of gamma_i of BJK", 0.0, 1e10);
  db.add("vtafc_nodal_output", "",
         "file for the final nodal values (x y [z] u per line); empty: none");
  db.add("vtafc_verbose_steps", (size_t)0, "print statistics every n steps (0: never)",
         (size_t)0, (size_t)1000000);
  return db;
}

/* ************************************************************************* */
template <int d>
TimeConvectionDiffusion_VariationalAFC<d>::TimeConvectionDiffusion_VariationalAFC(
  const TDomain& domain, const ParameterDatabase& param_db, const Example_TimeCD& ex)
 : db(default_database()), example(ex)
{
  db.merge(LocalAssembling<d>::default_local_assembling_database(), true);
  db.merge(TimeDiscretization::default_TimeDiscretization_database(), true);
  db.merge(param_db, false);
  init(domain.get_grid_collections().front());
}

template <int d>
TimeConvectionDiffusion_VariationalAFC<d>::TimeConvectionDiffusion_VariationalAFC(
  const TCollection* coll, const ParameterDatabase& param_db, const Example_TimeCD& ex)
 : db(default_database()), example(ex)
{
  db.merge(LocalAssembling<d>::default_local_assembling_database(), true);
  db.merge(TimeDiscretization::default_TimeDiscretization_database(), true);
  db.merge(param_db, false);
  init(coll);
}

template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::init(const TCollection* coll)
{
  double t0 = SpaceTimeAFC::wall_time();
  space = std::make_shared<FESpace>(coll, "space", example.get_bc(0), 1);
  double t1 = SpaceTimeAFC::wall_time();
  build_mesh();
  double t2 = SpaceTimeAFC::wall_time();
  assemble_matrices();
  double t3 = SpaceTimeAFC::wall_time();
  read_options();
  if(std::getenv("VTAFC_PROFILE"))
    Output::print("    init: space ", t1 - t0, " s, mesh ", t2 - t1, " s, assembly ", t3 - t2,
                  " s, stabilisation ", SpaceTimeAFC::wall_time() - t3, " s");
  Output::print("VariationalAFC: ", mesh.N, " vertices (", space->get_n_active(), " free), ",
                op->graph().nE, " edges, scheme ", scheme->name(), ", stabilisation ",
                SpaceTimeAFC::to_string(op->method()), ", limiting ", opt.limiting);
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::build_mesh()
{
  const TCollection* coll = space->GetCollection();
  int N = space->get_n_dof();
  mesh.dim = d;
  mesh.N = N;
  mesh.X.assign(N * d, 0.0);
#ifdef __2D__
  // P1 on triangles: the local dof k lies at the vertex k (GetDOFPosition searches the cells
  // for every dof, quadratic in N on the adaptive meshes)
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    const int* dof = space->GetGlobalDOF(c);
    for(int k = 0; k < 3; ++k)
    {
      mesh.X[2 * dof[k]] = coll->GetCell(c)->GetVertex(k)->GetX();
      mesh.X[2 * dof[k] + 1] = coll->GetCell(c)->GetVertex(k)->GetY();
    }
  }
#else
  for(int i = 0; i < N; ++i)
    space->GetDOFPosition(i, mesh.X[3 * i], mesh.X[3 * i + 1], mesh.X[3 * i + 2]);
#endif
  int nc = coll->GetN_Cells();
  mesh.cells.resize(nc * (d + 1));
  mesh.boundary.assign(N, 0);
  for(int c = 0; c < nc; ++c)
  {
    if(space->get_n_local_dof(c) != (unsigned)(d + 1))
      ErrThrow("VariationalAFC: P1 on simplices only (cell ", c, " has ",
               space->get_n_local_dof(c), " dofs)");
    const int* dof = space->GetGlobalDOF(c);
    for(int k = 0; k <= d; ++k)
      mesh.cells[c * (d + 1) + k] = dof[k];
    const TBaseCell* cell = coll->GetCell(c);
    const FiniteElement& fe = space->get_fe(c);
    const FEDescriptor* desc = fe.GetFEDesc();
    for(int j = 0; j < cell->GetN_Joints(); ++j)
      if(!cell->GetJoint(j)->InnerJoint())
      {
        const int* jd = desc->GetJointDOF(j);
        for(int k = 0; k < desc->GetN_JointDOF(); ++k)
          mesh.boundary[dof[jd[k]]] = 1;
      }
  }
  mesh.build_vertex_cells();
  isfree.assign(N, 0);
  for(int i = 0; i < space->get_n_active(); ++i)
    isfree[i] = 1;
}

namespace
{
SpaceTimeAFC::Csr to_csr(const FEMatrix& M)
{
  int n = M.get_n_rows();
  const int* rp = M.get_row_ptr();
  const int* cols = M.get_vector_columns();
  const double* v = M.GetEntries();
  std::vector<int> r, c;
  std::vector<double> vals;
  for(int i = 0; i < n; ++i)
    for(int k = rp[i]; k < rp[i + 1]; ++k)
    {
      r.push_back(i);
      c.push_back(cols[k]);
      vals.push_back(v[k]);
    }
  return SpaceTimeAFC::Csr::from_triplets(n, n, r, c, vals);
}
} // namespace

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::assemble_matrices()
{
  using SquareMatrixD = typename Template_names<d>::SquareMatrixD;
#ifdef __3D__
  BlockFEMatrix stiff = BlockFEMatrix::CD3D(space);
  BlockFEMatrix mass = BlockFEMatrix::CD3D(space);
#else
  BlockFEMatrix stiff = BlockFEMatrix::CD2D(space);
  BlockFEMatrix mass = BlockFEMatrix::CD2D(space);
#endif
  BlockVector rhs(stiff, true), sol(stiff, false);
  FEFunction fefct(space, "c", sol.get_entries());
  std::vector<const FEFunction*> fefcts = {&fefct};
  ParameterDatabase ladb(db);
  ladb["space_discretization_type"] = "galerkin";
  TDatabase::TimeDB->CURRENTTIME = db["time_start"];
  t_assembly = db["time_start"];
  if(example.convection_time_factor && example.convection_time_factor(t_assembly) == 0.0)
    ErrThrow("VariationalAFC: the convection factor vanishes at the assembly time ", t_assembly);
  LocalAssembling<d> la(ladb, LocalAssembling_type::TCDStiffMassRhs, fefcts,
                        example.get_coeffs());
  auto sblock = stiff.get_blocks_uniquely()[0].get();
  auto mblock = mass.get_blocks_uniquely()[0].get();
  SquareMatrixD* sq[2] = {reinterpret_cast<SquareMatrixD*>(sblock),
                          reinterpret_cast<SquareMatrixD*>(mblock)};
  sq[0]->reset();
  sq[1]->reset();
  double* rhs_entries = rhs.get_entries();
  const FESpace* sp = space.get();
  auto* bc = sp->get_boundary_condition();
  auto* bv = example.get_bd(0);
  // natural boundary conditions on all rows: assemble_dirichlet_rows = true (as ParMooN's AFC)
#ifdef __2D__
  Assemble2D(1, &sp, 2, sq, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bv, la, true);
#else
  Assemble3D(1, &sp, 2, sq, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bv, la, true);
#endif
  A = to_csr(*sblock);
  Mc = to_csr(*mblock);
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::load(double t, std::vector<double>& F) const
{
  using SquareMatrixD = typename Template_names<d>::SquareMatrixD;
  F.assign(mesh.N, 0.0);
  if(db["vtafc_f_zero"])
    return;  // f = 0: no load (saves an assembly per time node)
#ifdef __3D__
  BlockFEMatrix stiff = BlockFEMatrix::CD3D(space);
#else
  BlockFEMatrix stiff = BlockFEMatrix::CD2D(space);
#endif
  BlockVector rhs(stiff, true), sol(stiff, false);
  FEFunction fefct(space, "c", sol.get_entries());
  std::vector<const FEFunction*> fefcts = {&fefct};
  ParameterDatabase ladb(db);
  ladb["space_discretization_type"] = "galerkin";
  double t_old = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = t;
  LocalAssembling<d> la(ladb, LocalAssembling_type::TCDRhsOnly, fefcts, example.get_coeffs());
  double* rhs_entries = rhs.get_entries();
  const FESpace* sp = space.get();
  auto* bc = sp->get_boundary_condition();
  auto* bv = example.get_bd(0);
#ifdef __2D__
  Assemble2D(1, &sp, 0, (SquareMatrixD**)nullptr, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bv,
             la, true);
#else
  Assemble3D(1, &sp, 0, (SquareMatrixD**)nullptr, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bv,
             la, true);
#endif
  TDatabase::TimeDB->CURRENTTIME = t_old;
  for(int i = 0; i < mesh.N; ++i)
    F[i] = rhs_entries[i];
}

/* ************************************************************************* */
template <int d>
double TimeConvectionDiffusion_VariationalAFC<d>::conv_factor(double t) const
{
  if(!example.convection_time_factor)
    return 1.0;
  return example.convection_time_factor(t) / example.convection_time_factor(t_assembly);
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::dirichlet(double t,
                                                          std::vector<double>& g) const
{
  g.assign(mesh.N, 0.0);
  double t_old = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = t;
  FEFunction f(space, "g", g.data());
  f.SetDirichletBC(example.get_bc(0), example.get_bd(0));
  TDatabase::TimeDB->CURRENTTIME = t_old;
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::read_options()
{
  scheme.reset(new VariationalTimeScheme(db["vtafc_scheme"].get<std::string>()));
  op.reset(new SpaceTimeAFC::AlgebraicStabilisation(
    A, isfree, mesh, SpaceTimeAFC::method_from_string(db["vtafc_stabilisation"]),
    db["vtafc_bbk_p"], db["vtafc_gamma_scale"]));
  opt.limiting = db["vtafc_limiting"].get<std::string>();
  opt.mass = db["vtafc_mass"].get<std::string>();
  opt.gamma_t = db["vtafc_gamma_t"];
  opt.limit_time = db["vtafc_limit_time"];
  opt.time_theta = db["vtafc_time_theta"].get<std::string>();
  opt.reg = db["vtafc_reg"];
  std::string relax = db["vtafc_relax"];
  opt.relax.kind = relax == "none" ? "" : relax;
  std::string rs = db["vtafc_relax_space"];
  opt.relax_space = rs == "none" ? "" : rs;
  opt.relax.omega = db["vtafc_omega"];
  opt.relax.indicator = SpaceTimeAFC::indicator_from_string(db["vtafc_indicator"]);
  opt.relax.flat_range = db["vtafc_flat"].is("range");
  double fc = db["vtafc_floor_c"];
  opt.relax.floor = fc > 0.0;
  opt.relax.floor_c = fc;
  opt.relax.floor_s = db["vtafc_floor_s"];
  opt.high = db["vtafc_high"].get<std::string>();
  opt.limit = db["vtafc_limit"];
  opt.bounds_given = db["vtafc_bounds_given"];
  opt.lo = db["vtafc_bound_lo"];
  opt.hi = db["vtafc_bound_hi"];
  opt.newton.solver = db["vtafc_solver"].get<std::string>();
  opt.newton.tol = db["vtafc_newton_tol"];
  opt.newton.maxiter = (size_t)db["vtafc_newton_maxiter"];
  opt.newton.min_step = db["vtafc_newton_min_step"];
  opt.newton.reuse = db["vtafc_jacobian_reuse"];
  opt.newton.stall = (size_t)db["vtafc_newton_stall"];
  opt.newton.anderson_maxiter = (size_t)db["vtafc_anderson_maxiter"];
  opt.newton.anderson_depth = (size_t)db["vtafc_anderson_depth"];
  opt.newton.anderson_matrix = db["vtafc_anderson_matrix"].get<std::string>();
  opt.newton.exact_jacobian = db["vtafc_jacobian"].is("exact");
}

/* ************************************************************************* */
template <int d>
std::unique_ptr<SpaceTimeAFC::Runner> TimeConvectionDiffusion_VariationalAFC<d>::make_runner()
{
  std::unique_ptr<SpaceTimeAFC::Runner> run(
    new SpaceTimeAFC::Runner(*op, mesh, Mc, *scheme, opt));
  run->load = [this](double t, std::vector<double>& F) { load(t, F); };
  run->dirichlet = [this](double t, std::vector<double>& g) { dirichlet(t, g); };
  run->f_zero = db["vtafc_f_zero"];
  if(example.convection_time_factor)
    run->speed = [this](double t) { return conv_factor(t); };
  return run;
}

template <int d>
std::vector<double> TimeConvectionDiffusion_VariationalAFC<d>::initial_value(double t) const
{
  TDatabase::TimeDB->CURRENTTIME = t;
  std::vector<double> u0(mesh.N, 0.0);
  {
    FEFunction f(space, "u0", u0.data());
    f.Interpolate(example.get_initial_cond(0));
  }
  std::vector<double> g;
  dirichlet(t, g);
  for(int i = 0; i < mesh.N; ++i)
    if(!isfree[i])
      u0[i] = g[i];
  return u0;
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::solve()
{
  // initial value: interpolation of the example's initial condition
  double t0 = db["time_start"];
  t_end = db["time_end"];
  double dt = db["time_step_length"];
  TDatabase::TimeDB->CURRENTTIME = t0;
  std::vector<double> u0(mesh.N, 0.0);
  {
    FEFunction f(space, "u0", u0.data());
    f.Interpolate(example.get_initial_cond(0));
  }
  SpaceTimeAFC::Runner run(*op, mesh, Mc, *scheme, opt);
  run.load = [this, t0](double t, std::vector<double>& F) { load(t0 + t, F); };
  run.dirichlet = [this, t0](double t, std::vector<double>& g) { dirichlet(t0 + t, g); };
  run.f_zero = db["vtafc_f_zero"];
  if(example.convection_time_factor)
    run.speed = [this, t0](double t) { return conv_factor(t0 + t); };
  size_t every = db["vtafc_verbose_steps"];
  run.callback = [every](int n, double t, const std::vector<double>& un)
  {
    if(every > 0 && n % (int)every == 0)
    {
      double mn = *std::min_element(un.begin(), un.end());
      double mx = *std::max_element(un.begin(), un.end());
      Output::print("  step ", n, "  t = ", t, "  min u = ", mn, "  max u = ", mx);
    }
  };
  res = run.run(u0, dt, t_end - t0);
  u = res.u;
  TDatabase::TimeDB->CURRENTTIME = t_end;
}

/* ************************************************************************* */
template <int d>
std::array<double, 4> TimeConvectionDiffusion_VariationalAFC<d>::errors() const
{
  TDatabase::TimeDB->CURRENTTIME = t_end;
  std::vector<double> uh(u);
  FEFunction f(space, "u", uh.data());
  std::array<double, 5> err;
#ifdef __3D__
  TAuxParam3D aux;
  MultiIndex3D der[4] = {MultiIndex3D::D000, MultiIndex3D::D100, MultiIndex3D::D010,
                         MultiIndex3D::D001};
  const FESpace* sp = space.get();
  f.GetErrors(example.get_exact(0), d + 1, der, 5, conv_diff_l2_h1_linf_error<d>,
              example.get_coeffs(), &aux, 1, &sp, err.data());
#else
  TAuxParam2D aux;
  MultiIndex2D der[3] = {MultiIndex2D::D00, MultiIndex2D::D10, MultiIndex2D::D01};
  const FESpace* sp = space.get();
  f.GetErrors(example.get_exact(0), d + 1, der, 5, conv_diff_l2_h1_linf_error<d>,
              example.get_coeffs(), &aux, 1, &sp, err.data(), false,
              [](const TBaseCell*, int) { return false; }, db);
#endif
  if(std::getenv("VTAFC_DEBUG"))
    Output::print("GetErrors: ", err[0], " ", err[1], " ", err[2], " ", err[3], " ", err[4]);
  double emax = 0.0;
  std::vector<double> z(mesh.N);
  for(int i = 0; i < mesh.N; ++i)
  {
    double vals[5];  // u, the d derivatives, the Laplacian (2D: 4, 3D: 5 values)
#ifdef __2D__
    example.get_exact(0)(mesh.X[2 * i], mesh.X[2 * i + 1], vals);
#else
    example.get_exact(0)(mesh.X[3 * i], mesh.X[3 * i + 1], mesh.X[3 * i + 2], vals);
#endif
    z[i] = vals[0] - u[i];
    emax = std::max(emax, std::abs(z[i]));
  }
  double dh = op->bh(u.data(), z.data());
  return {err[0], err[1], emax, std::sqrt(std::max(dh, 0.0))};
}

/* ************************************************************************* */
template <int d>
void TimeConvectionDiffusion_VariationalAFC<d>::output()
{
  std::array<double, 4> e = errors();
  double mn = *std::min_element(u.begin(), u.end());
  double mx = *std::max_element(u.begin(), u.end());
  Output::print(std::setprecision(10), "VariationalAFC result at t = ", t_end);
  Output::print(std::setprecision(10), "  L2      : ", e[0]);
  Output::print(std::setprecision(10), "  H1-semi : ", e[1]);
  Output::print(std::setprecision(10), "  max(vtx): ", e[2]);
  Output::print(std::setprecision(10), "  d_h     : ", e[3]);
  Output::print(std::setprecision(10), "  min u   : ", mn, "   max u: ", mx);
  Output::print(std::setprecision(6), "  bounds [", res.lo, ", ", res.hi,
                "]  overshoot ", res.max_overshoot, "  undershoot ", res.max_undershoot,
                "  (at t_n: ", res.max_overshoot_tn, ", ", res.max_undershoot_tn, ")");
  Output::print("  steps ", res.steps, "  Newton iterations ", res.newton_total, " (Jacobians ",
                res.jacobians, ", max ",
                res.newton_max, ")  fixed-point steps ", res.fixed_point_steps,
                "  Anderson ", res.anderson_steps, "/", res.anderson_its,
                "  not converged ", res.not_converged.size(), "  residual max ",
                res.residual_max, "  FD colours ", res.jacobian_colours);
  if(opt.limiting == "low")
    Output::print("  low: theta_min ", res.theta_min, "  limited fraction ",
                  res.limited_fraction, "  low-order violation ", res.low_order_violation);
  Output::print("  solve time ", res.solve_time, " s");
  std::string file = db["vtafc_nodal_output"];
  if(!file.empty())
  {
    std::ofstream os(file);
    os << std::setprecision(17);
    for(int i = 0; i < mesh.N; ++i)
    {
      for(int l = 0; l < d; ++l)
        os << mesh.X[i * d + l] << " ";
      os << u[i] << "\n";
    }
  }
}

#ifdef __3D__
template class TimeConvectionDiffusion_VariationalAFC<3>;
#else
template class TimeConvectionDiffusion_VariationalAFC<2>;
#endif
