#ifdef __2D__
#include "TimeNavierStokesSPG.h"
#include "Assemble2D.h"
#include "Database.h"
#include "FEDatabase.h"
#include "LocalAssembling.h"
#include "Matrix2D.h"
#include "MooNMD_Io.h"
#include "NSE_SPG_ErrorEstimator.h"
#include "SquareMatrix2D.h"
#include "AuxParam2D.h"
#include "MainUtilities.h"
#include "QuadratureFormulaDatabase.h"
#include "BaseFunctions.h"
#include "BaseCell.h"
#include "Vertex.h"
#include "BoundEdge.h"
#include "Joint.h"
#include "FiniteElement.h"
#include "NSE_local_assembling_routines.h"
#include <algorithm>
#include <cmath>

TimeNavierStokesSPG::TimeNavierStokesSPG(const TDomain& domain,
  const ParameterDatabase& param_db, const Example_TimeNSE2D& example)
 : domain(domain), time_example(example),
   steady_example(example.get_stationary_example()),
   ns(domain, param_db, steady_example),
   M(BlockFEMatrix::NSE2D_Type14(ns.get_velocity_space(), ns.get_pressure_space())),
   S(BlockFEMatrix::NSE2D_Type14(ns.get_velocity_space(), ns.get_pressure_space())),
   ud(ns.get_solution()), ud_old(ns.get_solution()), u_saved(ns.get_solution()),
   ud_saved(ns.get_solution()), ud_old_saved(ns.get_solution()),
   u_pred(ns.get_solution()), rhs(ns.get_rhs()),
   solver(param_db), db(param_db), t(0.), last_error(-1.), n_picard(0), sigma_S(0.),
   last_estimate_t(-1.), dt_alpha(0.), min_delta(0.),
   est_sol(ns.get_solution()), est_ud(ns.get_solution()), est_t(0.),
   has_est(false),
   aux_check(domain, param_db, [](NavierStokes<2>& sys, BlockFEMatrix& Mat,
                                  const ParameterDatabase& la_db)
                               { assemble_mass(sys, Mat, la_db); })
{
  n_u = ns.get_velocity_space()->get_n_dof();
  n_p = ns.get_pressure_space()->get_n_dof();
  n_active_u = ns.get_velocity_space()->get_n_active();
  ud.reset();
  ud_old.reset();
  ud_old_saved.reset();
  nonlin_tol = db["nonlinloop_epsilon"];
  maxit = db["nonlinloop_maxit"];
  ud_fct.reset(new TFEVectFunct2D(ns.get_velocity_space(), "dt_u", ud.get_entries(), 2));
  ns.add_to_output(ud_fct.get());
  t = db["time_start"];
  // lower bound of the step size: alpha min_K delta_K
  dt_alpha = db.contains("tnse_dt_alpha") ? (double) db["tnse_dt_alpha"] : 0.;
  {
    const TCollection* coll = ns.get_velocity_space()->GetCollection();
    const double nu = 1./TDatabase::ParamDB->RE_NR;
    const bool equal_order = (TDatabase::ParamDB->VELOCITY_SPACE
                              == TDatabase::ParamDB->PRESSURE_SPACE);
    const double delta0 = db["spg_delta0"], mu0 = db["spg_mu0"];
    min_delta = 1e300;
    for(int i = 0; i < coll->GetN_Cells(); ++i)
    {
      double dK, mK;
      compute_SPG_parameters(
        coll->GetCell(i)->Get_hK(TDatabase::ParamDB->CELL_MEASURE), nu, delta0,
        mu0, equal_order, dK, mK);
      min_delta = std::min(min_delta, dK);
    }
  }
}

// L2 projection of the initial condition u_0 onto the velocity space (u_0 is
// evaluated at TDatabase::TimeDB->CURRENTTIME = time_start), Dirichlet dofs from
// the boundary data (the lifting of the manuscript): M x = (u_0, phi_i) on the
// free dofs, solved by Jacobi-preconditioned CG
void TimeNavierStokesSPG::l2_projection_of_initial_velocity()
{
  ParameterDatabase db0(db);
  db0["spg_delta0"] = 0.;                     // plain mass matrix in A11, A22
  BlockFEMatrix Mg(BlockFEMatrix::NSE2D_Type14(ns.get_velocity_space(),
                                               ns.get_pressure_space()));
  assemble_mass(Mg, db0);
  auto block = Mg.get_blocks_uniquely()[0];
  const int* rowptr = block->get_row_ptr();
  const int* kcol = block->get_vector_columns();
  const double* ent = block->GetEntries();
  auto space = ns.get_velocity_space();
  const TCollection* coll = space->GetCollection();
  const Example_NSE2D& example = ns.get_example();
  int n_qp;
  const double *w, *xi, *eta;
  int degree = 2*space->get_fe(0).GetBaseFunct()->GetPolynomialDegree() + 6;
  QuadratureFormulaDatabase::qf_from_degree(degree, BFRefElements::BFUnitTriangle)
    ->GetFormulaData(n_qp, w, xi, eta);
  double wsum = 0.;
  for(int q = 0; q < n_qp; ++q)
    wsum += w[q];
  BlockVector& sol = ns.get_solution();
  for(int c = 0; c < 2; ++c)
  {
    std::vector<double> b(n_u, 0.), phi(MaxN_BaseFunctions2D);
    for(int i = 0; i < coll->GetN_Cells(); ++i)
    {
      const TBaseCell* cell = coll->GetCell(i);
      double v[6];
      for(int k = 0; k < 3; ++k)
      {
        v[2*k] = cell->GetVertex(k)->GetX();
        v[2*k+1] = cell->GetVertex(k)->GetY();
      }
      double area = 0.5*std::abs((v[2]-v[0])*(v[5]-v[1]) - (v[4]-v[0])*(v[3]-v[1]));
      const FiniteElement& fe = space->get_fe(i);
      const BaseFunctions* bf = fe.GetBaseFunct();
      int n_loc = fe.GetN_DOF();
      const int* DOF = space->GetGlobalDOF(i);
      for(int q = 0; q < n_qp; ++q)
      {
        double x = v[0] + xi[q]*(v[2]-v[0]) + eta[q]*(v[4]-v[0]);
        double y = v[1] + xi[q]*(v[3]-v[1]) + eta[q]*(v[5]-v[1]);
        double ue[4];
        time_example.get_initial_cond(c)(x, y, ue);
        bf->GetDerivatives(MultiIndex2D::D00, xi[q], eta[q], phi.data());
        double wq = w[q]*area/wsum;
        for(int k = 0; k < n_loc; ++k)
          b[DOF[k]] += wq*ue[0]*phi[k];
      }
    }
    // unknowns: free dofs; Dirichlet entries (boundary data) already in x
    double* x = sol.get_entries() + c*n_u;
    const size_t na = n_active_u;
    auto matvec = [&](const std::vector<double>& p, std::vector<double>& q)
    {
      for(size_t r = 0; r < na; ++r)
      {
        double s_ = 0.;
        for(int j = rowptr[r]; j < rowptr[r+1]; ++j)
          if((size_t) kcol[j] < na)
            s_ += ent[j]*p[kcol[j]];
        q[r] = s_;
      }
    };
    std::vector<double> diag(na, 1.), rhs(na), xa(na);
    for(size_t r = 0; r < na; ++r)
    {
      double s_ = b[r];
      for(int j = rowptr[r]; j < rowptr[r+1]; ++j)
      {
        if((size_t) kcol[j] >= na)
          s_ -= ent[j]*x[kcol[j]];
        else if((size_t) kcol[j] == r)
          diag[r] = ent[j];
      }
      rhs[r] = s_;
      xa[r] = x[r];
    }
    std::vector<double> rr(na), z(na), p(na), Ap(na);
    matvec(xa, Ap);
    double rz = 0., r0 = 0.;
    for(size_t r = 0; r < na; ++r)
    {
      rr[r] = rhs[r] - Ap[r];
      z[r] = rr[r]/diag[r];
      p[r] = z[r];
      rz += rr[r]*z[r];
      r0 += rhs[r]*rhs[r];
    }
    r0 = std::sqrt(r0);
    int it = 0;
    for(; it < 5000; ++it)
    {
      double rn = 0.;
      for(size_t r = 0; r < na; ++r)
        rn += rr[r]*rr[r];
      if(std::sqrt(rn) <= 1e-14*std::max(r0, 1e-300))
        break;
      matvec(p, Ap);
      double pAp = 0.;
      for(size_t r = 0; r < na; ++r)
        pAp += p[r]*Ap[r];
      double a = rz/pAp;
      double rz_new = 0.;
      for(size_t r = 0; r < na; ++r)
      {
        xa[r] += a*p[r];
        rr[r] -= a*Ap[r];
        z[r] = rr[r]/diag[r];
        rz_new += rr[r]*z[r];
      }
      for(size_t r = 0; r < na; ++r)
        p[r] = z[r] + rz_new/rz*p[r];
      rz = rz_new;
    }
    for(size_t r = 0; r < na; ++r)
      x[r] = xa[r];
    Output::print<2>("L2 projection of u_0, component ", c, ": ", it,
                     " CG iterations");
  }
}

void TimeNavierStokesSPG::initialize()

{
  // initial condition and (Ud^0, P^0)
  t = db["time_start"];
  TDatabase::TimeDB->CURRENTTIME = t;
  const Example_NSE2D& example = ns.get_example();
  BlockVector& sol = ns.get_solution();
  ns.get_velocity().GetComponent(0)->Interpolate(time_example.get_initial_cond(0));
  ns.get_velocity().GetComponent(1)->Interpolate(time_example.get_initial_cond(1));
  set_dirichlet_values(t, sol);
  std::string init = db.contains("tnse_initial_value")
                     ? db["tnse_initial_value"].value_as_string() : "l2_projection";
  if(init == "l2_projection")
  {
    // the choice of the manuscript (Section 2.4): U^0 = L2 projection of u_0
    l2_projection_of_initial_velocity();
  }
  else if(init == "consistent_projection")
  {
    // the projection solves the steady stabilized operator A^b alone; without
    // Dirichlet velocity data (e.g. periodic in all directions) a constant
    // velocity lies in its kernel and the projection is not defined
    if(n_active_u == n_u)
      ErrThrow("tnse_initial_value consistent_projection needs Dirichlet data "
               "for the velocity (without them, e.g. with periodic boundaries "
               "in all directions, a constant velocity is undetermined); use "
               "l2_projection or interpolation");
    // The interpolant of u(t0) is not consistent with the discrete
    // constraint (divergence row with PSPG); its component in the stiff modes
    // (stiffness ~ 1/(delta_0 h^2)) is carried on by the trapezoidal rule with
    // factor ~ -1 and pollutes the pressure, which is the multiplier of the
    // constraint (L2 pressure error O(1) on fine meshes with fixed steps).
    // Projection: the stabilized equations at t0 with the exact time
    // derivative, linearized at b = I_h u(t0):
    //   A^b (U0, P0) = L(t0) - M^b I_h d_t u(t0),   U0 = g(t0) on the boundary.
    const double eps = 1e-5*std::max(1., std::abs(t));
    BlockVector up(sol), um(sol), ut(sol);
    for(int sgn : {1, -1})
    {
      TDatabase::TimeDB->CURRENTTIME = t + sgn*eps;
      BlockVector& v = (sgn > 0) ? up : um;
      TFEVectFunct2D vf(ns.get_velocity_space(), "v", v.get_entries(), 2);
      vf.GetComponent(0)->Interpolate(example.get_exact(0));
      vf.GetComponent(1)->Interpolate(example.get_exact(1));
    }
    TDatabase::TimeDB->CURRENTTIME = t;
    ut.reset();
    for(size_t i = 0; i < 2*n_u; ++i)
      ut.get_entries()[i] = (up.get_entries()[i] - um.get_entries()[i])/(2.*eps);
    ns.assemble_linear_terms();    // A^b, L(t0), b = I_h u(t0)
    assemble_mass(M, db);          // M^b
    rhs = ns.get_rhs();
    M.apply_scaled_add(ut, rhs, -1.);
    rhs.copy_nonactive(ns.get_rhs());
    sol.copy_nonactive(rhs);
    solver.solve(ns.get_matrix(), rhs, sol);
    project_pressure();
  }
  else if(init != "interpolation")
    ErrThrow("tnse_initial_value must be l2_projection, consistent_projection "
             "or interpolation");
  if(db.contains("trab2_first_step") && !db["trab2_first_step"].is("semidiscrete"))
  {
    // the first step consists of one or two backward Euler steps, which need no
    // initial time derivative: Ud^0 is used only for their initial iterate
    ud.reset();
    set_dirichlet_time_derivative(t, ud);
    ud_old = ud;
  }
  else
  {
    // TR is not L-stable: the part of U^0 in the stiff modes (inconsistent
    // with the PSPG constraint) is carried on with factor ~ -1 and pollutes
    // the pressure; in fixed-step mode nothing removes it (no averaging)
    if(init != "consistent_projection" && db.contains("trab2_adaptive")
       && !db["trab2_adaptive"].get<bool>())
      Output::warn("TimeNavierStokesSPG", "fixed steps, trab2_first_step "
                   "semidiscrete and tnse_initial_value ", init, ": the "
                   "pressure keeps an O(1) error from the inconsistent initial "
                   "value; use trab2_first_step backward_euler");
    initial_time_derivative(t);
  }
}

void TimeNavierStokesSPG::assemble_mass(NavierStokes<2>& sys,
  BlockFEMatrix& Mat, const ParameterDatabase& la_db)
{
  const TFEVectFunct2D& u = sys.get_velocity();
  auto u1 = u.GetComponent(0);
  auto u2 = u.GetComponent(1);
  std::vector<const TFEFunction2D*> fcts = {u1.get(), u2.get()};
  LocalAssembling<2> la(la_db, LocalAssembling_type::TimeNavierStokesMass,
                        fcts, sys.get_example().get_coeffs());
  // block layout of NSTYPE 14 (row-major): A11 A12 B1T / A21 A22 B2T / B1 B2 C
  auto blocks = Mat.get_blocks_uniquely();
  if(blocks.size() != 9)
    ErrThrow("unexpected number of blocks: ", blocks.size());
  for(auto& b : blocks)
    b->reset();
  TSquareMatrix2D* sq[5] = {
    reinterpret_cast<TSquareMatrix2D*>(blocks[0].get()),
    reinterpret_cast<TSquareMatrix2D*>(blocks[1].get()),
    reinterpret_cast<TSquareMatrix2D*>(blocks[3].get()),
    reinterpret_cast<TSquareMatrix2D*>(blocks[4].get()),
    reinterpret_cast<TSquareMatrix2D*>(blocks[8].get())};
  TMatrix2D* re[4] = {
    reinterpret_cast<TMatrix2D*>(blocks[6].get()),
    reinterpret_cast<TMatrix2D*>(blocks[7].get()),
    reinterpret_cast<TMatrix2D*>(blocks[2].get()),
    reinterpret_cast<TMatrix2D*>(blocks[5].get())};
  const TFESpace2D* spaces[2] = {sys.get_velocity_space().get(),
                                 sys.get_pressure_space().get()};
  BoundCondFunct2D* bc[3] = {sys.get_velocity_space()->get_boundary_condition(),
                             sys.get_velocity_space()->get_boundary_condition(),
                             sys.get_pressure_space()->get_boundary_condition()};
  BoundValueFunct2D* bd[3] = {sys.get_example().get_bd(0), sys.get_example().get_bd(1),
                              sys.get_example().get_bd(2)};
  // some LocalAssembling setups declare right-hand sides which are not
  // needed here; provide scratch vectors for them
  int n_rhs = la.get_n_rhs();
  BlockVector scratch(sys.get_rhs());
  scratch.reset();
  double* rhs_array[3] = {scratch.block(0), scratch.block(1), scratch.block(2)};
  const TFESpace2D* rhs_spaces[3] = {spaces[0], spaces[0], spaces[1]};
  Assemble2D(2, spaces, 5, sq, 4, re, n_rhs, rhs_array, rhs_spaces,
             bc, bd, la, false);
}

// L2 norm of the velocity part by quadrature. (An assembled mass matrix is
// not usable here: its Dirichlet rows are identity rows, which weight the
// boundary values with 1 instead of O(h^2), and the Galerkin mass routine
// of ParMooN writes the second component into a different block than the
// SUPG/PSPG layout used for M.)
double TimeNavierStokesSPG::l2_norm_velocity(const BlockVector& v)
{
  auto space = ns.get_velocity_space();
  double s = 0.;
  for(int c = 0; c < 2; ++c)
  {
    TFEFunction2D f(space, "e", const_cast<double*>(v.get_entries()) + c*n_u);
    double n = f.get_L2_norm();
    s += n*n;
  }
  return std::sqrt(s);
}

// zero the Dirichlet entries of the velocity blocks of a vector
void TimeNavierStokesSPG::zero_velocity_dirichlet(BlockVector& v)
{
  for(int c = 0; c < 2; ++c)
    for(size_t i = n_active_u; i < n_u; ++i)
      v.get_entries()[c*n_u + i] = 0.;
}

void TimeNavierStokesSPG::set_dirichlet_values(double time, BlockVector& v)
{
  const double t_save = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = time;
  auto space = ns.get_velocity_space();
  for(int c = 0; c < 2; ++c)
  {
    TFEFunction2D comp(space, "bd", v.get_entries() + c*n_u);
    comp.SetDirichletBC(space->get_boundary_condition(),
                        ns.get_example().get_bd(c));
  }
  TDatabase::TimeDB->CURRENTTIME = t_save;
}

void TimeNavierStokesSPG::set_dirichlet_time_derivative(double time,
                                                        BlockVector& v)
{
  const double eps = 1e-5*std::max(1., std::abs(time));
  BlockVector gp(v), gm(v);
  set_dirichlet_values(time + eps, gp);
  set_dirichlet_values(time - eps, gm);
  for(int c = 0; c < 2; ++c)
    for(size_t i = n_active_u; i < n_u; ++i)
      v.get_entries()[c*n_u + i] = (gp.get_entries()[c*n_u + i]
                                    - gm.get_entries()[c*n_u + i])/(2.*eps);
}

// (Ud^0, P^0) from the semidiscrete problem at t = 0 with U = U^0
void TimeNavierStokesSPG::initial_time_derivative(double time)
{
  TDatabase::TimeDB->CURRENTTIME = time;
  ns.assemble_linear_terms();        // A^{U0}, L (b = U0)
  assemble_mass(M, db);              // M^{U0}
  // With PSPG (delta_0 > 0) the pressure rows of the semidiscrete problem
  // contain d_t u and p,  M_pu Ud + C P = L_p - A_pu U0,  and determine P:
  //   S = [M_uu  B^T; M_pu  C],  rhs = L - A (U0, 0).
  // Without PSPG (delta_0 = 0, Galerkin pressure rows) M_pu and C vanish, the
  // pressure rows are the constraint B u = 0 on u alone and that system is
  // singular; (Ud, P) then follow from the differentiated constraint B Ud = 0:
  //   S = [M_uu  B^T; B  0],  rhs = (L_u - A_uu U0, 0)
  // (the Dirichlet entries of Ud carry the derivative of the boundary data, so
  // B Ud = 0 includes their contribution).
  //
  // With PSPG and a boundary with natural (do-nothing) conditions the PSPG
  // system is singular as well: its pressure rows determine only the
  // combination Ud + grad P, and besides the constant pressure (removed by the
  // mean value condition for enclosed flows) there is a null vector made of a
  // time derivative concentrated at the outflow and a pressure field (found
  // with the exact solution of example 34: S d = 3e-13 for |d| = 20). Then the
  // differentiated constraint is used as well, with the divergence matrix of
  // the Galerkin method (B Ud = 0; the PSPG rows of A contain the residual).
  // That system is consistent (the exact solution satisfies B d_t u = 0) and
  // regular for inf-sup stable pairs; for equal-order pairs B is not inf-sup
  // stable and the initial derivative is not determined.
  const bool pspg = (double) db["spg_delta0"] > 0.;
  const bool enclosed = ns.get_matrix().pressure_projection_enabled();
  const bool equal_order = (TDatabase::ParamDB->VELOCITY_SPACE
                            == TDatabase::ParamDB->PRESSURE_SPACE);
  const bool constraint = !pspg || !enclosed;
  if(constraint && pspg && equal_order)
    ErrThrow("TimeNavierStokesSPG: the initial time derivative is not determined "
             "for equal-order pairs with PSPG and an outflow (Neumann) boundary; "
             "use an inf-sup stable pair");
  S = M;
  auto sb = S.get_blocks_uniquely();
  auto ab = ns.get_matrix().get_blocks_uniquely();
  for(size_t i : {2, 5, 8}) // B1T, B2T, C
    *sb[i] = *ab[i];
  if(constraint)
  {
    if(!pspg)
      for(size_t i : {6, 7}) // B1, B2 of A are the Galerkin divergence matrix
        *sb[i] = *ab[i];
    else
    {
      // divergence matrix of the Galerkin method on the same spaces
      ParameterDatabase db0(db);
      db0["spg_delta0"] = 0.;
      NavierStokes<2> ns0(domain, db0, steady_example);
      ns0.get_solution() = ns.get_solution();
      ns0.assemble_linear_terms();
      auto gb = ns0.get_matrix().get_blocks_uniquely();
      for(size_t i : {6, 7})
        *sb[i] = *gb[i];
      sb[8]->reset();          // no pressure-pressure block in B Ud = 0
    }
  }
  // right-hand side: L - A (U0, 0); with the constraint B Ud = 0 the pressure
  // rows are 0
  BlockVector x(ns.get_solution());
  for(size_t i = 0; i < n_p; ++i)
    x.get_entries()[2*n_u + i] = 0.;
  rhs = ns.get_rhs();
  ns.get_matrix().apply_scaled_add(x, rhs, -1.);
  if(constraint)
    for(size_t i = 0; i < n_p; ++i)
      rhs.get_entries()[2*n_u + i] = 0.;
  // Dirichlet rows: the time derivative of the boundary data (zero for
  // time-independent data); the interior rows couple to it through M
  set_dirichlet_time_derivative(time, rhs);
  BlockVector y(ns.get_solution());
  y.reset();
  y.copy_nonactive(rhs);
  solver.solve(S, rhs, y);
  for(size_t i = 0; i < 2*n_u; ++i)
    ud.get_entries()[i] = y.get_entries()[i];
  set_dirichlet_time_derivative(time, ud);
  for(size_t i = 0; i < n_p; ++i)
    ns.get_solution().get_entries()[2*n_u + i] = y.get_entries()[2*n_u + i];
  project_pressure();
  ud_old = ud;
}

void TimeNavierStokesSPG::project_pressure()
{
  if(ns.get_matrix().pressure_projection_enabled())
    ns.get_pressure().project_into_L20();
}


void TimeNavierStokesSPG::save_state()
{
  u_saved = ns.get_solution();
  ud_saved = ud;
  ud_old_saved = ud_old;
}

void TimeNavierStokesSPG::restore_state()
{
  ns.get_solution() = u_saved;
  ud = ud_saved;
  ud_old = ud_old_saved;
}

void TimeNavierStokesSPG::predict(double k, double r)
{
  u_pred = ns.get_solution();
  for(size_t i = 0; i < 2*n_u; ++i)
    u_pred.get_entries()[i] += 0.5*k*((2. + r)*ud.get_entries()[i]
                                      - r*ud_old.get_entries()[i]);
}

void TimeNavierStokesSPG::tr_step(double time, double k)
{
  implicit_step(time, k, false);
}

void TimeNavierStokesSPG::be_step(double time, double k)
{
  implicit_step(time, k, true);
  ud_old = ud; // restart the derivative history of the AB2 predictor
}

void TimeNavierStokesSPG::restart_step(double time, double k, RestartStep kind)
{
  if(kind == RestartStep::backward_euler)
  {
    be_step(time, k);
    return;
  }
  const bool second_order = (kind == RestartStep::second_order);
  const double theta = restart_theta();
  BlockVector& sol = ns.get_solution();
  BlockVector w(sol), g(sol), gt(sol);
  // implicit problem at t_new with the derivative Ud = sigma (U - base) - c Ud^n,
  // i.e. sigma U - w with w = sigma base + c Ud^n
  auto stage = [&](double t_new, double length, const BlockVector& base,
                   double sigma, double c)
  {
    // initial iterate base + length Ud^n. The derivative of the first stage is
    // not used here: it contains the part of U^n that violates the discrete
    // constraint, divided by the length of the stage
    u_pred = base;
    for(size_t i = 0; i < 2*n_u; ++i)
    {
      u_pred.get_entries()[i] += length*ud_saved.get_entries()[i];
      w.get_entries()[i] = sigma*base.get_entries()[i]
                           + c*ud_saved.get_entries()[i];
    }
    for(size_t i = 0; i < n_p; ++i)
      w.get_entries()[2*n_u + i] = 0.;
    // on the Dirichlet dofs, sigma U - w is the derivative of the boundary data
    // at t_new. The difference quotient of the data has an error O(length) in
    // the first stage. The interior rows are coupled to it, and the second order
    // step would lose its order for time-dependent data
    set_dirichlet_values(t_new, g);
    set_dirichlet_time_derivative(t_new, gt);
    for(int comp = 0; comp < 2; ++comp)
      for(size_t i = comp*n_u + n_active_u; i < (comp + 1)*n_u; ++i)
        w.get_entries()[i] = sigma*g.get_entries()[i] - gt.get_entries()[i];
    solve_implicit(t_new, length, sigma, w);
  };
  // backward Euler stage of length k1
  const double k1 = (second_order ? theta : 0.5)*k, k2 = k - k1;
  static bool warned = false; // once per run (new system after each mesh change)
  if(!warned && k1 < minimal_step() && TDatabase::ParamDB->VELOCITY_SPACE
                                       == TDatabase::ParamDB->PRESSURE_SPACE)
  {
    Output::warn("TimeNavierStokesSPG", "restart step: the first stage has the "
                 "length ", k1, ", below the lower bound ", minimal_step(),
                 " of the step size. Equal-order pairs can become unstable there: "
                 "use trab2_restart_step backward_euler or a larger tnse_dt_alpha");
    warned = true;
  }
  stage(time + k1, k1, u_saved, 1./k1, 0.);
  const int n_picard_1 = n_picard;
  // second stage, starting from U_1
  const BlockVector u1(sol);
  const double sigma = second_order ? 1./((1. - 2.*theta)*k) : 1./k2;
  stage(time + k, k2, u1, sigma, second_order ? theta/(1. - 2.*theta) : 0.);
  n_picard += n_picard_1;
  for(size_t i = 0; i < 2*n_u; ++i)
    ud.get_entries()[i] = sigma*sol.get_entries()[i] - w.get_entries()[i];
  t = time + k;
  set_dirichlet_time_derivative(t, ud);
  ud_old = ud;
}

double TimeNavierStokesSPG::derivative_difference_norm(double r, bool filter)
{
  BlockVector e(ud);
  for(size_t i = 0; i < 2*n_u; ++i)
    e.get_entries()[i] += -(1. + r)*ud_saved.get_entries()[i]
                          + r*ud_old_saved.get_entries()[i];
  for(size_t i = 0; i < n_p; ++i)
    e.get_entries()[2*n_u + i] = 0.;
  if(filter)
  {
    // S e_f = sigma M e with the matrices of the last stage, S = sigma M + A: a
    // backward Euler step of the linearized problem with the initial value e
    BlockVector b(e), e_f(e);
    b.reset();
    M.apply_scaled_add(e, b, sigma_S);
    b.copy_nonactive(e);
    solver.solve(S, b, e_f);
    return l2_norm_velocity(e_f);
  }
  return l2_norm_velocity(e);
}

void TimeNavierStokesSPG::implicit_step(double time, double k, bool be)
{
  BlockVector& sol = ns.get_solution();
  const double sigma = be ? 1./k : 2./k;
  // w = sigma U^n (+ Ud^n for TR), velocity part only
  BlockVector w(sol);
  for(size_t i = 0; i < 2*n_u; ++i)
    w.get_entries()[i] = sigma*u_saved.get_entries()[i]
                         + (be ? 0. : ud_saved.get_entries()[i]);
  for(size_t i = 0; i < n_p; ++i)
    w.get_entries()[2*n_u + i] = 0.;
  solve_implicit(time + k, k, sigma, w);
  // TR: Ud^{n+1} = 2/k (U^{n+1} - U^n) - Ud^n; BE: Ud^{n+1} = (U^{n+1} - U^n)/k,
  // on all velocity dofs. On the Dirichlet dofs the derivative of the data is
  // used instead: setting it to zero is only correct for time-independent
  // data, and the trapezoidal recurrence would carry its O(k^2) error on with
  // alternating sign into the interior rows of the following steps (5 times
  // larger global error on the verification example 28 at k = 0.025)
  for(size_t i = 0; i < 2*n_u; ++i)
    ud.get_entries()[i] = be
      ? (sol.get_entries()[i] - u_saved.get_entries()[i])/k
      : 2./k*(sol.get_entries()[i] - u_saved.get_entries()[i])
        - ud_saved.get_entries()[i];
  t = time + k;
  set_dirichlet_time_derivative(t, ud);
}

void TimeNavierStokesSPG::solve_implicit(double t_new, double k, double sigma,
                                         const BlockVector& w)
{
  BlockVector& sol = ns.get_solution();
  sigma_S = sigma;
  TDatabase::TimeDB->CURRENTTIME = t_new;
  // delta_K <= spg_delta_dt_factor * k (spg_delta_dt_limit); the bound stays set
  // after the step, so that the estimator uses the delta_K of this step
  if(db.contains("spg_delta_dt_limit") && (bool) db["spg_delta_dt_limit"])
    set_SPG_delta_cap((double) db["spg_delta_dt_factor"] * k);
  // Picard iteration, starting from the predictor
  for(size_t i = 0; i < 2*n_u; ++i)
    sol.get_entries()[i] = u_pred.get_entries()[i];
  n_picard = 0;
  for(unsigned int it = 0; it <= maxit; ++it)
  {
    ns.assemble_linear_terms();   // A^{U}, L with b = current iterate
    assemble_mass(M, db);
    S = ns.get_matrix();
    S.add_blockfe_matrix(M, sigma);
    rhs = ns.get_rhs();
    M.apply_scaled_add(w, rhs, 1.);
    rhs.copy_nonactive(ns.get_rhs());
    BlockVector defect(rhs);
    S.apply_scaled_add(sol, defect, -1.);
    zero_velocity_dirichlet(defect);
    if(ns.get_matrix().pressure_projection_enabled())
    {
      TFEFunction2D d_fct(ns.get_pressure_space(), "pd", &defect.get_entries()[2*n_u]);
      d_fct.project_into_L20();
    }
    double res = defect.norm();
    Output::print<3>("  Picard ", it, ": residual = ", res);
    if(!std::isfinite(res))
      ErrThrow("TimeNavierStokesSPG: the residual of the Picard iteration is not "
               "finite (", res, ") after ", it, " iterations in the step to t = ",
               t_new, " with dt = ", k, ". The solution has blown up or the linear "
               "system could not be solved.");
    if(res < nonlin_tol || it == maxit)
    {
      if(it == maxit && res >= nonlin_tol)
        Output::warn("TimeNavierStokesSPG", "Picard iteration did not converge, "
                     "residual = ", res);
      break;
    }
    sol.copy_nonactive(rhs);
    solver.solve(S, rhs, sol);
    project_pressure();
    n_picard++;
  }
}

double TimeNavierStokesSPG::predictor_difference_norm()
{
  BlockVector e(ns.get_solution());
  for(size_t i = 0; i < 2*n_u; ++i)
    e.get_entries()[i] -= u_pred.get_entries()[i];
  return l2_norm_velocity(e);
}

void TimeNavierStokesSPG::average_with_saved(double t_mid)
{
  est_sol = ns.get_solution();
  est_ud = ud;
  est_t = t;
  has_est = true;
  // velocity, pressure (the pressure enters the estimator and the output) and
  // the time derivative are averaged; the averaged state belongs to t_mid
  BlockVector& sol = ns.get_solution();
  for(size_t i = 0; i < sol.length(); ++i)
    sol.get_entries()[i] = 0.5*(sol.get_entries()[i] + u_saved.get_entries()[i]);
  for(size_t i = 0; i < 2*n_u; ++i)
    ud.get_entries()[i] = 0.5*(ud.get_entries()[i] + ud_saved.get_entries()[i]);
  t = t_mid;
  // the mean of the boundary values at t^n and t^{n+1} is not the boundary
  // value at t_mid (O(k^2) off for time-dependent data); the next step would
  // force the difference into the trapezoidal derivative as O(k^2)/k and the
  // recurrence would carry it on with alternating sign
  set_dirichlet_values(t, sol);
  set_dirichlet_time_derivative(t, ud);
}

void TimeNavierStokesSPG::shift_derivative()
{
  ud_old = ud_saved;
}

void TimeNavierStokesSPG::estimate(ErrorEstimator<2>& estimator)
{
  auto* est = dynamic_cast<NSE_SPG_ErrorEstimator*>(&estimator);
  if(est == nullptr)
    ErrThrow("TimeNavierStokesSPG::estimate needs an NSE_SPG_ErrorEstimator");
  // after an averaging step: estimate with the non-averaged pair at t^{n+1}
  BlockVector keep_sol(ns.get_solution()), keep_ud(ud);
  const double keep_t = t;
  if(has_est)
  {
    ns.get_solution() = est_sol;
    ud = est_ud;
    t = est_t;
  }
  TDatabase::TimeDB->CURRENTTIME = t;
  TFEVectFunct2D ud_fct(ns.get_velocity_space(), "ud", ud.get_entries(), 2);
  est->set_transient(&ud_fct);
  est->estimate(ns.get_example(), ns.get_velocity(), ns.get_pressure());
  est->set_transient(nullptr);
  // a negative value if the exact solution is not known
  last_error = est->exact_solution_known() ? est->get_error_spg() : -1.;
  if(aux_check.is_due())
    aux_check.check(t, ns.get_example(), ns.get_velocity(), ns.get_pressure(),
                    ud_fct, est->get_estimated_global_error());
  last_estimate_t = t;
  auto ep = est->get_error_parts();
  auto error_part = [&](int i)
  { return last_error < 0. ? -1. : std::sqrt(std::max(ep[i], 0.)); };
  last_contributions = {
    {"eta_res", est->get_eta_res()}, {"eta_div", est->get_eta_div()},
    {"eta_F", est->get_eta_F()}, {"eta_delta", est->get_eta_delta()},
    {"eta_mu", est->get_eta_mu()},
    // parts of the error, square roots: nu^1/2 |e_u|_1, (sum mu_K ||div e_u||^2)^1/2,
    // (sum delta_K ||(b.grad) e_u + grad e_p||^2)^1/2
    {"err_grad", error_part(0)}, {"err_div", error_part(2)},
    {"err_supg", error_part(3)}};
  cached_columns = compute_error_columns();
  if(has_est)
  {
    ns.get_solution() = keep_sol;
    ud = keep_ud;
    t = keep_t;
    TDatabase::TimeDB->CURRENTTIME = t;
    has_est = false;
  }
}

const TCollection* TimeNavierStokesSPG::get_collection() const
{
  return ns.get_velocity_space()->GetCollection();
}

std::vector<SolutionTransfer::Snapshot> TimeNavierStokesSPG::record_state() const
{
  std::vector<SolutionTransfer::Snapshot> maps;
  auto add = [&](const TFEVectFunct2D& f)
  { auto m = SolutionTransfer::record(f); maps.insert(maps.end(), m.begin(), m.end()); };
  add(ns.get_velocity());
  maps.push_back(SolutionTransfer::record(ns.get_pressure()));
  TFEVectFunct2D ud_fct(ns.get_velocity_space(), "ud", const_cast<double*>(ud.get_entries()), 2);
  TFEVectFunct2D udo_fct(ns.get_velocity_space(), "udo", const_cast<double*>(ud_old.get_entries()), 2);
  add(ud_fct);
  add(udo_fct);
  return maps; // u1 u2 p d1 d2 do1 do2
}

void TimeNavierStokesSPG::apply_state(const std::vector<SolutionTransfer::Snapshot>& maps)
{
  if(maps.size() != 7)
    ErrThrow("TimeNavierStokesSPG::apply_state: seven maps expected");
  SolutionTransfer::apply(ns.get_velocity(), {maps[0], maps[1]});
  SolutionTransfer::apply(ns.get_pressure(), maps[2]);
  TFEVectFunct2D ud_fct(ns.get_velocity_space(), "ud", ud.get_entries(), 2);
  TFEVectFunct2D udo_fct(ns.get_velocity_space(), "udo", ud_old.get_entries(), 2);
  SolutionTransfer::apply(ud_fct, {maps[3], maps[4]});
  SolutionTransfer::apply(udo_fct, {maps[5], maps[6]});
  // the Dirichlet values of the new mesh come from the boundary data, not
  // from the interpolation of the old mesh (see TimeConvectionDiffusionTR::
  // apply_state for why this matters)
  TDatabase::TimeDB->CURRENTTIME = t;
  set_dirichlet_values(t, ns.get_solution());
  set_dirichlet_time_derivative(t, ud);
  u_saved = ns.get_solution();
  ud_saved = ud;
  u_pred = ns.get_solution();
}

void TimeNavierStokesSPG::output(int index)
{
  TDatabase::TimeDB->CURRENTTIME = t;
  ns.output(index);
}

std::vector<std::pair<std::string, double>> TimeNavierStokesSPG::error_columns()
{
  if(!cached_columns.empty())
    return cached_columns;
  return compute_error_columns();
}

std::vector<std::pair<std::string, double>> TimeNavierStokesSPG::compute_error_columns()
{
  const Example_NSE2D& example = ns.get_example();
  if(example.get_exact().size() < 3)
    return {};
  TDatabase::TimeDB->CURRENTTIME = t;
  TAuxParam2D aux;
  MultiIndex2D derivs[3] = {MultiIndex2D::D00, MultiIndex2D::D10,
                            MultiIndex2D::D01};
  const TFESpace2D* vspace = ns.get_velocity_space().get();
  const TFESpace2D* pspace = ns.get_pressure_space().get();
  // without a known exact solution, all columns that need it contain -1; the
  // names and the positions of the columns are the same for every example
  const bool known = example.has_exact_solution(3);
  double err_u = -1., err_grad_u = -1., err_p = -1.;
  if(known)
  {
    double l2u = 0., h1u = 0.;
    for(int c = 0; c < 2; ++c)
    {
      double e[4] = {0., 0., 0., 0.};
      ns.get_velocity().GetComponent(c)->GetErrors(example.get_exact(c), 3, derivs,
        2, L2H1Errors, example.get_coeffs(), &aux, 1, &vspace, e);
      l2u += e[0]*e[0];
      h1u += e[1]*e[1];
    }
    double ep[4] = {0., 0., 0., 0.};
    ns.get_pressure().GetErrors(example.get_exact(2), 3, derivs, 2, L2H1Errors,
                                nullptr, &aux, 1, &pspace, ep);
    err_u = std::sqrt(l2u);
    err_grad_u = std::sqrt(h1u);
    err_p = ep[0];
  }
  double div = ns.get_velocity().GetL2NormDivergenceError(example.get_exact(0),
                                                          example.get_exact(1));
  std::vector<std::pair<std::string, double>> cols = {
    {"L2(u)", err_u}, {"H1(u)", err_grad_u}, {"L2(div_u)", div}, {"L2(p)", err_p}};
  flow_quantities(cols);
  obstacle_quantities(cols);
  if(last_contributions.empty()) // before the first estimate: names only
    for(const char* n : {"eta_res", "eta_div", "eta_F", "eta_delta", "eta_mu",
                         "err_grad", "err_div", "err_supg"})
      cols.push_back({n, 0.});
  else
    cols.insert(cols.end(), last_contributions.begin(), last_contributions.end());
  // interpolation error of the exact velocity, ||u - I_h u||_L2 and |u - I_h u|_H1,
  // I_h the nodal interpolation into the velocity space (cf. the comparison with
  // ||u - I_h^V u|| in [AAJ27, Fig. 5]); last columns, so that the older ones keep
  // their positions
  if(!known)
  {
    cols.push_back({"L2(u-Ihu)", -1.});
    cols.push_back({"H1(u-Ihu)", -1.});
  }
  else
  {
    std::vector<double> iu(vspace->get_n_dof(), 0.);
    TFEFunction2D ih(ns.get_velocity_space(), "Ihu", iu.data());
    double l2i = 0., h1i = 0.;
    for(int c = 0; c < 2; ++c)
    {
      ih.Interpolate(example.get_exact(c));
      double e[4] = {0., 0., 0., 0.};
      ih.GetErrors(example.get_exact(c), 3, derivs, 2, L2H1Errors,
                   example.get_coeffs(), &aux, 1, &vspace, e);
      l2i += e[0]*e[0];
      h1i += e[1]*e[1];
    }
    cols.push_back({"L2(u-Ihu)", std::sqrt(l2i)});
    cols.push_back({"H1(u-Ihu)", std::sqrt(h1i)});
  }
  return cols;
}

void TimeNavierStokesSPG::flow_quantities(
  std::vector<std::pair<std::string, double>>& cols)
{
  auto space = ns.get_velocity_space();
  const TCollection* coll = space->GetCollection();
  const Example_NSE2D& example = ns.get_example();
  const bool have_exact = example.has_exact_solution(2);
  int degree = db.contains("spg_error_quad_degree")
               ? (int) db["spg_error_quad_degree"] : 19;
  int n_qp;
  const double *w, *xq, *yq;
  QuadratureFormulaDatabase::qf_from_degree(degree, BFRefElements::BFUnitTriangle)
    ->GetFormulaData(n_qp, w, xq, yq);
  double wsum = 0.;
  for(int q = 0; q < n_qp; ++q)
    wsum += w[q];
  const double* U = ns.get_solution().get_entries();
  double E_h = 0., E = 0., Z_h = 0., Z = 0., eZ = 0.;
  double om_min = 1e300, om_max = -1e300, ome_min = 1e300, ome_max = -1e300;
  double cw_h = 0., cx_h = 0., cy_h = 0., cw = 0., cx = 0., cy = 0.;
  std::vector<double> phi(MaxN_BaseFunctions2D), dxi(MaxN_BaseFunctions2D),
                      deta(MaxN_BaseFunctions2D);
  for(int i = 0; i < coll->GetN_Cells(); ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    double v[6];
    for(int k = 0; k < 3; ++k)
    {
      v[2*k] = cell->GetVertex(k)->GetX();
      v[2*k+1] = cell->GetVertex(k)->GetY();
    }
    // affine map x = v0 + J (xi, eta): J = [[x1-x0, x2-x0], [y1-y0, y2-y0]]
    const double j11 = v[2]-v[0], j12 = v[4]-v[0], j21 = v[3]-v[1], j22 = v[5]-v[1];
    const double det = j11*j22 - j12*j21;
    const double area = 0.5*std::abs(det);
    const FiniteElement& fe = space->get_fe(i);
    const BaseFunctions* bf = fe.GetBaseFunct();
    const int n_loc = fe.GetN_DOF();
    const int* DOF = space->GetGlobalDOF(i);
    for(int q = 0; q < n_qp; ++q)
    {
      const double x = v[0] + xq[q]*j11 + yq[q]*j12;
      const double y = v[1] + xq[q]*j21 + yq[q]*j22;
      bf->GetDerivatives(MultiIndex2D::D00, xq[q], yq[q], phi.data());
      bf->GetDerivatives(MultiIndex2D::D10, xq[q], yq[q], dxi.data());
      bf->GetDerivatives(MultiIndex2D::D01, xq[q], yq[q], deta.data());
      double u1 = 0., u2 = 0., u1y = 0., u2x = 0.;
      for(int k = 0; k < n_loc; ++k)
      {
        // physical gradient: J^{-T} (d/dxi, d/deta)
        const double gx = ( j22*dxi[k] - j21*deta[k])/det;
        const double gy = (-j12*dxi[k] + j11*deta[k])/det;
        const double a = U[DOF[k]], b = U[n_u + DOF[k]];
        u1 += a*phi[k];
        u2 += b*phi[k];
        u1y += a*gy;
        u2x += b*gx;
      }
      const double om_h = u2x - u1y;
      const double wq = w[q]*area/wsum;
      E_h += wq*(u1*u1 + u2*u2);
      Z_h += wq*om_h*om_h;
      om_min = std::min(om_min, om_h);
      om_max = std::max(om_max, om_h);
      cw_h += wq*std::abs(om_h);
      cx_h += wq*std::abs(om_h)*x;
      cy_h += wq*std::abs(om_h)*y;
      if(have_exact)
      {
        double e1[4], e2[4];
        example.get_exact(0)(x, y, e1);
        example.get_exact(1)(x, y, e2);
        const double om = e2[1] - e1[2];
        E += wq*(e1[0]*e1[0] + e2[0]*e2[0]);
        Z += wq*om*om;
        eZ += wq*(om_h - om)*(om_h - om);
        ome_min = std::min(ome_min, om);
        ome_max = std::max(ome_max, om);
        cw += wq*std::abs(om);
        cx += wq*std::abs(om)*x;
        cy += wq*std::abs(om)*y;
      }
    }
  }
  const double ch_x = cw_h > 0. ? cx_h/cw_h : 0., ch_y = cw_h > 0. ? cy_h/cw_h : 0.;
  const double ce_x = cw > 0. ? cx/cw : 0., ce_y = cw > 0. ? cy/cw : 0.;
  // -1: the exact solution is not known
  auto exact_value = [&](double v) { return have_exact ? v : -1.; };
  cols.push_back({"E_kin", 0.5*E_h});
  cols.push_back({"E_kin_exact", exact_value(0.5*E)});
  cols.push_back({"enstrophy", 0.5*Z_h});
  cols.push_back({"enstrophy_exact", exact_value(0.5*Z)});
  cols.push_back({"L2(omega)", exact_value(std::sqrt(eZ))});
  cols.push_back({"omega_min", om_min});
  cols.push_back({"omega_max", om_max});
  cols.push_back({"omega_min_exact", exact_value(ome_min)});
  cols.push_back({"omega_max_exact", exact_value(ome_max)});
  cols.push_back({"centroid_x", ch_x});
  cols.push_back({"centroid_y", ch_y});
  cols.push_back({"centroid_err",
                  exact_value(std::hypot(ch_x - ce_x, ch_y - ce_y))});
}

void TimeNavierStokesSPG::obstacle_quantities(
  std::vector<std::pair<std::string, double>>& cols)
{
  const int comp = db.contains("tnse_obstacle_component")
                   ? (int) db["tnse_obstacle_component"] : -1;
  if(comp < 0)
    return;
  const double scale = db.contains("tnse_force_scale")
                       ? (double) db["tnse_force_scale"] : 1.;
  // an obstacle made of several boundary components (e.g. the four sides of a
  // square): components comp, ..., comp + n_comp - 1
  const int n_comp = db.contains("tnse_obstacle_n_components")
                     ? (int) db["tnse_obstacle_n_components"] : 1;
  auto vspace = ns.get_velocity_space();
  auto pspace = ns.get_pressure_space();
  const TCollection* coll = vspace->GetCollection();
  const int n_cells = coll->GetN_Cells();
  // w: velocity finite element function, 1 in the dofs on the obstacle
  // boundary, 0 in all others (the test function of the volume formula)
  std::vector<double> wv(n_u, 0.);
  for(int i = 0; i < n_cells; ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    const FiniteElement& fe = vspace->get_fe(i);
    const int* DOF = vspace->GetGlobalDOF(i);
    for(int e = 0; e < cell->GetN_Edges(); ++e)
    {
      const TJoint* joint = cell->GetJoint(e);
      if(joint->GetType() != BoundaryEdge && joint->GetType() != IsoBoundEdge)
        continue;
      const int id = static_cast<const TBoundEdge*>(joint)->GetBoundComp()->GetID();
      if(id < comp || id >= comp + n_comp)
        continue;
      const int* jdof = fe.GetFEDesc()->GetJointDOF(e);
      for(int k = 0; k < fe.GetFEDesc()->GetN_JointDOF(); ++k)
        wv[DOF[jdof[k]]] = 1.;
    }
  }
  // F = -[(d_t u, v) + (nu grad u, grad v) + ((u.grad) u, v) - (p, div v)]
  // with v = w e_x (drag) and v = w e_y (lift): the force of the fluid on the
  // obstacle (volume formula, e.g. John 2004, IJNMF 44), times tnse_force_scale
  // (2/(U^2 D) gives the coefficients c_D, c_L for density 1)
  int n_qp;
  const double *wq, *xq, *yq;
  QuadratureFormulaDatabase::qf_from_degree(8, BFRefElements::BFUnitTriangle)
    ->GetFormulaData(n_qp, wq, xq, yq);
  double wsum = 0.;
  for(int q = 0; q < n_qp; ++q)
    wsum += wq[q];
  const double* U = ns.get_solution().get_entries();
  const double* P = U + 2*n_u;
  const double* Ud = ud.get_entries();
  std::vector<double> phi(MaxN_BaseFunctions2D), dxi(MaxN_BaseFunctions2D),
                      deta(MaxN_BaseFunctions2D), psi(MaxN_BaseFunctions2D);
  std::vector<double> cbuf(20);
  double* cptr[1] = {cbuf.data()};
  double Fx = 0., Fy = 0.;
  TDatabase::TimeDB->CURRENTTIME = t;
  for(int i = 0; i < n_cells; ++i)
  {
    const FiniteElement& fe = vspace->get_fe(i);
    const int n_loc = fe.GetN_DOF();
    const int* DOF = vspace->GetGlobalDOF(i);
    bool active = false;
    for(int k = 0; k < n_loc && !active; ++k)
      active = wv[DOF[k]] != 0.;
    if(!active)
      continue;
    const TBaseCell* cell = coll->GetCell(i);
    double v[6];
    for(int k = 0; k < 3; ++k)
    {
      v[2*k] = cell->GetVertex(k)->GetX();
      v[2*k+1] = cell->GetVertex(k)->GetY();
    }
    const double j11 = v[2]-v[0], j12 = v[4]-v[0], j21 = v[3]-v[1], j22 = v[5]-v[1];
    const double det = j11*j22 - j12*j21;
    const double area = 0.5*std::abs(det);
    const BaseFunctions* bf = fe.GetBaseFunct();
    const FiniteElement& pfe = pspace->get_fe(i);
    const BaseFunctions* pbf = pfe.GetBaseFunct();
    const int pn_loc = pfe.GetN_DOF();
    const int* PDOF = pspace->GetGlobalDOF(i);
    for(int q = 0; q < n_qp; ++q)
    {
      double x = v[0] + xq[q]*j11 + yq[q]*j12;
      double y = v[1] + xq[q]*j21 + yq[q]*j22;
      ns.get_example().get_coeffs()(1, &x, &y, nullptr, cptr);
      const double nu = cbuf[0];
      bf->GetDerivatives(MultiIndex2D::D00, xq[q], yq[q], phi.data());
      bf->GetDerivatives(MultiIndex2D::D10, xq[q], yq[q], dxi.data());
      bf->GetDerivatives(MultiIndex2D::D01, xq[q], yq[q], deta.data());
      pbf->GetDerivatives(MultiIndex2D::D00, xq[q], yq[q], psi.data());
      double u1 = 0., u2 = 0., u1x = 0., u1y = 0., u2x = 0., u2y = 0.;
      double d1 = 0., d2 = 0., w = 0., wx = 0., wy = 0., p = 0.;
      for(int k = 0; k < n_loc; ++k)
      {
        const double gx = ( j22*dxi[k] - j21*deta[k])/det;
        const double gy = (-j12*dxi[k] + j11*deta[k])/det;
        const double a = U[DOF[k]], b = U[n_u + DOF[k]], c = wv[DOF[k]];
        u1 += a*phi[k];  u2 += b*phi[k];
        u1x += a*gx;     u1y += a*gy;
        u2x += b*gx;     u2y += b*gy;
        d1 += Ud[DOF[k]]*phi[k];
        d2 += Ud[n_u + DOF[k]]*phi[k];
        w += c*phi[k];   wx += c*gx;   wy += c*gy;
      }
      for(int k = 0; k < pn_loc; ++k)
        p += P[PDOF[k]]*psi[k];
      const double qw = wq[q]*area/wsum;
      Fx += qw*(d1*w + nu*(u1x*wx + u1y*wy) + (u1*u1x + u2*u1y)*w - p*wx);
      Fy += qw*(d2*w + nu*(u2x*wx + u2y*wy) + (u1*u2x + u2*u2y)*w - p*wy);
    }
  }
  cols.push_back({"drag", -scale*Fx});
  cols.push_back({"lift", -scale*Fy});
  if(db.contains("tnse_pdiff_x1"))
  {
    double a[3], b[3];
    ns.get_pressure().FindGradient((double) db["tnse_pdiff_x1"], (double) db["tnse_pdiff_y1"], a);
    ns.get_pressure().FindGradient((double) db["tnse_pdiff_x2"], (double) db["tnse_pdiff_y2"], b);
    cols.push_back({"pdiff", a[0] - b[0]});
  }
}

void TimeNavierStokesSPG::copy_time_state(const AdaptiveTimeSystem& old)
{
  const auto* o = dynamic_cast<const TimeNavierStokesSPG*>(&old);
  if(o != nullptr)
    t = o->t;
}
#endif // __2D__
