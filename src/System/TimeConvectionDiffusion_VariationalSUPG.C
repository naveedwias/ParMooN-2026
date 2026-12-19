#include "TimeConvectionDiffusion_VariationalSUPG.h"
#include <cstdlib>
#ifdef __3D__
#include "Assemble3D.h"
#include "SquareMatrix3D.h"
#else
#include "Assemble2D.h"
#include "AuxParam2D.h"
#include "SquareMatrix2D.h"
#endif
#include "BaseCell.h"
#include "BlockFEMatrix.h"
#include "BlockVector.h"
#include "CDErrorEstimator.h"
#include "ConvDiff.h"
#include "Database.h"
#include "LocalAssembling.h"
#include "MooNMD_Io.h"
#include "VariationalSlabSolver.h"

#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <fstream>
#include <iomanip>

using SpaceTimeAFC::Csr;
using VariationalSlab::Solver;

ParameterDatabase TimeConvectionDiffusion_VariationalSUPG::default_database()
{
  ParameterDatabase db("TimeConvectionDiffusion_VariationalSUPG database");
  db.add("vtsupg_scheme", "dg1", "variational time discretisation: cgp<k>, dg<k>");
  db.add("vtsupg_f_zero", true, "f = 0 and time-independent data: the load is assembled once");
  db.add("vtsupg_time_dependent_coefficients", false,
         "the coefficients (convection, reaction, delta_K) depend on t: assemble the matrices at "
         "every time node (always on for example 20)");
  db.add("vtsupg_paper_mass_form", false,
         "time-dependent coefficients: the SUPG mass part as printed in Ahmed & John (2015), "
         "sum_j alpha_ij M(t_j) U^j, instead of the consistent sum_j [phi_j'(s_i) M(t_i) + "
         "(alpha_ij - phi_j'(s_i)) M(t_0)] U^j (only to reproduce the paper; not consistent)");
  db.add("vtsupg_transfer", "interpolation",
         "start value after a change of the mesh: interpolation of u_h, or ritz: A U = F - M d "
         "with the transferred discrete time derivative d, damped (vtsupg_ritz_damping) (removes "
         "the transient that the time indicator would resolve; the undamped form needs A "
         "invertible, i.e. not for closed streamlines "
         "with c = 0 and eps -> 0, unless damped)", {"interpolation", "ritz"});
  db.add("vtsupg_ritz_damping", 0.1,
         "vtsupg_transfer ritz: (A + sigma M) U = F - M d + sigma M u_tr, sigma = damping / tau "
         "(tau the last step): fast modes get the Ritz value, slow modes and the kernel of A "
         "keep the transferred u_tr; 0: pure Ritz projection (singular for closed streamlines)",
         0., 1e10);
  db.add("vtsupg_solver", "direct",
         "slab and mass solves: direct (UMFPACK on the assembled block matrix) or gmres "
         "(restarted GMRES on the block operator, block Gauss-Seidel / ILU(0) preconditioner; "
         "for 3D, where the LU of the block matrix does not fit into memory)",
         {"direct", "gmres"});
  db.add("vtsupg_gmres_tol", 1e-10, "vtsupg_solver gmres: relative residual", 0., 1.);
  db.add("vtsupg_gmres_restart", 50u, "vtsupg_solver gmres: restart length", 1u, 10000u);
  db.add("vtsupg_gmres_maxit", 2000u, "vtsupg_solver gmres: maximal iterations", 1u, 1000000u);
  db.add("vtsupg_probe", false,
         "write u_h at the point (vtsupg_probe_x, vtsupg_probe_y, vtsupg_probe_z) into the "
         "table of the accepted steps (last column)");
  db.add("vtsupg_probe_x", 0.0, "vtsupg_probe: x", -1e10, 1e10);
  db.add("vtsupg_probe_y", 0.0, "vtsupg_probe: y", -1e10, 1e10);
  db.add("vtsupg_probe_z", 0.0, "vtsupg_probe: z (3D)", -1e10, 1e10);
  db.add("vtsupg_check_time_error", false,
         "verification: compute the root-mean-square error over every slab against the exact "
         "solution (3-point Gauss rule in time) and print it with eta_t");
  db.add("vtsupg_check_every", 1u, "vtsupg_check_time_error: check every n-th slab", 1u,
         1000000u);
  db.add("vtsupg_check_substeps", 20u,
         "vtsupg_check_time_error: substeps of the reference (AFC: also twice as many)", 1u,
         100000u);
  return db;
}

namespace
{
Csr to_csr(const FEMatrix& Mat)
{
  int n = Mat.get_n_rows();
  const int* rp = Mat.get_row_ptr();
  const int* cols = Mat.get_vector_columns();
  const double* v = Mat.GetEntries();
  std::vector<int> r, c;
  std::vector<double> vals;
  for(int i = 0; i < n; ++i)
    for(int k = rp[i]; k < rp[i + 1]; ++k)
    {
      r.push_back(i);
      c.push_back(cols[k]);
      vals.push_back(v[k]);
    }
  return Csr::from_triplets(n, n, r, c, vals);
}
} // namespace

TimeConvectionDiffusion_VariationalSUPG::TimeConvectionDiffusion_VariationalSUPG(
  const TDomain& domain, const ParameterDatabase& param_db, const ExampleTimeD& ex,
  const VariationalTimeScheme& scheme)
 : space(new FESpaceD(domain.GetCollection(It_Finest, 0), "space", ex.get_bc(0),
                      TDatabase::ParamDB->ANSATZ_ORDER)),
   example(ex),
#ifdef __2D__
   steady_example(ex.get_exact(),
                  std::vector<BoundCondFunct2D*>(ex.get_bc(), ex.get_bc() + 1),
                  std::vector<BoundValueFunct2D*>(ex.get_bd(), ex.get_bd() + 1),
                  ex.get_coeffs()),
#endif
   db(default_database()), sch(scheme)
{
  db.merge(LocalAssembling<VT_DIM>::default_local_assembling_database(), true);
  db.merge(param_db, true);
  N = space->get_n_dof();
  isfree.assign(N, 0);
  for(int i = 0; i < space->get_n_active(); ++i)
    isfree[i] = 1;
  fi.reset(new SpaceTimeAFC::FreeIndex(isfree));
  u.assign(N, 0.0);
  d.assign(N, 0.0);
  u_fct.reset(new FEFunctionD(space, "u", u.data()));
  d_fct.reset(new FEFunctionD(space, "dt_u", d.data()));
  iterative = db["vtsupg_solver"].is("gmres");
  static_rhs = db["vtsupg_f_zero"];
  paper_mass = db["vtsupg_paper_mass_form"];
  ritz_transfer = db["vtsupg_transfer"].is("ritz");
  time_dep = db["vtsupg_time_dependent_coefficients"]
             || (db.contains("example") && (int)db["example"] == 20);
  if(time_dep && static_rhs)
    static_rhs = false;   // F follows the coefficients (SUPG part of f)
  F_static.assign(N, 0.0);
  assemble(db["time_start"], &M, &A, &F_static);
}

void TimeConvectionDiffusion_VariationalSUPG::assemble(double time, Csr* Mo, Csr* Ao,
                                                       std::vector<double>* F)
{
  TDatabase::TimeDB->CURRENTTIME = time;
  TDatabase::TimeDB->THETA1 = 1.;
  TDatabase::TimeDB->CURRENTTIMESTEPLENGTH = 1.;
#ifdef __3D__
  BlockFEMatrix Am = BlockFEMatrix::CD3D(space), Mm = BlockFEMatrix::CD3D(space);
  using SquareMatrixD = TSquareMatrix3D;
  using BoundCondD = BoundCondFunct3D;
  using BoundValueD = BoundValueFunct3D;
#else
  BlockFEMatrix Am = BlockFEMatrix::CD2D(space), Mm = BlockFEMatrix::CD2D(space);
  using SquareMatrixD = TSquareMatrix2D;
  using BoundCondD = BoundCondFunct2D;
  using BoundValueD = BoundValueFunct2D;
#endif
  BlockVector rhs(Am, true), sol(Am, false);
  FEFunctionD fct(space, "w", sol.get_entries());
  std::vector<const FEFunctionD*> fcts = {&fct};
  LocalAssembling<VT_DIM> la(db, LocalAssembling_type::TCDStiffMassRhs, fcts,
                             example.get_coeffs());
  auto A_block = Am.get_blocks_uniquely()[0].get();
  auto M_block = Mm.get_blocks_uniquely()[0].get();
  SquareMatrixD* sq[2] = {reinterpret_cast<SquareMatrixD*>(A_block),
                          reinterpret_cast<SquareMatrixD*>(M_block)};
  sq[0]->reset();
  sq[1]->reset();
  double* rhs_entries = rhs.get_entries();
  const FESpaceD* sp = space.get();
  BoundCondD* bc = space->get_boundary_condition();
  BoundValueD* bd = example.get_bd(0);
  // natural boundary conditions on all rows (the Dirichlet rows are dropped below)
#ifdef __3D__
  Assemble3D(
#else
  Assemble2D(
#endif
1, &sp, 2, sq, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bd, la, true);
  if(Ao)
    *Ao = to_csr(*A_block);
  if(Mo)
    *Mo = to_csr(*M_block);
  if(F)
    F->assign(rhs_entries, rhs_entries + N);
}

std::vector<double> TimeConvectionDiffusion_VariationalSUPG::load(double time)
{
  if(static_rhs)
    return F_static;
  std::vector<double> F;
  assemble(time, nullptr, nullptr, &F);
  return F;
}

void TimeConvectionDiffusion_VariationalSUPG::dirichlet_values(double time,
                                                               std::vector<double>& v) const
{
  std::vector<double> g(N, 0.0);
  double t_old = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = time;
  FEFunctionD f(space, "g", g.data());
  f.SetDirichletBC(example.get_bc(0), example.get_bd(0));
  TDatabase::TimeDB->CURRENTTIME = t_old;
  for(int i = 0; i < N; ++i)
    if(!isfree[i])
      v[i] = g[i];
}

void TimeConvectionDiffusion_VariationalSUPG::dirichlet_time_derivative(
  double time, std::vector<double>& v) const
{
  // central difference quotient of the boundary data (exact zero for constant data)
  const double h = 1e-6;
  std::vector<double> gp(N, 0.0), gm(N, 0.0);
  dirichlet_values(time + h, gp);
  dirichlet_values(time - h, gm);
  for(int i = 0; i < N; ++i)
    if(!isfree[i])
      v[i] = (gp[i] - gm[i]) / (2 * h);
}

void TimeConvectionDiffusion_VariationalSUPG::initialize(double time)
{
  t = time;
  TDatabase::TimeDB->CURRENTTIME = t;
  u_fct->Interpolate(example.get_initial_cond(0));
  // Dirichlet dofs from the boundary data (cf. TimeConvectionDiffusionTR::initialize)
  dirichlet_values(t, u);
}

void TimeConvectionDiffusion_VariationalSUPG::mass_solve(const Csr& Mx,
                                                         const std::vector<double>& r,
                                                         std::vector<double>& x)
{
  int nf = fi->nf();
  std::shared_ptr<Solver> lu = (&Mx == &M) ? mass_lu : nullptr;
  if(!lu)
  {
    auto Mf = std::make_shared<Csr>(restricted(Mx));
    if(iterative)
      lu = std::make_shared<VariationalSlab::BlockGMRES>(
        1, nf, std::vector<VariationalSlab::BlockGMRES::Term>{{0, 0, Mf, 1.0}},
        std::vector<Csr>{*Mf}, (double)db["vtsupg_gmres_tol"],
        (int)(size_t)db["vtsupg_gmres_restart"], (int)(size_t)db["vtsupg_gmres_maxit"]);
    else
    {
      auto dlu = std::make_shared<VariationalSlab::Direct>(*Mf);
      if(!dlu->ok())
        ErrThrow("VariationalSUPG: the mass matrix is singular");
      lu = dlu;
    }
    if(&Mx == &M)
      mass_lu = lu;
  }
  // move the Dirichlet columns: r_f - M_fD x_D
  std::vector<double> xD(N, 0.0), MxD(N);
  for(int i = 0; i < N; ++i)
    if(!isfree[i])
      xD[i] = x[i];
  Mx.mult(xD.data(), MxD.data());
  std::vector<double> b(nf), y(nf);
  for(int p = 0; p < nf; ++p)
  {
    b[p] = r[fi->idx[p]] - MxD[fi->idx[p]];
    y[p] = x[fi->idx[p]];   // initial guess of the iterative solver
  }
  if(!lu->solve(b.data(), y.data()))
    ErrThrow("VariationalSUPG: mass solve failed (relative residual ", lu->last_residual, ")");
  n_gmres += lu->last_iterations;
  for(int p = 0; p < nf; ++p)
    x[fi->idx[p]] = y[p];
}

double TimeConvectionDiffusion_VariationalSUPG::l2_norm(const std::vector<double>& v) const
{
  std::vector<double> w(v);
  FEFunctionD f(space, "e", w.data());
  return f.get_L2_norm();
}

void TimeConvectionDiffusion_VariationalSUPG::node_data(const VariationalTimeScheme& sc,
                                                        double t0, double tau, NodeData& nd)
{
  const int q = sc.q();
  nd.F.assign(q + 1, {});
  nd.M.clear();
  nd.A.clear();
  if(time_dep)
  {
    nd.M.resize(q + 1);
    nd.A.resize(q + 1);
  }
  for(int j = 0; j <= q; ++j)
  {
    double tj = t0 + 0.5 * tau * (sc.nodes()[j] + 1.0);
    if(time_dep)
      assemble(tj, &nd.M[j], &nd.A[j], &nd.F[j]);
    else
      nd.F[j] = load(tj);
  }
}

Csr TimeConvectionDiffusion_VariationalSUPG::restricted(const Csr& C) const
{
  std::vector<std::vector<const Csr*>> blocks(1, std::vector<const Csr*>(1, &C));
  std::vector<std::vector<double>> coef(1, std::vector<double>(1, 1.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    1, std::vector<const std::vector<double>*>(1, nullptr));
  return SpaceTimeAFC::restrict_blocks(blocks, coef, diag, *fi);
}

std::shared_ptr<Solver> TimeConvectionDiffusion_VariationalSUPG::slab_matrix(
  const VariationalTimeScheme& sc, double tau, const NodeData& nd)
{
  // block (i, j) = D1_ij M(t_i) + D0_ij M(t_0) + delta_ij tau/2 A(t_i); with constant
  // matrices alpha_ij M + delta_ij tau/2 A
  const int q = sc.q();
  std::vector<Csr> B(q * q);
  std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
  std::vector<std::vector<double>> coef(q, std::vector<double>(q, 1.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    q, std::vector<const std::vector<double>*>(q, nullptr));
  for(int i = 1; i <= q; ++i)
    for(int j = 1; j <= q; ++j)
    {
      Csr& b = B[(i - 1) * q + j - 1];
      double d1 = sc.basis_derivative(j, sc.nodes()[i]), d0 = sc.alpha(i, j) - d1;
      if(time_dep && paper_mass)
        b = SpaceTimeAFC::add(nd.M[j], sc.alpha(i, j), nd.M[0], 0.0);
      else if(time_dep)
        b = SpaceTimeAFC::add(nd.M[i], d1, nd.M[0], d0);
      if(i == j)
        b = time_dep ? SpaceTimeAFC::add(b, 1.0, nd.A[i], 0.5 * tau)
                     : SpaceTimeAFC::add(M, sc.alpha(i, j), A, 0.5 * tau);
      if(time_dep || i == j)
        blocks[i - 1][j - 1] = &b;
      else
      {
        blocks[i - 1][j - 1] = &M;
        coef[i - 1][j - 1] = sc.alpha(i, j);
      }
    }
  if(iterative)
  {
    // matrix-free block operator: one term per block (shared restricted M, A if constant)
    using Term = VariationalSlab::BlockGMRES::Term;
    std::vector<Term> terms;
    std::vector<Csr> diag_blocks(q);
    if(!time_dep)
    {
      if(!Mf_shared)
      {
        Mf_shared = std::make_shared<Csr>(restricted(M));
        Af_shared = std::make_shared<Csr>(restricted(A));
      }
      for(int i = 0; i < q; ++i)
      {
        for(int j = 0; j < q; ++j)
          terms.push_back({i, j, Mf_shared, sc.alpha(i + 1, j + 1)});
        terms.push_back({i, i, Af_shared, 0.5 * tau});
        diag_blocks[i] = SpaceTimeAFC::add(*Mf_shared, sc.alpha(i + 1, i + 1), *Af_shared,
                                           0.5 * tau);
      }
    }
    else
      for(int i = 0; i < q; ++i)
        for(int j = 0; j < q; ++j)
        {
          auto Bf = std::make_shared<Csr>(restricted(*blocks[i][j]));
          terms.push_back({i, j, Bf, coef[i][j]});
          if(i == j)
            diag_blocks[i] = *Bf;
        }
    return std::make_shared<VariationalSlab::BlockGMRES>(
      q, fi->nf(), std::move(terms), diag_blocks, (double)db["vtsupg_gmres_tol"],
      (int)(size_t)db["vtsupg_gmres_restart"], (int)(size_t)db["vtsupg_gmres_maxit"]);
  }
  auto lu = std::make_shared<VariationalSlab::Direct>(
    SpaceTimeAFC::restrict_blocks(blocks, coef, diag, *fi));
  if(!lu->ok())
    ErrThrow("VariationalSUPG: the slab matrix is singular");
  return lu;
}

void TimeConvectionDiffusion_VariationalSUPG::solve_levels(const VariationalTimeScheme& sc,
                                                           double t0, double tau,
                                                           const NodeData& nd, Solver& lu,
                                                           std::vector<std::vector<double>>& V)
{
  const int q = sc.q(), nf = fi->nf();
  V.resize(q + 1);
  for(int j = 1; j <= q; ++j)
  {
    V[j].assign(N, 0.0);
    dirichlet_values(t0 + 0.5 * tau * (sc.nodes()[j] + 1.0), V[j]);
  }
  // M(t_i) x and M(t_0) x for x = U^0 and the Dirichlet parts of U^j
  std::vector<std::vector<double>> X(q + 1, std::vector<double>(N, 0.0));
  X[0] = V[0];
  for(int j = 1; j <= q; ++j)
    for(int a = 0; a < N; ++a)
      if(!isfree[a])
        X[j][a] = V[j][a];
  std::vector<std::vector<double>> M0X(q + 1, std::vector<double>(N));
  for(int j = 0; j <= q; ++j)
    Mn(nd, 0).mult(X[j].data(), M0X[j].data());
  std::vector<double> AU0(N), tmp(N), b(q * nf), x(q * nf);
  An(nd, 0).mult(V[0].data(), AU0.data());
  for(int i = 1; i <= q; ++i)
  {
    std::vector<double> r(N);
    for(int a = 0; a < N; ++a)
    {
      r[a] = 0.5 * tau * nd.F[i][a];
      if(sc.betaF(i) != 0.0)
        r[a] += 0.5 * tau * sc.betaF(i) * (nd.F[0][a] - AU0[a]);
    }
    // - sum_j [D1_ij M(t_i) + D0_ij M(t_0)] X_j - tau/2 A(t_i) X_i (X_0 = U^0, X_j = U^j_D)
    for(int j = 0; j <= q; ++j)
    {
      double d1 = sc.basis_derivative(j, sc.nodes()[i]), d0 = sc.alpha(i, j) - d1;
      if(time_dep && paper_mass)
      {
        // literal form of Ahmed & John (2015): sum_j alpha_ij M(t_j) U^j (inconsistent)
        nd.M[j].mult(X[j].data(), tmp.data());
        for(int a = 0; a < N; ++a)
          r[a] -= sc.alpha(i, j) * tmp[a];
      }
      else
      {
        if(time_dep)
          nd.M[i].mult(X[j].data(), tmp.data());
        else
          tmp = M0X[j];
        for(int a = 0; a < N; ++a)
          r[a] -= d1 * tmp[a] + d0 * M0X[j][a];
      }
      if(j == i)
      {
        An(nd, i).mult(X[j].data(), tmp.data());
        for(int a = 0; a < N; ++a)
          r[a] -= 0.5 * tau * tmp[a];
      }
    }
    for(int p = 0; p < nf; ++p)
    {
      b[(i - 1) * nf + p] = r[fi->idx[p]];
      x[(i - 1) * nf + p] = V[0][fi->idx[p]];   // initial guess (iterative solver): U^0
    }
  }
  if(!lu.solve(b.data(), x.data()))
    ErrThrow("VariationalSUPG: slab solve failed (relative residual ", lu.last_residual, ")");
  n_gmres += lu.last_iterations;
  if(iterative)
    Output::print<3>("  slab solve: ", lu.last_iterations, " GMRES iterations, residual ",
                     lu.last_residual);
  for(int j = 1; j <= q; ++j)
    for(int p = 0; p < nf; ++p)
      V[j][fi->idx[p]] = x[(j - 1) * nf + p];
}

void TimeConvectionDiffusion_VariationalSUPG::solve_slab(double time, double tau)
{
  const int q = sch.q();
  t = time;
  tau_last = tau;
  NodeData nd;
  node_data(sch, t, tau, nd);
  std::shared_ptr<Solver> lu;
  if(time_dep)
    lu = slab_matrix(sch, tau, nd);
  else
  {
    long long key = std::llround(tau * 1e14);
    if(!slab_lu.count(key))
    {
      // the iterative solver (3D) keeps only the current step length: its ILU factors are large
      if(slab_lu.size() > (iterative ? 0u : 8u))
        slab_lu.clear();
      slab_lu[key] = slab_matrix(sch, tau, nd);
    }
    lu = slab_lu[key];
  }
  U.assign(1, u);
  solve_levels(sch, t, tau, nd, *lu, U);
  const std::vector<std::vector<double>>& F = nd.F;
  // time indicator from the post-processing
  std::vector<double> a(N, 0.0);
  if(sch.is_cgp())
  {
    // a = M^{-1} (F(t+tau) - A U^q - M u_h'(t+tau)), u_h' = 2/tau sum_j phi_j'(1) U^j
    std::vector<double> up(N, 0.0), AUq(N), Mup(N), r(N);
    for(int j = 0; j <= q; ++j)
    {
      double c = 2.0 / tau * sch.basis_derivative(j, 1.0);
      for(int k = 0; k < N; ++k)
        up[k] += c * U[j][k];
    }
    An(nd, q).mult(U[q].data(), AUq.data());
    Mn(nd, q).mult(up.data(), Mup.data());
    for(int k = 0; k < N; ++k)
      r[k] = F[q][k] - AUq[k] - Mup[k];
    mass_solve(Mn(nd, q), r, a);   // Dirichlet entries of a stay 0
  }
  else
  {
    // a = (U^0 - u_h(t^+)) / (tau/2 zhat(-1)), u_h(t^+) = sum_j phi_j(-1) U^j
    double z = 0.5 * tau * sch.pp_value(-1.0);
    for(int k = 0; k < N; ++k)
    {
      if(!isfree[k])
        continue;
      double uplus = 0.0;
      for(int j = 1; j <= q; ++j)
        uplus += sch.basis(j, -1.0) * U[j][k];
      a[k] = (U[0][k] - uplus) / z;
    }
  }
  eta_t = 0.5 * tau * l2_norm(a) * sch.pp_rms();
  ++n_solves;
  if((bool)db["vtsupg_check_time_error"]
     && n_solves % (int)(size_t)db["vtsupg_check_every"] == 0)
  {
    double tc0 = SpaceTimeAFC::wall_time();
    // local time error of the slab: u_h and Pi u against a reference from the same U^0
    // (cGP(3), 20 substeps up to each Gauss point of the slab). The RMS in time with
    // k + 2 Gauss points, exact up to degree 2k + 3: the leading error of cGP(k) / dG(k) is
    // a polynomial of degree k + 1 (zhat), its square has degree 2k + 2. (Up to Dec 2026 three
    // points were used, exact only up to degree 5: for cGP(2), cGP(3), dG(2) that biased
    // the measured effectivity by the factors 1.195, 0.713, 1.309 in the asymptotic regime;
    // dG(1) was exact.)
    static const VariationalTimeScheme ref("cgp3");
    std::vector<double> sg, wg;
    VariationalTimeScheme::gauss_legendre(sch.degree() + 2, sg, wg);
    double e2 = 0.0, p2 = 0.0;
    std::vector<std::vector<double>> Ukeep = U;
    for(size_t g = 0; g < sg.size(); ++g)
    {
      double tg = t + 0.5 * tau * (sg[g] + 1.0);
      std::vector<double> uref =
        levels_with(ref, t, tg - t, (int)(size_t)db["vtsupg_check_substeps"], Ukeep[0]);
      std::vector<double> uh(N, 0.0), pu(N);
      for(int j = 0; j <= q; ++j)
        for(int k = 0; k < N; ++k)
          uh[k] += sch.basis(j, sg[g]) * Ukeep[j][k];
      dirichlet_values(tg, uh);
      for(int k = 0; k < N; ++k)
      {
        pu[k] = uh[k] + 0.5 * tau * sch.pp_value(sg[g]) * a[k] - uref[k];
        uh[k] -= uref[k];
      }
      e2 += 0.5 * wg[g] * std::pow(l2_norm(uh), 2);
      p2 += 0.5 * wg[g] * std::pow(l2_norm(pu), 2);
    }
    U = Ukeep;
    // the same format as TimeConvectionDiffusion_AdaptiveAFC::check_time_error (cGP(3) with
    // 20 substeps is converged: no second reference)
    Output::print(std::setprecision(6), "  check slab (", t, ", ", t + tau, "] tau ", tau,
                  " eta_t ", eta_t, " error ", std::sqrt(e2), " Pi_error ", std::sqrt(p2),
                  " effectivity ", eta_t / std::sqrt(e2), " effectivity_coarse_ref nan",
                  " ref_change nan (", SpaceTimeAFC::wall_time() - tc0, " s)");
  }
}

std::vector<double> TimeConvectionDiffusion_VariationalSUPG::levels_with(
  const VariationalTimeScheme& sc, double t0, double length, int nsub, std::vector<double> w)
{
  // nsub slabs of the scheme sc from w at t0 (no caching: verification only)
  double tau = length / nsub;
  std::shared_ptr<Solver> lu;
  for(int n = 0; n < nsub; ++n)
  {
    double ts = t0 + n * tau;
    NodeData nd;
    node_data(sc, ts, tau, nd);
    if(time_dep || !lu)
      lu = slab_matrix(sc, tau, nd);
    std::vector<std::vector<double>> V(1, w);
    solve_levels(sc, ts, tau, nd, *lu, V);
    w = V[sc.q()];
  }
  return w;
}

void TimeConvectionDiffusion_VariationalSUPG::accept()
{
  u = U[sch.q()];
  t += tau_last;
}

void TimeConvectionDiffusion_VariationalSUPG::compute_time_derivative()
{
  Csr Mt, At;
  std::vector<double> F, Au(N), r(N);
  if(time_dep)
    assemble(t, &Mt, &At, &F);
  else
    F = load(t);
  (time_dep ? At : A).mult(u.data(), Au.data());
  for(int k = 0; k < N; ++k)
    r[k] = F[k] - Au[k];
  std::fill(d.begin(), d.end(), 0.0);
  dirichlet_time_derivative(t, d);
  mass_solve(time_dep ? Mt : M, r, d);
}

void TimeConvectionDiffusion_VariationalSUPG::estimate(ErrorEstimator<VT_DIM>& estimator)
{
#ifdef __3D__
  auto* te = dynamic_cast<TetSUPGEstimator*>(&estimator);
  if(te == nullptr)
    ErrThrow("TimeConvectionDiffusion_VariationalSUPG::estimate (3D) needs a TetSUPGEstimator");
  compute_time_derivative();
  TDatabase::TimeDB->CURRENTTIME = t;
  BoundCondFunct3D* bc = example.get_bc(0);
  te->estimate(tet_mesh(), u, d, example.get_coeffs(),
               [bc](const double* x)
               {
                 BoundCond cond;
                 bc(0, x[0], x[1], x[2], cond);
                 return cond == NEUMANN;
               });
#else
  auto* cd = dynamic_cast<CDErrorEstimator<2>*>(&estimator);
  if(cd == nullptr)
    ErrThrow("TimeConvectionDiffusion_VariationalSUPG::estimate needs a CDErrorEstimator");
  compute_time_derivative();
  TDatabase::TimeDB->CURRENTTIME = t;
  cd->set_time_derivative(d_fct.get());
  cd->estimate(steady_example, *u_fct);
  cd->set_time_derivative(nullptr);
#endif
}

const TCollection* TimeConvectionDiffusion_VariationalSUPG::get_collection() const
{
  return space->GetCollection();
}

std::vector<SolutionTransfer::Snapshot>
TimeConvectionDiffusion_VariationalSUPG::record_state() const
{
#ifdef __3D__
  ErrThrow("VariationalSUPG: no solution transfer in 3D (fixed mesh only)");
#else
  // u and its discrete time derivative d (from the last estimate; used by vtsupg_transfer ritz)
  return {SolutionTransfer::record(*u_fct), SolutionTransfer::record(*d_fct)};
#endif
}

void TimeConvectionDiffusion_VariationalSUPG::apply_state(
  const std::vector<SolutionTransfer::Snapshot>& maps, double time)
{
  t = time;
#ifdef __3D__
  (void)maps;
  ErrThrow("VariationalSUPG: no solution transfer in 3D (fixed mesh only)");
#else
  SolutionTransfer::apply(*u_fct, maps.at(0));
  dirichlet_values(t, u);
  if(ritz_transfer && maps.size() > 1)
  {
    // Ritz-type start value on the new mesh: (A + sigma M) U = F - M d + sigma M u_tr with d
    // the transferred discrete time derivative, u_tr the transferred u_h, sigma =
    // vtsupg_ritz_damping / tau (tau: the last step). Modes with |lambda| tau >> 1 get the Ritz
    // value (discrete derivative M^{-1} (F - A U) = d: no fast transient, which the time
    // indicator would otherwise resolve with small steps), slow modes and the kernel of A
    // (closed streamlines with c = 0, eps -> 0) keep u_tr. sigma = 0: pure Ritz projection.
    SolutionTransfer::apply(*d_fct, maps.at(1));
    Csr Mt, At;
    std::vector<double> F, Md(N), Mu(N), r(N);
    if(time_dep)
      assemble(t, &Mt, &At, &F);
    else
      F = load(t);
    const Csr& Mx = time_dep ? Mt : M;
    const Csr& Ax = time_dep ? At : A;
    const double sigma = tau_last > 0.0 ? (double)db["vtsupg_ritz_damping"] / tau_last : 0.0;
    Mx.mult(d.data(), Md.data());
    Mx.mult(u.data(), Mu.data());
    for(int k = 0; k < N; ++k)
      r[k] = F[k] - Md[k] + sigma * Mu[k];
    if(sigma > 0.0)
    {
      Csr S = SpaceTimeAFC::add(Ax, 1.0, Mx, sigma);
      mass_solve(S, r, u);   // the Dirichlet values of u stay
    }
    else
      mass_solve(Ax, r, u);
  }
#endif
}

std::array<double, 6> TimeConvectionDiffusion_VariationalSUPG::errors() const
{
  std::array<double, 6> out = {-1, -1, -1, 0, 0, 0};
  TDatabase::TimeDB->CURRENTTIME = t;
#ifdef __2D__
  if(!example.get_exact().empty() && example.get_exact(0) != nullptr)
  {
    TAuxParam2D aux;
    MultiIndex2D der[3] = {MultiIndex2D::D00, MultiIndex2D::D10, MultiIndex2D::D01};
    const TFESpace2D* sp = space.get();
    std::array<double, 5> err;
    u_fct->GetErrors(example.get_exact(0), 3, der, 5, conv_diff_l2_h1_linf_error<2>,
                     example.get_coeffs(), &aux, 1, &sp, err.data(), false,
                     [](const TBaseCell*, int) { return false; }, db);
    out[0] = err[0];
    out[1] = err[1];
    out[2] = err[2];
  }
#else
  // 3D: errors against the exact solution of the example on tetrahedral meshes (P1 / P2), by
  // quadrature (TetP2::error_norms; exact solutions with jumps are resolved by a finer rule on
  // the cut cells); otherwise the L2 norm of u_h in the place of the L2 error
  bool tets = space->GetCollection()->GetCell(0)->GetN_Vertices() == 4;
  if(tets && (bool)db["output_compute_errors"] && !example.get_exact().empty()
     && example.get_exact(0) != nullptr)
  {
    auto en = TetP2::error_norms(tet_mesh(), u, example.get_exact(0), example.get_coeffs());
    out[0] = en[0];
    out[1] = en[1];
    out[2] = en[2];
    last_streamline_error = en[3];
  }
  else
    out[0] = u_fct->get_L2_norm();
#endif
  out[3] = *std::min_element(u.begin(), u.end());
  out[4] = *std::max_element(u.begin(), u.end());
  // integral: sum over cells of area * mean of the vertex values (P1)
  const TCollection* coll = space->GetCollection();
  double integral = 0.0;
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    const TBaseCell* cell = coll->GetCell(c);
    const int* dof = space->GetGlobalDOF(c);
    int nl = space->get_n_local_dof(c);
    double mean = 0.0;
    for(int k = 0; k < nl; ++k)
      mean += u[dof[k]] / nl;
    integral += cell->GetMeasure() * mean;
  }
  out[5] = integral;
  return out;
}

namespace
{
void zero_function(double, double, double* values)
{
  values[0] = values[1] = values[2] = values[3] = 0.0;
}
} // namespace

double TimeConvectionDiffusion_VariationalSUPG::estimator_norm() const
{
#ifdef __3D__
  // SUPG norm of u_h on tetrahedral meshes (the errors against the zero function)
  if(space->GetCollection()->GetCell(0)->GetN_Vertices() != 4)
    return -1.0;
  TDatabase::TimeDB->CURRENTTIME = t;
  auto zero = [](double, double, double, double* v) { v[0] = v[1] = v[2] = v[3] = v[4] = 0.0; };
  static DoubleFunct3D* zf = zero;
  return TetP2::error_norms(tet_mesh(), u, zf, example.get_coeffs())[2];
#else
  // the SUPG part of conv_diff_l2_h1_linf_error with the exact solution 0
  TDatabase::TimeDB->CURRENTTIME = t;
  TAuxParam2D aux;
  MultiIndex2D der[3] = {MultiIndex2D::D00, MultiIndex2D::D10, MultiIndex2D::D01};
  const TFESpace2D* sp = space.get();
  std::array<double, 5> err;
  u_fct->GetErrors(zero_function, 3, der, 5, conv_diff_l2_h1_linf_error<2>,
                   example.get_coeffs(), &aux, 1, &sp, err.data(), false,
                   [](const TBaseCell*, int) { return false; }, db);
  return err[2];
#endif
}

std::array<double, 2> TimeConvectionDiffusion_VariationalSUPG::difference_norms(
  const std::vector<double>& v) const
{
  // L2 and SUPG norm of u_h - v (v on the same mesh, same numbering of the dofs)
  if((int)v.size() != N)
    ErrThrow("difference_norms: ", v.size(), " values for ", N, " dofs");
#ifdef __3D__
  std::vector<double> w(N);
  for(int i = 0; i < N; ++i)
    w[i] = u[i] - v[i];
  return {l2_norm(w), -1.0};
#else
  std::vector<double> w(N);
  for(int i = 0; i < N; ++i)
    w[i] = u[i] - v[i];
  TFEFunction2D e(space, "e", w.data());
  TDatabase::TimeDB->CURRENTTIME = t;
  TAuxParam2D aux;
  MultiIndex2D der[3] = {MultiIndex2D::D00, MultiIndex2D::D10, MultiIndex2D::D01};
  const TFESpace2D* sp = space.get();
  std::array<double, 5> err;
  e.GetErrors(zero_function, 3, der, 5, conv_diff_l2_h1_linf_error<2>, example.get_coeffs(),
              &aux, 1, &sp, err.data(), false, [](const TBaseCell*, int) { return false; }, db);
  return {err[0], err[2]};
#endif
}

double TimeConvectionDiffusion_VariationalSUPG::convection_max(double time) const
{
  // the coefficient function at all vertices of the mesh at the given time
  const TCollection* coll = space->GetCollection();
  std::vector<double> X, Y, Z;
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    const TBaseCell* cell = coll->GetCell(c);
    for(int v = 0; v < cell->GetN_Vertices(); ++v)
    {
#ifdef __3D__
      double x, y, z;
      cell->GetVertex(v)->GetCoords(x, y, z);
      Z.push_back(z);
#else
      double x, y;
      cell->GetVertex(v)->GetCoords(x, y);
#endif
      X.push_back(x);
      Y.push_back(y);
    }
  }
  const int n = X.size();
  std::vector<double> store(n * 20, 0.0);
  std::vector<double*> coeffs(n);
  for(int i = 0; i < n; ++i)
    coeffs[i] = &store[20 * i];
  double t_old = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = time;
#ifdef __3D__
  example.get_coeffs()(n, X.data(), Y.data(), Z.data(), nullptr, coeffs.data());
  double bmax = 0.0;
  for(int i = 0; i < n; ++i)
    bmax = std::max(bmax, std::sqrt(coeffs[i][1] * coeffs[i][1] + coeffs[i][2] * coeffs[i][2]
                                    + coeffs[i][3] * coeffs[i][3]));
  TDatabase::TimeDB->CURRENTTIME = t_old;
  return bmax;
#else
  example.get_coeffs()(n, X.data(), Y.data(), nullptr, coeffs.data());
  TDatabase::TimeDB->CURRENTTIME = t_old;
  double bmax = 0.0;
  for(int i = 0; i < n; ++i)
    bmax = std::max(bmax, std::hypot(coeffs[i][1], coeffs[i][2]));
  return bmax;
#endif
}

void TimeConvectionDiffusion_VariationalSUPG::write_nodal(const std::string& file) const
{
  // P1: lumped weights m_a = sum of |T| / 3 over the cells T containing a
  std::vector<double> m(N, 0.0);
  const TCollection* coll = space->GetCollection();
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    const int* dof = space->GetGlobalDOF(c);
    int nl = space->get_n_local_dof(c);
    double area = coll->GetCell(c)->GetMeasure();
    for(int k = 0; k < nl; ++k)
      m[dof[k]] += area / nl;
  }
  std::ofstream os(file);
  os << std::setprecision(VT_DIM == 3 ? 9 : 17);   // 3D: 10^5 - 10^6 dofs per file
  for(int i = 0; i < N; ++i)
  {
#ifdef __3D__
    double x, y, z;
    space->GetDOFPosition(i, x, y, z);
    os << x << " " << y << " " << z << " " << u[i] << " " << m[i] << "\n";
#else
    double x, y;
    space->GetDOFPosition(i, x, y);
    os << x << " " << y << " " << u[i] << " " << m[i] << "\n";
#endif
  }
}

double TimeConvectionDiffusion_VariationalSUPG::point_value(const std::array<double, 3>& x) const
{
#ifdef __3D__
  std::vector<double> v(4, 0.0);
  if(!u_fct->FindGradient(x[0], x[1], x[2], v))
    return std::numeric_limits<double>::quiet_NaN();
  return v[0];
#else
  double v[3] = {0.0, 0.0, 0.0};
  u_fct->FindGradient(x[0], x[1], v);
  return v[0];
#endif
}



#ifdef __3D__
const TetP2::Mesh& TimeConvectionDiffusion_VariationalSUPG::tet_mesh() const
{
  if(!tmesh)
  {
    tmesh.reset(new TetP2::Mesh());
    tmesh->build(*space);
  }
  return *tmesh;
}

const TetP2::Locator& TimeConvectionDiffusion_VariationalSUPG::tet_locator() const
{
  if(!tlocator)
    tlocator.reset(new TetP2::Locator(tet_mesh()));
  return *tlocator;
}
#endif

void TimeConvectionDiffusion_VariationalSUPG::transfer_from(const AdaptiveVariationalSystem& o,
                                                            double time)
{
#ifdef __3D__
  auto* old = dynamic_cast<const TimeConvectionDiffusion_VariationalSUPG*>(&o);
  if(old == nullptr)
    ErrThrow("transfer_from: the old system is not a TimeConvectionDiffusion_VariationalSUPG");
  t = time;
  const TetP2::Mesh& om = old->tet_mesh();
  const TetP2::Locator& loc = old->tet_locator();
  // interpolation of u_h and of its discrete time derivative d (computed by estimate() on the
  // old mesh before the marking)
  int lost = 0;
  std::vector<double> d_tr(N, 0.0);
  for(int i = 0; i < N; ++i)
  {
    double x[3], l[4];
    space->GetDOFPosition(i, x[0], x[1], x[2]);
    int c = loc.find(x, l);
    if(c < 0)
    {
      lost++;
      u[i] = 0.0;
      continue;
    }
    u[i] = om.eval(c, l, old->u.data());
    d_tr[i] = om.eval(c, l, old->d.data());
  }
  if(lost > 0)
    Output::warn("transfer_from", lost, " dofs not found in the old mesh (set to 0)");
  dirichlet_values(t, u);
  // diagnostics: mismatch of the discrete time derivative of the start value,
  // || M^{-1} (F - A u) - d_tr ||_L2 / ||d_tr||_L2 (a start value consistent with the discrete
  // problem has the transferred derivative; the interpolation error excites fast modes)
  auto mismatch = [&]()
  {
    compute_time_derivative();   // d = M^{-1} (F - A u), Dirichlet rows g'(t)
    std::vector<double> e(N);
    for(int i = 0; i < N; ++i)
      e[i] = d[i] - d_tr[i];
    double nd = l2_norm(d_tr);
    return std::array<double, 2>{l2_norm(e), nd};
  };
  auto m_int = mismatch();
  std::array<double, 2> m_ritz = {-1.0, m_int[1]};
  if(ritz_transfer)
  {
    // (A + sigma M) U = F - M d_tr + sigma M u_tr, sigma = vtsupg_ritz_damping / tau (as the 2D
    // apply_state): fast modes get the discrete derivative d_tr, slow modes keep u_tr
    std::vector<double> F = load(t), Md(N), Mu(N), r(N);
    const double sigma = tau_last > 0.0 ? (double)db["vtsupg_ritz_damping"] / tau_last : 0.0;
    M.mult(d_tr.data(), Md.data());
    M.mult(u.data(), Mu.data());
    for(int k = 0; k < N; ++k)
      r[k] = F[k] - Md[k] + sigma * Mu[k];
    if(sigma > 0.0)
    {
      Csr S = SpaceTimeAFC::add(A, 1.0, M, sigma);
      mass_solve(S, r, u);   // the Dirichlet values of u stay
    }
    else
      mass_solve(A, r, u);
    m_ritz = mismatch();
  }
  // the discrete derivative of the actual start value is kept in d (as after estimate())
  Output::print(std::setprecision(6), "  transfer t ", t, " dofs ", N, " |d_tr| ", m_int[1],
                " mismatch_interp ", m_int[0] / std::max(m_int[1], 1e-300), " mismatch_ritz ",
                m_ritz[0] < 0 ? -1.0 : m_ritz[0] / std::max(m_ritz[1], 1e-300), " sigma_tau ",
                ritz_transfer ? (double)db["vtsupg_ritz_damping"] : 0.0);
#else
  (void)o;
  (void)time;
  ErrThrow("transfer_from: 3D only (2D uses record_state / apply_state)");
#endif
}

void TimeConvectionDiffusion_VariationalSUPG::write_samples(const std::string& file, int n) const
{
#ifdef __3D__
  const TetP2::Mesh& m = tet_mesh();
  const TetP2::Locator& loc = tet_locator();
  std::ofstream os(file);
  os << std::setprecision(8);
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < n; ++j)
      for(int k = 0; k < n; ++k)
      {
        double x[3] = {(double)i / (n - 1), (double)j / (n - 1), (double)k / (n - 1)}, l[4];
        int c = loc.find(x, l);
        double v = c < 0 ? 0.0 : m.eval(c, l, u.data());
        os << x[0] << " " << x[1] << " " << x[2] << " " << v << " 0\n";
      }
#else
  (void)file;
  (void)n;
#endif
}

void TimeConvectionDiffusion_VariationalSUPG::write_vtk_3d(const std::string& file,
                                                         const std::vector<double>* eta) const
{
#ifdef __3D__
  // u_h at the vertices: the dof at the position of each vertex (P1 / P2 on tetrahedra, Q1 / Q2
  // on hexahedra have dofs at the vertices)
  const TCollection* coll = space->GetCollection();
  const int nc = coll->GetN_Cells();
  auto key = [](double x, double y, double z)
  {
    auto r = [](double v) { return (long long)std::llround(v * 1e9); };
    return std::array<long long, 3>{r(x), r(y), r(z)};
  };
  std::map<std::array<long long, 3>, int> dof_at;
  for(int c = 0; c < nc; ++c)
  {
    const int* gd = space->GetGlobalDOF(c);
    for(int l = 0; l < (int)space->get_n_local_dof(c); ++l)
    {
      double x, y, z;
      space->GetDOFPosition(gd[l], x, y, z);
      dof_at.emplace(key(x, y, z), gd[l]);
    }
  }
  std::map<const TVertex*, int> vid;
  std::vector<double> X;
  std::vector<double> val;
  std::vector<std::vector<int>> conn(nc);
  std::vector<double> hmean(nc);
  for(int c = 0; c < nc; ++c)
  {
    TBaseCell* cell = coll->GetCell(c);
    const int nv = cell->GetN_Vertices();
    std::vector<std::array<double, 3>> P(nv);
    for(int v = 0; v < nv; ++v)
    {
      const TVertex* vx = cell->GetVertex(v);
      vx->GetCoords(P[v][0], P[v][1], P[v][2]);
      auto it = vid.find(vx);
      if(it == vid.end())
      {
        it = vid.emplace(vx, (int)vid.size()).first;
        X.insert(X.end(), {P[v][0], P[v][1], P[v][2]});
        auto d = dof_at.find(key(P[v][0], P[v][1], P[v][2]));
        val.push_back(d == dof_at.end() ? 0.0 : u[d->second]);
      }
      conn[c].push_back(it->second);
    }
    double s = 0.0;
    int ne = 0;
    for(int a = 0; a < nv; ++a)
      for(int b = a + 1; b < nv; ++b)
      {
        double l = std::sqrt(std::pow(P[a][0] - P[b][0], 2) + std::pow(P[a][1] - P[b][1], 2)
                             + std::pow(P[a][2] - P[b][2], 2));
        if(nv == 8 && l > 1.01 * std::cbrt(cell->GetMeasure()) * 1.0)
          continue;   // hexahedra: only the edges, not the face and space diagonals
        s += l;
        ne++;
      }
    hmean[c] = ne > 0 ? s / ne : 0.0;
  }
  std::ofstream os(file);
  os << "# vtk DataFile Version 3.0\nu_h t = " << std::setprecision(17) << t << " dofs " << N
     << "\nASCII\nDATASET UNSTRUCTURED_GRID\nFIELD FieldData 1\nTIME 1 1 double\n" << t
     << "\n";
  const int np = val.size();
  os << "POINTS " << np << " double\n" << std::setprecision(10);
  for(int i = 0; i < np; ++i)
    os << X[3 * i] << " " << X[3 * i + 1] << " " << X[3 * i + 2] << "\n";
  size_t total = 0;
  for(auto& cc : conn)
    total += cc.size() + 1;
  os << "CELLS " << nc << " " << total << "\n";
  for(auto& cc : conn)
  {
    os << cc.size();
    for(int v : cc)
      os << " " << v;
    os << "\n";
  }
  os << "CELL_TYPES " << nc << "\n";
  for(auto& cc : conn)
    os << (cc.size() == 4 ? 10 : (cc.size() == 8 ? 12 : 7)) << "\n";
  os << "CELL_DATA " << nc << "\nSCALARS h_mean double 1\nLOOKUP_TABLE default\n"
     << std::setprecision(8);
  for(double h : hmean)
    os << h << "\n";
  if(eta && (int)eta->size() == nc)
  {
    os << "SCALARS eta_K double 1\nLOOKUP_TABLE default\n";
    for(double e : *eta)
      os << e << "\n";
  }
  os << "POINT_DATA " << np << "\nSCALARS u double 1\nLOOKUP_TABLE default\n"
     << std::setprecision(12);
  for(double v : val)
    os << v << "\n";
#else
  (void)file;
  (void)eta;
#endif
}
