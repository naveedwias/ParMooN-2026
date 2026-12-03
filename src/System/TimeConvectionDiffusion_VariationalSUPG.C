#include "TimeConvectionDiffusion_VariationalSUPG.h"
#include "Assemble2D.h"
#include "AuxParam2D.h"
#include "BaseCell.h"
#include "BlockFEMatrix.h"
#include "BlockVector.h"
#include "CDErrorEstimator.h"
#include "ConvDiff.h"
#include "Database.h"
#include "LocalAssembling.h"
#include "MooNMD_Io.h"
#include "SquareMatrix2D.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>

#ifdef __2D__

using SpaceTimeAFC::Csr;
using SpaceTimeAFC::SparseLU;

ParameterDatabase TimeConvectionDiffusion_VariationalSUPG::default_database()
{
  ParameterDatabase db("TimeConvectionDiffusion_VariationalSUPG database");
  db.add("vtsupg_scheme", "dg1", "variational time discretisation: cgp<k>, dg<k>");
  db.add("vtsupg_f_zero", true, "f = 0 and time-independent data: the load is assembled once");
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
  const TDomain& domain, const ParameterDatabase& param_db, const Example_TimeCD2D& ex,
  const VariationalTimeScheme& scheme)
 : space(new TFESpace2D(domain.GetCollection(It_Finest, 0), "space", ex.get_bc(0),
                        TDatabase::ParamDB->ANSATZ_ORDER)),
   example(ex),
   steady_example(ex.get_exact(),
                  std::vector<BoundCondFunct2D*>(ex.get_bc(), ex.get_bc() + 1),
                  std::vector<BoundValueFunct2D*>(ex.get_bd(), ex.get_bd() + 1),
                  ex.get_coeffs()),
   db(default_database()), sch(scheme)
{
  db.merge(LocalAssembling<2>::default_local_assembling_database(), true);
  db.merge(param_db, true);
  N = space->get_n_dof();
  isfree.assign(N, 0);
  for(int i = 0; i < space->get_n_active(); ++i)
    isfree[i] = 1;
  fi.reset(new SpaceTimeAFC::FreeIndex(isfree));
  u.assign(N, 0.0);
  d.assign(N, 0.0);
  u_fct.reset(new TFEFunction2D(space, "u", u.data()));
  d_fct.reset(new TFEFunction2D(space, "dt_u", d.data()));
  static_rhs = db["vtsupg_f_zero"];
  F_static.assign(N, 0.0);
  assemble(db["time_start"], true, &F_static);
}

void TimeConvectionDiffusion_VariationalSUPG::assemble(double time, bool matrices,
                                                       std::vector<double>* F)
{
  TDatabase::TimeDB->CURRENTTIME = time;
  TDatabase::TimeDB->THETA1 = 1.;
  TDatabase::TimeDB->CURRENTTIMESTEPLENGTH = 1.;
  BlockFEMatrix Am = BlockFEMatrix::CD2D(space), Mm = BlockFEMatrix::CD2D(space);
  BlockVector rhs(Am, true), sol(Am, false);
  TFEFunction2D fct(space, "w", sol.get_entries());
  std::vector<const TFEFunction2D*> fcts = {&fct};
  LocalAssembling<2> la(db, LocalAssembling_type::TCDStiffMassRhs, fcts, example.get_coeffs());
  auto A_block = Am.get_blocks_uniquely()[0].get();
  auto M_block = Mm.get_blocks_uniquely()[0].get();
  TSquareMatrix2D* sq[2] = {reinterpret_cast<TSquareMatrix2D*>(A_block),
                            reinterpret_cast<TSquareMatrix2D*>(M_block)};
  sq[0]->reset();
  sq[1]->reset();
  double* rhs_entries = rhs.get_entries();
  const TFESpace2D* sp = space.get();
  BoundCondFunct2D* bc = space->get_boundary_condition();
  BoundValueFunct2D* bd = example.get_bd(0);
  // natural boundary conditions on all rows (the Dirichlet rows are dropped below)
  Assemble2D(1, &sp, 2, sq, 0, nullptr, 1, &rhs_entries, &sp, &bc, &bd, la, true);
  if(matrices)
  {
    A = to_csr(*A_block);
    M = to_csr(*M_block);
  }
  if(F)
    F->assign(rhs_entries, rhs_entries + N);
}

std::vector<double> TimeConvectionDiffusion_VariationalSUPG::load(double time)
{
  if(static_rhs)
    return F_static;
  std::vector<double> F;
  assemble(time, false, &F);
  return F;
}

void TimeConvectionDiffusion_VariationalSUPG::dirichlet_values(double time,
                                                               std::vector<double>& v) const
{
  std::vector<double> g(N, 0.0);
  double t_old = TDatabase::TimeDB->CURRENTTIME;
  TDatabase::TimeDB->CURRENTTIME = time;
  TFEFunction2D f(space, "g", g.data());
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

void TimeConvectionDiffusion_VariationalSUPG::mass_solve(const std::vector<double>& r,
                                                         std::vector<double>& x)
{
  int nf = fi->nf();
  if(!mass_lu)
  {
    std::vector<std::vector<const Csr*>> blocks(1, std::vector<const Csr*>(1, &M));
    std::vector<std::vector<double>> coef(1, std::vector<double>(1, 1.0));
    std::vector<std::vector<const std::vector<double>*>> diag(
      1, std::vector<const std::vector<double>*>(1, nullptr));
    mass_lu = std::make_shared<SparseLU>(SpaceTimeAFC::restrict_blocks(blocks, coef, diag, *fi));
    if(!mass_lu->ok())
      ErrThrow("VariationalSUPG: the mass matrix is singular");
  }
  // move the Dirichlet columns: r_f - M_fD x_D
  std::vector<double> xD(N, 0.0), MxD(N);
  for(int i = 0; i < N; ++i)
    if(!isfree[i])
      xD[i] = x[i];
  M.mult(xD.data(), MxD.data());
  std::vector<double> b(nf), y(nf);
  for(int p = 0; p < nf; ++p)
    b[p] = r[fi->idx[p]] - MxD[fi->idx[p]];
  mass_lu->solve(b.data(), y.data());
  for(int p = 0; p < nf; ++p)
    x[fi->idx[p]] = y[p];
}

double TimeConvectionDiffusion_VariationalSUPG::l2_norm(const std::vector<double>& v) const
{
  std::vector<double> w(v);
  TFEFunction2D f(space, "e", w.data());
  return f.get_L2_norm();
}

void TimeConvectionDiffusion_VariationalSUPG::solve_slab(double time, double tau)
{
  const int q = sch.q(), nf = fi->nf();
  t = time;
  tau_last = tau;
  long long key = std::llround(tau * 1e14);
  if(!slab_lu.count(key))
  {
    std::vector<Csr> MA(q);
    std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
    std::vector<std::vector<double>> coef(q, std::vector<double>(q, 0.0));
    std::vector<std::vector<const std::vector<double>*>> diag(
      q, std::vector<const std::vector<double>*>(q, nullptr));
    for(int i = 0; i < q; ++i)
      for(int j = 0; j < q; ++j)
      {
        if(i == j)
        {
          MA[i] = SpaceTimeAFC::add(M, sch.alpha(i + 1, j + 1), A, 0.5 * tau);
          blocks[i][j] = &MA[i];
          coef[i][j] = 1.0;
        }
        else
        {
          blocks[i][j] = &M;
          coef[i][j] = sch.alpha(i + 1, j + 1);
        }
      }
    if(slab_lu.size() > 8)
      slab_lu.clear();
    slab_lu[key] = std::make_shared<SparseLU>(
      SpaceTimeAFC::restrict_blocks(blocks, coef, diag, *fi));
    if(!slab_lu[key]->ok())
      ErrThrow("VariationalSUPG: the slab matrix is singular");
  }
  // nodal values: U^0 = u, Dirichlet values at the nodes
  U.assign(q + 1, std::vector<double>(N, 0.0));
  U[0] = u;
  std::vector<std::vector<double>> F(q + 1);
  for(int j = 0; j <= q; ++j)
  {
    double tj = t + 0.5 * tau * (sch.nodes()[j] + 1.0);
    F[j] = load(tj);
    if(j >= 1)
      dirichlet_values(tj, U[j]);
  }
  std::vector<double> MU0(N), AU0(N), tmp(N), tmp2(N);
  M.mult(U[0].data(), MU0.data());
  A.mult(U[0].data(), AU0.data());
  std::vector<double> b(q * nf), x(q * nf);
  for(int i = 1; i <= q; ++i)
  {
    std::vector<double> r(N);
    for(int a = 0; a < N; ++a)
    {
      r[a] = 0.5 * tau * F[i][a] - sch.alpha(i, 0) * MU0[a];
      if(sch.betaF(i) != 0.0)
        r[a] += 0.5 * tau * sch.betaF(i) * (F[0][a] - AU0[a]);
    }
    // Dirichlet columns of the levels j: - alpha_ij M U^j_D - delta_ij tau/2 A U^i_D
    for(int j = 1; j <= q; ++j)
    {
      std::vector<double> UD(N, 0.0);
      for(int a = 0; a < N; ++a)
        if(!isfree[a])
          UD[a] = U[j][a];
      M.mult(UD.data(), tmp.data());
      for(int a = 0; a < N; ++a)
        r[a] -= sch.alpha(i, j) * tmp[a];
      if(j == i)
      {
        A.mult(UD.data(), tmp2.data());
        for(int a = 0; a < N; ++a)
          r[a] -= 0.5 * tau * tmp2[a];
      }
    }
    for(int p = 0; p < nf; ++p)
      b[(i - 1) * nf + p] = r[fi->idx[p]];
  }
  if(!slab_lu[key]->solve(b.data(), x.data()))
    ErrThrow("VariationalSUPG: slab solve failed");
  for(int j = 1; j <= q; ++j)
    for(int p = 0; p < nf; ++p)
      U[j][fi->idx[p]] = x[(j - 1) * nf + p];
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
    A.mult(U[q].data(), AUq.data());
    M.mult(up.data(), Mup.data());
    for(int k = 0; k < N; ++k)
      r[k] = F[q][k] - AUq[k] - Mup[k];
    mass_solve(r, a);   // Dirichlet entries of a stay 0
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
    // (cGP(3), 20 substeps up to each of the 3 Gauss points of the slab)
    static const VariationalTimeScheme ref("cgp3");
    const double sg[3] = {-std::sqrt(0.6), 0.0, std::sqrt(0.6)};
    const double wg[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    double e2 = 0.0, p2 = 0.0;
    std::vector<std::vector<double>> Ukeep = U;
    for(int g = 0; g < 3; ++g)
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
  const int q = sc.q(), nf = fi->nf();
  double tau = length / nsub;
  std::vector<Csr> MA(q);
  std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
  std::vector<std::vector<double>> coef(q, std::vector<double>(q, 0.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    q, std::vector<const std::vector<double>*>(q, nullptr));
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
      if(i == j)
      {
        MA[i] = SpaceTimeAFC::add(M, sc.alpha(i + 1, j + 1), A, 0.5 * tau);
        blocks[i][j] = &MA[i];
        coef[i][j] = 1.0;
      }
      else
      {
        blocks[i][j] = &M;
        coef[i][j] = sc.alpha(i + 1, j + 1);
      }
  SparseLU lu(SpaceTimeAFC::restrict_blocks(blocks, coef, diag, *fi));
  for(int n = 0; n < nsub; ++n)
  {
    double ts = t0 + n * tau;
    std::vector<std::vector<double>> V(q + 1, std::vector<double>(N, 0.0)), F(q + 1);
    V[0] = w;
    for(int j = 0; j <= q; ++j)
    {
      F[j] = load(ts + 0.5 * tau * (sc.nodes()[j] + 1.0));
      if(j >= 1)
        dirichlet_values(ts + 0.5 * tau * (sc.nodes()[j] + 1.0), V[j]);
    }
    std::vector<double> MU0(N), AU0(N), tmp(N), b(q * nf), x(q * nf);
    M.mult(V[0].data(), MU0.data());
    A.mult(V[0].data(), AU0.data());
    for(int i = 1; i <= q; ++i)
    {
      std::vector<double> r(N);
      for(int k = 0; k < N; ++k)
      {
        r[k] = 0.5 * tau * F[i][k] - sc.alpha(i, 0) * MU0[k];
        if(sc.betaF(i) != 0.0)
          r[k] += 0.5 * tau * sc.betaF(i) * (F[0][k] - AU0[k]);
      }
      for(int j = 1; j <= q; ++j)
      {
        std::vector<double> UD(N, 0.0);
        for(int k = 0; k < N; ++k)
          if(!isfree[k])
            UD[k] = V[j][k];
        M.mult(UD.data(), tmp.data());
        for(int k = 0; k < N; ++k)
          r[k] -= sc.alpha(i, j) * tmp[k];
        if(j == i)
        {
          A.mult(UD.data(), tmp.data());
          for(int k = 0; k < N; ++k)
            r[k] -= 0.5 * tau * tmp[k];
        }
      }
      for(int p = 0; p < nf; ++p)
        b[(i - 1) * nf + p] = r[fi->idx[p]];
    }
    lu.solve(b.data(), x.data());
    for(int p = 0; p < nf; ++p)
      V[q][fi->idx[p]] = x[(q - 1) * nf + p];
    w = V[q];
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
  std::vector<double> F = load(t), Au(N), r(N);
  A.mult(u.data(), Au.data());
  for(int k = 0; k < N; ++k)
    r[k] = F[k] - Au[k];
  std::fill(d.begin(), d.end(), 0.0);
  dirichlet_time_derivative(t, d);
  mass_solve(r, d);
}

void TimeConvectionDiffusion_VariationalSUPG::estimate(ErrorEstimator<2>& estimator)
{
  auto* cd = dynamic_cast<CDErrorEstimator<2>*>(&estimator);
  if(cd == nullptr)
    ErrThrow("TimeConvectionDiffusion_VariationalSUPG::estimate needs a CDErrorEstimator");
  compute_time_derivative();
  TDatabase::TimeDB->CURRENTTIME = t;
  cd->set_time_derivative(d_fct.get());
  cd->estimate(steady_example, *u_fct);
  cd->set_time_derivative(nullptr);
}

const TCollection* TimeConvectionDiffusion_VariationalSUPG::get_collection() const
{
  return space->GetCollection();
}

std::vector<SolutionTransfer::Snapshot>
TimeConvectionDiffusion_VariationalSUPG::record_state() const
{
  return {SolutionTransfer::record(*u_fct)};
}

void TimeConvectionDiffusion_VariationalSUPG::apply_state(
  const std::vector<SolutionTransfer::Snapshot>& maps, double time)
{
  t = time;
  SolutionTransfer::apply(*u_fct, maps.at(0));
  dirichlet_values(t, u);
}

std::array<double, 6> TimeConvectionDiffusion_VariationalSUPG::errors() const
{
  std::array<double, 6> out = {-1, -1, -1, 0, 0, 0};
  TDatabase::TimeDB->CURRENTTIME = t;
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
  os << std::setprecision(17);
  for(int i = 0; i < N; ++i)
  {
    double x, y;
    space->GetDOFPosition(i, x, y);
    os << x << " " << y << " " << u[i] << " " << m[i] << "\n";
  }
}

#endif // __2D__
