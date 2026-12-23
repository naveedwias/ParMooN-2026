#include "TimeConvectionDiffusion_AdaptiveAFC.h"
#include "CDErrorEstimator.h"
#include "Database.h"
#include "FEFunction2D.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <memory>

#ifdef __2D__

using SpaceTimeAFC::Csr;
using SpaceTimeAFC::SparseLU;

TimeConvectionDiffusion_AdaptiveAFC::TimeConvectionDiffusion_AdaptiveAFC(
  const TDomain& domain, const ParameterDatabase& db, const Example_TimeCD2D& ex)
 : example(ex),
   steady_example(ex.get_exact(),
                  std::vector<BoundCondFunct2D*>(ex.get_bc(), ex.get_bc() + 1),
                  std::vector<BoundValueFunct2D*>(ex.get_bd(), ex.get_bd() + 1),
                  ex.get_coeffs())
{
  double t0 = SpaceTimeAFC::wall_time();
  afc.reset(new TimeConvectionDiffusion_VariationalAFC<2>(domain.GetCollection(It_Finest, 0),
                                                          db, ex));
  double t1 = SpaceTimeAFC::wall_time();
  runner = afc->make_runner();
  conservative_transfer = db["vtafc_transfer"].is("conservative");
  if(db.contains("vtsupg_check_time_error"))
  {
    check_time = db["vtsupg_check_time_error"];
    check_every = (size_t)db["vtsupg_check_every"];
    check_sub = (size_t)db["vtsupg_check_substeps"];
  }
  if(std::getenv("VTAFC_PROFILE"))
    Output::print("    setup: system ", t1 - t0, " s, runner ", SpaceTimeAFC::wall_time() - t1,
                  " s");
  const SpaceTimeAFC::Csr& Mc = afc->get_mass();
  N = afc->get_mesh().N;
  m.assign(N, 0.0);
  for(int a = 0; a < N; ++a)
    for(int k = Mc.ptr[a]; k < Mc.ptr[a + 1]; ++k)
      m[a] += Mc.val[k];
  u.assign(N, 0.0);
  SpaceTimeAFC::Profile::get().setup += SpaceTimeAFC::wall_time() - t0;
}

void TimeConvectionDiffusion_AdaptiveAFC::initialize(double time)
{
  t = time;
  u = afc->initial_value(t);
  history.assign(1, u);
  have_slab = false;
}

void TimeConvectionDiffusion_AdaptiveAFC::copy_from(const AdaptiveVariationalSystem& o)
{
  auto* old = dynamic_cast<const TimeConvectionDiffusion_AdaptiveAFC*>(&o);
  if(!old)
    ErrThrow("TimeConvectionDiffusion_AdaptiveAFC::copy_from: wrong system type");
  // the bounds of the initial data stay the global bounds on every mesh
  runner->set_bounds(old->runner->bound_lo(), old->runner->bound_hi(), old->runner->G_lo(),
                     old->runner->G_hi());
  res = old->res;
  transfer_mass_change = old->transfer_mass_change;
  transfer_max_rel = old->transfer_max_rel;
  n_transfers = old->n_transfers;
  n_steps = old->n_steps;
  n_solves = old->n_solves;
}

double TimeConvectionDiffusion_AdaptiveAFC::l2_norm(const std::vector<double>& v) const
{
  std::vector<double> w(v);
  TFEFunction2D f(afc->get_space(), "e", w.data());
  return f.get_L2_norm();
}

void TimeConvectionDiffusion_AdaptiveAFC::solve_slab(double time, double tau)
{
  t = time;
  tau_last = tau;
  const VariationalTimeScheme& sch = afc->get_scheme();
  const int q = sch.q();
  double t0 = SpaceTimeAFC::wall_time();
  const int its0 = res.newton_total;
  U = runner->step(t, tau, u, history, res, n_steps + 1);
  last_iterations = res.newton_total - its0;
  SpaceTimeAFC::Profile::get().step += SpaceTimeAFC::wall_time() - t0;
  // bound violations at the time nodes of the slab
  double lo = runner->bound_lo(), hi = runner->bound_hi();
  for(int j = 1; j <= q; ++j)
    for(int a = 0; a < N; ++a)
    {
      res.max_overshoot = std::max(res.max_overshoot, U[j][a] - hi);
      res.max_undershoot = std::max(res.max_undershoot, lo - U[j][a]);
    }
  // time indicator
  const std::vector<char>& isfree = afc->get_stabilisation().isfree();
  std::vector<double> a(N, 0.0);
  if(sch.is_cgp())
  {
    SpaceTimeAFC::AlgebraicStabilisation& op = afc->get_stabilisation();
    const Csr& Mc = afc->get_mass();
    std::vector<double> F, b(op.graph().nE), KU(N), up(N, 0.0), Mup(N), r(N);
    afc->load(t + tau, F);
    if(F.empty())
      F.assign(N, 0.0);
    op.b_edges(U[q].data(), b.data());
    op.apply_K(U[q].data(), b.data(), KU.data());
    const double sq = afc->conv_factor(t + tau);
    for(double& v : KU)
      v *= sq;
    for(int j = 0; j <= q; ++j)
    {
      double c = 2.0 / tau * sch.basis_derivative(j, 1.0);
      for(int k = 0; k < N; ++k)
        up[k] += c * U[j][k];
    }
    Mc.mult(up.data(), Mup.data());
    for(int k = 0; k < N; ++k)
      r[k] = F[k] - KU[k] - Mup[k];
    SpaceTimeAFC::FreeIndex fi(isfree);
    if(!mass_lu)
    {
      std::vector<std::vector<const Csr*>> blocks(1, std::vector<const Csr*>(1, &Mc));
      std::vector<std::vector<double>> coef(1, std::vector<double>(1, 1.0));
      std::vector<std::vector<const std::vector<double>*>> diag(
        1, std::vector<const std::vector<double>*>(1, nullptr));
      mass_lu = std::make_shared<SparseLU>(SpaceTimeAFC::restrict_blocks(blocks, coef, diag, fi));
    }
    std::vector<double> rf(fi.nf()), xf(fi.nf());
    for(int p = 0; p < fi.nf(); ++p)
      rf[p] = r[fi.idx[p]];
    mass_lu->solve(rf.data(), xf.data());
    for(int p = 0; p < fi.nf(); ++p)
      a[fi.idx[p]] = xf[p];
  }
  else
  {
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
  if(check_time && check_every > 0 && n_solves % check_every == 0)
    check_time_error(a);
}

void TimeConvectionDiffusion_AdaptiveAFC::check_time_error(const std::vector<double>& a)
{
  // local time error of the slab (t, t + tau] at the 3 Gauss points: u_h and Pi u = u_h + a zeta
  // against the same AFC method from the same U^0 with ns substeps up to the Gauss point
  // (ns = check_sub and 2 check_sub: the difference of the two shows whether the reference
  // is converged); the history of the substeps starts with the history of the slab
  const VariationalTimeScheme& sch = afc->get_scheme();
  const int q = sch.q();
  const double tau = tau_last;
  // k + 2 Gauss points: exact for the square of the leading error (degree k + 1); three
  // points (used up to Dec 2026) bias the effectivity of cGP(2), cGP(3), dG(2), dG(3) by
  // the factors 1.195, 0.713, 1.309, 1.502 in the asymptotic regime (dG(1), cGP(1): exact)
  std::vector<double> sg, wg;
  VariationalTimeScheme::gauss_legendre(sch.degree() + 2, sg, wg);
  double e2[2] = {0, 0}, p2[2] = {0, 0}, r2 = 0.0;
  double t0 = SpaceTimeAFC::wall_time();
  for(size_t g = 0; g < sg.size(); ++g)
  {
    const double tg = t + 0.5 * tau * (sg[g] + 1.0);
    std::vector<double> uh(N, 0.0), pu(N), uref[2];
    for(int j = 0; j <= q; ++j)
      for(int k = 0; k < N; ++k)
        uh[k] += sch.basis(j, sg[g]) * U[j][k];
    for(int k = 0; k < N; ++k)
      pu[k] = uh[k] + 0.5 * tau * sch.pp_value(sg[g]) * a[k];
    for(int l = 0; l < 2; ++l)
    {
      const int ns = check_sub * (l + 1);
      const double h = (tg - t) / ns;
      std::vector<double> w = U[0];
      std::vector<std::vector<double>> hist = history;
      SpaceTimeAFC::RunResult dummy;
      for(int s = 0; s < ns; ++s)
      {
        auto L = runner->step(t + s * h, h, w, hist, dummy, 0);
        w = L[q];
        hist.insert(hist.begin(), w);
        if(hist.size() > 3)
          hist.resize(3);
      }
      uref[l] = w;
      std::vector<double> d(N), dp(N);
      for(int k = 0; k < N; ++k)
      {
        d[k] = uh[k] - w[k];
        dp[k] = pu[k] - w[k];
      }
      e2[l] += 0.5 * wg[g] * std::pow(l2_norm(d), 2);
      p2[l] += 0.5 * wg[g] * std::pow(l2_norm(dp), 2);
    }
    std::vector<double> dr(N);
    for(int k = 0; k < N; ++k)
      dr[k] = uref[1][k] - uref[0][k];
    r2 += 0.5 * wg[g] * std::pow(l2_norm(dr), 2);
  }
  Output::print(std::setprecision(6), "  check slab (", t, ", ", t + tau, "] tau ", tau,
                " eta_t ", eta_t, " error ", std::sqrt(e2[1]), " Pi_error ", std::sqrt(p2[1]),
                " effectivity ", eta_t / std::sqrt(e2[1]), " effectivity_coarse_ref ",
                eta_t / std::sqrt(e2[0]), " ref_change ", std::sqrt(r2), " (",
                SpaceTimeAFC::wall_time() - t0, " s)");
}

void TimeConvectionDiffusion_AdaptiveAFC::accept()
{
  const int q = afc->get_scheme().q();
  u = U[q];
  history.insert(history.begin(), u);
  if(history.size() > 3)
    history.resize(3);
  t += tau_last;
  ++n_steps;
  have_slab = true;
}

void TimeConvectionDiffusion_AdaptiveAFC::estimate(ErrorEstimator<2>& estimator)
{
  double t0 = SpaceTimeAFC::wall_time();
  auto* cd = dynamic_cast<CDErrorEstimator<2>*>(&estimator);
  if(cd == nullptr)
    ErrThrow("TimeConvectionDiffusion_AdaptiveAFC::estimate needs a CDErrorEstimator");
  std::vector<double> d(N, 0.0);
  if(have_slab)
  {
    // u_h'(t) at the end of the last slab
    const VariationalTimeScheme& sch = afc->get_scheme();
    for(int j = 0; j <= sch.q(); ++j)
    {
      double c = 2.0 / tau_last * sch.basis_derivative(j, 1.0);
      for(int k = 0; k < N; ++k)
        d[k] += c * U[j][k];
    }
  }
  else
  {
    // from the equation with the lumped mass: d = M_L^{-1} (F - K(u) u)
    SpaceTimeAFC::AlgebraicStabilisation& op = afc->get_stabilisation();
    std::vector<double> F, b(op.graph().nE), Ku(N);
    afc->load(t, F);
    if(F.empty())
      F.assign(N, 0.0);
    op.b_edges(u.data(), b.data());
    op.apply_K(u.data(), b.data(), Ku.data());
    const double st = afc->conv_factor(t);
    for(double& v : Ku)
      v *= st;
    const std::vector<char>& isfree = op.isfree();
    for(int k = 0; k < N; ++k)
      d[k] = isfree[k] ? (F[k] - Ku[k]) / m[k] : 0.0;
  }
  std::vector<double> uc(u);
  TFEFunction2D ufct(afc->get_space(), "u", uc.data()), dfct(afc->get_space(), "d", d.data());
  TDatabase::TimeDB->CURRENTTIME = t;
  cd->set_time_derivative(&dfct);
  cd->estimate(steady_example, ufct);
  cd->set_time_derivative(nullptr);
  SpaceTimeAFC::Profile::get().estimate += SpaceTimeAFC::wall_time() - t0;
}

const TCollection* TimeConvectionDiffusion_AdaptiveAFC::get_collection() const
{
  return afc->get_space()->GetCollection();
}

std::vector<SolutionTransfer::Snapshot> TimeConvectionDiffusion_AdaptiveAFC::record_state() const
{
  std::vector<SolutionTransfer::Snapshot> out;
  for(const auto& h : history)
  {
    std::vector<double> c(h);
    TFEFunction2D f(afc->get_space(), "h", c.data());
    out.push_back(SolutionTransfer::record(f));
  }
  return out;
}

void TimeConvectionDiffusion_AdaptiveAFC::apply_state(
  const std::vector<SolutionTransfer::Snapshot>& maps, double time)
{
  t = time;
  history.clear();
  std::vector<double> g;
  afc->dirichlet(t, g);
  const std::vector<char>& isfree = afc->get_stabilisation().isfree();
  // exact moments of all levels (one intersection of the meshes); mass_old: int u_old
  std::vector<std::vector<double>> B, LO, HI;
  std::unique_ptr<SparseLU> full_lu;
  {
    double t0 = SpaceTimeAFC::wall_time();
    std::vector<const SolutionTransfer::Snapshot*> sp;
    for(const auto& snap : maps)
      sp.push_back(&snap);
    SolutionTransfer::p1_moments(sp, *afc->get_space(), B, LO, HI);
    if(conservative_transfer)
    {
      full_lu.reset(new SparseLU(afc->get_mass()));
      if(!full_lu->ok())
        ErrThrow("TimeConvectionDiffusion_AdaptiveAFC: the mass matrix is singular");
    }
    SpaceTimeAFC::Profile::get().transfer += SpaceTimeAFC::wall_time() - t0;
  }
  for(size_t h = 0; h < maps.size(); ++h)
  {
    std::vector<double> v(N, 0.0);
    double mass_old = 0.0;
    for(double x : B[h])
      mass_old += x;
    if(conservative_transfer)
      v = conservative(B[h], LO[h], HI[h], *full_lu);
    else
    {
      TFEFunction2D f(afc->get_space(), "h", v.data());
      SolutionTransfer::apply(f, maps[h]);
    }
    if(h == 0 && std::getenv("VTAFC_DEBUG"))
    {
      double mb = 0.0, md = 0.0;
      for(int k = 0; k < N; ++k)
      {
        mb += m[k] * v[k];
        if(!isfree[k])
          md += m[k] * (g[k] - v[k]);
      }
      Output::print("    transfer: mass old ", mass_old, ", new before Dirichlet ", mb,
                    " (", mb - mass_old, "), Dirichlet change ", md);
    }
    for(int k = 0; k < N; ++k)
      if(!isfree[k])
        v[k] = g[k];
    if(h == 0)
    {
      // mass of u_n before and after (before: the exact integral of the old P1 function)
      double mass_new = 0.0;
      for(int k = 0; k < N; ++k)
        mass_new += m[k] * v[k];
      transfer_mass_change += mass_new - mass_old;
      if(mass_old != 0.0)
        transfer_max_rel = std::max(transfer_max_rel,
                                    std::abs(mass_new - mass_old) / std::abs(mass_old));
      n_transfers++;
    }
    history.push_back(v);
  }
  u = history.at(0);
  have_slab = false;
}

std::vector<double> TimeConvectionDiffusion_AdaptiveAFC::conservative(
  const std::vector<double>& b, const std::vector<double>& lo, const std::vector<double>& hi,
  const SparseLU& lu)
{
  double t0 = SpaceTimeAFC::wall_time();
  const Csr& Mc = afc->get_mass();
  // low order: lumped L2 projection; high order: L2 projection
  std::vector<double> u(N), uh(N);
  for(int i = 0; i < N; ++i)
    u[i] = b[i] / m[i];
  if(!lu.solve(b.data(), uh.data()))
    ErrThrow("TimeConvectionDiffusion_AdaptiveAFC: the mass matrix is singular");
  // antidiffusive fluxes f_ij = m_ij (u^H_i - u^H_j) on the edges i < j
  std::vector<int> ei, ej;
  std::vector<double> f;
  for(int i = 0; i < N; ++i)
    for(int k = Mc.ptr[i]; k < Mc.ptr[i + 1]; ++k)
    {
      int j = Mc.col[k];
      if(j > i && Mc.val[k] != 0.0)
      {
        ei.push_back(i);
        ej.push_back(j);
        f.push_back(Mc.val[k] * (uh[i] - uh[j]));
      }
    }
  // iterated Zalesak limiter, bounds: the range of u_old on the support of phi_i
  const int nE = f.size();
  std::vector<double> Pp(N), Pm(N), Rp(N), Rm(N);
  double scale = 0.0;
  for(int i = 0; i < N; ++i)
    scale = std::max(scale, std::max(std::abs(hi[i]), std::abs(lo[i])));
  for(int it = 0; it < 50; ++it)
  {
    std::fill(Pp.begin(), Pp.end(), 0.0);
    std::fill(Pm.begin(), Pm.end(), 0.0);
    for(int e = 0; e < nE; ++e)
    {
      // f_ij enters u_i with +, u_j with -
      if(f[e] > 0)
      {
        Pp[ei[e]] += f[e];
        Pm[ej[e]] -= f[e];
      }
      else
      {
        Pm[ei[e]] += f[e];
        Pp[ej[e]] -= f[e];
      }
    }
    for(int i = 0; i < N; ++i)
    {
      double Qp = std::max(0.0, m[i] * (hi[i] - u[i]));
      double Qm = std::min(0.0, m[i] * (lo[i] - u[i]));
      Rp[i] = Pp[i] > 0 ? std::min(1.0, Qp / Pp[i]) : 1.0;
      Rm[i] = Pm[i] < 0 ? std::min(1.0, Qm / Pm[i]) : 1.0;
    }
    double change = 0.0;
    for(int e = 0; e < nE; ++e)
    {
      int i = ei[e], j = ej[e];
      double a = f[e] > 0 ? std::min(Rp[i], Rm[j]) : std::min(Rm[i], Rp[j]);
      double g = a * f[e];
      u[i] += g / m[i];
      u[j] -= g / m[j];
      f[e] -= g;
      change = std::max(change, std::max(std::abs(g / m[i]), std::abs(g / m[j])));
    }
    if(change <= 1e-14 * std::max(scale, 1e-300))
      break;
  }
  SpaceTimeAFC::Profile::get().transfer += SpaceTimeAFC::wall_time() - t0;
  return u;
}

std::array<double, 6> TimeConvectionDiffusion_AdaptiveAFC::errors() const
{
  afc->set_solution(u, t);
  std::array<double, 4> e = afc->errors();
  double integral = 0.0;
  for(int k = 0; k < N; ++k)
    integral += m[k] * u[k];
  return {e[0], e[1], e[3], *std::min_element(u.begin(), u.end()),
          *std::max_element(u.begin(), u.end()), integral};
}

void TimeConvectionDiffusion_AdaptiveAFC::write_nodal(const std::string& file) const
{
  const SpaceTimeAFC::P1Mesh& mesh = afc->get_mesh();
  std::ofstream os(file);
  os << std::setprecision(17);
  for(int i = 0; i < N; ++i)
    os << mesh.X[2 * i] << " " << mesh.X[2 * i + 1] << " " << u[i] << " " << m[i] << "\n";
}

const int* TimeConvectionDiffusion_AdaptiveAFC::cell_dofs(int c, int& n_local) const
{
  n_local = afc->get_space()->get_n_local_dof(c);
  return afc->get_space()->GetGlobalDOF(c);
}

void TimeConvectionDiffusion_AdaptiveAFC::print_statistics() const
{
  Output::print(std::setprecision(6), "  AFC: bounds [", runner->bound_lo(), ", ",
                runner->bound_hi(), "], overshoot ", res.max_overshoot, ", undershoot ",
                res.max_undershoot, " (all slabs, all time nodes)");
  Output::print("  AFC: nonlinear iterations ", res.newton_total, " (Anderson ",
                res.anderson_its, ", Jacobians ", res.jacobians,
                ", max ", res.newton_max,
                " per slab), fixed-point steps ", res.fixed_point_steps,
                ", not converged slabs ", res.not_converged.size(), ", residual max ",
                res.residual_max);
  Output::print("  AFC: transfers ", n_transfers, (conservative_transfer ? " (conservative)"
                                                                       : " (interpolation)"),
                ", mass change ", transfer_mass_change, " in total, largest relative ",
                transfer_max_rel);
  if(std::getenv("VTAFC_PROFILE"))
    SpaceTimeAFC::Profile::get().print();
}

#endif // __2D__
