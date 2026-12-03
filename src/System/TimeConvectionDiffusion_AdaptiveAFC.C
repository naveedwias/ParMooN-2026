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
  n_steps = old->n_steps;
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
  U = runner->step(t, tau, u, history, res, n_steps + 1);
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
  for(const auto& snap : maps)
  {
    std::vector<double> v(N, 0.0);
    TFEFunction2D f(afc->get_space(), "h", v.data());
    SolutionTransfer::apply(f, snap);
    for(int k = 0; k < N; ++k)
      if(!isfree[k])
        v[k] = g[k];
    history.push_back(v);
  }
  u = history.at(0);
  have_slab = false;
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

void TimeConvectionDiffusion_AdaptiveAFC::print_statistics() const
{
  Output::print(std::setprecision(6), "  AFC: bounds [", runner->bound_lo(), ", ",
                runner->bound_hi(), "], overshoot ", res.max_overshoot, ", undershoot ",
                res.max_undershoot, " (all slabs, all time nodes)");
  Output::print("  AFC: Newton iterations ", res.newton_total, " (Jacobians ", res.jacobians,
                ", max ", res.newton_max,
                " per slab), fixed-point steps ", res.fixed_point_steps,
                ", not converged slabs ", res.not_converged.size(), ", residual max ",
                res.residual_max);
  if(std::getenv("VTAFC_PROFILE"))
    SpaceTimeAFC::Profile::get().print();
}

#endif // __2D__
