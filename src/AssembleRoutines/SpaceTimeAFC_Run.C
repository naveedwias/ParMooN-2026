// Time stepping driver of SpaceTimeAFC: stage 1 ("space"), stage 2 ("spacetime") and the
// "limit to low order" variant ("low"). Reference: galerkit afc_time.run_afc_variational,
// afc_spacetime.run_afc_spacetime, afc_limit_low.run_afc_limit_low.
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>

namespace SpaceTimeAFC
{
Runner::Runner(AlgebraicStabilisation& op_, const P1Mesh& mesh_, const Csr& Mc_,
               const VariationalTimeScheme& sch_, const RunOptions& opt_)
 : op(op_), mesh(mesh_), Mc(Mc_), sch(sch_), opt(opt_)
{
  int N = op.N();
  m.assign(N, 0.0);
  for(int a = 0; a < N; ++a)
    for(int k = Mc.ptr[a]; k < Mc.ptr[a + 1]; ++k)
      m[a] += Mc.val[k];
  if(opt.limiting != "space" && opt.limiting != "spacetime" && opt.limiting != "low")
    ErrThrow("limiting must be 'space', 'spacetime' or 'low'");
  if(opt.mass != "lumped" && opt.mass != "consistent")
    ErrThrow("mass must be 'lumped' or 'consistent'");
  if(opt.time_theta != "pair" && opt.time_theta != "node")
    ErrThrow("time_theta must be 'pair' or 'node'");
  if(opt.reg != 0.0 && !(opt.reg > 0.0 && opt.reg < 1.0))
    ErrThrow("reg (delta) must lie in (0, 1)");
  if(opt.newton.solver != "newton" && opt.newton.solver != "hybrid")
    ErrThrow("solver must be 'newton' or 'hybrid'");
  if(opt.limiting != "space")
    for(int i = 1; i <= sch.q(); ++i)
      if(sch.betaF(i) < -1 - 1e-12)
      {
        if(opt.limiting == "low")
          ErrThrow(sch.name(), ": beta_i < -1, the low-order scheme is not an M-matrix");
        Output::warn("SpaceTimeAFC", sch.name(),
                     ": beta_i < -1, the row sums of the low-order scheme can be negative");
      }
}

void Runner::set_bounds(double lo, double hi, double G_lo, double G_hi)
{
  lo_ = lo;
  hi_ = hi;
  G_lo_ = G_lo;
  G_hi_ = G_hi;
  bounds_set_ = true;
}

void Runner::begin(const std::vector<double>& u)
{
  int N = op.N(), q = sch.q();
  fi_.reset(new FreeIndex(op.isfree()));
  FreeIndex& fi = *fi_;
  if(!bounds_set_)
  {
    // bounds of the statistics and the global bounds G
    std::vector<double> gD(N, 0.0);
    dirichlet(0.0, gD);
    double lo = opt.lo, hi = opt.hi;
    if(!opt.bounds_given)
    {
      lo = *std::min_element(u.begin(), u.end());
      hi = *std::max_element(u.begin(), u.end());
      for(int a = 0; a < N; ++a)
        if(fi.pos[a] < 0)
        {
          lo = std::min(lo, gD[a]);
          hi = std::max(hi, gD[a]);
        }
    }
    double G_lo = -inf, G_hi = inf;
    if(opt.bounds_given || f_zero)
    {
      G_lo = lo;
      G_hi = hi;
    }

    lo_ = lo;
    hi_ = hi;
    G_lo_ = G_lo;
    G_hi_ = G_hi;
    bounds_set_ = true;
  }
  bool space = opt.limiting == "space", low = opt.limiting == "low";
  bool high_afc = opt.high == "afc";
  if(!opt.relax.kind.empty() && !space)
    trel_.reset(new SmoothnessRelaxation(op, mesh, opt.relax));
  if(!opt.relax_space.empty() && (!low || high_afc))
  {
    RelaxationOptions ro = opt.relax;
    ro.kind = opt.relax_space;
    srel_.reset(new SmoothnessRelaxation(op, mesh, ro));
  }
  jac_.reset(new FDJacobian(op.graph(), fi.idx, q));
}

std::vector<std::vector<double>> Runner::step(double t, double h, const std::vector<double>& u,
                                              const std::vector<std::vector<double>>& history,
                                              RunResult& res, int n)
{
  if(!fi_)
    begin(u);
  int N = op.N(), q = sch.q();
  int nf = fi_->nf();
  bool space = opt.limiting == "space", st = opt.limiting == "spacetime",
       low = opt.limiting == "low";
  bool high_afc = opt.high == "afc";
  const Csr* Mc_ptr = opt.mass == "consistent" ? &Mc : nullptr;
  long long key = std::llround(h * 1e14);
    SlabData data;
    data.tau = h;
    data.U0 = u;
    data.F.assign(q + 1, std::vector<double>(N, 0.0));
    data.Ub.assign(q, std::vector<double>(N, 0.0));
    for(int j = 0; j <= q; ++j)
    {
      double tj = t + 0.5 * h * (sch.nodes()[j] + 1.0);
      load(tj, data.F[j]);
      if(j >= 1)
        dirichlet(tj, data.Ub[j - 1]);
      if(speed)
        data.s.push_back(speed(tj));
    }
    if(srel_)
      op.set_relaxation(srel_->rho(history), G_lo_, G_hi_);
    std::vector<double> x(q * nf);
    for(int j = 0; j < q; ++j)
      for(int p = 0; p < nf; ++p)
        x[j * nf + p] = u[fi_->idx[p]];
    std::vector<std::vector<double>> U;
    NewtonStats ns;
    bool solved_nonlinear = false;
    if(space || (low && high_afc))
    {
      const Csr* M1 = opt.mass == "consistent" ? &Mc : nullptr;
      Stage1Slab slab(op, sch, *fi_, M1, m, data);
      newton(slab, *jac_, x, opt.newton, ns);
      U = slab.levels(x);
      solved_nonlinear = true;
    }
    if(st)
    {
      SpaceTimeOptions so;
      so.gamma_t = opt.gamma_t;
      so.limit_time = opt.limit_time;
      so.node_theta = opt.time_theta == "node";
      so.reg = opt.reg;
      so.consistent_mass = opt.mass == "consistent";
      SpaceTimeSlab slab(op, sch, *fi_, m, Mc_ptr, data, so);
      if(trel_)
        slab.set_relaxation(trel_->rho(history), G_lo_, G_hi_);
      if(opt.newton.solver == "newton")
        newton(slab, *jac_, x, opt.newton, ns);
      else
      {
        NewtonOptions o1 = opt.newton;
        o1.maxiter = std::min(opt.newton.stall, opt.newton.maxiter);
        newton(slab, *jac_, x, o1, ns);
        if(ns.residual > opt.newton.tol)
        {
          if(opt.newton.anderson_matrix == "frozen")
          {
            SparseLU P(slab.frozen_matrix(x));
            anderson(slab, P, x, opt.newton, ns);
          }
          else
          {
            if(speed)   // the matrix changes with t: no cache
            {
              SparseLU P(slab.low_order_matrix());
              anderson(slab, P, x, opt.newton, ns);
            }
            else
            {
              if(!lowlu_.count(key))
                lowlu_[key] = std::make_shared<SparseLU>(slab.low_order_matrix());
              anderson(slab, *lowlu_[key], x, opt.newton, ns);
            }
          }
          newton(slab, *jac_, x, opt.newton, ns);
        }
      }
      U = slab.levels(x);
      solved_nonlinear = true;
    }
    if(low)
    {
      std::vector<std::vector<double>> UH, UL;
      if(speed)   // the matrices change with t: no cache
        SlabPair(op, sch, *fi_, m, Mc_ptr, h, data.s).solve(data, UH, UL);
      else
      {
        if(!pairs_.count(key))
          pairs_[key] = std::make_shared<SlabPair>(op, sch, *fi_, m, Mc_ptr, h);
        pairs_[key]->solve(data, UH, UL);
      }
      if(high_afc)
        UH = U;
      double lmax = -inf, lmin = inf;
      for(int j = 1; j <= q; ++j)
        for(int a = 0; a < N; ++a)
        {
          lmax = std::max(lmax, UL[j][a]);
          lmin = std::min(lmin, UL[j][a]);
        }
      res.low_order_violation = std::max(res.low_order_violation,
                                         std::max(lmax - hi_, lo_ - lmin));
      if(opt.limit)
      {
        bool cgp = false;
        for(int i = 1; i <= q; ++i)
          cgp = cgp || sch.betaF(i) != 0.0;
        std::vector<std::vector<double>> umax, umin;
        local_bounds(op.graph(), UL, cgp, umax, umin);
        std::vector<double> rho;
        if(trel_)
          rho = trel_->rho(history);
        U.assign(q + 1, std::vector<double>(N));
        U[0] = u;
        for(int i = 1; i <= q; ++i)
          for(int a = 0; a < N; ++a)
          {
            double mx = umax[i - 1][a], mn = umin[i - 1][a];
            if(trel_)
            {
              mx = std::min(mx + rho[a], G_hi_);
              mn = std::max(mn - rho[a], G_lo_);
            }
            double v = std::min(std::max(UH[i][a], mn), mx);
            U[i][a] = v;
            double dH = UH[i][a] - UL[i][a];
            double th = std::abs(dH) > 1e-300 ? (v - UL[i][a]) / dH : 1.0;
            th = std::max(0.0, std::min(1.0, th));
            res.theta_min = std::min(res.theta_min, th);
            n_lim_ += th < 1 - 1e-12;
            n_tot_++;
          }
      }
      else
        U = UH;
    }
    if(solved_nonlinear)
    {
      res.newton_total += ns.iterations;
      res.jacobians += ns.jacobians;
      res.newton_max = std::max(res.newton_max, ns.iterations);
      res.fixed_point_steps += ns.fixed_point_steps;
      res.anderson_steps += ns.anderson_steps;
      res.anderson_its += ns.anderson_its;
      res.residual_max = std::max(res.residual_max, ns.residual);
      if(ns.residual > opt.newton.tol)
        res.not_converged.push_back(n);
    }
  return U;
}

RunResult Runner::run(std::vector<double> u, double dt, double T)
{
  using clock = std::chrono::steady_clock;
  RunResult res;
  int N = op.N(), q = sch.q();
  begin(u);
  res.lo = lo_;
  res.hi = hi_;
  res.jacobian_colours = jac_->colours();
  const double lo = lo_, hi = hi_;
  std::vector<std::vector<double>> history(1, u);
  int nsteps = (int)std::ceil(T / dt - 1e-12);
  double t = 0.0;
  if(callback)
    callback(0, 0.0, u);
  auto t0 = clock::now();
  for(int n = 1; n <= nsteps; ++n)
  {
    double h = std::min(dt, T - t);
    std::vector<std::vector<double>> U = step(t, h, u, history, res, n);
    double umin_ = inf, umax_ = -inf;
    for(int j = 1; j <= q; ++j)
      for(int a = 0; a < N; ++a)
      {
        umin_ = std::min(umin_, U[j][a]);
        umax_ = std::max(umax_, U[j][a]);
      }
    res.max_overshoot = std::max(res.max_overshoot, umax_ - hi);
    res.max_undershoot = std::max(res.max_undershoot, lo - umin_);
    double emax = *std::max_element(U[q].begin(), U[q].end());
    double emin = *std::min_element(U[q].begin(), U[q].end());
    res.max_overshoot_tn = std::max(res.max_overshoot_tn, emax - hi);
    res.max_undershoot_tn = std::max(res.max_undershoot_tn, lo - emin);
    u = U[q];
    history.insert(history.begin(), u);
    if(history.size() > 3)
      history.resize(3);
    t += h;
    if(callback)
      callback(n, t, u);
  }
  res.solve_time = std::chrono::duration<double>(clock::now() - t0).count();
  res.u = u;
  res.t = t;
  res.steps = nsteps;
  res.limited_fraction = n_tot_ ? double(n_lim_) / n_tot_ : 0.0;
  return res;
}
} // namespace SpaceTimeAFC
