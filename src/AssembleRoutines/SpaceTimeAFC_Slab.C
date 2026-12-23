// Slab systems of SpaceTimeAFC: stage 1, stage 2 (space-time AFC with the consistent-mass
// correction), the "limit to low order" slab pair, the coloured finite-difference Jacobian,
// Newton's method with Armijo line search and fixed-point fallback, Anderson acceleration.
// Reference: galerkit afc_time.py, afc_spacetime.py, afc_limit_low.py (see SpaceTimeAFC.h).
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>

namespace SpaceTimeAFC
{
namespace
{
double norm2(const std::vector<double>& v)
{
  double s = 0.0;
  for(double x : v)
    s += x * x;
  return std::sqrt(s);
}

bool all_finite(const std::vector<double>& v)
{
  for(double x : v)
    if(!std::isfinite(x))
      return false;
  return true;
}

// C^1 regularisation of min{1, Q/P} (galerkit _reg_ratio), P, Q of the same sign convention as
// R^+ (P >= 0, Q >= 0)
double reg_ratio(double Q, double P, double delta)
{
  if(P > 0 && Q > 0)
  {
    double x = Q / P, lo = 1.0 - delta, hi = 1.0 + delta;
    if(x <= lo)
      return x;
    if(x >= hi)
      return 1.0;
    return x - (x - lo) * (x - lo) / (4.0 * delta);
  }
  if(P > 0)
    return 0.0;
  return 1.0;
}
} // namespace

FreeIndex::FreeIndex(const std::vector<char>& isfree)
{
  pos.assign(isfree.size(), -1);
  for(size_t i = 0; i < isfree.size(); ++i)
    if(isfree[i])
    {
      pos[i] = idx.size();
      idx.push_back(i);
    }
}

Csr restrict_blocks(const std::vector<std::vector<const Csr*>>& blocks,
                    const std::vector<std::vector<double>>& coef,
                    const std::vector<std::vector<const std::vector<double>*>>& diag,
                    const FreeIndex& fi)
{
  int q = blocks.size(), nf = fi.nf();
  std::vector<int> r, c;
  std::vector<double> v;
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
    {
      const Csr* B = blocks[i][j];
      const std::vector<double>* dg = diag[i][j];
      for(int p = 0; p < nf; ++p)
      {
        int a = fi.idx[p];
        if(B && coef[i][j] != 0.0)
          for(int k = B->ptr[a]; k < B->ptr[a + 1]; ++k)
          {
            int pb = fi.pos[B->col[k]];
            if(pb < 0)
              continue;
            r.push_back(i * nf + p);
            c.push_back(j * nf + pb);
            v.push_back(coef[i][j] * B->val[k]);
          }
        if(dg)
        {
          r.push_back(i * nf + p);
          c.push_back(j * nf + p);
          v.push_back((*dg)[a]);
        }
      }
    }
  return Csr::from_triplets(q * nf, q * nf, r, c, v);
}

// ============================================================================================
// coloured finite-difference Jacobian (galerkit AFCOperator._fd_jacobian, for all levels)
// ============================================================================================
FDJacobian::FDJacobian(const EdgeGraph& g, const std::vector<int>& free_idx, int q_)
 : q(q_), nf(free_idx.size())
{
  std::vector<int> pos(g.N, -1);
  for(int p = 0; p < nf; ++p)
    pos[free_idx[p]] = p;
  pptr.assign(nf + 1, 0);
  for(int p = 0; p < nf; ++p)
  {
    std::vector<int> b = g.ball(free_idx[p], 2);
    for(int x : b)
      if(pos[x] >= 0)
        pidx.push_back(pos[x]);
    pptr[p + 1] = pidx.size();
  }
  // conflicts: two columns sharing a row
  std::vector<std::vector<int>> rows_of(nf);
  for(int p = 0; p < nf; ++p)
    for(int k = pptr[p]; k < pptr[p + 1]; ++k)
      rows_of[pidx[k]].push_back(p);
  colour.assign(nf, -1);
  ncolours = 0;
  std::vector<int> mark;
  for(int c = 0; c < nf; ++c)
  {
    std::vector<int> used;
    for(int r : rows_of[c])
      for(int k = pptr[r]; k < pptr[r + 1]; ++k)
        if(colour[pidx[k]] >= 0)
          used.push_back(colour[pidx[k]]);
    int col = 0;
    if(!used.empty())
    {
      mark.assign(*std::max_element(used.begin(), used.end()) + 2, 0);
      for(int u : used)
        mark[u] = 1;
      while(mark[col])
        ++col;
    }
    colour[c] = col;
    ncolours = std::max(ncolours, col + 1);
  }
}

Csr FDJacobian::compute(SlabProblem& p, const std::vector<double>& x,
                        const std::vector<double>& R0)
{
  Csr Jm;
  int n = q * nf;
  Jm.nrows = Jm.ncols = n;
  Jm.ptr.assign(n + 1, 0);
  for(int i = 0; i < q; ++i)
    for(int b = 0; b < nf; ++b)
      Jm.ptr[i * nf + b + 1] = q * (pptr[b + 1] - pptr[b]);
  for(int r = 0; r < n; ++r)
    Jm.ptr[r + 1] += Jm.ptr[r];
  Jm.col.resize(Jm.ptr[n]);
  Jm.val.assign(Jm.ptr[n], 0.0);
  for(int i = 0; i < q; ++i)
    for(int b = 0; b < nf; ++b)
    {
      int r = i * nf + b, len = pptr[b + 1] - pptr[b];
      for(int j = 0; j < q; ++j)
        for(int k = 0; k < len; ++k)
          Jm.col[Jm.ptr[r] + j * len + k] = j * nf + pidx[pptr[b] + k];
    }
  double xmax = 0.0;
  for(double v : x)
    xmax = std::max(xmax, std::abs(v));
  double h = 1e-7 * std::max(1.0, xmax);
  std::vector<double> xp(x), Rp;
  for(int j = 0; j < q; ++j)
    for(int c = 0; c < ncolours; ++c)
    {
      bool any = false;
      for(int a = 0; a < nf; ++a)
        if(colour[a] == c)
        {
          xp[j * nf + a] += h;
          any = true;
        }
      if(!any)
        continue;
      p.residual(xp, Rp);
      for(int i = 0; i < q; ++i)
        for(int b = 0; b < nf; ++b)
        {
          int r = i * nf + b, len = pptr[b + 1] - pptr[b];
          double dr = (Rp[r] - R0[r]) / h;
          for(int k = 0; k < len; ++k)
            if(colour[pidx[pptr[b] + k]] == c)
              Jm.val[Jm.ptr[r] + j * len + k] = dr;
        }
      for(int a = 0; a < nf; ++a)
        if(colour[a] == c)
          xp[j * nf + a] = x[j * nf + a];
    }
  return Jm;
}

// ============================================================================================
// Newton and Anderson (galerkit afc_spacetime._newton, _anderson)
// ============================================================================================
void newton(SlabProblem& p, FDJacobian& jac, std::vector<double>& x, const NewtonOptions& o,
            NewtonStats& st)
{
  std::vector<double> R, Rn, xn, dx(x.size()), mR(x.size());
  p.residual(x, R);
  double res = norm2(R);
  int it = 0, n_jac = 0;
  const bool reuse = o.reuse > 0.0;
  const int max_steps = reuse ? 10 * o.maxiter : o.maxiter;
  std::unique_ptr<SparseLU> lu;   // factorised Jacobian (kept with reuse)
  bool trust = false;   // the factorisation gave an undamped step
  auto eval = [&](const std::vector<double>& y, std::vector<double>& Ry) {
    double tr = wall_time();
    p.residual(y, Ry);
    Profile::get().residual += wall_time() - tr;
    Profile::get().n_residual++;
    return norm2(Ry);
  };
  while(res > o.tol && n_jac < o.maxiter && it < max_steps)
  {
    ++it;
    bool accepted = false;
    double rn = res;
    for(size_t k = 0; k < R.size(); ++k)
      mR[k] = -R[k];
    // (1) modified Newton step with the old factorisation: full step, accept on decrease
    if(reuse && lu && trust)
    {
      if(lu->solve(mR.data(), dx.data(), false) && all_finite(dx))
      {
        xn = x;
        for(size_t k = 0; k < x.size(); ++k)
          xn[k] += dx[k];
        rn = eval(xn, Rn);
        accepted = rn <= o.reuse * res;
      }
    }
    // (2) Newton step with a new Jacobian, Armijo line search
    if(!accepted)
    {
      Csr Jm;
      double tj = wall_time();
      bool exact = o.exact_jacobian && p.jacobian(x, Jm);
      if(!exact)
        Jm = jac.compute(p, x, R);
      Profile::get().jacobian += wall_time() - tj;
      Profile::get().n_jacobian++;
      if(exact && std::getenv("VTAFC_JACCHECK"))
      {
        // compare the exact with the finite-difference Jacobian (relative to max |J|)
        Csr Jf = jac.compute(p, x, R);
        Csr D = add(Jm, 1.0, Jf, -1.0);
        double dmax = 0.0, jmax = 0.0;
        int imax = 0, kmax = 0;
        for(int r = 0; r < D.nrows; ++r)
          for(int k = D.ptr[r]; k < D.ptr[r + 1]; ++k)
            if(std::abs(D.val[k]) > dmax)
            {
              dmax = std::abs(D.val[k]);
              imax = r;
              kmax = D.col[k];
            }
        for(double v : Jm.val)
          jmax = std::max(jmax, std::abs(v));
        Output::print("    Jacobian check: max |J_exact - J_fd| / max |J| = ", dmax / jmax,
                      "  at (", imax, ", ", kmax, "): exact ", Jm.get(imax, kmax), ", fd ",
                      Jf.get(imax, kmax));
      }
      ++n_jac;
      lu.reset(new SparseLU(Jm));
      trust = false;
      if(lu->ok() && lu->solve(mR.data(), dx.data(), false) && all_finite(dx))
      {
        double lam = 1.0;
        while(lam >= o.min_step)
        {
          xn = x;
          for(size_t k = 0; k < x.size(); ++k)
            xn[k] += lam * dx[k];
          rn = eval(xn, Rn);
          if(rn <= (1 - 1e-4 * lam) * res)
          {
            accepted = true;
            break;
          }
          lam *= 0.5;
        }
        // after a damped step the Jacobian is not reused for a full step
        trust = accepted && lam == 1.0;
        if(std::getenv("VTAFC_DEBUG"))
          Output::print("    line search: lambda = ", accepted ? lam : 0.0);
      }
      else
        lu.reset();
    }
    if(!accepted)
    {
      st.fixed_point_steps++;
      lu.reset();
      Csr P = p.frozen_matrix(x);
      SparseLU flu(P);
      if(!flu.ok() || !flu.solve(mR.data(), dx.data()))
        ErrThrow("SpaceTimeAFC::newton: the frozen fixed-point matrix is singular");
      xn = x;
      for(size_t k = 0; k < x.size(); ++k)
        xn[k] += dx[k];
      rn = eval(xn, Rn);
    }
    x.swap(xn);
    R.swap(Rn);
    res = rn;
    if(std::getenv("VTAFC_DEBUG"))
      Output::print("    Newton it ", it, ": |R| = ", res, accepted ? "" : " (fixed point)");
  }
  st.iterations += it;
  st.jacobians += n_jac;
  st.residual = res;
}

void anderson(SlabProblem& p, const SparseLU& P, std::vector<double>& x,
              const NewtonOptions& o, NewtonStats& st)
{
  std::vector<double> R;
  p.residual(x, R);
  double res = norm2(R);
  double best_res = res;
  std::vector<double> best_x(x);
  std::vector<std::vector<double>> dF, dG;
  std::vector<double> f_old, g_old, f(x.size()), g(x.size());
  int n = x.size();
  int it = 0;
  while(res > o.tol && it < o.anderson_maxiter)
  {
    ++it;
    std::vector<double> mR(n);
    for(int k = 0; k < n; ++k)
      mR[k] = -R[k];
    P.solve(mR.data(), f.data(), false);
    for(int k = 0; k < n; ++k)
      g[k] = x[k] + f[k];
    if(!f_old.empty())
    {
      std::vector<double> a(n), b(n);
      for(int k = 0; k < n; ++k)
      {
        a[k] = f[k] - f_old[k];
        b[k] = g[k] - g_old[k];
      }
      dF.push_back(a);
      dG.push_back(b);
      if((int)dF.size() > o.anderson_depth)
      {
        dF.erase(dF.begin());
        dG.erase(dG.begin());
      }
    }
    f_old = f;
    g_old = g;
    if(!dF.empty())
    {
      // least squares min |dF gam - f| by modified Gram-Schmidt QR (rank-deficient columns
      // get gam = 0, cf. the minimum-norm solution of numpy.linalg.lstsq)
      int m = dF.size();
      std::vector<std::vector<double>> Q(m);
      std::vector<double> Rm(m * m, 0.0);
      std::vector<char> keep(m, 1);
      double scale = 0.0;
      for(int c = 0; c < m; ++c)
        scale = std::max(scale, norm2(dF[c]));
      for(int c = 0; c < m; ++c)
      {
        std::vector<double> v(dF[c]);
        for(int r = 0; r < c; ++r)
        {
          if(!keep[r])
            continue;
          double s = 0.0;
          for(int k = 0; k < n; ++k)
            s += Q[r][k] * v[k];
          Rm[r * m + c] = s;
          for(int k = 0; k < n; ++k)
            v[k] -= s * Q[r][k];
        }
        double nv = norm2(v);
        if(nv <= 1e-13 * scale)
        {
          keep[c] = 0;
          continue;
        }
        Rm[c * m + c] = nv;
        for(int k = 0; k < n; ++k)
          v[k] /= nv;
        Q[c] = v;
      }
      std::vector<double> qtf(m, 0.0), gam(m, 0.0);
      for(int c = 0; c < m; ++c)
        if(keep[c])
          for(int k = 0; k < n; ++k)
            qtf[c] += Q[c][k] * f[k];
      for(int c = m - 1; c >= 0; --c)
      {
        if(!keep[c])
          continue;
        double s = qtf[c];
        for(int cc = c + 1; cc < m; ++cc)
          if(keep[cc])
            s -= Rm[c * m + cc] * gam[cc];
        gam[c] = s / Rm[c * m + c];
      }
      for(int k = 0; k < n; ++k)
      {
        double s = g[k];
        for(int c = 0; c < m; ++c)
          s -= dG[c][k] * gam[c];
        x[k] = s;
      }
    }
    else
      x = g;
    double tr = wall_time();
    p.residual(x, R);
    Profile::get().residual += wall_time() - tr;
    Profile::get().n_residual++;
    res = norm2(R);
    if(res < best_res)
    {
      best_res = res;
      best_x = x;
    }
  }
  x = best_x;
  st.anderson_steps++;
  st.anderson_its += it;
  st.iterations += it;
  st.residual = best_res;
}

// ============================================================================================
// stage 1
// ============================================================================================
Stage1Slab::Stage1Slab(const AlgebraicStabilisation& op_, const VariationalTimeScheme& sch_,
                       const FreeIndex& fi_, const Csr* Mc_, const std::vector<double>& m_,
                       const SlabData& data_)
 : op(op_), sch(sch_), fi(fi_), Mc(Mc_), m(m_), data(data_)
{
  int q = sch.q(), N = op.N();
  std::vector<double> KU0(N), MU0(N), b0(op.graph().nE);
  bool need_K = false;
  for(int i = 1; i <= q; ++i)
    need_K = need_K || sch.betaF(i) != 0.0;
  if(need_K)
  {
    op.b_edges(data.U0.data(), b0.data());
    op.apply_K(data.U0.data(), b0.data(), KU0.data());
  }
  apply_M(data.U0.data(), MU0.data());
  base.assign(q, std::vector<double>(N));
  for(int i = 1; i <= q; ++i)
    for(int a = 0; a < N; ++a)
    {
      double r = 0.5 * data.tau * data.F[i][a] - sch.alpha(i, 0) * MU0[a];
      if(sch.betaF(i) != 0.0)
        r += 0.5 * data.tau * sch.betaF(i) * (data.F[0][a] - data.sf(0) * KU0[a]);
      base[i - 1][a] = r;
    }
}

void Stage1Slab::apply_M(const double* u, double* y) const
{
  if(Mc)
    Mc->mult(u, y);
  else
    for(int a = 0; a < op.N(); ++a)
      y[a] = m[a] * u[a];
}

int Stage1Slab::size() const
{
  return sch.q() * fi.nf();
}

std::vector<std::vector<double>> Stage1Slab::levels(const std::vector<double>& x) const
{
  int q = sch.q(), nf = fi.nf();
  std::vector<std::vector<double>> U(q + 1);
  U[0] = data.U0;
  for(int j = 1; j <= q; ++j)
  {
    U[j] = data.Ub[j - 1];
    for(int p = 0; p < nf; ++p)
      U[j][fi.idx[p]] = x[(j - 1) * nf + p];
  }
  return U;
}

void Stage1Slab::residual(const std::vector<double>& x, std::vector<double>& R)
{
  int q = sch.q(), N = op.N(), nf = fi.nf();
  std::vector<std::vector<double>> U = levels(x);
  std::vector<std::vector<double>> MU(q + 1, std::vector<double>(N));
  for(int j = 1; j <= q; ++j)
    apply_M(U[j].data(), MU[j].data());
  R.assign(q * nf, 0.0);
  std::vector<double> b(op.graph().nE), Ku(N);
  for(int i = 1; i <= q; ++i)
  {
    op.b_edges(U[i].data(), b.data());
    op.apply_K(U[i].data(), b.data(), Ku.data());
    for(int p = 0; p < nf; ++p)
    {
      int a = fi.idx[p];
      double r = 0.5 * data.tau * data.sf(i) * Ku[a] - base[i - 1][a];
      for(int j = 1; j <= q; ++j)
        r += sch.alpha(i, j) * MU[j][a];
      R[(i - 1) * nf + p] = r;
    }
  }
}

Csr Stage1Slab::frozen_matrix(const std::vector<double>& x)
{
  int q = sch.q();
  std::vector<std::vector<double>> U = levels(x);
  std::vector<Csr> K(q);
  std::vector<double> b(op.graph().nE);
  for(int i = 1; i <= q; ++i)
  {
    op.b_edges(U[i].data(), b.data());
    K[i - 1] = op.K_matrix(b.data());
  }
  std::vector<Csr> Mdiag(q);  // consistent: alpha_ii M + tau/2 K_i
  std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
  std::vector<std::vector<double>> coef(q, std::vector<double>(q, 0.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    q, std::vector<const std::vector<double>*>(q, nullptr));
  std::vector<std::vector<std::vector<double>>> dvec(q, std::vector<std::vector<double>>(q));
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
    {
      double al = sch.alpha(i + 1, j + 1);
      if(Mc)
      {
        if(i == j)
        {
          Mdiag[i] = add(*Mc, al, K[i], 0.5 * data.tau * data.sf(i + 1));
          blocks[i][j] = &Mdiag[i];
          coef[i][j] = 1.0;
        }
        else
        {
          blocks[i][j] = Mc;
          coef[i][j] = al;
        }
      }
      else
      {
        dvec[i][j].resize(m.size());
        for(size_t a = 0; a < m.size(); ++a)
          dvec[i][j][a] = al * m[a];
        diag[i][j] = &dvec[i][j];
        if(i == j)
        {
          blocks[i][j] = &K[i];
          coef[i][j] = 0.5 * data.tau * data.sf(i + 1);
        }
      }
    }
  return restrict_blocks(blocks, coef, diag, fi);
}

// ============================================================================================
// stage 2
// ============================================================================================
SpaceTimeSlab::SpaceTimeSlab(const AlgebraicStabilisation& op_,
                             const VariationalTimeScheme& sch_, const FreeIndex& fi_,
                             const std::vector<double>& m_, const Csr* Mc,
                             const SlabData& data_, const SpaceTimeOptions& opt_)
 : op(op_), sch(sch_), fi(fi_), m(m_), data(data_), opt(opt_), q(sch_.q()), N(op_.N())
{
  const EdgeGraph& g = op.graph();
  const Csr& A = op.matrix();
  const std::vector<double>& s = op.row_sums();
  double tau = data.tau;
  std::vector<double> b0(g.nE);
  op.b_edges(data.U0.data(), b0.data());
  kIJ.resize(g.nE);
  kJI.resize(g.nE);
  for(int e = 0; e < g.nE; ++e)
  {
    kIJ[e] = data.sf(0) * (A.get(g.I[e], g.J[e]) + b0[e]);
    kJI[e] = data.sf(0) * (A.get(g.J[e], g.I[e]) + b0[e]);
  }
  c0.assign(q, std::vector<double>(N));
  d0.assign(q, std::vector<double>(N));
  rhs.assign(q, std::vector<double>(N));
  eI.assign(q, std::vector<double>());
  eJ.assign(q, std::vector<double>());
  has_e.assign(q, 0);
  bool any_beta = false;
  for(int i = 1; i <= q; ++i)
  {
    double beta = sch.betaF(i);
    any_beta = any_beta || beta != 0.0;
    for(int a = 0; a < N; ++a)
    {
      c0[i - 1][a] = sch.alpha(i, 0) * m[a] + 0.5 * tau * beta * data.sf(0) * s[a];
      d0[i - 1][a] = -std::max(c0[i - 1][a], 0.0);
      double r = 0.5 * tau * data.F[i][a];
      if(beta != 0.0)
        r += 0.5 * tau * beta * data.F[0][a];
      rhs[i - 1][a] = r - (c0[i - 1][a] + d0[i - 1][a]) * data.U0[a];
    }
    if(beta != 0.0)
    {
      has_e[i - 1] = 1;
      eI[i - 1].resize(g.nE);
      eJ[i - 1].resize(g.nE);
      for(int e = 0; e < g.nE; ++e)
      {
        double du = data.U0[g.J[e]] - data.U0[g.I[e]];
        eI[i - 1][e] = -0.5 * tau * beta * kIJ[e] * du;
        eJ[i - 1][e] = -0.5 * tau * beta * kJI[e] * (-du);
      }
    }
  }
  std::vector<double> absm;
  if(opt.consistent_mass)
  {
    if(!Mc)
      ErrThrow("SpaceTimeSlab: the consistent-mass correction needs M_C");
    mE.resize(g.nE);
    absm.assign(N, 0.0);
    for(int e = 0; e < g.nE; ++e)
    {
      mE[e] = Mc->get(g.I[e], g.J[e]);
      absm[g.I[e]] += std::abs(mE[e]);
      absm[g.J[e]] += std::abs(mE[e]);
    }
  }
  std::vector<double> absk(N, 0.0);
  for(int e = 0; e < g.nE; ++e)
  {
    absk[g.I[e]] += std::abs(kIJ[e]);
    absk[g.J[e]] += std::abs(kJI[e]);
  }
  qw.assign(q, std::vector<double>(N));
  for(int i = 1; i <= q; ++i)
  {
    double dsum = 0.0, asum = 0.0;
    for(int j = 1; j <= q; ++j)
      dsum += sch.d_time(i, j);
    for(int j = 0; j <= q; ++j)
      asum += std::abs(sch.alpha(i, j));
    for(int a = 0; a < N; ++a)
    {
      double w = d0[i - 1][a] + dsum * m[a] - 0.5 * tau * std::abs(sch.betaF(i)) * absk[a];
      if(opt.consistent_mass)
        w -= asum * absm[a];
      qw[i - 1][a] = opt.gamma_t * w;
    }
  }
  data_max = data.U0;
  data_min = data.U0;
  if(any_beta)
    for(int e = 0; e < g.nE; ++e)
    {
      int I = g.I[e], J = g.J[e];
      data_max[I] = std::max(data_max[I], data.U0[J]);
      data_max[J] = std::max(data_max[J], data.U0[I]);
      data_min[I] = std::min(data_min[I], data.U0[J]);
      data_min[J] = std::min(data_min[J], data.U0[I]);
    }
}

void SpaceTimeSlab::set_relaxation(const std::vector<double>& r, double lo, double hi)
{
  rho = r;
  G_lo = lo;
  G_hi = hi;
}

int SpaceTimeSlab::size() const
{
  return q * fi.nf();
}

std::vector<std::vector<double>> SpaceTimeSlab::levels(const std::vector<double>& x) const
{
  int nf = fi.nf();
  std::vector<std::vector<double>> U(q + 1);
  U[0] = data.U0;
  for(int j = 1; j <= q; ++j)
  {
    U[j] = data.Ub[j - 1];
    for(int p = 0; p < nf; ++p)
      U[j][fi.idx[p]] = x[(j - 1) * nf + p];
  }
  return U;
}

void SpaceTimeSlab::limited_sum(const std::vector<std::vector<double>>& U,
                                std::vector<std::vector<double>>& S, LimiterState* st) const
{
  const EdgeGraph& g = op.graph();
  int nE = g.nE;
  const std::vector<int>& I = g.I;
  const std::vector<int>& J = g.J;
  // time fluxes: to U^0 and to the other unknown levels
  // flux of row (a, i) to level j (j = 0: U^0): f = d (U^j_a - U^i_a)
  auto tflux = [&](int i, int j, int a) -> double
  {
    if(j == 0)
      return d0[i - 1][a] * (data.U0[a] - U[i][a]);
    return sch.d_time(i, j) * m[a] * (U[j][a] - U[i][a]);
  };
  std::vector<std::vector<int>> partners(q + 1);
  for(int i = 1; i <= q; ++i)
    for(int j = 1; j <= q; ++j)
      if(j != i && sch.d_time(i, j) != 0.0)
        partners[i].push_back(j);
  // mass fluxes f_e = m_ab (V^i_a - V^i_b)
  std::vector<std::vector<double>> mf;
  if(opt.consistent_mass)
  {
    mf.assign(q, std::vector<double>(nE));
    std::vector<double> V(N);
    for(int i = 1; i <= q; ++i)
    {
      for(int a = 0; a < N; ++a)
      {
        double v = sch.alpha(i, 0) * data.U0[a];
        for(int j = 1; j <= q; ++j)
          v += sch.alpha(i, j) * U[j][a];
        V[a] = v;
      }
      for(int e = 0; e < nE; ++e)
        mf[i - 1][e] = mE[e] * (V[I[e]] - V[J[e]]);
    }
  }
  S.assign(q, std::vector<double>(N, 0.0));
  if(st)
    st->mf = mf;
  if(opt.low)
    return;
  std::vector<std::vector<double>> Rp(q, std::vector<double>(N, 1.0)),
    Rm(q, std::vector<double>(N, 1.0));
  if(opt.limit_time)
  {
    // P^+-
    std::vector<std::vector<double>> Pp(q, std::vector<double>(N, 0.0)),
      Pm(q, std::vector<double>(N, 0.0));
    for(int i = 1; i <= q; ++i)
    {
      for(int a = 0; a < N; ++a)
      {
        double f = tflux(i, 0, a);
        Pp[i - 1][a] += std::max(f, 0.0);
        Pm[i - 1][a] += std::min(f, 0.0);
        for(int j : partners[i])
        {
          f = tflux(i, j, a);
          Pp[i - 1][a] += std::max(f, 0.0);
          Pm[i - 1][a] += std::min(f, 0.0);
        }
      }
      if(has_e[i - 1])
        for(int e = 0; e < nE; ++e)
        {
          Pp[i - 1][I[e]] += std::max(eI[i - 1][e], 0.0);
          Pm[i - 1][I[e]] += std::min(eI[i - 1][e], 0.0);
          Pp[i - 1][J[e]] += std::max(eJ[i - 1][e], 0.0);
          Pm[i - 1][J[e]] += std::min(eJ[i - 1][e], 0.0);
        }
      if(opt.consistent_mass)
        for(int e = 0; e < nE; ++e)
        {
          double f = mf[i - 1][e];
          Pp[i - 1][I[e]] += std::max(f, 0.0);
          Pm[i - 1][I[e]] += std::min(f, 0.0);
          Pp[i - 1][J[e]] += std::max(-f, 0.0);
          Pm[i - 1][J[e]] += std::min(-f, 0.0);
        }
    }
    if(st)
    {
      st->Pp = Pp;
      st->Pm = Pm;
      st->Qp.assign(q, std::vector<double>(N, 0.0));
      st->Qm.assign(q, std::vector<double>(N, 0.0));
      st->rmax.assign(q, std::vector<double>(N));
      st->rmin.assign(q, std::vector<double>(N));
      st->umax.assign(q, std::vector<double>(N));
      st->umin.assign(q, std::vector<double>(N));
    }
    // patch extrema
    std::vector<double> lmax(N, -inf), lmin(N, inf);
    for(int j = 1; j <= q; ++j)
      for(int a = 0; a < N; ++a)
      {
        lmax[a] = std::max(lmax[a], U[j][a]);
        lmin[a] = std::min(lmin[a], U[j][a]);
      }
    for(int i = 1; i <= q; ++i)
    {
      std::vector<double> mx(U[i]), mn(U[i]);
      for(int e = 0; e < nE; ++e)
      {
        mx[I[e]] = std::max(mx[I[e]], U[i][J[e]]);
        mx[J[e]] = std::max(mx[J[e]], U[i][I[e]]);
        mn[I[e]] = std::min(mn[I[e]], U[i][J[e]]);
        mn[J[e]] = std::min(mn[J[e]], U[i][I[e]]);
      }
      for(int a = 0; a < N; ++a)
      {
        double umax = std::max(std::max(mx[a], lmax[a]), data_max[a]);
        double umin = std::min(std::min(mn[a], lmin[a]), data_min[a]);
        if(st)
        {
          st->rmax[i - 1][a] = umax;
          st->rmin[i - 1][a] = umin;
        }
        if(!rho.empty())
        {
          umax = std::min(umax + rho[a], G_hi);
          umin = std::max(umin - rho[a], G_lo);
        }
        double Qp = qw[i - 1][a] * (U[i][a] - umax);
        double Qm = qw[i - 1][a] * (U[i][a] - umin);
        if(st)
        {
          st->umax[i - 1][a] = umax;
          st->umin[i - 1][a] = umin;
          st->Qp[i - 1][a] = Qp;
          st->Qm[i - 1][a] = Qm;
        }
        if(!op.isfree()[a])
          continue;   // R = 1
        if(opt.reg > 0.0)
        {
          Rp[i - 1][a] = reg_ratio(Qp, Pp[i - 1][a], opt.reg);
          Rm[i - 1][a] = reg_ratio(-Qm, -Pm[i - 1][a], opt.reg);
        }
        else
        {
          Rp[i - 1][a] = ratio(Qp, Pp[i - 1][a]);
          Rm[i - 1][a] = ratio(Qm, Pm[i - 1][a]);
        }
      }
    }
  }
  const bool node = opt.node_theta && opt.limit_time;
  std::vector<double> tn;
  std::vector<int> kn;
  if(node)
  {
    // theta_a = min over the levels and signs; kn = the key 2 ((i-1) N + a) + sign attaining it
    // (first in the order level, sign, as numpy's argmin in galerkit)
    tn.assign(N, inf);
    kn.assign(N, -1);
    for(int a = 0; a < N; ++a)
      for(int i = 0; i < q; ++i)
        for(int sg = 0; sg < 2; ++sg)
        {
          double r = sg == 0 ? Rp[i][a] : Rm[i][a];
          if(r < tn[a])
          {
            tn[a] = r;
            kn[a] = 2 * (i * N + a) + sg;
          }
        }
  }
  if(st)
  {
    st->Rp = Rp;
    st->Rm = Rm;
    st->tn = tn;
    st->kn = kn;
  }
  for(int i = 1; i <= q; ++i)
  {
    std::vector<double>& Si = S[i - 1];
    const std::vector<double>& rp = Rp[i - 1];
    const std::vector<double>& rm = Rm[i - 1];
    for(int a = 0; a < N; ++a)
    {
      double f = tflux(i, 0, a);
      double t = node ? tn[a] : (f > 0 ? rp[a] : (f < 0 ? rm[a] : 1.0));
      Si[a] += t * f;
      for(int j : partners[i])
      {
        f = tflux(i, j, a);
        if(node)
          t = tn[a];
        else
          t = f > 0 ? std::min(rp[a], Rm[j - 1][a])
                    : (f < 0 ? std::min(rm[a], Rp[j - 1][a]) : 1.0);
        Si[a] += t * f;
      }
    }
    if(has_e[i - 1])
      for(int e = 0; e < nE; ++e)
      {
        double fI = eI[i - 1][e], fJ = eJ[i - 1][e];
        double tI = node ? tn[I[e]] : (fI > 0 ? rp[I[e]] : (fI < 0 ? rm[I[e]] : 1.0));
        double tJ = node ? tn[J[e]] : (fJ > 0 ? rp[J[e]] : (fJ < 0 ? rm[J[e]] : 1.0));
        Si[I[e]] += tI * fI;
        Si[J[e]] += tJ * fJ;
      }
    if(opt.consistent_mass)
      for(int e = 0; e < nE; ++e)
      {
        double f = mf[i - 1][e];
        double t;
        if(node)
          t = std::min(tn[I[e]], tn[J[e]]);
        else
          t = f > 0 ? std::min(rp[I[e]], rm[J[e]])
                    : (f < 0 ? std::min(rm[I[e]], rp[J[e]]) : 1.0);
        Si[I[e]] += t * f;
        Si[J[e]] -= t * f;
      }
  }
}

void SpaceTimeSlab::residual(const std::vector<double>& x, std::vector<double>& R)
{
  int nf = fi.nf();
  std::vector<std::vector<double>> U = levels(x), S;
  limited_sum(U, S);
  R.assign(q * nf, 0.0);
  std::vector<double> b(op.graph().nE), Ku(N);
  for(int i = 1; i <= q; ++i)
  {
    op.b_edges(U[i].data(), b.data());
    op.apply_K(U[i].data(), b.data(), Ku.data());
    for(int p = 0; p < nf; ++p)
    {
      int a = fi.idx[p];
      double r = 0.5 * data.tau * data.sf(i) * Ku[a] - d0[i - 1][a] * U[i][a];
      for(int j = 1; j <= q; ++j)
        r += sch.alphaL(i, j) * m[a] * U[j][a];
      R[(i - 1) * nf + p] = r - S[i - 1][a] - rhs[i - 1][a];
    }
  }
}

Csr SpaceTimeSlab::frozen_matrix(const std::vector<double>& x)
{
  std::vector<std::vector<double>> U = levels(x);
  std::vector<Csr> K(q);
  std::vector<double> b(op.graph().nE);
  for(int i = 1; i <= q; ++i)
  {
    op.b_edges(U[i].data(), b.data());
    K[i - 1] = op.K_matrix(b.data());
  }
  std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
  std::vector<std::vector<double>> coef(q, std::vector<double>(q, 0.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    q, std::vector<const std::vector<double>*>(q, nullptr));
  std::vector<std::vector<std::vector<double>>> dvec(q, std::vector<std::vector<double>>(q));
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
    {
      dvec[i][j].resize(N);
      for(int a = 0; a < N; ++a)
        dvec[i][j][a] = sch.alphaL(i + 1, j + 1) * m[a] - (i == j ? d0[i][a] : 0.0);
      diag[i][j] = &dvec[i][j];
      if(i == j)
      {
        blocks[i][j] = &K[i];
        coef[i][j] = 0.5 * data.tau * data.sf(i + 1);
      }
    }
  return restrict_blocks(blocks, coef, diag, fi);
}

Csr SpaceTimeSlab::low_order_matrix() const
{
  Csr KL = add(op.matrix(), 1.0, graph_laplacian(op.graph(), op.d().data()), 1.0);
  std::vector<std::vector<const Csr*>> blocks(q, std::vector<const Csr*>(q, nullptr));
  std::vector<std::vector<double>> coef(q, std::vector<double>(q, 0.0));
  std::vector<std::vector<const std::vector<double>*>> diag(
    q, std::vector<const std::vector<double>*>(q, nullptr));
  std::vector<std::vector<std::vector<double>>> dvec(q, std::vector<std::vector<double>>(q));
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
    {
      dvec[i][j].resize(N);
      for(int a = 0; a < N; ++a)
        dvec[i][j][a] = sch.alphaL(i + 1, j + 1) * m[a] - (i == j ? d0[i][a] : 0.0);
      diag[i][j] = &dvec[i][j];
      if(i == j)
      {
        blocks[i][j] = &KL;
        coef[i][j] = 0.5 * data.tau * data.sf(i + 1);
      }
    }
  return restrict_blocks(blocks, coef, diag, fi);
}

// ============================================================================================
// limit to low order
// ============================================================================================
SlabPair::SlabPair(const AlgebraicStabilisation& op_, const VariationalTimeScheme& sch_,
                   const FreeIndex& fi_, const std::vector<double>& m_, const Csr* Mc_,
                   double tau_, const std::vector<double>& s_)
 : op(op_), sch(sch_), fi(fi_), m(m_), Mc(Mc_), tau(tau_), s(s_)
{
  auto sf = [this](int i) { return s.empty() ? 1.0 : s[i]; };
  int q = sch.q(), N = op.N();
  const Csr& A = op.matrix();
  Csr KL = add(A, 1.0, graph_laplacian(op.graph(), op.d().data()), 1.0);
  d0.assign(q, std::vector<double>(N));
  for(int i = 1; i <= q; ++i)
    for(int a = 0; a < N; ++a)
      d0[i - 1][a] = -std::max(sch.alpha(i, 0) * m[a], 0.0);
  // full block matrices (q N x q N)
  std::vector<int> rH, cH, rL, cL;
  std::vector<double> vH, vL;
  for(int i = 0; i < q; ++i)
    for(int j = 0; j < q; ++j)
    {
      double al = sch.alpha(i + 1, j + 1);
      if(Mc)
      {
        for(int a = 0; a < N; ++a)
          for(int k = Mc->ptr[a]; k < Mc->ptr[a + 1]; ++k)
          {
            rH.push_back(i * N + a);
            cH.push_back(j * N + Mc->col[k]);
            vH.push_back(al * Mc->val[k]);
          }
      }
      else
        for(int a = 0; a < N; ++a)
        {
          rH.push_back(i * N + a);
          cH.push_back(j * N + a);
          vH.push_back(al * m[a]);
        }
      for(int a = 0; a < N; ++a)
      {
        rL.push_back(i * N + a);
        cL.push_back(j * N + a);
        vL.push_back(sch.alphaL(i + 1, j + 1) * m[a] - (i == j ? d0[i][a] : 0.0));
      }
      if(i == j)
      {
        for(int a = 0; a < N; ++a)
          for(int k = A.ptr[a]; k < A.ptr[a + 1]; ++k)
          {
            rH.push_back(i * N + a);
            cH.push_back(j * N + A.col[k]);
            vH.push_back(0.5 * tau * sf(i + 1) * A.val[k]);
          }
        double f = 0.5 * tau * (sf(i + 1) + sch.betaF(i + 1) * sf(0));
        for(int a = 0; a < N; ++a)
          for(int k = KL.ptr[a]; k < KL.ptr[a + 1]; ++k)
          {
            rL.push_back(i * N + a);
            cL.push_back(j * N + KL.col[k]);
            vL.push_back(f * KL.val[k]);
          }
      }
    }
  Hf = Csr::from_triplets(q * N, q * N, rH, cH, vH);
  Lf = Csr::from_triplets(q * N, q * N, rL, cL, vL);
  // restriction to the free rows / columns
  int nf = fi.nf();
  auto restrict_ = [&](const Csr& F) -> Csr
  {
    std::vector<int> r, c;
    std::vector<double> v;
    for(int i = 0; i < q; ++i)
      for(int p = 0; p < nf; ++p)
      {
        int row = i * N + fi.idx[p];
        for(int k = F.ptr[row]; k < F.ptr[row + 1]; ++k)
        {
          int jc = F.col[k] / N, b = F.col[k] % N;
          if(fi.pos[b] < 0)
            continue;
          r.push_back(i * nf + p);
          c.push_back(jc * nf + fi.pos[b]);
          v.push_back(F.val[k]);
        }
      }
    return Csr::from_triplets(q * nf, q * nf, r, c, v);
  };
  Hff = restrict_(Hf);
  Lff = restrict_(Lf);
  lus.push_back(new SparseLU(Hff));
  lus.push_back(new SparseLU(Lff));
  if(!lus[0]->ok() || !lus[1]->ok())
    ErrThrow("SlabPair: factorisation failed");
}

SlabPair::~SlabPair()
{
  for(auto p : lus)
    delete p;
}

void SlabPair::solve(const SlabData& data, std::vector<std::vector<double>>& UH,
                     std::vector<std::vector<double>>& UL) const
{
  int q = sch.q(), N = op.N(), nf = fi.nf();
  const Csr& A = op.matrix();
  std::vector<double> AU0(N), MU0(N);
  A.mult(data.U0.data(), AU0.data());
  if(Mc)
    Mc->mult(data.U0.data(), MU0.data());
  else
    for(int a = 0; a < N; ++a)
      MU0[a] = m[a] * data.U0[a];
  std::vector<double> rH(q * N), rL(q * N);
  for(int i = 1; i <= q; ++i)
  {
    double beta = sch.betaF(i);
    for(int a = 0; a < N; ++a)
    {
      double f = 0.5 * data.tau * data.F[i][a];
      if(beta != 0.0)
        f += 0.5 * data.tau * beta * data.F[0][a];
      rH[(i - 1) * N + a] = f - sch.alpha(i, 0) * MU0[a]
                            - 0.5 * data.tau * beta * data.sf(0) * AU0[a];
      rL[(i - 1) * N + a] = f - (sch.alpha(i, 0) * m[a] + d0[i - 1][a]) * data.U0[a];
    }
  }
  const Csr* full[2] = {&Hf, &Lf};
  std::vector<double>* rr[2] = {&rH, &rL};
  std::vector<std::vector<double>>* out[2] = {&UH, &UL};
  for(int s = 0; s < 2; ++s)
  {
    std::vector<double> X(q * N, 0.0), FX(q * N);
    for(int i = 0; i < q; ++i)
      for(int a = 0; a < N; ++a)
        if(fi.pos[a] < 0)
          X[i * N + a] = data.Ub[i][a];
    full[s]->mult(X.data(), FX.data());
    std::vector<double> b(q * nf), x(q * nf);
    for(int i = 0; i < q; ++i)
      for(int p = 0; p < nf; ++p)
      {
        int row = i * N + fi.idx[p];
        b[i * nf + p] = (*rr[s])[row] - FX[row];
      }
    if(!lus[s]->solve(b.data(), x.data()))
      ErrThrow("SlabPair: solve failed");
    std::vector<std::vector<double>>& U = *out[s];
    U.assign(q + 1, std::vector<double>(N));
    U[0] = data.U0;
    for(int i = 0; i < q; ++i)
    {
      for(int a = 0; a < N; ++a)
        U[i + 1][a] = X[i * N + a];
      for(int p = 0; p < nf; ++p)
        U[i + 1][fi.idx[p]] = x[i * nf + p];
    }
  }
}

void local_bounds(const EdgeGraph& g, const std::vector<std::vector<double>>& UL, bool cgp,
                  std::vector<std::vector<double>>& umax, std::vector<std::vector<double>>& umin)
{
  int q = UL.size() - 1, N = g.N;
  std::vector<double> lmax(N, -inf), lmin(N, inf), dmax(UL[0]), dmin(UL[0]);
  for(int j = 1; j <= q; ++j)
    for(int a = 0; a < N; ++a)
    {
      lmax[a] = std::max(lmax[a], UL[j][a]);
      lmin[a] = std::min(lmin[a], UL[j][a]);
    }
  if(cgp)
    for(int e = 0; e < g.nE; ++e)
    {
      int I = g.I[e], J = g.J[e];
      dmax[I] = std::max(dmax[I], UL[0][J]);
      dmax[J] = std::max(dmax[J], UL[0][I]);
      dmin[I] = std::min(dmin[I], UL[0][J]);
      dmin[J] = std::min(dmin[J], UL[0][I]);
    }
  umax.assign(q, std::vector<double>(N));
  umin.assign(q, std::vector<double>(N));
  for(int i = 1; i <= q; ++i)
  {
    std::vector<double> mx(UL[i]), mn(UL[i]);
    for(int e = 0; e < g.nE; ++e)
    {
      int I = g.I[e], J = g.J[e];
      mx[I] = std::max(mx[I], UL[i][J]);
      mx[J] = std::max(mx[J], UL[i][I]);
      mn[I] = std::min(mn[I], UL[i][J]);
      mn[J] = std::min(mn[J], UL[i][I]);
    }
    for(int a = 0; a < N; ++a)
    {
      umax[i - 1][a] = std::max(std::max(mx[a], lmax[a]), dmax[a]);
      umin[i - 1][a] = std::min(std::min(mn[a], lmin[a]), dmin[a]);
    }
  }
}
} // namespace SpaceTimeAFC
