// Exact (generalised) Jacobians of SpaceTimeAFC: the spatial stabilisations (galerkit
// afc.AFCOperator.jacobian, _jacobian_muas, _jacobian_mc, _jacobian_bbk) and the slab systems of
// stage 1 and stage 2 (galerkit afc_time._stage1_interval, afc_spacetime.SpaceTimeInterval.jacobian,
// _flux_jac). The limiters are piecewise smooth; the derivative is taken on the current smooth
// branch (R = Q / P on the "active" keys, argmax / argmin vertex of the patch extrema).
// galerkit differentiates the residual g - K(u) u; here d(K(u) u)/du is returned (opposite sign).
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cmath>

namespace SpaceTimeAFC
{
namespace
{
struct Triplets
{
  std::vector<int> r, c;
  std::vector<double> v;
  void add(int i, int j, double x)
  {
    if(x == 0.0)
      return;
    r.push_back(i);
    c.push_back(j);
    v.push_back(x);
  }
  Csr csr(int nr, int nc) const { return Csr::from_triplets(nr, nc, r, c, v); }
};

// C = sum_k W(row, k) * D(k, col) for W given as triplets and D as Csr (rows = keys)
void add_product(const Triplets& W, const Csr& D, double scale, Triplets& out)
{
  for(size_t t = 0; t < W.r.size(); ++t)
  {
    int k = W.c[t];
    for(int p = D.ptr[k]; p < D.ptr[k + 1]; ++p)
      out.add(W.r[t], D.col[p], scale * W.v[t] * D.val[p]);
  }
}

// derivative of the C^1 regularisation (galerkit _reg_ratio): R = phi(Q/P) for P > 0, Q > 0;
// returns cQ = dR/dQ, cP = dR/dP (0 elsewhere)
void reg_ratio_derivative(double Q, double P, double delta, double& cQ, double& cP)
{
  cQ = cP = 0.0;
  if(P > 0 && Q > 0)
  {
    double x = Q / P, lo = 1.0 - delta, hi = 1.0 + delta;
    double dphi = x <= lo ? 1.0 : (x >= hi ? 0.0 : 1.0 - (x - lo) / (2.0 * delta));
    cQ = dphi / P;
    cP = -dphi * x / P;
  }
}
} // namespace

// ============================================================================================
// spatial stabilisations
// ============================================================================================
Csr AlgebraicStabilisation::jacobian_Ku(const double* u) const
{
  const int N = g.N, nE = g.nE;
  const std::vector<int>& I = g.I;
  const std::vector<int>& J = g.J;
  std::vector<double> b(nE);
  b_edges(u, b.data());
  // base: A + L(b)
  Triplets T;
  for(int i = 0; i < N; ++i)
    for(int k = A.ptr[i]; k < A.ptr[i + 1]; ++k)
      T.add(i, A.col[k], A.val[k]);
  for(int e = 0; e < nE; ++e)
  {
    T.add(I[e], J[e], b[e]);
    T.add(J[e], I[e], b[e]);
    T.add(I[e], I[e], -b[e]);
    T.add(J[e], J[e], -b[e]);
  }
  if(m == Method::NONE)
    return T.csr(N, N);

  // d(Ku)/du += Wt DB with Wt(I, e) = u_J - u_I, Wt(J, e) = u_I - u_J and DB = d b / du
  auto add_edge_term = [&](const Triplets& DB)
  {
    for(size_t t = 0; t < DB.r.size(); ++t)
    {
      int e = DB.r[t];
      double du = u[J[e]] - u[I[e]];
      T.add(I[e], DB.c[t], du * DB.v[t]);
      T.add(J[e], DB.c[t], -du * DB.v[t]);
    }
  };

  if(m == Method::BJK || m == Method::KUZMIN)
  {
    // directed edges: s = I (e < nE) or J, fd = f or -f
    std::vector<double> f(nE);
    for(int e = 0; e < nE; ++e)
      f[e] = d_e[e] * (u[J[e]] - u[I[e]]);
    std::vector<double> P(2 * N, 0.0), Q(2 * N, 0.0);
    Triplets dQ, dP;
    std::vector<char> own(nE);
    for(int e = 0; e < nE; ++e)
      own[e] = aji[e] <= aij[e];
    for(int de = 0; de < 2 * nE; ++de)
    {
      int e = de % nE;
      bool first = de < nE;
      int s = first ? I[e] : J[e];
      double fd = first ? f[e] : -f[e];
      bool inP = (m == Method::BJK) ? true : (first ? own[e] : !own[e]);
      if(inP && fd > 0)
        P[2 * s] += fd;
      if(inP && fd < 0)
        P[2 * s + 1] += fd;
    }
    if(m == Method::BJK)
    {
      std::vector<double> umax, umin;
      extrema(u, umax, umin);
      std::vector<double> Umax(umax), Umin(umin);
      relaxed_extrema(Umax, Umin);
      std::vector<char> cmax(N, 0), cmin(N, 0);
      if(!relax.empty())
        for(int i = 0; i < N; ++i)
        {
          cmax[i] = umax[i] + relax[i] > G_hi;
          cmin[i] = umin[i] - relax[i] < G_lo;
        }
      std::vector<int> amax(N, -1), amin(N, -1);   // first neighbour attaining the extremum
      for(int de = 0; de < 2 * nE; ++de)
      {
        int e = de % nE;
        int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
        if(amax[s] < 0 && u[l] > u[s] && u[l] == umax[s])
          amax[s] = l;
        if(amin[s] < 0 && u[l] < u[s] && u[l] == umin[s])
          amin[s] = l;
      }
      for(int i = 0; i < N; ++i)
      {
        double qi = gam[i] * sum_d[i];
        Q[2 * i] = qi * (u[i] - Umax[i]);
        Q[2 * i + 1] = qi * (u[i] - Umin[i]);
        if(cmax[i])
          dQ.add(2 * i, i, qi);
        else if(amax[i] >= 0)
        {
          dQ.add(2 * i, i, qi);
          dQ.add(2 * i, amax[i], -qi);
        }
        if(cmin[i])
          dQ.add(2 * i + 1, i, qi);
        else if(amin[i] >= 0)
        {
          dQ.add(2 * i + 1, i, qi);
          dQ.add(2 * i + 1, amin[i], -qi);
        }
      }
    }
    else
    {
      for(int de = 0; de < 2 * nE; ++de)
      {
        int e = de % nE;
        bool first = de < nE;
        int s = first ? I[e] : J[e], l = first ? J[e] : I[e];
        double fd = first ? f[e] : -f[e];
        double dd = d_e[e];
        if(fd < 0)
        {
          Q[2 * s] -= fd;
          dQ.add(2 * s, l, -dd);
          dQ.add(2 * s, s, dd);
        }
        if(fd > 0)
        {
          Q[2 * s + 1] -= fd;
          dQ.add(2 * s + 1, l, -dd);
          dQ.add(2 * s + 1, s, dd);
        }
      }
      if(!relax.empty())
      {
        std::vector<double> cp, cm;
        relax_shift(u, cp, cm);
        for(int i = 0; i < N; ++i)
        {
          Q[2 * i] -= sum_d[i] * cp[i];
          Q[2 * i + 1] += sum_d[i] * cm[i];
          double up = G_hi - u[i], dn = u[i] - G_lo;
          double dcp = (up > 0 && up < relax[i]) ? -1.0 : 0.0;
          double dcm = (dn > 0 && dn < relax[i]) ? 1.0 : 0.0;
          dQ.add(2 * i, i, -sum_d[i] * dcp);
          dQ.add(2 * i + 1, i, sum_d[i] * dcm);
        }
      }
    }
    std::vector<double> R(2 * N);
    std::vector<char> active(2 * N);
    for(int k = 0; k < 2 * N; ++k)
    {
      R[k] = ratio(Q[k], P[k]);
      active[k] = P[k] != 0 && std::abs(Q[k]) < std::abs(P[k]) && Q[k] * P[k] >= 0;
    }
    if(m == Method::KUZMIN)
      for(int i = 0; i < N; ++i)
        if(!free[i])
        {
          R[2 * i] = R[2 * i + 1] = 1.0;
          active[2 * i] = active[2 * i + 1] = 0;
        }
    // - R dP
    for(int de = 0; de < 2 * nE; ++de)
    {
      int e = de % nE;
      bool first = de < nE;
      int s = first ? I[e] : J[e], l = first ? J[e] : I[e];
      double fd = first ? f[e] : -f[e];
      bool inP = (m == Method::BJK) ? true : (first ? own[e] : !own[e]);
      if(!inP || fd == 0)
        continue;
      int k = 2 * s + (fd > 0 ? 0 : 1);
      dP.add(k, l, d_e[e]);
      dP.add(k, s, -d_e[e]);
    }
    Triplets DRt;
    for(size_t t = 0; t < dQ.r.size(); ++t)
      if(active[dQ.r[t]])
        DRt.add(dQ.r[t], dQ.c[t], dQ.v[t] / P[dQ.r[t]]);
    for(size_t t = 0; t < dP.r.size(); ++t)
      if(active[dP.r[t]])
        DRt.add(dP.r[t], dP.c[t], -R[dP.r[t]] * dP.v[t] / P[dP.r[t]]);
    Csr DR = DRt.csr(2 * N, N);
    // the key of every edge limiter; d(Ku) -= W DR with W(I, src) = f, W(J, src) = -f
    Triplets W;
    for(int e = 0; e < nE; ++e)
    {
      if(f[e] == 0)
        continue;
      int src;
      if(m == Method::BJK)
      {
        int ki = 2 * I[e] + (f[e] > 0 ? 0 : 1), kj = 2 * J[e] + (-f[e] > 0 ? 0 : 1);
        bool fi = free[I[e]], fj = free[J[e]];
        if(fi && fj)
          src = R[ki] <= R[kj] ? ki : kj;
        else
          src = fi ? ki : kj;
      }
      else
      {
        int o = own[e] ? I[e] : J[e];
        double fo = own[e] ? f[e] : -f[e];
        src = 2 * o + (fo > 0 ? 0 : 1);
      }
      if(!active[src])
        continue;
      W.add(I[e], src, f[e]);
      W.add(J[e], src, -f[e]);
    }
    add_product(W, DR, -1.0, T);
    return T.csr(N, N);
  }

  if(m == Method::MUAS || m == Method::SMUAS)
  {
    const Reflection* Rf = (m == Method::SMUAS) ? &reflection() : nullptr;
    std::vector<double> P(2 * N, 0.0), Q(2 * N, 0.0), ds(2 * nE);
    Triplets dP, dQ;
    std::vector<double> qsum(N, 0.0);
    for(int de = 0; de < 2 * nE; ++de)
    {
      int e = de % nE;
      int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
      ds[de] = u[s] - u[l];
      qsum[s] += q_w[de];
      int nterms = Rf ? 2 : 1;
      for(int term = 0; term < nterms; ++term)
      {
        // diff = u_s - u_l (term 0) or u_s - u_sl (term 1, reflected value)
        double diff = term == 0 ? ds[de] : u[s] - Rf->apply(de, u);
        auto add_minus_other = [&](Triplets& Tr, int key, double coef)
        {
          // Tr(key, .) += coef (e_s - e_l) or coef (e_s - W_de)
          Tr.add(key, s, coef);
          if(term == 0)
            Tr.add(key, l, -coef);
          else
            for(int k = Rf->ptr[de]; k < Rf->ptr[de + 1]; ++k)
              Tr.add(key, Rf->idx[k], -coef * Rf->val[k]);
        };
        if(diff > 0)
        {
          P[2 * s] += p_w[de] * diff;
          add_minus_other(dP, 2 * s, p_w[de]);
          Q[2 * s + 1] += -q_w[de] * diff;
          add_minus_other(dQ, 2 * s + 1, -q_w[de]);
        }
        else if(diff < 0)
        {
          P[2 * s + 1] += p_w[de] * diff;
          add_minus_other(dP, 2 * s + 1, p_w[de]);
          Q[2 * s] += -q_w[de] * diff;
          add_minus_other(dQ, 2 * s, -q_w[de]);
        }
      }
    }
    if(!relax.empty())
    {
      double fac = (m == Method::SMUAS) ? 2.0 : 1.0;
      std::vector<double> cp, cm;
      relax_shift(u, cp, cm);
      for(int i = 0; i < N; ++i)
      {
        double qs = fac * qsum[i];
        Q[2 * i] += qs * cp[i];
        Q[2 * i + 1] -= qs * cm[i];
        double up = G_hi - u[i], dn = u[i] - G_lo;
        double dcp = (up > 0 && up < relax[i]) ? -1.0 : 0.0;
        double dcm = (dn > 0 && dn < relax[i]) ? 1.0 : 0.0;
        dQ.add(2 * i, i, qs * dcp);
        dQ.add(2 * i + 1, i, -qs * dcm);
      }
    }
    std::vector<double> R(2 * N);
    std::vector<char> active(2 * N);
    for(int k = 0; k < 2 * N; ++k)
    {
      bool fixed = !free[k / 2];
      R[k] = fixed ? 1.0 : ratio(Q[k], P[k]);
      active[k] = !fixed && P[k] != 0 && std::abs(Q[k]) < std::abs(P[k]) && Q[k] * P[k] >= 0;
    }
    Triplets DRt;
    for(size_t t = 0; t < dQ.r.size(); ++t)
      if(active[dQ.r[t]])
        DRt.add(dQ.r[t], dQ.c[t], dQ.v[t] / P[dQ.r[t]]);
    for(size_t t = 0; t < dP.r.size(); ++t)
      if(active[dP.r[t]])
        DRt.add(dP.r[t], dP.c[t], -R[dP.r[t]] * dP.v[t] / P[dP.r[t]]);
    Csr DR = DRt.csr(2 * N, N);
    // b_e = -max{t1, 0, t2}, t = (1 - R) a: db = a dR on the attaining branch
    Triplets Csel;
    for(int e = 0; e < nE; ++e)
    {
      int k1 = 2 * I[e] + (ds[e] > 0 ? 0 : 1), k2 = 2 * J[e] + (ds[e + nE] > 0 ? 0 : 1);
      double be1 = ds[e] > 0 ? 1.0 - R[2 * I[e]] : (ds[e] < 0 ? 1.0 - R[2 * I[e] + 1] : 0.0);
      double be2 = ds[e + nE] > 0 ? 1.0 - R[2 * J[e]]
                                  : (ds[e + nE] < 0 ? 1.0 - R[2 * J[e] + 1] : 0.0);
      double t1 = be1 * raw_aij[e], t2 = be2 * raw_aji[e];
      bool use1 = t1 >= t2 && t1 > 0 && ds[e] != 0;
      bool use2 = !use1 && t2 > 0 && ds[e + nE] != 0;
      if(use1)
        Csel.add(e, k1, raw_aij[e]);
      else if(use2)
        Csel.add(e, k2, raw_aji[e]);
    }
    Triplets DB;
    add_product(Csel, DR, 1.0, DB);
    add_edge_term(DB);
    return T.csr(N, N);
  }

  if(m == Method::MC)
  {
    std::vector<double> f(nE);
    for(int e = 0; e < nE; ++e)
      f[e] = d_e[e] * (u[J[e]] - u[I[e]]);
    std::vector<double> umax, umin;
    extrema(u, umax, umin);
    std::vector<double> Umax(umax), Umin(umin);
    relaxed_extrema(Umax, Umin);
    std::vector<char> cmax(N, 0), cmin(N, 0);
    if(!relax.empty())
      for(int i = 0; i < N; ++i)
      {
        cmax[i] = umax[i] + relax[i] > G_hi;
        cmin[i] = umin[i] - relax[i] < G_lo;
      }
    std::vector<int> amax(N), amin(N);
    for(int i = 0; i < N; ++i)
      amax[i] = amin[i] = i;
    std::vector<char> smax(N, 0), smin(N, 0);
    for(int de = 0; de < 2 * nE; ++de)
    {
      int e = de % nE;
      int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
      if(!smax[s] && u[l] > u[s] && u[l] == umax[s])
      {
        amax[s] = l;
        smax[s] = 1;
      }
      if(!smin[s] && u[l] < u[s] && u[l] == umin[s])
      {
        amin[s] = l;
        smin[s] = 1;
      }
    }
    Triplets DB;
    for(int e = 0; e < nE; ++e)
    {
      double d = d_e[e];
      if(d == 0.0 || f[e] == 0.0)
        continue;
      int Ie = I[e], Je = J[e];
      double cIij = 0.5 - aij[e] / (2 * d), cJij = 0.5 + aij[e] / (2 * d);
      double cIji = 0.5 + aji[e] / (2 * d), cJji = 0.5 - aji[e] / (2 * d);
      double ubij = cIij * u[Ie] + cJij * u[Je];
      double ubji = cIji * u[Ie] + cJji * u[Je];
      bool pos = f[e] > 0;
      int E1n = pos ? amax[Ie] : amin[Ie], E2n = pos ? amin[Je] : amax[Je];
      double E1v = pos ? Umax[Ie] : Umin[Ie], E2v = pos ? Umin[Je] : Umax[Je];
      bool E1c = pos ? cmax[Ie] : cmin[Ie], E2c = pos ? cmin[Je] : cmax[Je];
      double fs = f[e];
      double t1 = 2 * d * (ubij - E1v) / fs, t2 = 2 * d * (E2v - ubji) / fs;
      bool use1 = t1 < 1 && t1 <= t2 && t1 > 0;
      bool use2 = !use1 && t2 < 1 && t2 > 0;
      if(!use1 && !use2)
        continue;
      double t = use1 ? t1 : t2, sb = use1 ? 1.0 : -1.0;
      double cI = use1 ? cIij : cIji, cJ = use1 ? cJij : cJji;
      int En = use1 ? E1n : E2n;
      bool Ec = use1 ? E1c : E2c;
      double gg = 2 * d / fs, gE = Ec ? 0.0 : gg;
      // dalpha entries, db = -d dalpha
      DB.add(e, Ie, -d * sb * gg * cI);
      DB.add(e, Je, -d * sb * gg * cJ);
      DB.add(e, En, d * sb * gE);
      DB.add(e, Je, d * t / fs * d);
      DB.add(e, Ie, -d * t / fs * d);
    }
    add_edge_term(DB);
    return T.csr(N, N);
  }

  // BBK
  std::vector<double> S(N, 0.0), Tn(N, 0.0), deg(N, 0.0);
  for(int de = 0; de < 2 * nE; ++de)
  {
    int e = de % nE;
    int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
    double du = u[s] - u[l];
    S[s] += du;
    Tn[s] += std::abs(du);
    deg[s] += 1.0;
  }
  std::vector<double> xi(N, 0.0), c1(N, 0.0), c2(N, 0.0);
  for(int i = 0; i < N; ++i)
    if(Tn[i] > 0 && free[i])
    {
      xi[i] = std::abs(S[i]) / Tn[i];
      double sg = S[i] > 0 ? 1.0 : (S[i] < 0 ? -1.0 : 0.0);
      c1[i] = sg / Tn[i];
      c2[i] = std::abs(S[i]) / (Tn[i] * Tn[i]);
    }
  // Dxi rows: diag c1 deg - c2 sum sgn, off (s, l): -c1[s] + c2[s] sgn(u_s - u_l)
  std::vector<std::vector<std::pair<int, double>>> Dxi(N);
  std::vector<double> diag(N, 0.0);
  for(int de = 0; de < 2 * nE; ++de)
  {
    int e = de % nE;
    int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
    double du = u[s] - u[l];
    double sgn = du > 0 ? 1.0 : (du < 0 ? -1.0 : 0.0);
    diag[s] -= c2[s] * sgn;
    Dxi[s].push_back(std::make_pair(l, -c1[s] + c2[s] * sgn));
  }
  for(int i = 0; i < N; ++i)
    Dxi[i].push_back(std::make_pair(i, c1[i] * deg[i] + diag[i]));
  Triplets DB;
  for(int e = 0; e < nE; ++e)
  {
    double mx = std::max(xi[I[e]], xi[J[e]]);
    int pick = xi[I[e]] >= xi[J[e]] ? I[e] : J[e];
    double coef = mx > 0 ? d_e[e] * bbk_p * std::pow(mx, bbk_p - 1) : 0.0;
    if(coef == 0.0)
      continue;
    for(auto& pr : Dxi[pick])
      DB.add(e, pr.first, coef * pr.second);
  }
  add_edge_term(DB);
  return T.csr(N, N);
}

// ============================================================================================
// stage 1: blocks alpha_ij M + delta_ij tau/2 d(K(U^i) U^i)/dU^i
// ============================================================================================
bool Stage1Slab::jacobian(const std::vector<double>& x, Csr& Jm)
{
  int q = sch.q();
  std::vector<std::vector<double>> U = levels(x);
  std::vector<Csr> JK(q), Mdiag(q);
  for(int i = 1; i <= q; ++i)
    JK[i - 1] = op.jacobian_Ku(U[i].data());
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
          Mdiag[i] = add(*Mc, al, JK[i], 0.5 * data.tau * data.sf(i + 1));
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
          blocks[i][j] = &JK[i];
          coef[i][j] = 0.5 * data.tau * data.sf(i + 1);
        }
      }
    }
  Jm = restrict_blocks(blocks, coef, diag, fi);
  return true;
}

// ============================================================================================
// stage 2 (galerkit SpaceTimeInterval.jacobian and _flux_jac)
// ============================================================================================
bool SpaceTimeSlab::jacobian(const std::vector<double>& x, Csr& Jm)
{
  const EdgeGraph& g = op.graph();
  const int nE = g.nE;
  const std::vector<int>& I = g.I;
  const std::vector<int>& J = g.J;
  std::vector<std::vector<double>> U = levels(x), S;
  LimiterState st;
  limited_sum(U, S, &st);
  const bool limit = opt.limit_time && !opt.low;
  const bool node = opt.node_theta && limit;
  auto idx = [this](int i, int a) { return (i - 1) * N + a; };   // level i >= 1, vertex a
  Triplets T;  // the full (q N x q N) Jacobian
  // low-order part: alpha^L m, -d0, tau/2 d(K u)/du
  for(int i = 1; i <= q; ++i)
  {
    for(int j = 1; j <= q; ++j)
      for(int a = 0; a < N; ++a)
        T.add(idx(i, a), idx(j, a), sch.alphaL(i, j) * m[a]);
    for(int a = 0; a < N; ++a)
      T.add(idx(i, a), idx(i, a), -d0[i - 1][a]);
    Csr JK = op.jacobian_Ku(U[i].data());
    for(int a = 0; a < N; ++a)
      for(int k = JK.ptr[a]; k < JK.ptr[a + 1]; ++k)
        T.add(idx(i, a), idx(i, JK.col[k]), 0.5 * data.tau * data.sf(i) * JK.val[k]);
  }
  if(!opt.low)
  {
    // the fluxes of row (i, a): to U^0 and to the partner levels
    std::vector<std::vector<int>> partners(q + 1);
    for(int i = 1; i <= q; ++i)
      for(int j = 1; j <= q; ++j)
        if(j != i && sch.d_time(i, j) != 0.0)
          partners[i].push_back(j);
    auto f0 = [&](int i, int a) { return d0[i - 1][a] * (data.U0[a] - U[i][a]); };
    auto fp = [&](int i, int j, int a)
    { return sch.d_time(i, j) * m[a] * (U[j][a] - U[i][a]); };
    std::vector<double> one(N, 1.0);
    auto Rp = [&](int i, int a) { return limit ? st.Rp[i - 1][a] : 1.0; };
    auto Rm = [&](int i, int a) { return limit ? st.Rm[i - 1][a] : 1.0; };
    // theta dg (theta frozen), subtracted
    for(int i = 1; i <= q; ++i)
      for(int a = 0; a < N; ++a)
      {
        double f = f0(i, a);
        double t = node ? st.tn[a] : (f > 0 ? Rp(i, a) : (f < 0 ? Rm(i, a) : 1.0));
        T.add(idx(i, a), idx(i, a), t * d0[i - 1][a]);
        for(int j : partners[i])
        {
          f = fp(i, j, a);
          t = node ? st.tn[a]
                   : (f > 0 ? std::min(Rp(i, a), Rm(j, a))
                            : (f < 0 ? std::min(Rm(i, a), Rp(j, a)) : 1.0));
          double dm = sch.d_time(i, j) * m[a];
          T.add(idx(i, a), idx(j, a), -t * dm);
          T.add(idx(i, a), idx(i, a), t * dm);
        }
      }
    if(opt.consistent_mass)
      for(int i = 1; i <= q; ++i)
        for(int e = 0; e < nE; ++e)
        {
          double f = st.mf[i - 1][e];
          double t;
          if(node)
            t = std::min(st.tn[I[e]], st.tn[J[e]]);
          else
            t = f > 0 ? std::min(Rp(i, I[e]), Rm(i, J[e]))
                      : (f < 0 ? std::min(Rm(i, I[e]), Rp(i, J[e])) : 1.0);
          double tm = t * mE[e];
          for(int j = 1; j <= q; ++j)
          {
            double al = sch.alpha(i, j);
            if(al == 0.0)
              continue;
            T.add(idx(i, I[e]), idx(j, I[e]), -al * tm);
            T.add(idx(i, I[e]), idx(j, J[e]), al * tm);
            T.add(idx(i, J[e]), idx(j, I[e]), al * tm);
            T.add(idx(i, J[e]), idx(j, J[e]), -al * tm);
          }
        }
    if(limit)
    {
      // keys k = 2 p + sign, p = (i - 1) N + a
      const int nk = 2 * q * N;
      std::vector<double> P(nk), Q(nk), R(nk), cQ(nk, 0.0), cP(nk, 0.0);
      std::vector<char> active(nk, 0);
      for(int i = 1; i <= q; ++i)
        for(int a = 0; a < N; ++a)
        {
          int p = idx(i, a);
          P[2 * p] = st.Pp[i - 1][a];
          P[2 * p + 1] = st.Pm[i - 1][a];
          Q[2 * p] = st.Qp[i - 1][a];
          Q[2 * p + 1] = st.Qm[i - 1][a];
          R[2 * p] = st.Rp[i - 1][a];
          R[2 * p + 1] = st.Rm[i - 1][a];
        }
      for(int k = 0; k < nk; ++k)
      {
        bool fixed = !op.isfree()[(k / 2) % N];
        if(fixed)
          continue;
        if(opt.reg > 0.0)
        {
          double sg = (k % 2 == 0) ? 1.0 : -1.0, a, b;
          reg_ratio_derivative(sg * Q[k], sg * P[k], opt.reg, a, b);
          cQ[k] = sg * a;
          cP[k] = sg * b;
          active[k] = a != 0.0;
        }
        else
        {
          double r = P[k] != 0 ? Q[k] / P[k] : 2.0;
          active[k] = r > 0 && r < 1;
          if(active[k])
          {
            cQ[k] = 1.0 / P[k];
            cP[k] = -R[k] / P[k];
          }
        }
      }
      Triplets dQ, dP;
      for(int i = 1; i <= q; ++i)
        for(int a = 0; a < N; ++a)
        {
          int p = idx(i, a);
          double f = f0(i, a);
          if(f != 0)
            dP.add(2 * p + (f > 0 ? 0 : 1), p, -d0[i - 1][a]);
          for(int j : partners[i])
          {
            f = fp(i, j, a);
            if(f == 0)
              continue;
            double dm = sch.d_time(i, j) * m[a];
            int k = 2 * p + (f > 0 ? 0 : 1);
            dP.add(k, idx(j, a), dm);
            dP.add(k, p, -dm);
          }
        }
      if(opt.consistent_mass)
        for(int i = 1; i <= q; ++i)
          for(int e = 0; e < nE; ++e)
          {
            double f = st.mf[i - 1][e];
            for(int side = 0; side < 2; ++side)
            {
              int rs = side == 0 ? I[e] : J[e];
              double sgn = side == 0 ? 1.0 : -1.0, fr = sgn * f;
              if(fr == 0)
                continue;
              int k = 2 * idx(i, rs) + (fr > 0 ? 0 : 1);
              for(int j = 1; j <= q; ++j)
              {
                double al = sch.alpha(i, j);
                if(al == 0.0)
                  continue;
                double c = sgn * al * mE[e];
                dP.add(k, idx(j, I[e]), c);
                dP.add(k, idx(j, J[e]), -c);
              }
            }
          }
      // dQ = q (e_p - e_arg): the vertex / level attaining the patch extremum
      for(int i = 1; i <= q; ++i)
      {
        const std::vector<double>& ui = U[i];
        std::vector<int> amax(N, -1), amin(N, -1);
        for(int a = 0; a < N; ++a)
          for(int jj = 1; jj <= q; ++jj)
          {
            if(jj == i)
              continue;
            if(amax[a] < 0 && U[jj][a] == st.rmax[i - 1][a] && U[jj][a] > ui[a])
              amax[a] = idx(jj, a);
            if(amin[a] < 0 && U[jj][a] == st.rmin[i - 1][a] && U[jj][a] < ui[a])
              amin[a] = idx(jj, a);
          }
        std::vector<char> tmax(N, 0), tmin(N, 0);
        for(int a = 0; a < N; ++a)
        {
          tmax[a] = amax[a] >= 0;
          tmin[a] = amin[a] >= 0;
        }
        for(int de = 0; de < 2 * nE; ++de)
        {
          int e = de % nE;
          int s = de < nE ? I[e] : J[e], l = de < nE ? J[e] : I[e];
          if(!tmax[s] && amax[s] < 0 && ui[l] == st.rmax[i - 1][s] && ui[l] > ui[s])
            amax[s] = idx(i, l);
          if(!tmin[s] && amin[s] < 0 && ui[l] == st.rmin[i - 1][s] && ui[l] < ui[s])
            amin[s] = idx(i, l);
        }
        for(int a = 0; a < N; ++a)
        {
          int p = idx(i, a);
          double qi = qw[i - 1][a];
          double r = rho.empty() ? 0.0 : rho[a];
          for(int off = 0; off < 2; ++off)
          {
            double ext = off == 0 ? st.rmax[i - 1][a] : st.rmin[i - 1][a];
            double rel = off == 0 ? st.umax[i - 1][a] : st.umin[i - 1][a];
            bool clipped = off == 0 ? rel < ext + r : rel > ext - r;
            int arg = off == 0 ? amax[a] : amin[a];
            double dext = off == 0 ? data_max[a] : data_min[a];
            bool better = off == 0 ? ext > ui[a] : ext < ui[a];
            bool data_ext = ext == dext && arg < 0 && better;
            bool self = ext == ui[a] && !clipped;
            if(self)
              continue;
            int k = 2 * p + off;
            dQ.add(k, p, qi);
            if(arg >= 0 && !data_ext && !clipped)
              dQ.add(k, arg, -qi);
          }
        }
      }
      Triplets DRt;
      for(size_t t = 0; t < dQ.r.size(); ++t)
        DRt.add(dQ.r[t], dQ.c[t], cQ[dQ.r[t]] * dQ.v[t]);
      for(size_t t = 0; t < dP.r.size(); ++t)
        DRt.add(dP.r[t], dP.c[t], cP[dP.r[t]] * dP.v[t]);
      Csr DR = DRt.csr(nk, q * N);
      // W: the flux times the derivative of its theta (the key attaining it)
      Triplets W;
      if(node)
        for(int i = 1; i <= q; ++i)
        {
          std::vector<double> tot(N, 0.0);
          for(int a = 0; a < N; ++a)
          {
            tot[a] += f0(i, a);
            for(int j : partners[i])
              tot[a] += fp(i, j, a);
          }
          if(has_e[i - 1])
            for(int e = 0; e < nE; ++e)
            {
              tot[I[e]] += eI[i - 1][e];
              tot[J[e]] += eJ[i - 1][e];
            }
          for(int a = 0; a < N; ++a)
            if(tot[a] != 0 && active[st.kn[a]])
              W.add(idx(i, a), st.kn[a], tot[a]);
        }
      else
        for(int i = 1; i <= q; ++i)
        {
          for(int a = 0; a < N; ++a)
          {
            int p = idx(i, a);
            double f = f0(i, a);
            int kp = 2 * p + (f > 0 ? 0 : 1);
            if(f != 0 && active[kp])
              W.add(p, kp, f);
            for(int j : partners[i])
            {
              f = fp(i, j, a);
              if(f == 0)
                continue;
              kp = 2 * p + (f > 0 ? 0 : 1);
              int kq = 2 * idx(j, a) + (f > 0 ? 1 : 0);
              int ks = R[kp] <= R[kq] ? kp : kq;
              if(active[ks])
                W.add(p, ks, f);
            }
          }
          if(has_e[i - 1])
            for(int e = 0; e < nE; ++e)
              for(int side = 0; side < 2; ++side)
              {
                int rs = side == 0 ? I[e] : J[e];
                double ev = side == 0 ? eI[i - 1][e] : eJ[i - 1][e];
                if(ev == 0)
                  continue;
                int ks = 2 * idx(i, rs) + (ev > 0 ? 0 : 1);
                if(active[ks])
                  W.add(idx(i, rs), ks, ev);
              }
        }
      if(opt.consistent_mass)
        for(int i = 1; i <= q; ++i)
          for(int e = 0; e < nE; ++e)
          {
            double f = st.mf[i - 1][e];
            if(f == 0)
              continue;
            int ks;
            if(node)
              ks = st.tn[I[e]] <= st.tn[J[e]] ? st.kn[I[e]] : st.kn[J[e]];
            else
            {
              int kI = 2 * idx(i, I[e]) + (f > 0 ? 0 : 1);
              int kJ = 2 * idx(i, J[e]) + (f > 0 ? 1 : 0);
              ks = R[kI] <= R[kJ] ? kI : kJ;
            }
            if(!active[ks])
              continue;
            W.add(idx(i, I[e]), ks, f);
            W.add(idx(i, J[e]), ks, -f);
          }
      add_product(W, DR, -1.0, T);
    }
  }
  // restriction to the free rows / columns
  Csr full = T.csr(q * N, q * N);
  int nf = fi.nf();
  Triplets Tf;
  for(int i = 1; i <= q; ++i)
    for(int p = 0; p < nf; ++p)
    {
      int row = idx(i, fi.idx[p]);
      for(int k = full.ptr[row]; k < full.ptr[row + 1]; ++k)
      {
        int jc = full.col[k] / N, b = full.col[k] % N;
        if(fi.pos[b] < 0)
          continue;
        Tf.add((i - 1) * nf + p, jc * nf + fi.pos[b], full.val[k]);
      }
    }
  Jm = Tf.csr(q * nf, q * nf);
  return true;
}
} // namespace SpaceTimeAFC
