/**
 * Unit test of the exact (generalised) Jacobians of SpaceTimeAFC against finite differences:
 * d(K(u) u)/du of the six spatial stabilisations (with and without relaxed bounds) at random
 * states u on a structured P1 mesh of the unit square, where the limiters are a.s. away from their
 * kinks; the step of the difference quotient is small enough not to cross one.
 */
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <cmath>
#include <random>

using namespace SpaceTimeAFC;

namespace
{
// unit square, n x n squares, diagonals (i, j)-(i+1, j+1); P1 matrix of
// eps (grad u, grad v) + (b . grad u, v) with b = (1, 0.5) (exact quadrature), Dirichlet boundary
void build(int n, P1Mesh& mesh, Csr& A, std::vector<char>& isfree, Csr* Mc = nullptr)
{
  mesh.dim = 2;
  mesh.N = (n + 1) * (n + 1);
  mesh.X.resize(2 * mesh.N);
  auto id = [n](int i, int j) { return i * (n + 1) + j; };
  for(int i = 0; i <= n; ++i)
    for(int j = 0; j <= n; ++j)
    {
      mesh.X[2 * id(i, j)] = double(i) / n;
      mesh.X[2 * id(i, j) + 1] = double(j) / n;
    }
  for(int i = 0; i < n; ++i)
    for(int j = 0; j < n; ++j)
    {
      int a = id(i, j), b = id(i + 1, j), c = id(i + 1, j + 1), d = id(i, j + 1);
      int t1[3] = {a, b, c}, t2[3] = {a, c, d};
      mesh.cells.insert(mesh.cells.end(), t1, t1 + 3);
      mesh.cells.insert(mesh.cells.end(), t2, t2 + 3);
    }
  mesh.boundary.assign(mesh.N, 0);
  isfree.assign(mesh.N, 1);
  for(int i = 0; i <= n; ++i)
    for(int j = 0; j <= n; ++j)
      if(i == 0 || j == 0 || i == n || j == n)
      {
        mesh.boundary[id(i, j)] = 1;
        isfree[id(i, j)] = 0;
      }
  mesh.build_vertex_cells();
  double eps = 1e-3, bx = 1.0, by = 0.5;
  std::vector<int> r, c;
  std::vector<double> v;
  double G[6];
  for(int t = 0; t < mesh.n_cells(); ++t)
  {
    mesh.grad_lambda(t, G);
    const int* vt = &mesh.cells[3 * t];
    double x0 = mesh.X[2 * vt[0]], y0 = mesh.X[2 * vt[0] + 1];
    double area = 0.5 * std::abs((mesh.X[2 * vt[1]] - x0) * (mesh.X[2 * vt[2] + 1] - y0)
                                 - (mesh.X[2 * vt[2]] - x0) * (mesh.X[2 * vt[1] + 1] - y0));
    for(int k = 0; k < 3; ++k)
      for(int l = 0; l < 3; ++l)
      {
        double diff = eps * area * (G[2 * k] * G[2 * l] + G[2 * k + 1] * G[2 * l + 1]);
        double conv = area / 3.0 * (bx * G[2 * l] + by * G[2 * l + 1]);  // int phi_k = area / 3
        r.push_back(vt[k]);
        c.push_back(vt[l]);
        v.push_back(diff + conv);
      }
  }
  A = Csr::from_triplets(mesh.N, mesh.N, r, c, v);
  if(Mc)
  {
    std::vector<int> rm, cm;
    std::vector<double> vm;
    for(int t = 0; t < mesh.n_cells(); ++t)
    {
      const int* vt = &mesh.cells[3 * t];
      double x0 = mesh.X[2 * vt[0]], y0 = mesh.X[2 * vt[0] + 1];
      double area = 0.5 * std::abs((mesh.X[2 * vt[1]] - x0) * (mesh.X[2 * vt[2] + 1] - y0)
                                   - (mesh.X[2 * vt[2]] - x0) * (mesh.X[2 * vt[1] + 1] - y0));
      for(int k = 0; k < 3; ++k)
        for(int l = 0; l < 3; ++l)
        {
          rm.push_back(vt[k]);
          cm.push_back(vt[l]);
          vm.push_back(area / 12.0 * (k == l ? 2.0 : 1.0));
        }
    }
    *Mc = Csr::from_triplets(mesh.N, mesh.N, rm, cm, vm);
  }
}

// max |J_exact - J_fd| / max |J| of a slab problem at x (central differences, all columns)
double check_slab(SlabProblem& p, const std::vector<double>& x)
{
  Csr Je;
  if(!p.jacobian(x, Je))
    ErrThrow("no exact Jacobian");
  int n = x.size();
  double h = 1e-7, dmax = 0.0, jmax = 0.0;
  std::vector<double> Rp, Rm;
  for(int j = 0; j < n; ++j)
  {
    std::vector<double> xp(x), xm(x);
    xp[j] += h;
    xm[j] -= h;
    p.residual(xp, Rp);
    p.residual(xm, Rm);
    for(int i = 0; i < n; ++i)
    {
      double fd = (Rp[i] - Rm[i]) / (2 * h);
      dmax = std::max(dmax, std::abs(fd - Je.get(i, j)));
      jmax = std::max(jmax, std::abs(fd));
    }
  }
  return dmax / jmax;
}
} // namespace

int main(int, char**)
{
  P1Mesh mesh;
  Csr A;
  std::vector<char> isfree;
  build(8, mesh, A, isfree);
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> dist(0.0, 1.0);
  double worst = 0.0;
  for(Method m : {Method::BJK, Method::KUZMIN, Method::MC, Method::MUAS, Method::SMUAS,
                  Method::BBK})
    for(int relax = 0; relax < 2; ++relax)
    {
      AlgebraicStabilisation op(A, isfree, mesh, m);
      int N = op.N();
      std::vector<double> u(N);
      for(double& x : u)
        x = dist(gen);
      if(relax)
      {
        std::vector<double> rho(N);
        for(double& x : rho)
          x = 0.3 * dist(gen);
        op.set_relaxation(rho, 0.05, 0.95);
      }
      Csr Je = op.jacobian_Ku(u.data());
      // finite differences, column by column (central)
      std::vector<double> b(op.graph().nE), Kp(N), Km(N);
      double h = 1e-7, dmax = 0.0, jmax = 0.0;
      for(int j = 0; j < N; ++j)
      {
        std::vector<double> up(u), um(u);
        up[j] += h;
        um[j] -= h;
        op.b_edges(up.data(), b.data());
        op.apply_K(up.data(), b.data(), Kp.data());
        op.b_edges(um.data(), b.data());
        op.apply_K(um.data(), b.data(), Km.data());
        for(int i = 0; i < N; ++i)
        {
          if(!isfree[i])
            continue;
          double fd = (Kp[i] - Km[i]) / (2 * h);
          double ex = Je.get(i, j);
          dmax = std::max(dmax, std::abs(fd - ex));
          jmax = std::max(jmax, std::abs(fd));
        }
      }
      Output::print(to_string(m), relax ? " relaxed" : "", ": max |J_exact - J_fd| = ", dmax,
                    "  (max |J| = ", jmax, ")");
      worst = std::max(worst, dmax / jmax);
    }
  if(worst > 1e-5)
    ErrThrow("spatial Jacobian differs from finite differences: ", worst);

  // slab Jacobians at random states (stage 1 and stage 2 with all options)
  {
    P1Mesh mesh2;
    Csr A2, Mc;
    std::vector<char> free2;
    build(6, mesh2, A2, free2, &Mc);
    FreeIndex fi(free2);
    int N = mesh2.N;
    std::vector<double> m(N, 0.0);
    for(int a = 0; a < N; ++a)
      for(int k = Mc.ptr[a]; k < Mc.ptr[a + 1]; ++k)
        m[a] += Mc.val[k];
    double worst_slab = 0.0;
    for(std::string scheme : {"dg1", "cgp2", "dg2"})
      for(Method meth : {Method::BJK, Method::SMUAS, Method::MC})
      {
        VariationalTimeScheme sch(scheme);
        AlgebraicStabilisation op(A2, free2, mesh2, meth);
        int q = sch.q();
        SlabData data;
        data.tau = 0.05;
        data.U0.resize(N);
        for(double& x : data.U0)
          x = dist(gen);
        data.F.assign(q + 1, std::vector<double>(N, 0.0));
        data.Ub.assign(q, std::vector<double>(N));
        for(auto& v : data.Ub)
          for(double& x : v)
            x = dist(gen);
        std::vector<double> x(q * fi.nf());
        for(double& y : x)
          y = dist(gen);
        for(int sv = 0; sv < 2; ++sv)
        {
        // sv = 1: factors of the spatial operator at the time nodes (time-dependent convection)
        data.s.clear();
        if(sv)
          for(int j = 0; j <= q; ++j)
            data.s.push_back(0.5 + 2.5 * dist(gen));
        for(int mass = 0; mass < 2; ++mass)
        {
          Stage1Slab s1(op, sch, fi, mass ? &Mc : nullptr, m, data);
          double e1 = check_slab(s1, x);
          Output::print(scheme, " ", to_string(meth), " stage 1", mass ? " M_C" : "", ": ", e1);
          worst_slab = std::max(worst_slab, e1);
        }
        for(int variant = 0; variant < 6; ++variant)
        {
          SpaceTimeOptions so;
          so.gamma_t = variant == 1 ? 4.0 : 1.0;
          so.node_theta = variant == 2 || variant == 3;
          so.reg = variant == 3 ? 0.5 : 0.0;
          so.consistent_mass = variant == 4 || variant == 5;
          so.limit_time = true;
          SpaceTimeSlab s2(op, sch, fi, m, &Mc, data, so);
          if(variant == 1 || variant == 5)
          {
            std::vector<double> rho(N);
            for(double& r : rho)
              r = 0.2 * dist(gen);
            s2.set_relaxation(rho, 0.05, 0.95);
          }
          double e2 = check_slab(s2, x);
          Output::print(scheme, " ", to_string(meth), " stage 2 variant ", variant,
                        sv ? " s_i" : "", ": ", e2);
          worst_slab = std::max(worst_slab, e2);
        }
        }
      }
    if(worst_slab > 1e-5)
      ErrThrow("slab Jacobian differs from finite differences: ", worst_slab);
  }

  // homogeneity of degree 1 in A: K(c A; u) u = c K(A; u) u for all six stabilisations (with and
  // without relaxed bounds), the basis of SlabData::s (convection b = s(t) b_0)
  {
    double worst_h = 0.0;
    for(double c : {0.3, 7.0})
    {
      Csr cA = add(A, c, A, 0.0);
      for(Method meth : {Method::BJK, Method::KUZMIN, Method::MC, Method::MUAS, Method::SMUAS,
                         Method::BBK})
        for(int relax = 0; relax < 2; ++relax)
        {
          AlgebraicStabilisation op1(A, isfree, mesh, meth), opc(cA, isfree, mesh, meth);
          int N = op1.N();
          std::vector<double> u(N), rho(N);
          for(double& x : u)
            x = dist(gen);
          for(double& x : rho)
            x = 0.3 * dist(gen);
          if(relax)
          {
            op1.set_relaxation(rho, 0.05, 0.95);
            opc.set_relaxation(rho, 0.05, 0.95);
          }
          std::vector<double> b1(op1.graph().nE), bc(op1.graph().nE), K1(N), Kc(N);
          op1.b_edges(u.data(), b1.data());
          op1.apply_K(u.data(), b1.data(), K1.data());
          opc.b_edges(u.data(), bc.data());
          opc.apply_K(u.data(), bc.data(), Kc.data());
          double dmax = 0.0, kmax = 0.0;
          for(int i = 0; i < N; ++i)
          {
            dmax = std::max(dmax, std::abs(Kc[i] - c * K1[i]));
            kmax = std::max(kmax, std::abs(c * K1[i]));
          }
          Output::print("homogeneity ", to_string(meth), relax ? " relaxed" : "", " c = ", c,
                        ": ", dmax / kmax);
          worst_h = std::max(worst_h, dmax / kmax);
        }
    }
    if(worst_h > 1e-12)
      ErrThrow("the stabilisation is not homogeneous of degree 1 in A: ", worst_h);
  }

  // slabs with constant factors s_i = c equal the slabs of the operator c A (stage 1, stage 2,
  // limit to low): residuals at a random state and the low-order slab solutions
  {
    P1Mesh mesh2;
    Csr A2, Mc;
    std::vector<char> free2;
    build(6, mesh2, A2, free2, &Mc);
    FreeIndex fi(free2);
    int N = mesh2.N;
    std::vector<double> m(N, 0.0);
    for(int a = 0; a < N; ++a)
      for(int k = Mc.ptr[a]; k < Mc.ptr[a + 1]; ++k)
        m[a] += Mc.val[k];
    const double c = 3.7;
    Csr cA = add(A2, c, A2, 0.0);
    double worst_s = 0.0;
    for(std::string scheme : {"dg1", "cgp2"})
    {
      VariationalTimeScheme sch(scheme);
      AlgebraicStabilisation op1(A2, free2, mesh2, Method::BJK),
        opc(cA, free2, mesh2, Method::BJK);
      int q = sch.q();
      SlabData d1;
      d1.tau = 0.05;
      d1.U0.resize(N);
      for(double& x : d1.U0)
        x = dist(gen);
      d1.F.assign(q + 1, std::vector<double>(N, 0.0));
      d1.Ub.assign(q, std::vector<double>(N, 0.0));
      SlabData dc = d1;
      d1.s.assign(q + 1, c);
      std::vector<double> x(q * fi.nf()), R1, Rc;
      for(double& y : x)
        y = dist(gen);
      auto diff = [](const std::vector<double>& a, const std::vector<double>& b)
      {
        double d = 0.0, n = 0.0;
        for(size_t i = 0; i < a.size(); ++i)
        {
          d = std::max(d, std::abs(a[i] - b[i]));
          n = std::max(n, std::abs(b[i]));
        }
        return d / n;
      };
      {
        Stage1Slab s1(op1, sch, fi, &Mc, m, d1), sc(opc, sch, fi, &Mc, m, dc);
        s1.residual(x, R1);
        sc.residual(x, Rc);
        worst_s = std::max(worst_s, diff(R1, Rc));
      }
      {
        SpaceTimeOptions so;
        so.consistent_mass = true;
        SpaceTimeSlab s1(op1, sch, fi, m, &Mc, d1, so), sc(opc, sch, fi, m, &Mc, dc, so);
        s1.residual(x, R1);
        sc.residual(x, Rc);
        worst_s = std::max(worst_s, diff(R1, Rc));
      }
      {
        std::vector<std::vector<double>> H1, L1, Hc, Lc;
        SlabPair(op1, sch, fi, m, &Mc, d1.tau, d1.s).solve(d1, H1, L1);
        SlabPair(opc, sch, fi, m, &Mc, dc.tau).solve(dc, Hc, Lc);
        for(int j = 1; j <= q; ++j)
          worst_s = std::max(worst_s, std::max(diff(H1[j], Hc[j]), diff(L1[j], Lc[j])));
      }
      Output::print(scheme, " slabs with s_i = c against c A: ", worst_s);
    }
    if(worst_s > 1e-12)
      ErrThrow("slab with factors s_i differs from the slab of the scaled operator: ", worst_s);
  }
  Output::print("spacetime_afc_jacobian_test: ok");
  return 0;
}
