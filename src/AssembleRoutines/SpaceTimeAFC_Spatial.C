// Spatial part of SpaceTimeAFC: sparse matrices, UMFPACK, mesh geometry, edge graph, reflected
// values, the six algebraic stabilisations, gamma of BJK17, smoothness indicators and the
// smoothness-based relaxation. Reference: galerkit afc.py, afc_spacetime.py (see SpaceTimeAFC.h).
#include "SpaceTimeAFC.h"
#include "MooNMD_Io.h"

#include "umfpack.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <numeric>

namespace SpaceTimeAFC
{
// ============================================================================================
// Csr
// ============================================================================================
int Csr::find(int i, int j) const
{
  auto b = col.begin() + ptr[i], e = col.begin() + ptr[i + 1];
  auto it = std::lower_bound(b, e, j);
  if(it != e && *it == j)
    return it - col.begin();
  return -1;
}

double Csr::get(int i, int j) const
{
  int k = find(i, j);
  return k < 0 ? 0.0 : val[k];
}

void Csr::mult(const double* x, double* y) const
{
  for(int i = 0; i < nrows; ++i)
  {
    double s = 0.0;
    for(int k = ptr[i]; k < ptr[i + 1]; ++k)
      s += val[k] * x[col[k]];
    y[i] = s;
  }
}

Csr Csr::from_triplets(int nr, int nc, const std::vector<int>& r, const std::vector<int>& c,
                       const std::vector<double>& v)
{
  Csr M;
  M.nrows = nr;
  M.ncols = nc;
  std::vector<int> cnt(nr + 1, 0);
  for(int x : r)
    cnt[x + 1]++;
  for(int i = 0; i < nr; ++i)
    cnt[i + 1] += cnt[i];
  std::vector<int> order(r.size());
  {
    std::vector<int> pos(cnt.begin(), cnt.end() - 1);
    for(size_t k = 0; k < r.size(); ++k)
      order[pos[r[k]]++] = k;
  }
  M.ptr.assign(nr + 1, 0);
  for(int i = 0; i < nr; ++i)
  {
    // sort the entries of row i by column and sum duplicates
    std::vector<std::pair<int, double>> row;
    row.reserve(cnt[i + 1] - cnt[i]);
    for(int k = cnt[i]; k < cnt[i + 1]; ++k)
      row.push_back(std::make_pair(c[order[k]], v[order[k]]));
    std::sort(row.begin(), row.end(),
              [](const std::pair<int, double>& a, const std::pair<int, double>& b)
              { return a.first < b.first; });
    for(size_t k = 0; k < row.size(); ++k)
    {
      if(!M.col.empty() && (int)M.col.size() > M.ptr[i] && M.col.back() == row[k].first)
        M.val.back() += row[k].second;
      else
      {
        M.col.push_back(row[k].first);
        M.val.push_back(row[k].second);
      }
    }
    M.ptr[i + 1] = M.col.size();
  }
  return M;
}

Csr add(const Csr& A, double alpha, const Csr& B, double beta)
{
  std::vector<int> r, c;
  std::vector<double> v;
  r.reserve(A.val.size() + B.val.size());
  c.reserve(r.capacity());
  v.reserve(r.capacity());
  for(int i = 0; i < A.nrows; ++i)
    for(int k = A.ptr[i]; k < A.ptr[i + 1]; ++k)
    {
      r.push_back(i);
      c.push_back(A.col[k]);
      v.push_back(alpha * A.val[k]);
    }
  for(int i = 0; i < B.nrows; ++i)
    for(int k = B.ptr[i]; k < B.ptr[i + 1]; ++k)
    {
      r.push_back(i);
      c.push_back(B.col[k]);
      v.push_back(beta * B.val[k]);
    }
  return Csr::from_triplets(A.nrows, A.ncols, r, c, v);
}

// ============================================================================================
// SparseLU (UMFPACK): the CSR arrays of A are the CSC arrays of A^T; UMFPACK_At solves A x = b
// ============================================================================================
Profile& Profile::get()
{
  static Profile p;
  return p;
}

void Profile::print() const
{
  Output::print("  AFC profile [s]: setup ", setup, ", estimator ", estimate, ", slabs ", step, ", jacobian ", jacobian, " (", n_jacobian, "), symbolic ", symbolic,
                " (", n_symbolic, "), numeric ", numeric, " (", n_numeric, "), solve ", solve, " (",
                n_solve, "), residual ", residual, " (", n_residual, "), transfer ", transfer);
}

double wall_time()
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
    .count();
}

SparseLU::SparseLU(const Csr& A) : At(A)
{
  if(A.nrows != A.ncols)
    ErrThrow("SparseLU: matrix not square");
  int n = A.nrows;
  double Control[UMFPACK_CONTROL];
  umfpack_di_defaults(Control);
  Profile& pr = Profile::get();
  double t0 = wall_time();
  int e = umfpack_di_symbolic(n, n, At.ptr.data(), At.col.data(), At.val.data(), &symbolic,
                              Control, nullptr);
  double t1 = wall_time();
  pr.symbolic += t1 - t0;
  pr.n_symbolic++;
  if(e != UMFPACK_OK)
    return;
  e = umfpack_di_numeric(At.ptr.data(), At.col.data(), At.val.data(), symbolic, &numeric,
                         Control, nullptr);
  pr.numeric += wall_time() - t1;
  pr.n_numeric++;
  status_ok = (e == UMFPACK_OK);
}

SparseLU::~SparseLU()
{
  if(symbolic)
    umfpack_di_free_symbolic(&symbolic);
  if(numeric)
    umfpack_di_free_numeric(&numeric);
}

bool SparseLU::solve(const double* b, double* x, bool refine) const
{
  if(!status_ok)
    return false;
  double t0 = wall_time();
  double Control[UMFPACK_CONTROL];
  umfpack_di_defaults(Control);
  if(!refine)
    Control[UMFPACK_IRSTEP] = 0;
  int e = umfpack_di_solve(UMFPACK_At, At.ptr.data(), At.col.data(), At.val.data(), x, b,
                           numeric, Control, nullptr);
  Profile::get().solve += wall_time() - t0;
  Profile::get().n_solve++;
  return e == UMFPACK_OK;
}

// ============================================================================================
// mesh
// ============================================================================================
void P1Mesh::build_vertex_cells()
{
  int nv = dim + 1, nc = n_cells();
  vc_ptr.assign(N + 1, 0);
  for(int c = 0; c < nc; ++c)
    for(int k = 0; k < nv; ++k)
      vc_ptr[cells[c * nv + k] + 1]++;
  for(int i = 0; i < N; ++i)
    vc_ptr[i + 1] += vc_ptr[i];
  vc_idx.assign(vc_ptr[N], 0);
  std::vector<int> pos(vc_ptr.begin(), vc_ptr.end() - 1);
  for(int c = 0; c < nc; ++c)
    for(int k = 0; k < nv; ++k)
      vc_idx[pos[cells[c * nv + k]]++] = c;
}

void P1Mesh::grad_lambda(int c, double* G) const
{
  int nv = dim + 1;
  const int* v = &cells[c * nv];
  // B = [x_1 - x_0, ..., x_d - x_0] (columns), grad lambda_k (k >= 1) = row k-1 of B^{-1}
  double B[9], Bi[9];
  for(int k = 1; k <= dim; ++k)
    for(int l = 0; l < dim; ++l)
      B[l * dim + (k - 1)] = X[v[k] * dim + l] - X[v[0] * dim + l];
  if(dim == 2)
  {
    double det = B[0] * B[3] - B[1] * B[2];
    Bi[0] = B[3] / det;
    Bi[1] = -B[1] / det;
    Bi[2] = -B[2] / det;
    Bi[3] = B[0] / det;
  }
  else
  {
    double det = B[0] * (B[4] * B[8] - B[5] * B[7]) - B[1] * (B[3] * B[8] - B[5] * B[6])
                 + B[2] * (B[3] * B[7] - B[4] * B[6]);
    Bi[0] = (B[4] * B[8] - B[5] * B[7]) / det;
    Bi[1] = (B[2] * B[7] - B[1] * B[8]) / det;
    Bi[2] = (B[1] * B[5] - B[2] * B[4]) / det;
    Bi[3] = (B[5] * B[6] - B[3] * B[8]) / det;
    Bi[4] = (B[0] * B[8] - B[2] * B[6]) / det;
    Bi[5] = (B[2] * B[3] - B[0] * B[5]) / det;
    Bi[6] = (B[3] * B[7] - B[4] * B[6]) / det;
    Bi[7] = (B[1] * B[6] - B[0] * B[7]) / det;
    Bi[8] = (B[0] * B[4] - B[1] * B[3]) / det;
  }
  for(int l = 0; l < dim; ++l)
    G[0 * dim + l] = 0.0;
  for(int k = 1; k <= dim; ++k)
    for(int l = 0; l < dim; ++l)
    {
      G[k * dim + l] = Bi[(k - 1) * dim + l];
      G[0 * dim + l] -= G[k * dim + l];
    }
}

// ============================================================================================
// edge graph
// ============================================================================================
EdgeGraph::EdgeGraph(const Csr& A) : N(A.nrows)
{
  std::vector<std::pair<int, int>> e;
  for(int i = 0; i < N; ++i)
    for(int k = A.ptr[i]; k < A.ptr[i + 1]; ++k)
    {
      int j = A.col[k];
      if(j != i)
        e.push_back(std::make_pair(std::min(i, j), std::max(i, j)));
    }
  std::sort(e.begin(), e.end());
  e.erase(std::unique(e.begin(), e.end()), e.end());
  nE = e.size();
  I.resize(nE);
  J.resize(nE);
  for(int k = 0; k < nE; ++k)
  {
    I[k] = e[k].first;
    J[k] = e[k].second;
  }
  nptr.assign(N + 1, 0);
  for(int k = 0; k < nE; ++k)
  {
    nptr[I[k] + 1]++;
    nptr[J[k] + 1]++;
  }
  for(int i = 0; i < N; ++i)
    nptr[i + 1] += nptr[i];
  nidx.resize(nptr[N]);
  nedge.resize(nptr[N]);
  std::vector<int> pos(nptr.begin(), nptr.end() - 1);
  for(int k = 0; k < nE; ++k)
  {
    nidx[pos[I[k]]] = J[k];
    nedge[pos[I[k]]++] = k;
    nidx[pos[J[k]]] = I[k];
    nedge[pos[J[k]]++] = k;
  }
}

std::vector<int> EdgeGraph::ball(int a, int r) const
{
  std::vector<int> cur(1, a), all(1, a);
  for(int step = 0; step < r; ++step)
  {
    std::vector<int> next;
    for(int x : cur)
      for(int k = nptr[x]; k < nptr[x + 1]; ++k)
        next.push_back(nidx[k]);
    std::sort(next.begin(), next.end());
    next.erase(std::unique(next.begin(), next.end()), next.end());
    std::vector<int> fresh;
    std::set_difference(next.begin(), next.end(), all.begin(), all.end(),
                        std::back_inserter(fresh));
    std::vector<int> merged;
    std::merge(all.begin(), all.end(), fresh.begin(), fresh.end(), std::back_inserter(merged));
    all.swap(merged);
    cur.swap(fresh);
  }
  return all;
}

Csr graph_laplacian(const EdgeGraph& g, const double* w)
{
  std::vector<int> r, c;
  std::vector<double> v;
  std::vector<double> diag(g.N, 0.0);
  for(int e = 0; e < g.nE; ++e)
  {
    r.push_back(g.I[e]);
    c.push_back(g.J[e]);
    v.push_back(w[e]);
    r.push_back(g.J[e]);
    c.push_back(g.I[e]);
    v.push_back(w[e]);
    diag[g.I[e]] -= w[e];
    diag[g.J[e]] -= w[e];
  }
  for(int i = 0; i < g.N; ++i)
  {
    r.push_back(i);
    c.push_back(i);
    v.push_back(diag[i]);
  }
  return Csr::from_triplets(g.N, g.N, r, c, v);
}

// ============================================================================================
// reflected values (galerkit afc.reflection_operator)
// ============================================================================================
Reflection::Reflection(const EdgeGraph& g, const P1Mesh& mesh, double tol)
{
  int dim = mesh.dim, nv = dim + 1;
  int ne = 2 * g.nE;
  ptr.assign(ne + 1, 0);
  hit.assign(ne, 0);
  std::vector<double> G(nv * dim);
  for(int e = 0; e < ne; ++e)
  {
    int s = e < g.nE ? g.I[e] : g.J[e - g.nE];
    int l = e < g.nE ? g.J[e] : g.I[e - g.nE];
    double v[3];
    double vn = 0.0;
    for(int k = 0; k < dim; ++k)
    {
      v[k] = mesh.X[s * dim + k] - mesh.X[l * dim + k];
      vn += v[k] * v[k];
    }
    vn = std::sqrt(vn);
    int found = -1;
    std::vector<double> gv(nv);
    for(int kc = mesh.vc_ptr[s]; kc < mesh.vc_ptr[s + 1] && found < 0; ++kc)
    {
      int c = mesh.vc_idx[kc];
      mesh.grad_lambda(c, G.data());
      bool ok = true;
      for(int k = 0; k < nv; ++k)
      {
        double gk = 0.0, gn = 0.0;
        for(int l2 = 0; l2 < dim; ++l2)
        {
          gk += G[k * dim + l2] * v[l2];
          gn += G[k * dim + l2] * G[k * dim + l2];
        }
        gv[k] = gk;
        if(mesh.cells[c * nv + k] != s && gk < -tol * vn * std::sqrt(gn))
          ok = false;
      }
      if(ok)
        found = c;
    }
    idx.push_back(s);
    val.push_back(1.0);
    if(found >= 0)
    {
      hit[e] = 1;
      for(int k = 0; k < nv; ++k)
      {
        idx.push_back(mesh.cells[found * nv + k]);
        val.push_back(gv[k]);
      }
    }
    ptr[e + 1] = idx.size();
  }
}

// ============================================================================================
// gamma of BJK17 (6.5): max |x_i - x_j| / dist(x_i, boundary of conv(patch))
// ============================================================================================
namespace
{
// distance from the origin to the boundary of the convex hull of the points P (n x dim),
// considering only the facets whose distance exceeds min_dist (to skip facets through 0)
double hull_distance(const std::vector<double>& P, int dim, double min_dist, double scale)
{
  int n = P.size() / dim;
  double best = inf;
  double tol = 1e-12 * scale;
  if(dim == 2)
  {
    for(int a = 0; a < n; ++a)
      for(int b = a + 1; b < n; ++b)
      {
        double tx = P[2 * b] - P[2 * a], ty = P[2 * b + 1] - P[2 * a + 1];
        double len = std::sqrt(tx * tx + ty * ty);
        if(len <= tol)
          continue;
        double nx = ty / len, ny = -tx / len;
        double c = nx * P[2 * a] + ny * P[2 * a + 1];
        bool le = true, ge = true;
        for(int r = 0; r < n; ++r)
        {
          double sd = nx * P[2 * r] + ny * P[2 * r + 1] - c;
          if(sd > tol)
            le = false;
          if(sd < -tol)
            ge = false;
        }
        if(!le && !ge)
          continue;
        // outward normal: the other points lie on the side n . x <= c
        double dist = le ? c : -c;  // distance of the origin (inside: n . 0 <= c)
        if(dist > min_dist)
          best = std::min(best, dist);
      }
  }
  else
  {
    for(int a = 0; a < n; ++a)
      for(int b = a + 1; b < n; ++b)
        for(int cc = b + 1; cc < n; ++cc)
        {
          double u[3], w[3], nn[3];
          for(int k = 0; k < 3; ++k)
          {
            u[k] = P[3 * b + k] - P[3 * a + k];
            w[k] = P[3 * cc + k] - P[3 * a + k];
          }
          nn[0] = u[1] * w[2] - u[2] * w[1];
          nn[1] = u[2] * w[0] - u[0] * w[2];
          nn[2] = u[0] * w[1] - u[1] * w[0];
          double len = std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
          if(len <= tol * scale)
            continue;
          for(int k = 0; k < 3; ++k)
            nn[k] /= len;
          double c = nn[0] * P[3 * a] + nn[1] * P[3 * a + 1] + nn[2] * P[3 * a + 2];
          bool le = true, ge = true;
          for(int r = 0; r < n; ++r)
          {
            double sd = nn[0] * P[3 * r] + nn[1] * P[3 * r + 1] + nn[2] * P[3 * r + 2] - c;
            if(sd > tol)
              le = false;
            if(sd < -tol)
              ge = false;
          }
          if(!le && !ge)
            continue;
          double dist = le ? c : -c;
          if(dist > min_dist)
            best = std::min(best, dist);
        }
  }
  return best;
}
} // namespace

std::vector<double> gamma_bjk(const P1Mesh& mesh, const EdgeGraph& g,
                              const std::vector<char>& isfree)
{
  int dim = mesh.dim;
  std::vector<double> gam(g.N, 1.0);
  std::map<std::vector<long long>, double> cache;
  for(int i = 0; i < g.N; ++i)
  {
    if(!isfree[i])
      continue;
    bool on_bnd = mesh.boundary[i];
    std::vector<double> rel;
    std::vector<long long> key(1, on_bnd ? 1 : 0);
    double scale = 0.0;
    std::vector<std::vector<long long>> keys;
    for(int k = g.nptr[i]; k < g.nptr[i + 1]; ++k)
    {
      int j = g.nidx[k];
      double r2 = 0.0;
      std::vector<long long> kk;
      for(int l = 0; l < dim; ++l)
      {
        double x = mesh.X[j * dim + l] - mesh.X[i * dim + l];
        rel.push_back(x);
        r2 += x * x;
        kk.push_back(std::llround(x * 1e10));
      }
      keys.push_back(kk);
      scale = std::max(scale, std::sqrt(r2));
    }
    std::sort(keys.begin(), keys.end());
    for(auto& kk : keys)
      key.insert(key.end(), kk.begin(), kk.end());
    auto it = cache.find(key);
    if(it != cache.end())
    {
      gam[i] = it->second;
      continue;
    }
    double dist;
    if(on_bnd)
    {
      std::vector<double> P(rel);
      for(int l = 0; l < dim; ++l)
        P.push_back(0.0);
      dist = hull_distance(P, dim, 1e-12 * scale, scale);
    }
    else
      dist = hull_distance(rel, dim, -inf, scale);
    if(!(dist > 1e-14 * scale) || std::isinf(dist))
      ErrThrow("gamma_bjk: vertex ", i, " lies on the boundary of the convex hull of its patch");
    gam[i] = scale / dist;
    cache[key] = gam[i];
  }
  return gam;
}

// ============================================================================================
// AlgebraicStabilisation
// ============================================================================================
Method method_from_string(const std::string& n)
{
  if(n == "bjk" || n == "afc")
    return Method::BJK;
  if(n == "kuzmin" || n == "afc_kuzmin")
    return Method::KUZMIN;
  if(n == "mc" || n == "afc_mc")
    return Method::MC;
  if(n == "muas")
    return Method::MUAS;
  if(n == "smuas")
    return Method::SMUAS;
  if(n == "bbk")
    return Method::BBK;
  if(n == "none" || n == "galerkin")
    return Method::NONE;
  ErrThrow("unknown algebraic stabilisation '", n, "' (bjk, kuzmin, mc, muas, smuas, bbk, none)");
}

std::string to_string(Method m)
{
  switch(m)
  {
    case Method::BJK: return "bjk";
    case Method::KUZMIN: return "kuzmin";
    case Method::MC: return "mc";
    case Method::MUAS: return "muas";
    case Method::SMUAS: return "smuas";
    case Method::BBK: return "bbk";
    default: return "none";
  }
}

AlgebraicStabilisation::AlgebraicStabilisation(const Csr& A_, const std::vector<char>& isfree,
                                               const P1Mesh& mesh_, Method m_, double bbk_p_,
                                               double gamma_scale)
 : A(A_), free(isfree), mesh(mesh_), m(m_), g(A_), bbk_p(bbk_p_)
{
  int nE = g.nE, N = g.N;
  raw_aij.resize(nE);
  raw_aji.resize(nE);
  for(int e = 0; e < nE; ++e)
  {
    raw_aij[e] = A.get(g.I[e], g.J[e]);
    raw_aji[e] = A.get(g.J[e], g.I[e]);
  }
  aij = raw_aij;
  aji = raw_aji;
  if(m == Method::BJK)
  {
    // (2.4): for i free, j Dirichlet with a_ij < 0 set a_ji := 0 (for d only)
    for(int e = 0; e < nE; ++e)
    {
      int I = g.I[e], J = g.J[e];
      if(free[I] && !free[J] && raw_aij[e] < 0)
        aji[e] = 0.0;
      if(free[J] && !free[I] && aji[e] < 0)
        aij[e] = 0.0;
    }
  }
  d_e.resize(nE);
  sum_d.assign(N, 0.0);
  for(int e = 0; e < nE; ++e)
  {
    d_e[e] = -std::max(std::max(aij[e], aji[e]), 0.0);
    sum_d[g.I[e]] += d_e[e];
    sum_d[g.J[e]] += d_e[e];
  }
  s_row.assign(N, 0.0);
  for(int i = 0; i < N; ++i)
    for(int k = A.ptr[i]; k < A.ptr[i + 1]; ++k)
      s_row[i] += A.val[k];
  gam.assign(N, 1.0);
  if(m == Method::BJK)
  {
    gam = gamma_bjk(mesh, g, free);
    for(double& x : gam)
      x *= gamma_scale;
  }
  if(m == Method::MUAS || m == Method::SMUAS)
  {
    p_w.resize(2 * nE);
    q_w.resize(2 * nE);
    for(int e = 0; e < 2 * nE; ++e)
    {
      double a_sl = e < nE ? raw_aij[e] : raw_aji[e - nE];
      double a_ls = e < nE ? raw_aji[e] : raw_aij[e - nE];
      q_w[e] = std::max(std::abs(a_sl), a_ls);
      if(m == Method::MUAS)
        p_w[e] = a_sl > 0 ? a_sl : 0.0;
      else
        p_w[e] = (a_sl > 0 || a_ls > 0) ? std::max(std::max(a_sl, 0.0), a_ls) : 0.0;
    }
    if(m == Method::SMUAS)
      reflection();
  }
}

const Reflection& AlgebraicStabilisation::reflection() const
{
  if(refl_cache.empty())
    refl_cache.push_back(Reflection(g, mesh));
  return refl_cache[0];
}

void AlgebraicStabilisation::set_relaxation(const std::vector<double>& rho, double lo,
                                            double hi)
{
  relax = rho;
  G_lo = lo;
  G_hi = hi;
}

void AlgebraicStabilisation::extrema(const double* u, std::vector<double>& umax,
                                     std::vector<double>& umin) const
{
  umax.assign(u, u + g.N);
  umin.assign(u, u + g.N);
  for(int e = 0; e < g.nE; ++e)
  {
    int I = g.I[e], J = g.J[e];
    umax[I] = std::max(umax[I], u[J]);
    umax[J] = std::max(umax[J], u[I]);
    umin[I] = std::min(umin[I], u[J]);
    umin[J] = std::min(umin[J], u[I]);
  }
}

void AlgebraicStabilisation::relaxed_extrema(std::vector<double>& umax,
                                             std::vector<double>& umin) const
{
  if(relax.empty())
    return;
  for(int i = 0; i < g.N; ++i)
  {
    double a = umax[i] + relax[i], b = umin[i] - relax[i];
    umax[i] = a > G_hi ? G_hi : a;
    umin[i] = b < G_lo ? G_lo : b;
  }
}

void AlgebraicStabilisation::relax_shift(const double* u, std::vector<double>& cp,
                                         std::vector<double>& cm) const
{
  cp.assign(g.N, 0.0);
  cm.assign(g.N, 0.0);
  if(relax.empty())
    return;
  for(int i = 0; i < g.N; ++i)
  {
    cp[i] = std::min(relax[i], std::max(G_hi - u[i], 0.0));
    cm[i] = std::min(relax[i], std::max(u[i] - G_lo, 0.0));
  }
}

void AlgebraicStabilisation::b_edges(const double* u, double* b) const
{
  int nE = g.nE, N = g.N;
  const std::vector<int>& I = g.I;
  const std::vector<int>& J = g.J;
  if(m == Method::NONE)
  {
    std::fill(b, b + nE, 0.0);
    return;
  }
  if(m == Method::BJK || m == Method::KUZMIN || m == Method::MC)
  {
    std::vector<double> f(nE);
    for(int e = 0; e < nE; ++e)
      f[e] = d_e[e] * (u[J[e]] - u[I[e]]);
    if(m == Method::BJK)
    {
      std::vector<double> Pp(N, 0.0), Pm(N, 0.0), umax, umin;
      for(int e = 0; e < nE; ++e)
      {
        double fp = std::max(f[e], 0.0), fm = std::min(f[e], 0.0);
        Pp[I[e]] += fp;
        Pp[J[e]] -= fm;
        Pm[I[e]] += fm;
        Pm[J[e]] -= fp;
      }
      extrema(u, umax, umin);
      relaxed_extrema(umax, umin);
      std::vector<double> Rp(N), Rm(N);
      for(int i = 0; i < N; ++i)
      {
        double qi = gam[i] * sum_d[i];
        Rp[i] = ratio(qi * (u[i] - umax[i]), Pp[i]);
        Rm[i] = ratio(qi * (u[i] - umin[i]), Pm[i]);
      }
      for(int e = 0; e < nE; ++e)
      {
        double ai = f[e] > 0 ? Rp[I[e]] : (f[e] < 0 ? Rm[I[e]] : 1.0);
        double aj = -f[e] > 0 ? Rp[J[e]] : (-f[e] < 0 ? Rm[J[e]] : 1.0);
        bool fi = free[I[e]], fj = free[J[e]];
        double al = (fi && fj) ? std::min(ai, aj) : (fi ? ai : (fj ? aj : 1.0));
        b[e] = (1.0 - al) * d_e[e];
      }
      return;
    }
    if(m == Method::KUZMIN)
    {
      std::vector<double> Pp(N, 0.0), Pm(N, 0.0), Qp(N, 0.0), Qm(N, 0.0);
      for(int e = 0; e < nE; ++e)
      {
        double fp = std::max(f[e], 0.0), fm = std::min(f[e], 0.0);
        bool own_i = aji[e] <= aij[e];
        Qp[I[e]] -= fm;
        Qp[J[e]] += fp;
        Qm[I[e]] -= fp;
        Qm[J[e]] += fm;
        if(own_i)
        {
          Pp[I[e]] += fp;
          Pm[I[e]] += fm;
        }
        else
        {
          Pp[J[e]] -= fm;
          Pm[J[e]] -= fp;
        }
      }
      if(!relax.empty())
      {
        std::vector<double> cp, cm;
        relax_shift(u, cp, cm);
        for(int i = 0; i < N; ++i)
        {
          Qp[i] -= sum_d[i] * cp[i];
          Qm[i] += sum_d[i] * cm[i];
        }
      }
      std::vector<double> Rp(N), Rm(N);
      for(int i = 0; i < N; ++i)
      {
        Rp[i] = free[i] ? ratio(Qp[i], Pp[i]) : 1.0;
        Rm[i] = free[i] ? ratio(Qm[i], Pm[i]) : 1.0;
      }
      for(int e = 0; e < nE; ++e)
      {
        bool own_i = aji[e] <= aij[e];
        double fo = own_i ? f[e] : -f[e];
        int o = own_i ? I[e] : J[e];
        double al = fo > 0 ? Rp[o] : (fo < 0 ? Rm[o] : 1.0);
        b[e] = (1.0 - al) * d_e[e];
      }
      return;
    }
    // MC
    std::vector<double> umax, umin;
    extrema(u, umax, umin);
    relaxed_extrema(umax, umin);
    for(int e = 0; e < nE; ++e)
    {
      double d = d_e[e];
      double al;
      if(d == 0.0)
        al = 1.0;
      else
      {
        double ubij = 0.5 * (u[I[e]] + u[J[e]]) + aij[e] * (u[J[e]] - u[I[e]]) / (2 * d);
        double ubji = 0.5 * (u[I[e]] + u[J[e]]) + aji[e] * (u[I[e]] - u[J[e]]) / (2 * d);
        double fs = f[e] != 0 ? f[e] : 1.0;
        if(f[e] > 0)
          al = std::min(1.0, std::min(2 * d * (ubij - umax[I[e]]) / fs,
                                      2 * d * (umin[J[e]] - ubji) / fs));
        else if(f[e] < 0)
          al = std::min(1.0, std::min(2 * d * (ubij - umin[I[e]]) / fs,
                                      2 * d * (umax[J[e]] - ubji) / fs));
        else
          al = 0.0;
        al = std::max(0.0, std::min(1.0, al));
      }
      b[e] = (1.0 - al) * d;
    }
    return;
  }
  if(m == Method::BBK)
  {
    std::vector<double> diff(N, 0.0), adiff(N, 0.0), xi(N, 0.0);
    for(int e = 0; e < nE; ++e)
    {
      double du = u[I[e]] - u[J[e]];
      diff[I[e]] += du;
      diff[J[e]] -= du;
      adiff[I[e]] += std::abs(du);
      adiff[J[e]] += std::abs(du);
    }
    for(int i = 0; i < N; ++i)
      xi[i] = (free[i] && adiff[i] > 0) ? std::abs(diff[i]) / adiff[i] : 0.0;
    for(int e = 0; e < nE; ++e)
      b[e] = d_e[e] * std::pow(std::max(xi[I[e]], xi[J[e]]), bbk_p);
    return;
  }
  // MUAS / SMUAS on the directed edges e = 0..2nE-1
  std::vector<double> Pp(N, 0.0), Pm(N, 0.0), Qp(N, 0.0), Qm(N, 0.0), ds(2 * nE);
  const Reflection* R = (m == Method::SMUAS) ? &reflection() : nullptr;
  std::vector<double> qsum(N, 0.0);
  for(int e = 0; e < 2 * nE; ++e)
  {
    int s = e < nE ? I[e] : J[e - nE];
    int l = e < nE ? J[e] : I[e - nE];
    double dd = u[s] - u[l];
    ds[e] = dd;
    double dp = std::max(dd, 0.0), dm = std::min(dd, 0.0);
    Pp[s] += p_w[e] * dp;
    Pm[s] += p_w[e] * dm;
    Qp[s] += q_w[e] * (-dm);
    Qm[s] += q_w[e] * (-dp);
    if(R)
    {
      double r = R->apply(e, u) - u[s];
      Pp[s] += p_w[e] * std::max(-r, 0.0);
      Pm[s] += p_w[e] * std::min(-r, 0.0);
      Qp[s] += q_w[e] * std::max(r, 0.0);
      Qm[s] += q_w[e] * std::min(r, 0.0);
    }
    qsum[s] += q_w[e];
  }
  if(!relax.empty())
  {
    std::vector<double> cp, cm;
    relax_shift(u, cp, cm);
    double fac = (m == Method::SMUAS) ? 2.0 : 1.0;
    for(int i = 0; i < N; ++i)
    {
      Qp[i] += fac * qsum[i] * cp[i];
      Qm[i] -= fac * qsum[i] * cm[i];
    }
  }
  std::vector<double> Rp(N), Rm(N);
  for(int i = 0; i < N; ++i)
  {
    Rp[i] = free[i] ? ratio(Qp[i], Pp[i]) : 1.0;
    Rm[i] = free[i] ? ratio(Qm[i], Pm[i]) : 1.0;
  }
  for(int e = 0; e < nE; ++e)
  {
    double bij_, bji_;
    {
      double dd = ds[e];
      double beta = dd > 0 ? 1.0 - Rp[I[e]] : (dd < 0 ? 1.0 - Rm[I[e]] : 0.0);
      bij_ = beta * raw_aij[e];
    }
    {
      double dd = ds[e + nE];
      double beta = dd > 0 ? 1.0 - Rp[J[e]] : (dd < 0 ? 1.0 - Rm[J[e]] : 0.0);
      bji_ = beta * raw_aji[e];
    }
    b[e] = -std::max(std::max(bij_, 0.0), bji_);
  }
}

void AlgebraicStabilisation::apply_K(const double* u, const double* b, double* Ku) const
{
  A.mult(u, Ku);
  for(int e = 0; e < g.nE; ++e)
  {
    double w = b[e] * (u[g.J[e]] - u[g.I[e]]);
    Ku[g.I[e]] += w;
    Ku[g.J[e]] -= w;
  }
}

Csr AlgebraicStabilisation::K_matrix(const double* b) const
{
  // apply_K adds b_e (u_J - u_I) to row I and b_e (u_I - u_J) to row J: K = A + graph Laplacian
  return add(A, 1.0, graph_laplacian(g, b), 1.0);
}

double AlgebraicStabilisation::bh(const double* u, const double* z) const
{
  std::vector<double> b(g.nE);
  b_edges(u, b.data());
  double s = 0.0;
  for(int e = 0; e < g.nE; ++e)
  {
    double dz = z[g.J[e]] - z[g.I[e]];
    s += -b[e] * dz * dz;
  }
  return s;
}

// ============================================================================================
// second differences and the smoothness-based relaxation
// ============================================================================================
Indicator indicator_from_string(const std::string& n)
{
  if(n == "graph")
    return Indicator::GRAPH;
  if(n == "reflect")
    return Indicator::REFLECT;
  if(n == "lsq")
    return Indicator::LSQ;
  if(n == "reflect+lsq" || n == "reflect_lsq")
    return Indicator::REFLECT_LSQ;
  ErrThrow("unknown indicator '", n, "' (graph, reflect, lsq, reflect+lsq)");
}

namespace
{
// least-squares solution operator P = (B^T B)^{-1} B^T (B: m x n, full column rank) via
// Householder QR; returns false if B is rank deficient (numpy matrix_rank criterion)
bool pinv_full_rank(const std::vector<double>& B, int mr, int nc, std::vector<double>& P)
{
  // singular values via the eigenvalues of B^T B would square the condition number; use QR
  // with column norms for the rank test: rank deficient if |R_kk| <= tol
  std::vector<double> Q(B);            // m x n, overwritten by Householder vectors
  std::vector<double> Rd(nc);
  std::vector<std::vector<double>> V;  // Householder vectors
  double smax = 0.0;
  for(int c = 0; c < nc; ++c)
  {
    double s = 0.0;
    for(int r = 0; r < mr; ++r)
      s += B[r * nc + c] * B[r * nc + c];
    smax = std::max(smax, std::sqrt(s));
  }
  double tol = smax * std::max(mr, nc) * 2.220446049250313e-16;
  std::vector<double> R(nc * nc, 0.0);
  for(int c = 0; c < nc; ++c)
  {
    double nrm = 0.0;
    for(int r = c; r < mr; ++r)
      nrm += Q[r * nc + c] * Q[r * nc + c];
    nrm = std::sqrt(nrm);
    std::vector<double> v(mr, 0.0);
    double alpha = Q[c * nc + c] > 0 ? -nrm : nrm;
    for(int r = c; r < mr; ++r)
      v[r] = Q[r * nc + c];
    v[c] -= alpha;
    double vn = 0.0;
    for(int r = c; r < mr; ++r)
      vn += v[r] * v[r];
    if(vn > 0)
      for(int cc = c; cc < nc; ++cc)
      {
        double s = 0.0;
        for(int r = c; r < mr; ++r)
          s += v[r] * Q[r * nc + cc];
        s *= 2.0 / vn;
        for(int r = c; r < mr; ++r)
          Q[r * nc + cc] -= s * v[r];
      }
    V.push_back(v);
    for(int cc = c; cc < nc; ++cc)
      R[c * nc + cc] = Q[c * nc + cc];
    if(std::abs(R[c * nc + c]) <= tol)
      return false;
  }
  // P = R^{-1} Q^T (first nc rows of Q^T): apply the reflections to the unit vectors
  P.assign(nc * mr, 0.0);
  for(int r = 0; r < mr; ++r)
  {
    std::vector<double> e(mr, 0.0);
    e[r] = 1.0;
    for(int c = 0; c < nc; ++c)
    {
      const std::vector<double>& v = V[c];
      double vn = 0.0, s = 0.0;
      for(int k = c; k < mr; ++k)
      {
        vn += v[k] * v[k];
        s += v[k] * e[k];
      }
      if(vn > 0)
        for(int k = c; k < mr; ++k)
          e[k] -= 2.0 * s / vn * v[k];
    }
    // e = Q^T e_r; solve R p = e[0:nc]
    for(int c = nc - 1; c >= 0; --c)
    {
      double s = e[c];
      for(int cc = c + 1; cc < nc; ++cc)
        s -= R[c * nc + cc] * P[cc * mr + r];
      P[c * mr + r] = s / R[c * nc + c];
    }
  }
  return true;
}
} // namespace

SecondDifference::SecondDifference(const AlgebraicStabilisation& op_, const P1Mesh& mesh,
                                   Indicator kind_, double zeta_)
 : op(op_), dim(mesh.dim), kind(kind_), zeta(zeta_)
{
  const EdgeGraph& g = op.graph();
  int N = g.N;
  if(kind == Indicator::GRAPH)
  {
    deg_inv.resize(N);
    for(int i = 0; i < N; ++i)
      deg_inv[i] = 1.0 / std::max(g.nptr[i + 1] - g.nptr[i], 1);
    return;
  }
  if(kind == Indicator::REFLECT || kind == Indicator::REFLECT_LSQ)
  {
    const Reflection& R = op.reflection();
    nh_inv.assign(N, 0.0);
    std::vector<int> nh(N, 0);
    for(int e = 0; e < 2 * g.nE; ++e)
      if(R.hit[e])
        nh[e < g.nE ? g.I[e] : g.J[e - g.nE]]++;
    for(int i = 0; i < N; ++i)
    {
      nh_inv[i] = nh[i] > 0 ? 1.0 / nh[i] : 0.0;
      if(nh[i] == 0 && kind == Indicator::REFLECT_LSQ)
        lsq_at.push_back(i);
    }
  }
  if(kind == Indicator::LSQ)
  {
    lsq_at.resize(N);
    std::iota(lsq_at.begin(), lsq_at.end(), 0);
  }
  // least-squares fits
  int nq = dim * (dim + 1) / 2;
  int need = dim + nq + 2;
  std::vector<int> iu0, iu1;
  for(int a = 0; a < dim; ++a)
    for(int b = a; b < dim; ++b)
    {
      iu0.push_back(a);
      iu1.push_back(b);
    }
  for(int x : lsq_at)
  {
    Fit F;
    F.x = x;
    F.Vbar.assign(dim * dim, 0.0);
    int n1 = g.nptr[x + 1] - g.nptr[x];
    double hx = 0.0;
    for(int k = g.nptr[x]; k < g.nptr[x + 1]; ++k)
    {
      int y = g.nidx[k];
      double v[3], l2 = 0.0;
      for(int l = 0; l < dim; ++l)
      {
        v[l] = mesh.X[y * dim + l] - mesh.X[x * dim + l];
        l2 += v[l] * v[l];
      }
      hx = std::max(hx, std::sqrt(l2));
      for(int a = 0; a < dim; ++a)
        for(int b = 0; b < dim; ++b)
          F.Vbar[a * dim + b] += v[a] * v[b] / n1;
    }
    if(n1 == 0)
      hx = 1.0;
    for(int r = 2; r <= 4 && !F.ok; ++r)
    {
      std::vector<int> ring = g.ball(x, r);
      std::vector<int> Rv;
      for(int y : ring)
        if(y != x)
          Rv.push_back(y);
      int nr = Rv.size(), nc = dim + nq;
      if(nr < need)
        continue;
      std::vector<double> B(nr * nc), Qm(nr * nq);
      for(int k = 0; k < nr; ++k)
      {
        double z[3];
        for(int l = 0; l < dim; ++l)
          z[l] = (mesh.X[Rv[k] * dim + l] - mesh.X[x * dim + l]) / hx;
        for(int l = 0; l < dim; ++l)
          B[k * nc + l] = z[l];
        for(int c = 0; c < nq; ++c)
        {
          double qv = z[iu0[c]] * z[iu1[c]] * (iu0[c] == iu1[c] ? 0.5 : 1.0);
          B[k * nc + dim + c] = qv;
          Qm[k * nq + c] = qv;
        }
      }
      std::vector<double> P;
      if(!pinv_full_rank(B, nr, nc, P))
        continue;
      F.ok = true;
      F.R = Rv;
      F.Ph.assign(nq * nr, 0.0);
      for(int c = 0; c < nq; ++c)
        for(int k = 0; k < nr; ++k)
          F.Ph[c * nr + k] = P[(dim + c) * nr + k] / (hx * hx);
      // residual map I - B P, quadratic map Q P[d:]
      F.Pr.assign(nr * nr, 0.0);
      F.Pq.assign(nr * nr, 0.0);
      for(int a = 0; a < nr; ++a)
        for(int b = 0; b < nr; ++b)
        {
          double bp = 0.0, qp = 0.0;
          for(int c = 0; c < nc; ++c)
            bp += B[a * nc + c] * P[c * nr + b];
          for(int c = 0; c < nq; ++c)
            qp += Qm[a * nq + c] * P[(dim + c) * nr + b];
          F.Pr[a * nr + b] = (a == b ? 1.0 : 0.0) - bp;
          F.Pq[a * nr + b] = qp;
        }
    }
    fits.push_back(F);
  }
}

void SecondDifference::apply(const double* u, double* L) const
{
  const EdgeGraph& g = op.graph();
  int N = g.N;
  std::fill(L, L + N, 0.0);
  if(kind == Indicator::GRAPH)
  {
    for(int e = 0; e < g.nE; ++e)
    {
      L[g.I[e]] += u[g.J[e]] - u[g.I[e]];
      L[g.J[e]] += u[g.I[e]] - u[g.J[e]];
    }
    for(int i = 0; i < N; ++i)
      L[i] *= deg_inv[i];
    return;
  }
  if(kind == Indicator::REFLECT || kind == Indicator::REFLECT_LSQ)
  {
    const Reflection& R = op.reflection();
    for(int e = 0; e < 2 * g.nE; ++e)
    {
      if(!R.hit[e])
        continue;
      int s = e < g.nE ? g.I[e] : g.J[e - g.nE];
      int l = e < g.nE ? g.J[e] : g.I[e - g.nE];
      L[s] += u[l] + R.apply(e, u) - 2.0 * u[s];
    }
    for(int i = 0; i < N; ++i)
      L[i] *= nh_inv[i];
  }
  int nq = dim * (dim + 1) / 2;
  for(const Fit& F : fits)
  {
    if(!F.ok)
    {
      L[F.x] = 0.0;
      continue;
    }
    int nr = F.R.size();
    std::vector<double> b(nr);
    for(int k = 0; k < nr; ++k)
      b[k] = u[F.R[k]] - u[F.x];
    double Hv[6];
    for(int c = 0; c < nq; ++c)
    {
      double s = 0.0;
      for(int k = 0; k < nr; ++k)
        s += F.Ph[c * nr + k] * b[k];
      Hv[c] = s;
    }
    double H[9];
    {
      int c = 0;
      for(int a = 0; a < dim; ++a)
        for(int bb = a; bb < dim; ++bb, ++c)
          H[a * dim + bb] = H[bb * dim + a] = Hv[c];
    }
    // definiteness (Sylvester)
    bool pd, nd;
    if(dim == 2)
    {
      double det = H[0] * H[3] - H[1] * H[2];
      pd = H[0] > 0 && det > 0;
      nd = H[0] < 0 && det > 0;
    }
    else
    {
      double m2 = H[0] * H[4] - H[1] * H[3];
      double det = H[0] * (H[4] * H[8] - H[5] * H[7]) - H[1] * (H[3] * H[8] - H[5] * H[6])
                   + H[2] * (H[3] * H[7] - H[4] * H[6]);
      pd = H[0] > 0 && m2 > 0 && det > 0;
      nd = H[0] < 0 && m2 > 0 && det < 0;
    }
    double r2 = 0.0, q2 = 0.0;
    for(int a = 0; a < nr; ++a)
    {
      double rr = 0.0, qq = 0.0;
      for(int k = 0; k < nr; ++k)
      {
        rr += F.Pr[a * nr + k] * b[k];
        qq += F.Pq[a * nr + k] * b[k];
      }
      r2 += rr * rr;
      q2 += qq * qq;
    }
    r2 /= nr;
    q2 /= nr;
    bool smooth = q2 > 0 && r2 <= zeta * zeta * q2;
    double val = 0.0;
    for(int k = 0; k < dim * dim; ++k)
      val += H[k] * F.Vbar[k];
    L[F.x] = ((pd || nd) && smooth) ? 0.5 * val : 0.0;
  }
}

SmoothnessRelaxation::SmoothnessRelaxation(const AlgebraicStabilisation& op_,
                                           const P1Mesh& mesh, const RelaxationOptions& o)
 : op(op_), opt(o), L(op_, mesh, o.indicator)
{
  if(opt.floor)
  {
    const EdgeGraph& g = op.graph();
    int dim = mesh.dim;
    double ell = 0.0;
    std::vector<double> lo(dim, inf), hi(dim, -inf);
    for(int i = 0; i < g.N; ++i)
      for(int l = 0; l < dim; ++l)
      {
        lo[l] = std::min(lo[l], mesh.X[i * dim + l]);
        hi[l] = std::max(hi[l], mesh.X[i * dim + l]);
      }
    for(int l = 0; l < dim; ++l)
      ell += (hi[l] - lo[l]) * (hi[l] - lo[l]);
    ell = std::sqrt(ell);
    hloc.assign(g.N, 0.0);
    for(int e = 0; e < g.nE; ++e)
    {
      double l2 = 0.0;
      for(int l = 0; l < dim; ++l)
      {
        double dx = mesh.X[g.J[e] * dim + l] - mesh.X[g.I[e] * dim + l];
        l2 += dx * dx;
      }
      double len = std::sqrt(l2);
      hloc[g.I[e]] = std::max(hloc[g.I[e]], len);
      hloc[g.J[e]] = std::max(hloc[g.J[e]], len);
    }
    for(double& h : hloc)
      h /= ell;
  }
}

void SmoothnessRelaxation::minmod(const std::vector<double>& v, std::vector<double>& out) const
{
  const EdgeGraph& g = op.graph();
  out.assign(g.N, 0.0);
  for(int a = 0; a < g.N; ++a)
  {
    bool pos = v[a] > 0, neg = v[a] < 0;
    double mag = std::abs(v[a]);
    for(int k = g.nptr[a]; k < g.nptr[a + 1]; ++k)
    {
      double x = v[g.nidx[k]];
      pos = pos && x > 0;
      neg = neg && x < 0;
      mag = std::min(mag, std::abs(x));
    }
    out[a] = (pos || neg) ? mag : 0.0;
  }
}

std::vector<double> SmoothnessRelaxation::rho(
  const std::vector<std::vector<double>>& history) const
{
  const EdgeGraph& g = op.graph();
  int N = g.N;
  const std::vector<double>& u0 = history[0];
  std::vector<double> Lu(N), rho_v, tmp;
  L.apply(u0.data(), Lu.data());
  minmod(Lu, rho_v);
  std::vector<char> gmask(N);
  for(int a = 0; a < N; ++a)
    gmask[a] = rho_v[a] > 0;
  if(history.size() >= 3)
  {
    std::vector<double> d2(N);
    for(int a = 0; a < N; ++a)
      d2[a] = history[0][a] - 2 * history[1][a] + history[2][a];
    minmod(d2, tmp);
    for(int a = 0; a < N; ++a)
      rho_v[a] = std::max(rho_v[a], tmp[a]);
  }
  if(opt.kind == "smooth1" && history.size() >= 2)
    for(int a = 0; a < N; ++a)
      if(gmask[a])
        rho_v[a] = std::max(rho_v[a], std::abs(history[0][a] - history[1][a]));
  if(opt.flat_range)
  {
    std::vector<double> rng(N, 0.0);
    for(int e = 0; e < g.nE; ++e)
    {
      double d = std::abs(u0[g.J[e]] - u0[g.I[e]]);
      rng[g.I[e]] = std::max(rng[g.I[e]], d);
      rng[g.J[e]] = std::max(rng[g.J[e]], d);
    }
    for(int a = 0; a < N; ++a)
      if(gmask[a])
        rho_v[a] = std::max(rho_v[a], rng[a]);
  }
  for(double& r : rho_v)
    r *= opt.omega;
  if(opt.floor)
  {
    double mx = *std::max_element(u0.begin(), u0.end());
    double mn = *std::min_element(u0.begin(), u0.end());
    for(int a = 0; a < N; ++a)
      rho_v[a] = std::max(rho_v[a],
                          opt.floor_c * (mx - mn) * std::pow(hloc[a], opt.floor_s));
  }
  return rho_v;
}
} // namespace SpaceTimeAFC
