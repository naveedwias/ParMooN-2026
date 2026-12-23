#include "TetP2Tools.h"

#ifdef __3D__

#include "BaseCell.h"
#include "Collection.h"
#include "ConvDiff.h"
#include "Database.h"
#include "MooNMD_Io.h"
#include "Vertex.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>

namespace TetP2
{
namespace
{
const int EDGE[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

double det3(const double* a, const double* b, const double* c)
{
  return a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
         + a[2] * (b[0] * c[1] - b[1] * c[0]);
}
} // namespace

void Mesh::build(const TFESpace3D& space)
{
  const TCollection* coll = space.GetCollection();
  n_cells = coll->GetN_Cells();
  X.resize(n_cells);
  G.resize(n_cells);
  dof.resize(n_cells);
  nb.assign(n_cells, {-1, -1, -1, -1});
  h.resize(n_cells);
  vol.resize(n_cells);
  edge_mean.resize(n_cells);
  order = -1;
  std::map<const TVertex*, int> vid;
  std::vector<std::array<int, 4>> cv(n_cells);
  for(int c = 0; c < n_cells; ++c)
  {
    TBaseCell* cell = coll->GetCell(c);
    if(cell->GetN_Vertices() != 4)
      ErrThrow("TetP2::Mesh: only tetrahedra (cell ", c, " has ", cell->GetN_Vertices(),
               " vertices)");
    for(int v = 0; v < 4; ++v)
    {
      const TVertex* vx = cell->GetVertex(v);
      vx->GetCoords(X[c][3 * v], X[c][3 * v + 1], X[c][3 * v + 2]);
      auto it = vid.find(vx);
      if(it == vid.end())
        it = vid.emplace(vx, (int)vid.size()).first;
      cv[c][v] = it->second;
    }
    const double* x = X[c].data();
    double a[3], b[3], e[3];
    for(int k = 0; k < 3; ++k)
    {
      a[k] = x[3 + k] - x[k];
      b[k] = x[6 + k] - x[k];
      e[k] = x[9 + k] - x[k];
    }
    double D = det3(a, b, e);
    vol[c] = std::abs(D) / 6.0;
    // inverse of J = [a b e] (columns): rows are grad lambda_1..3
    double* g = G[c].data();
    g[0] = (b[1] * e[2] - b[2] * e[1]) / D;
    g[1] = (b[2] * e[0] - b[0] * e[2]) / D;
    g[2] = (b[0] * e[1] - b[1] * e[0]) / D;
    g[3] = (e[1] * a[2] - e[2] * a[1]) / D;
    g[4] = (e[2] * a[0] - e[0] * a[2]) / D;
    g[5] = (e[0] * a[1] - e[1] * a[0]) / D;
    g[6] = (a[1] * b[2] - a[2] * b[1]) / D;
    g[7] = (a[2] * b[0] - a[0] * b[2]) / D;
    g[8] = (a[0] * b[1] - a[1] * b[0]) / D;
    double hmax = 0.0, hsum = 0.0;
    for(auto& ed : EDGE)
    {
      double l = std::sqrt(std::pow(x[3 * ed[0]] - x[3 * ed[1]], 2)
                           + std::pow(x[3 * ed[0] + 1] - x[3 * ed[1] + 1], 2)
                           + std::pow(x[3 * ed[0] + 2] - x[3 * ed[1] + 2], 2));
      hmax = std::max(hmax, l);
      hsum += l;
    }
    h[c] = hmax;
    edge_mean[c] = hsum / 6.0;
    // dofs by position: vertices and edge midpoints
    int nl = space.get_n_local_dof(c);
    if(order < 0)
      order = nl == 4 ? 1 : (nl == 10 ? 2 : -1);
    if((order == 1 && nl != 4) || (order == 2 && nl != 10) || order < 0)
      ErrThrow("TetP2::Mesh: only P1 and P2 (cell ", c, " has ", nl, " local dofs)");
    double node[10][3];
    for(int v = 0; v < 4; ++v)
      for(int k = 0; k < 3; ++k)
        node[v][k] = x[3 * v + k];
    for(int ed = 0; ed < 6; ++ed)
      for(int k = 0; k < 3; ++k)
        node[4 + ed][k] = 0.5 * (x[3 * EDGE[ed][0] + k] + x[3 * EDGE[ed][1] + k]);
    dof[c].fill(-1);
    const int* gd = space.GetGlobalDOF(c);
    for(int l = 0; l < nl; ++l)
    {
      double p[3];
      space.GetDOFPosition(gd[l], p[0], p[1], p[2]);
      int best = -1;
      double bd = 1e300;
      for(int j = 0; j < nl; ++j)
      {
        double dd = std::pow(p[0] - node[j][0], 2) + std::pow(p[1] - node[j][1], 2)
                    + std::pow(p[2] - node[j][2], 2);
        if(dd < bd)
        {
          bd = dd;
          best = j;
        }
      }
      if(bd > 1e-16 * hmax * hmax + 1e-24 || dof[c][best] >= 0)
        ErrThrow("TetP2::Mesh: dof ", gd[l], " of cell ", c, " does not lie on a node");
      dof[c][best] = gd[l];
    }
  }
  // face neighbours (face f opposite vertex f)
  std::map<std::array<int, 3>, std::pair<int, int>> faces;
  for(int c = 0; c < n_cells; ++c)
    for(int f = 0; f < 4; ++f)
    {
      std::array<int, 3> key;
      int k = 0;
      for(int v = 0; v < 4; ++v)
        if(v != f)
          key[k++] = cv[c][v];
      std::sort(key.begin(), key.end());
      auto it = faces.find(key);
      if(it == faces.end())
        faces.emplace(key, std::make_pair(c, f));
      else
      {
        nb[c][f] = it->second.first;
        nb[it->second.first][it->second.second] = c;
        faces.erase(it);
      }
    }
}

void Mesh::lambda(int c, const double* x, double* l) const
{
  const double* g = G[c].data();
  double r[3] = {x[0] - X[c][0], x[1] - X[c][1], x[2] - X[c][2]};
  l[1] = g[0] * r[0] + g[1] * r[1] + g[2] * r[2];
  l[2] = g[3] * r[0] + g[4] * r[1] + g[5] * r[2];
  l[3] = g[6] * r[0] + g[7] * r[1] + g[8] * r[2];
  l[0] = 1.0 - l[1] - l[2] - l[3];
}

void Mesh::grad_lambda(int c, int k, double* g) const
{
  const double* gg = G[c].data();
  if(k == 0)
    for(int i = 0; i < 3; ++i)
      g[i] = -(gg[i] + gg[3 + i] + gg[6 + i]);
  else
    for(int i = 0; i < 3; ++i)
      g[i] = gg[3 * (k - 1) + i];
}

double Mesh::eval(int c, const double* l, const double* u, double* g) const
{
  double gl[4][3];
  for(int k = 0; k < 4; ++k)
    grad_lambda(c, k, gl[k]);
  double val = 0.0;
  if(g)
    g[0] = g[1] = g[2] = 0.0;
  if(order == 1)
  {
    for(int k = 0; k < 4; ++k)
    {
      double uk = u[dof[c][k]];
      val += uk * l[k];
      if(g)
        for(int i = 0; i < 3; ++i)
          g[i] += uk * gl[k][i];
    }
    return val;
  }
  for(int k = 0; k < 4; ++k)
  {
    double uk = u[dof[c][k]];
    val += uk * l[k] * (2 * l[k] - 1);
    if(g)
      for(int i = 0; i < 3; ++i)
        g[i] += uk * (4 * l[k] - 1) * gl[k][i];
  }
  for(int e = 0; e < 6; ++e)
  {
    int a = EDGE[e][0], b = EDGE[e][1];
    double ue = u[dof[c][4 + e]];
    val += ue * 4 * l[a] * l[b];
    if(g)
      for(int i = 0; i < 3; ++i)
        g[i] += ue * 4 * (l[b] * gl[a][i] + l[a] * gl[b][i]);
  }
  return val;
}

double Mesh::laplace(int c, const double* u) const
{
  if(order == 1)
    return 0.0;
  double gl[4][3];
  for(int k = 0; k < 4; ++k)
    grad_lambda(c, k, gl[k]);
  auto dot = [](const double* a, const double* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  double s = 0.0;
  for(int k = 0; k < 4; ++k)
    s += u[dof[c][k]] * 4 * dot(gl[k], gl[k]);
  for(int e = 0; e < 6; ++e)
    s += u[dof[c][4 + e]] * 8 * dot(gl[EDGE[e][0]], gl[EDGE[e][1]]);
  return s;
}

Locator::Locator(const Mesh& m) : mesh(m)
{
  for(int k = 0; k < 3; ++k)
  {
    lo[k] = 1e300;
    hi[k] = -1e300;
  }
  for(int c = 0; c < m.n_cells; ++c)
    for(int v = 0; v < 4; ++v)
      for(int k = 0; k < 3; ++k)
      {
        lo[k] = std::min(lo[k], m.X[c][3 * v + k]);
        hi[k] = std::max(hi[k], m.X[c][3 * v + k]);
      }
  nb = std::max(1, (int)std::cbrt((double)m.n_cells / 2.0));
  bucket.assign((size_t)nb * nb * nb, {});
  for(int c = 0; c < m.n_cells; ++c)
  {
    double cl[3] = {1e300, 1e300, 1e300}, ch[3] = {-1e300, -1e300, -1e300};
    for(int v = 0; v < 4; ++v)
      for(int k = 0; k < 3; ++k)
      {
        cl[k] = std::min(cl[k], m.X[c][3 * v + k]);
        ch[k] = std::max(ch[k], m.X[c][3 * v + k]);
      }
    int a[3], b[3];
    index(cl, a);
    index(ch, b);
    for(int i = a[0]; i <= b[0]; ++i)
      for(int j = a[1]; j <= b[1]; ++j)
        for(int k = a[2]; k <= b[2]; ++k)
          bucket[((size_t)i * nb + j) * nb + k].push_back(c);
  }
}

int Locator::index(const double* x, int* ijk) const
{
  for(int k = 0; k < 3; ++k)
  {
    double s = (x[k] - lo[k]) / std::max(hi[k] - lo[k], 1e-300);
    ijk[k] = std::min(nb - 1, std::max(0, (int)std::floor(s * nb)));
  }
  return (ijk[0] * nb + ijk[1]) * nb + ijk[2];
}

int Locator::find(const double* x, double* l) const
{
  int ijk[3];
  int best = -1;
  double best_min = -1e300, lb[4];
  for(int ring = 0; ring <= 1 && best_min < -1e-12; ++ring)
  {
    index(x, ijk);
    for(int i = std::max(0, ijk[0] - ring); i <= std::min(nb - 1, ijk[0] + ring); ++i)
      for(int j = std::max(0, ijk[1] - ring); j <= std::min(nb - 1, ijk[1] + ring); ++j)
        for(int k = std::max(0, ijk[2] - ring); k <= std::min(nb - 1, ijk[2] + ring); ++k)
          for(int c : bucket[((size_t)i * nb + j) * nb + k])
          {
            mesh.lambda(c, x, lb);
            double mn = std::min(std::min(lb[0], lb[1]), std::min(lb[2], lb[3]));
            if(mn > best_min)
            {
              best_min = mn;
              best = c;
              std::copy(lb, lb + 4, l);
              if(mn >= -1e-12)
                return c;
            }
          }
  }
  if(best < 0 || best_min < -1e-6)
    return -1;
  // rounding: project to the cell
  double s = 0.0;
  for(int k = 0; k < 4; ++k)
    s += (l[k] = std::max(l[k], 0.0));
  for(int k = 0; k < 4; ++k)
    l[k] /= s;
  return best;
}
} // namespace TetP2

void TetSUPGEstimator::info()
{
  Output::print("TetSUPGEstimator: SUPG norm (John-Novo), P1/P2 tetrahedra, global eta ",
                estimated_global_error, ", max eta_K ", maximal_local_error);
}

namespace
{
/// barycentric centroids of the 8^levels subtetrahedra of red refinements (equal volumes)
std::vector<std::array<double, 4>> subtet_centroids(int levels = 2)
{
  using T = std::array<std::array<double, 4>, 4>;
  std::vector<T> tets = {T{{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}}};
  for(int level = 0; level < levels; ++level)
  {
    std::vector<T> next;
    for(const T& t : tets)
    {
      auto mid = [&](int a, int b)
      {
        std::array<double, 4> m;
        for(int k = 0; k < 4; ++k)
          m[k] = 0.5 * (t[a][k] + t[b][k]);
        return m;
      };
      auto m01 = mid(0, 1), m02 = mid(0, 2), m03 = mid(0, 3), m12 = mid(1, 2), m13 = mid(1, 3),
           m23 = mid(2, 3);
      next.push_back(T{{t[0], m01, m02, m03}});
      next.push_back(T{{m01, t[1], m12, m13}});
      next.push_back(T{{m02, m12, t[2], m23}});
      next.push_back(T{{m03, m13, m23, t[3]}});
      // octahedron split along the diagonal m02 - m13
      next.push_back(T{{m01, m02, m03, m13}});
      next.push_back(T{{m01, m02, m12, m13}});
      next.push_back(T{{m02, m03, m13, m23}});
      next.push_back(T{{m02, m12, m13, m23}});
    }
    tets.swap(next);
  }
  std::vector<std::array<double, 4>> c;
  for(const T& t : tets)
  {
    std::array<double, 4> m{};
    for(int v = 0; v < 4; ++v)
      for(int k = 0; k < 4; ++k)
        m[k] += 0.25 * t[v][k];
    c.push_back(m);
  }
  return c;
}
} // namespace

void TetSUPGEstimator::estimate(const TetP2::Mesh& m, const std::vector<double>& u,
                                const std::vector<double>& d, const CoeffFct3D& coeffs,
                                const std::function<bool(const double*)>& neumann)
{
  static const std::vector<std::array<double, 4>> qp = subtet_centroids();
  const int nq = qp.size();
  const double mu0 = TDatabase::ParamDB->INTERNAL_COERCIVITY;
  std::vector<double> e2(m.n_cells, 0.0), linfb_cell(m.n_cells, 0.0), eps_cell(m.n_cells, 0.0);
  std::vector<double> X(nq), Y(nq), Z(nq), store(nq * 20);
  std::vector<double*> cf(nq);
  for(int q = 0; q < nq; ++q)
    cf[q] = &store[20 * q];
  for(int c = 0; c < m.n_cells; ++c)
  {
    for(int q = 0; q < nq; ++q)
    {
      X[q] = Y[q] = Z[q] = 0.0;
      for(int v = 0; v < 4; ++v)
      {
        X[q] += qp[q][v] * m.X[c][3 * v];
        Y[q] += qp[q][v] * m.X[c][3 * v + 1];
        Z[q] += qp[q][v] * m.X[c][3 * v + 2];
      }
    }
    std::fill(store.begin(), store.end(), 0.0);
    coeffs(nq, X.data(), Y.data(), Z.data(), nullptr, cf.data());
    const double lap = m.laplace(c, u.data());
    double res = 0.0, linfb = 0.0, cmax = 0.0, eps = cf[0][0];
    for(int q = 0; q < nq; ++q)
    {
      const double* k = cf[q];
      double g[3];
      double uq = m.eval(c, qp[q].data(), u.data(), g);
      double dq = m.eval(c, qp[q].data(), d.data());
      double r = k[5] - dq + k[0] * lap - (k[1] * g[0] + k[2] * g[1] + k[3] * g[2]) - k[4] * uq;
      res += r * r;
      linfb = std::max({linfb, std::abs(k[1]), std::abs(k[2]), std::abs(k[3])});
      cmax = std::max(cmax, k[4]);
    }
    res *= m.vol[c] / nq;
    const double hK = m.h[c];
    std::array<double, 3> b = {cf[nq - 1][1], cf[nq - 1][2], cf[nq - 1][3]};
    double delta = Compute_SDFEM_delta<3>(hK, eps, b, cmax, linfb);
    double w = hK * hK / eps;
    if(mu0 > 0 && 1.0 / mu0 < w)
      w = 1.0 / mu0;
    w = std::min(w, 24 * delta) + 24 * delta;
    e2[c] = w * res;
    linfb_cell[c] = linfb;
    eps_cell[c] = eps;
  }
  // faces: jumps of eps grad u . n (interior, each face once) and eps grad u . n on Neumann faces
  for(int c = 0; c < m.n_cells; ++c)
    for(int f = 0; f < 4; ++f)
    {
      int n = m.nb[c][f];
      if(n >= 0 && n < c)
        continue;
      int fv[3], k = 0;
      for(int v = 0; v < 4; ++v)
        if(v != f)
          fv[k++] = v;
      const double* x = m.X[c].data();
      double p[3][3], e1[3], e2v[3], nn[3];
      for(int i = 0; i < 3; ++i)
        for(int j = 0; j < 3; ++j)
          p[i][j] = x[3 * fv[i] + j];
      for(int j = 0; j < 3; ++j)
      {
        e1[j] = p[1][j] - p[0][j];
        e2v[j] = p[2][j] - p[0][j];
      }
      nn[0] = e1[1] * e2v[2] - e1[2] * e2v[1];
      nn[1] = e1[2] * e2v[0] - e1[0] * e2v[2];
      nn[2] = e1[0] * e2v[1] - e1[1] * e2v[0];
      double area2 = std::sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
      for(int j = 0; j < 3; ++j)
        nn[j] /= area2;
      double area = 0.5 * area2;
      double hE = 0.0;
      for(int i = 0; i < 3; ++i)
        hE = std::max(hE, std::sqrt(std::pow(p[i][0] - p[(i + 1) % 3][0], 2)
                                    + std::pow(p[i][1] - p[(i + 1) % 3][1], 2)
                                    + std::pow(p[i][2] - p[(i + 1) % 3][2], 2)));
      double eps = eps_cell[c], linfb = linfb_cell[c];
      double centroid[3] = {(p[0][0] + p[1][0] + p[2][0]) / 3, (p[0][1] + p[1][1] + p[2][1]) / 3,
                            (p[0][2] + p[1][2] + p[2][2]) / 3};
      if(n < 0 && !neumann(centroid))
        continue;   // Dirichlet face
      double wF = hE / eps;
      if(mu0 > 0)
        wF = std::min(wF, 1.0 / std::sqrt(mu0 * eps));
      if(linfb > 0)
        wF = std::min(wF, 24.0 / linfb);
      double jump = 0.0;
      for(int i = 0; i < 3; ++i)
      {
        double xm[3];
        for(int j = 0; j < 3; ++j)
          xm[j] = 0.5 * (p[i][j] + p[(i + 1) % 3][j]);
        double l[4], g1[3], g2[3] = {0, 0, 0};
        m.lambda(c, xm, l);
        m.eval(c, l, u.data(), g1);
        if(n >= 0)
        {
          m.lambda(n, xm, l);
          m.eval(n, l, u.data(), g2);
        }
        double j = eps * ((g1[0] - g2[0]) * nn[0] + (g1[1] - g2[1]) * nn[1]
                          + (g1[2] - g2[2]) * nn[2]);
        jump += area / 3.0 * j * j;
      }
      if(n >= 0)
      {
        e2[c] += wF * jump / 2;
        e2[n] += wF * jump / 2;
      }
      else
        e2[c] += wF * jump;
    }
  eta_K.assign(m.n_cells, 0.0);
  double total = 0.0;
  maximal_local_error = 0.0;
  for(int c = 0; c < m.n_cells; ++c)
  {
    eta_K[c] = std::sqrt(e2[c]);
    total += e2[c];
    maximal_local_error = std::max(maximal_local_error, eta_K[c]);
  }
  estimated_global_error = std::sqrt(total);
}

#endif // __3D__

#ifdef __3D__
std::array<double, 4> TetP2::error_norms(const Mesh& m, const std::vector<double>& u,
                                         DoubleFunct3D* exact, const CoeffFct3D& coeffs)
{
  static const std::vector<std::array<double, 4>> q64 = subtet_centroids(2), q512 =
    subtet_centroids(3);
  double l2 = 0.0, h1 = 0.0, sl = 0.0, rc = 0.0, epsw = 0.0;
  std::vector<double> X(512), Y(512), Z(512), E(512 * 5), store(512 * 20);
  std::vector<double*> cf(512);
  for(int q = 0; q < 512; ++q)
    cf[q] = &store[20 * q];
  for(int c = 0; c < m.n_cells; ++c)
  {
    const std::vector<std::array<double, 4>>* qp = &q64;
    for(int pass = 0; pass < 2; ++pass)
    {
      const int nq = qp->size();
      for(int q = 0; q < nq; ++q)
      {
        X[q] = Y[q] = Z[q] = 0.0;
        for(int v = 0; v < 4; ++v)
        {
          X[q] += (*qp)[q][v] * m.X[c][3 * v];
          Y[q] += (*qp)[q][v] * m.X[c][3 * v + 1];
          Z[q] += (*qp)[q][v] * m.X[c][3 * v + 2];
        }
        exact(X[q], Y[q], Z[q], &E[5 * q]);
      }
      bool cut = false;
      for(int q = 1; q < nq && !cut; ++q)
        cut = E[5 * q] != E[0] && (E[5 * q] == 0.0 || E[0] == 0.0);
      if(pass == 0 && cut)
      {
        qp = &q512;
        continue;
      }
      std::fill(store.begin(), store.begin() + 20 * nq, 0.0);
      coeffs(nq, X.data(), Y.data(), Z.data(), nullptr, cf.data());
      double cl2 = 0, ch1 = 0, csl = 0, crc = 0, linfb = 0, cmax = 0;
      for(int q = 0; q < nq; ++q)
      {
        double g[3];
        double uq = m.eval(c, (*qp)[q].data(), u.data(), g);
        const double* e = &E[5 * q];
        const double* k = cf[q];
        double d0 = e[0] - uq, dx = e[1] - g[0], dy = e[2] - g[1], dz = e[3] - g[2];
        cl2 += d0 * d0;
        ch1 += dx * dx + dy * dy + dz * dz;
        double bd = k[1] * dx + k[2] * dy + k[3] * dz;
        csl += bd * bd;
        crc += k[4] * d0 * d0;
        linfb = std::max({linfb, std::abs(k[1]), std::abs(k[2]), std::abs(k[3])});
        cmax = std::max(cmax, k[4]);
      }
      const double w = m.vol[c] / nq;
      std::array<double, 3> b = {cf[nq - 1][1], cf[nq - 1][2], cf[nq - 1][3]};
      double delta = Compute_SDFEM_delta<3>(m.h[c], cf[0][0], b, cmax, linfb);
      l2 += w * cl2;
      h1 += w * ch1;
      sl += delta * w * csl;
      rc += w * crc;
      epsw += cf[0][0] * w * ch1;
      break;
    }
  }
  return {std::sqrt(l2), std::sqrt(h1), std::sqrt(epsw + rc + sl), std::sqrt(sl)};
}
#endif
