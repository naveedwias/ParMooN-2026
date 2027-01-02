#ifdef __2D__
#include "SolutionTransfer.h"
#include "BaseCell.h"
#include "BaseFunctions.h"
#include "Collection.h"
#include "FESpace2D.h"
#include "FiniteElement.h"
#include "MooNMD_Io.h"
#include "NodalFunctional.h"
#include "Vertex.h"
#include <algorithm>
#include <cmath>

bool SolutionTransfer::point_in_triangle(const double* v, double x, double y,
                                         double tol)
{
  double det = (v[2]-v[0])*(v[5]-v[1]) - (v[4]-v[0])*(v[3]-v[1]);
  double l1 = ((x-v[0])*(v[5]-v[1]) - (v[4]-v[0])*(y-v[1]))/det;
  double l2 = ((v[2]-v[0])*(y-v[1]) - (x-v[0])*(v[3]-v[1]))/det;
  return l1 >= -tol && l2 >= -tol && l1 + l2 <= 1. + tol;
}

int SolutionTransfer::Snapshot::bucket_index(double x, double y) const
{
  int i = (int) std::floor((x - x_min)/dx);
  int j = (int) std::floor((y - y_min)/dy);
  i = std::min(std::max(i, 0), nx - 1);
  j = std::min(std::max(j, 0), ny - 1);
  return j*nx + i;
}

int SolutionTransfer::Snapshot::find_cell(double x, double y) const
{
  // the bucket of the point, then its neighbours in growing rings: a cell is
  // registered in every bucket its bounding box touches, so the first ring is
  // enough unless the point is outside the stored mesh (round-off at the
  // boundary) -- then the nearest cell centre is used
  int i0 = std::min(std::max((int) std::floor((x - x_min)/dx), 0), nx - 1);
  int j0 = std::min(std::max((int) std::floor((y - y_min)/dy), 0), ny - 1);
  for(int ring = 0; ring <= 2; ++ring)
  {
    for(int j = std::max(j0-ring, 0); j <= std::min(j0+ring, ny-1); ++j)
      for(int i = std::max(i0-ring, 0); i <= std::min(i0+ring, nx-1); ++i)
      {
        if(ring > 0 && std::abs(i-i0) < ring && std::abs(j-j0) < ring)
          continue; // already looked at
        for(int c : buckets[j*nx + i])
          if(point_in_triangle(vertices[c].data(), x, y))
            return c;
      }
  }
  // fall back: nearest cell centre
  int best = -1;
  double best_d = 1e300;
  for(size_t c = 0; c < vertices.size(); ++c)
  {
    const auto& v = vertices[c];
    double cx = (v[0]+v[2]+v[4])/3., cy = (v[1]+v[3]+v[5])/3.;
    double d = (cx-x)*(cx-x) + (cy-y)*(cy-y);
    if(d < best_d)
    { best_d = d; best = (int) c; }
  }
  return best;
}

double SolutionTransfer::Snapshot::evaluate(double x, double y) const
{
  int c = find_cell(x, y);
  if(c < 0)
    ErrThrow("SolutionTransfer: empty snapshot");
  const auto& v = vertices[c];
  // reference coordinates of the affine map x = v0 + xi (v1-v0) + eta (v2-v0)
  double det = (v[2]-v[0])*(v[5]-v[1]) - (v[4]-v[0])*(v[3]-v[1]);
  double xi  = ((x-v[0])*(v[5]-v[1]) - (v[4]-v[0])*(y-v[1]))/det;
  double eta = ((v[2]-v[0])*(y-v[1]) - (x-v[0])*(v[3]-v[1]))/det;
  int n = basis[c]->GetDimension();
  std::vector<double> phi(n);
  basis[c]->GetDerivatives(MultiIndex2D::D00, xi, eta, phi.data());
  double value = 0.;
  for(int k = 0; k < n; ++k)
    value += phi[k]*values[c][k];
  return value;
}

namespace
{
  // nodal points of the element of 'space' on cell 'cell_no' in physical
  // coordinates (Lagrange elements: the nodal functionals are point
  // evaluations, in the order of the local degrees of freedom)
  void nodal_points(const std::shared_ptr<const TFESpace2D>& space, int cell_no,
                    const double* v, std::vector<std::pair<double,double>>& pts)
  {
    const FiniteElement& element = space->get_fe(cell_no);
    int n;
    const double *xi, *eta;
    element.GetNodalFunctional()->GetPointsForAll(n, xi, eta);
    pts.clear();
    for(int j = 0; j < n; ++j)
      pts.emplace_back(v[0] + xi[j]*(v[2]-v[0]) + eta[j]*(v[4]-v[0]),
                       v[1] + xi[j]*(v[3]-v[1]) + eta[j]*(v[5]-v[1]));
  }
}

SolutionTransfer::Snapshot SolutionTransfer::record(const TFEFunction2D& u)
{
  Snapshot s;
  auto space = u.GetFESpace2D();
  const TCollection* coll = space->GetCollection();
  int n_cells = coll->GetN_Cells();
  const double* entries = u.GetValues();
  s.vertices.resize(n_cells);
  s.basis.resize(n_cells);
  s.values.resize(n_cells);
  double x_max = -1e300, y_max = -1e300;
  s.x_min = s.y_min = 1e300;
  for(int i = 0; i < n_cells; ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    if(cell->GetN_Vertices() != 3)
      ErrThrow("SolutionTransfer: only triangles are supported");
    auto& v = s.vertices[i];
    for(int k = 0; k < 3; ++k)
    {
      v[2*k]   = cell->GetVertex(k)->GetX();
      v[2*k+1] = cell->GetVertex(k)->GetY();
      s.x_min = std::min(s.x_min, v[2*k]);
      x_max = std::max(x_max, v[2*k]);
      s.y_min = std::min(s.y_min, v[2*k+1]);
      y_max = std::max(y_max, v[2*k+1]);
    }
    const FiniteElement& element = space->get_fe(i);
    s.basis[i] = element.GetBaseFunct();
    int n_dof = element.GetN_DOF();
    const int* DOF = space->GetGlobalDOF(i);
    s.values[i].resize(n_dof);
    for(int k = 0; k < n_dof; ++k)
      s.values[i][k] = entries[DOF[k]];
  }
  // bucket grid: about one bucket per cell
  int n = std::max(1, (int) std::sqrt((double) n_cells));
  s.nx = s.ny = n;
  s.dx = std::max((x_max - s.x_min)/n, 1e-14);
  s.dy = std::max((y_max - s.y_min)/n, 1e-14);
  s.buckets.assign(n*n, {});
  for(int i = 0; i < n_cells; ++i)
  {
    const auto& v = s.vertices[i];
    double bx0 = std::min({v[0], v[2], v[4]}), bx1 = std::max({v[0], v[2], v[4]});
    double by0 = std::min({v[1], v[3], v[5]}), by1 = std::max({v[1], v[3], v[5]});
    int i0 = s.bucket_index(bx0, by0) % s.nx, j0 = s.bucket_index(bx0, by0)/s.nx;
    int i1 = s.bucket_index(bx1, by1) % s.nx, j1 = s.bucket_index(bx1, by1)/s.nx;
    for(int j = j0; j <= j1; ++j)
      for(int i2 = i0; i2 <= i1; ++i2)
        s.buckets[j*s.nx + i2].push_back(i);
  }
  return s;
}

std::vector<SolutionTransfer::Snapshot>
SolutionTransfer::record(const TFEVectFunct2D& u)
{
  std::vector<Snapshot> snapshots;
  for(int c = 0; c < u.GetN_Components(); ++c)
    snapshots.push_back(record(*u.GetComponent(c)));
  return snapshots;
}

void SolutionTransfer::apply(TFEFunction2D& u, const Snapshot& snapshot)
{
  auto space = u.GetFESpace2D();
  const TCollection* coll = space->GetCollection();
  double* entries = u.GetValues();
  std::vector<std::pair<double,double>> pts;
  double v[6];
  for(int i = 0; i < coll->GetN_Cells(); ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    for(int k = 0; k < 3; ++k)
    {
      v[2*k]   = cell->GetVertex(k)->GetX();
      v[2*k+1] = cell->GetVertex(k)->GetY();
    }
    nodal_points(space, i, v, pts);
    const int* DOF = space->GetGlobalDOF(i);
    for(size_t j = 0; j < pts.size(); ++j)
      entries[DOF[j]] = snapshot.evaluate(pts[j].first, pts[j].second);
  }
}

namespace
{
  // convex polygon with at most 9 vertices (a triangle clipped by three half planes)
  struct Poly
  {
    double x[12], y[12];
    int n = 0;
  };

  // Sutherland-Hodgman: clip P by the half plane to the left of a -> b
  void clip(Poly& P, double ax, double ay, double bx, double by)
  {
    Poly out;
    for(int k = 0; k < P.n; ++k)
    {
      int k1 = (k + 1) % P.n;
      double sp = (bx - ax) * (P.y[k] - ay) - (by - ay) * (P.x[k] - ax);
      double sq = (bx - ax) * (P.y[k1] - ay) - (by - ay) * (P.x[k1] - ax);
      if(sp >= 0)
      {
        out.x[out.n] = P.x[k];
        out.y[out.n++] = P.y[k];
      }
      if((sp >= 0) != (sq >= 0))
      {
        double t = sp / (sp - sq);
        out.x[out.n] = P.x[k] + t * (P.x[k1] - P.x[k]);
        out.y[out.n++] = P.y[k] + t * (P.y[k1] - P.y[k]);
      }
    }
    P = out;
  }

  // barycentric coordinates of (x, y) in the triangle v (x0 y0 x1 y1 x2 y2)
  void barycentric(const double* v, double x, double y, double* l)
  {
    double det = (v[2] - v[0]) * (v[5] - v[1]) - (v[4] - v[0]) * (v[3] - v[1]);
    l[1] = ((x - v[0]) * (v[5] - v[1]) - (v[4] - v[0]) * (y - v[1])) / det;
    l[2] = ((v[2] - v[0]) * (y - v[1]) - (x - v[0]) * (v[3] - v[1])) / det;
    l[0] = 1. - l[1] - l[2];
  }

  // the triangle as a counter-clockwise polygon
  Poly ccw(const double* v)
  {
    Poly t;
    t.n = 3;
    double det = (v[2] - v[0]) * (v[5] - v[1]) - (v[4] - v[0]) * (v[3] - v[1]);
    int o[3] = {0, 1, 2};
    if(det < 0)
      std::swap(o[1], o[2]);
    for(int k = 0; k < 3; ++k)
    {
      t.x[k] = v[2 * o[k]];
      t.y[k] = v[2 * o[k] + 1];
    }
    return t;
  }
}

void SolutionTransfer::p1_moments(const Snapshot& s, const TFESpace2D& space,
                                  std::vector<double>& b, std::vector<double>& lo,
                                  std::vector<double>& hi)
{
  std::vector<std::vector<double>> B, L, H;
  p1_moments(std::vector<const Snapshot*>(1, &s), space, B, L, H);
  b.swap(B[0]);
  lo.swap(L[0]);
  hi.swap(H[0]);
}

void SolutionTransfer::p1_moments(const std::vector<const Snapshot*>& snaps,
                                  const TFESpace2D& space,
                                  std::vector<std::vector<double>>& b,
                                  std::vector<std::vector<double>>& lo,
                                  std::vector<std::vector<double>>& hi)
{
  if(snaps.empty())
    ErrThrow("SolutionTransfer::p1_moments: no snapshot");
  const Snapshot& s = *snaps[0];
  const int ns = snaps.size();
  const TCollection* coll = space.GetCollection();
  const int n_dof = space.get_n_dof();
  b.assign(ns, std::vector<double>(n_dof, 0.));
  lo.assign(ns, std::vector<double>(n_dof, 1e300));
  hi.assign(ns, std::vector<double>(n_dof, -1e300));
  for(const Snapshot* t : snaps)
  {
    if(t->vertices.size() != s.vertices.size())
      ErrThrow("SolutionTransfer::p1_moments: the snapshots belong to different meshes");
    for(const auto& val : t->values)
      if(val.size() != 3)
        ErrThrow("SolutionTransfer::p1_moments: the snapshot is not P1");
  }
  // bounding boxes and counter-clockwise polygons of the old cells
  const int n_old = s.vertices.size();
  std::vector<std::array<double, 4>> box(n_old);
  std::vector<Poly> old_poly(n_old);
  for(int c = 0; c < n_old; ++c)
  {
    const auto& w = s.vertices[c];
    box[c] = {std::min({w[0], w[2], w[4]}), std::max({w[0], w[2], w[4]}),
              std::min({w[1], w[3], w[5]}), std::max({w[1], w[3], w[5]})};
    old_poly[c] = ccw(w.data());
  }
  std::vector<int> mark(n_old, -1), cand;
  std::vector<double> cell_lo(ns), cell_hi(ns), acc(3 * ns);
  double v[6];
  for(int i = 0; i < coll->GetN_Cells(); ++i)
  {
    const TBaseCell* cell = coll->GetCell(i);
    if(cell->GetN_Vertices() != 3 || space.get_fe(i).GetN_DOF() != 3)
      ErrThrow("SolutionTransfer::p1_moments: P1 on triangles only");
    for(int k = 0; k < 3; ++k)
    {
      v[2 * k] = cell->GetVertex(k)->GetX();
      v[2 * k + 1] = cell->GetVertex(k)->GetY();
    }
    const int* DOF = space.GetGlobalDOF(i);
    const double area = 0.5 * std::abs((v[2] - v[0]) * (v[5] - v[1])
                                       - (v[4] - v[0]) * (v[3] - v[1]));
    const double bx0 = std::min({v[0], v[2], v[4]}), bx1 = std::max({v[0], v[2], v[4]});
    const double by0 = std::min({v[1], v[3], v[5]}), by1 = std::max({v[1], v[3], v[5]});
    const double tol = 1e-12 * std::max(bx1 - bx0, by1 - by0);
    // old cells registered in the buckets of the bounding box, with overlapping boxes
    int b0 = s.bucket_index(bx0, by0), b1 = s.bucket_index(bx1, by1);
    cand.clear();
    for(int j = b0 / s.nx; j <= b1 / s.nx; ++j)
      for(int k = b0 % s.nx; k <= b1 % s.nx; ++k)
        for(int c : s.buckets[j * s.nx + k])
          if(mark[c] != i)
          {
            mark[c] = i;
            if(box[c][0] < bx1 - tol && box[c][1] > bx0 + tol && box[c][2] < by1 - tol
               && box[c][3] > by0 + tol)
              cand.push_back(c);
          }
    std::fill(cell_lo.begin(), cell_lo.end(), 1e300);
    std::fill(cell_hi.begin(), cell_hi.end(), -1e300);
    std::fill(acc.begin(), acc.end(), 0.);
    double covered = 0.;
    const Poly new_poly = ccw(v);
    for(int c : cand)
    {
      const double* w = s.vertices[c].data();
      const Poly& T = old_poly[c];
      Poly P = new_poly;
      for(int e = 0; e < 3 && P.n > 0; ++e)
        clip(P, T.x[e], T.y[e], T.x[(e + 1) % 3], T.y[(e + 1) % 3]);
      if(P.n < 3)
        continue;
      // fan triangulation; edge-midpoint rule (exact for quadratics) on every triangle
      double a_poly = 0.;
      for(int k = 1; k + 1 < P.n; ++k)
      {
        double x0 = P.x[0], y0 = P.y[0], x1 = P.x[k], y1 = P.y[k], x2 = P.x[k + 1],
               y2 = P.y[k + 1];
        double a = 0.5 * std::abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0));
        if(a <= 0.)
          continue;
        a_poly += a;
        const double mx[3] = {0.5 * (x0 + x1), 0.5 * (x1 + x2), 0.5 * (x2 + x0)};
        const double my[3] = {0.5 * (y0 + y1), 0.5 * (y1 + y2), 0.5 * (y2 + y0)};
        for(int q = 0; q < 3; ++q)
        {
          double ln[3], lold[3];
          barycentric(v, mx[q], my[q], ln);
          barycentric(w, mx[q], my[q], lold);
          for(int t = 0; t < ns; ++t)
          {
            const auto& val = snaps[t]->values[c];
            double u = lold[0] * val[0] + lold[1] * val[1] + lold[2] * val[2];
            for(int l = 0; l < 3; ++l)
              acc[3 * t + l] += a / 3. * u * ln[l];
          }
        }
      }
      // the old cell counts for the bounds if the intersection has a positive area
      if(a_poly > 1e-12 * area)
      {
        covered += a_poly;
        for(int t = 0; t < ns; ++t)
          for(int l = 0; l < 3; ++l)
          {
            cell_lo[t] = std::min(cell_lo[t], snaps[t]->values[c][l]);
            cell_hi[t] = std::max(cell_hi[t], snaps[t]->values[c][l]);
          }
      }
    }
    if(std::abs(covered - area) > 1e-10 * area)
      Output::warn("SolutionTransfer::p1_moments", "cell ", i, ": the old mesh covers ",
                   covered / area, " of its area");
    for(int t = 0; t < ns; ++t)
      for(int l = 0; l < 3; ++l)
      {
        b[t][DOF[l]] += acc[3 * t + l];
        lo[t][DOF[l]] = std::min(lo[t][DOF[l]], cell_lo[t]);
        hi[t][DOF[l]] = std::max(hi[t][DOF[l]], cell_hi[t]);
      }
  }
}

void SolutionTransfer::apply(TFEVectFunct2D& u,
                             const std::vector<Snapshot>& snapshots)
{
  if((int) snapshots.size() != u.GetN_Components())
    ErrThrow("SolutionTransfer: wrong number of components");
  for(int c = 0; c < u.GetN_Components(); ++c)
  {
    auto comp = u.GetComponent(c);
    apply(*comp, snapshots[c]);
  }
}
#endif // __2D__
