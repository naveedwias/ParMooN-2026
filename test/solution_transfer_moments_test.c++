/**
 * Test of SolutionTransfer::p1_moments (exact moments b_i = int u_old phi_i of a P1 function of
 * the old mesh for the P1 basis of the new mesh, and the range of u_old on supp phi_i), the
 * basis of the conservative transfer of TimeConvectionDiffusion_AdaptiveAFC:
 *  1. refinement (with conforming closure): u_old lies in the new space, so b = M_new I u_old
 *     (I: the nodal interpolation of SolutionTransfer::apply), and I u_old lies in [lo, hi];
 *  2. coarsening: sum_i b_i = int u_old (conservation), and the lumped projection b_i / m_i lies
 *     in [lo_i, hi_i];
 *  3. several snapshots at once give the same moments as one at a time.
 * u_old: random nodal values on a mesh with 3 uniform and 1 local refinement.
 */
#include "BaseCell.h"
#include "Collection.h"
#include "Database.h"
#include "Domain.h"
#include "FEFunction2D.h"
#include "FESpace2D.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"
#include "SolutionTransfer.h"
#include "Vertex.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <iostream>
#include <random>

namespace
{
void neumann(int, double, BoundCond& cond)
{
  cond = NEUMANN;
}

void cell_geometry(const TBaseCell* cell, double* v, double& area)
{
  for(int k = 0; k < 3; ++k)
  {
    v[2 * k] = cell->GetVertex(k)->GetX();
    v[2 * k + 1] = cell->GetVertex(k)->GetY();
  }
  area = 0.5 * std::abs((v[2] - v[0]) * (v[5] - v[1]) - (v[4] - v[0]) * (v[3] - v[1]));
}

/// y = M x (P1 consistent mass matrix, element matrix area / 12 (1 + delta_kl))
std::vector<double> mass_times(const TFESpace2D& sp, const std::vector<double>& x)
{
  std::vector<double> y(sp.get_n_dof(), 0.0);
  const TCollection* coll = sp.GetCollection();
  double v[6], area;
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    cell_geometry(coll->GetCell(c), v, area);
    const int* D = sp.GetGlobalDOF(c);
    for(int k = 0; k < 3; ++k)
      for(int l = 0; l < 3; ++l)
        y[D[k]] += area / 12.0 * (k == l ? 2.0 : 1.0) * x[D[l]];
  }
  return y;
}

std::vector<double> lumped(const TFESpace2D& sp)
{
  std::vector<double> one(sp.get_n_dof(), 1.0);
  return mass_times(sp, one);
}

double integral(const TFESpace2D& sp, const std::vector<double>& x)
{
  std::vector<double> m = lumped(sp);
  double s = 0.0;
  for(size_t i = 0; i < x.size(); ++i)
    s += m[i] * x[i];
  return s;
}

/// b_i = int u_old phi_i by brute force: every new cell split into 4^5 triangles, edge-midpoint
/// rule, u_old evaluated by point location in the snapshot (not exact where u_old has a kink
/// inside a sub-triangle)
std::vector<double> brute_moments(const SolutionTransfer::Snapshot& s, const TFESpace2D& sp)
{
  std::vector<double> b(sp.get_n_dof(), 0.0);
  const TCollection* coll = sp.GetCollection();
  const int L = 32;  // 32 x 32 = 4^5 sub-triangles of each kind
  for(int c = 0; c < coll->GetN_Cells(); ++c)
  {
    double v[6], area;
    cell_geometry(coll->GetCell(c), v, area);
    const int* D = sp.GetGlobalDOF(c);
    auto add = [&](double x0, double y0, double x1, double y1, double x2, double y2) {
      // reference coordinates -> physical; the barycentric coordinates are the reference ones
      double mx[3] = {0.5 * (x0 + x1), 0.5 * (x1 + x2), 0.5 * (x2 + x0)};
      double my[3] = {0.5 * (y0 + y1), 0.5 * (y1 + y2), 0.5 * (y2 + y0)};
      double w = area / (L * L) / 3.0;
      for(int q = 0; q < 3; ++q)
      {
        double l[3] = {1 - mx[q] - my[q], mx[q], my[q]};
        double X = v[0] + mx[q] * (v[2] - v[0]) + my[q] * (v[4] - v[0]);
        double Y = v[1] + mx[q] * (v[3] - v[1]) + my[q] * (v[5] - v[1]);
        double u = s.evaluate(X, Y);
        for(int k = 0; k < 3; ++k)
          b[D[k]] += w * u * l[k];
      }
    };
    for(int i = 0; i < L; ++i)
      for(int j = 0; i + j < L; ++j)
      {
        double h = 1.0 / L, x = i * h, y = j * h;
        add(x, y, x + h, y, x, y + h);
        if(i + j + 1 < L)
          add(x + h, y, x + h, y + h, x, y + h);
      }
  }
  return b;
}

void check(bool ok, const std::string& what, double value)
{
  std::cout << (ok ? "  ok    " : "  FAIL  ") << what << ": " << value << std::endl;
  if(!ok)
    ErrThrow("solution_transfer_moments_test: ", what);
}
} // namespace

int main(int, char**)
{
  parmoon::parmoon_initialize();
  ParameterDatabase db = ParameterDatabase::parmoon_default_database();
  db.merge(TDomain::default_domain_parameters(), true);
  db["boundary_file"].set<std::string>("Default_UnitSquare", false);
  db["geo_file"].set<std::string>("TwoTriangles", false);
  db["refinement_n_initial_steps"] = 3;
  db["conforming_closure"] = true;
  TDomain domain(db);
  domain.refine_and_get_hierarchy_of_collections(db);
  const int level = 3;

  // refine the cells with centre x < 0.4, then once more around (0.3, 0.3)
  for(int pass = 0; pass < 2; ++pass)
  {
    TCollection* coll = domain.GetCollection(It_Finest, 0);
    std::vector<bool> refine(coll->GetN_Cells(), false), coarsen(coll->GetN_Cells(), false);
    for(int c = 0; c < coll->GetN_Cells(); ++c)
    {
      double v[6], a;
      cell_geometry(coll->GetCell(c), v, a);
      double cx = (v[0] + v[2] + v[4]) / 3, cy = (v[1] + v[3] + v[5]) / 3;
      refine[c] = pass == 0 ? cx < 0.4 : std::hypot(cx - 0.3, cy - 0.3) < 0.15;
    }
    domain.RefineAndCoarsen(refine, coarsen, level);
  }

  std::mt19937 gen(7);
  std::uniform_real_distribution<double> dist(-1.0, 2.0);

  // ---- 1. refinement and the closure -----------------------------------------------------------
  {
    auto sp_old = std::make_shared<TFESpace2D>(domain.GetCollection(It_Finest, 0), "u",
                                               neumann, 1);
    const int n_old = sp_old->get_n_dof();
    std::vector<double> u(n_old), u2(n_old), ul(n_old);
    for(auto& x : u)
      x = dist(gen);
    for(auto& x : u2)
      x = dist(gen);
    for(int i = 0; i < n_old; ++i)
    {
      double x, y;
      sp_old->GetDOFPosition(i, x, y);
      ul[i] = 1.0 + 2.0 * x - 3.0 * y;
    }
    TFEFunction2D f(sp_old, "u", u.data()), f2(sp_old, "u2", u2.data()), fl(sp_old, "ul", ul.data());
    SolutionTransfer::Snapshot s = SolutionTransfer::record(f), s2 = SolutionTransfer::record(f2),
                               sl = SolutionTransfer::record(fl);
    const double mass_old = integral(*sp_old, u);

    TCollection* coll = domain.GetCollection(It_Finest, 0);
    std::vector<bool> refine(coll->GetN_Cells(), false), coarsen(coll->GetN_Cells(), false);
    for(int c = 0; c < coll->GetN_Cells(); c += 3)
      refine[c] = true;
    domain.RefineAndCoarsen(refine, coarsen, level);
    auto spp = std::make_shared<TFESpace2D>(domain.GetCollection(It_Finest, 0), "u", neumann, 1);
    const TFESpace2D& sp = *spp;
    const int n = sp.get_n_dof();
    std::cout << "refinement: " << n_old << " -> " << n << " dofs" << std::endl;
    std::vector<double> b, lo, hi;
    SolutionTransfer::p1_moments(s, sp, b, lo, hi);

    // (a) a linear function lies in every P1 space: b = M I u exactly
    {
      std::vector<double> bl, l1, h1, w(n, 0.0);
      SolutionTransfer::p1_moments(sl, sp, bl, l1, h1);
      TFEFunction2D g(spp, "w", w.data());
      SolutionTransfer::apply(g, sl);
      std::vector<double> Mw = mass_times(sp, w);
      double err = 0.0, bmax = 0.0;
      for(int i = 0; i < n; ++i)
      {
        err = std::max(err, std::abs(bl[i] - Mw[i]));
        bmax = std::max(bmax, std::abs(bl[i]));
      }
      check(err <= 1e-13 * bmax, "linear u: max |b - M I u| / max |b|", err / bmax);
    }
    // (b) random P1 data: against brute-force quadrature, conservation
    {
      std::vector<double> bb = brute_moments(s, sp);
      double err = 0.0, bmax = 0.0, sum = 0.0;
      for(int i = 0; i < n; ++i)
      {
        err = std::max(err, std::abs(b[i] - bb[i]));
        bmax = std::max(bmax, std::abs(b[i]));
        sum += b[i];
      }
      check(err <= 2e-3 * bmax, "random u: max |b - b_brute| / max |b|", err / bmax);
      check(std::abs(sum - mass_old) <= 1e-13, "|sum b - int u_old|", std::abs(sum - mass_old));
    }
    // (c) the interpolant lies in [lo, hi]
    {
      std::vector<double> w(n, 0.0);
      TFEFunction2D g(spp, "w", w.data());
      SolutionTransfer::apply(g, s);
      double viol = 0.0;
      for(int i = 0; i < n; ++i)
        viol = std::max(viol, std::max(lo[i] - w[i], w[i] - hi[i]));
      check(viol <= 1e-14, "bound violation of I u_old", viol);
    }

    // ---- 3. several snapshots at once ----------------------------------------------------------
    std::vector<std::vector<double>> B, L, H;
    SolutionTransfer::p1_moments({&s, &s2}, sp, B, L, H);
    std::vector<double> b2, lo2, hi2;
    SolutionTransfer::p1_moments(s2, sp, b2, lo2, hi2);
    double d = 0.0;
    for(int i = 0; i < sp.get_n_dof(); ++i)
      d = std::max(d, std::max(std::max(std::abs(B[0][i] - b[i]), std::abs(B[1][i] - b2[i])),
                               std::max(std::abs(L[1][i] - lo2[i]), std::abs(H[1][i] - hi2[i]))));
    check(d == 0.0, "two snapshots at once vs one at a time", d);
  }

  // ---- 2. coarsening: conservation and bounds of the lumped projection -----------------------
  {
    auto sp_old = std::make_shared<TFESpace2D>(domain.GetCollection(It_Finest, 0), "u",
                                               neumann, 1);
    std::vector<double> u(sp_old->get_n_dof());
    for(auto& x : u)
      x = dist(gen);
    TFEFunction2D f(sp_old, "u", u.data());
    SolutionTransfer::Snapshot s = SolutionTransfer::record(f);
    const double mass_old = integral(*sp_old, u);
    TCollection* coll = domain.GetCollection(It_Finest, 0);
    std::vector<bool> refine(coll->GetN_Cells(), false), coarsen(coll->GetN_Cells(), true);
    int n_deref = domain.RefineAndCoarsen(refine, coarsen, level);
    TFESpace2D sp(domain.GetCollection(It_Finest, 0), "u", neumann, 1);
    std::vector<double> b, lo, hi;
    SolutionTransfer::p1_moments(s, sp, b, lo, hi);
    std::vector<double> m = lumped(sp);
    double sum = 0.0, viol = 0.0;
    for(int i = 0; i < sp.get_n_dof(); ++i)
    {
      sum += b[i];
      viol = std::max(viol, std::max(lo[i] - b[i] / m[i], b[i] / m[i] - hi[i]));
    }
    std::cout << "coarsening: " << n_deref << " parents derefined, " << sp_old->get_n_dof()
              << " -> " << sp.get_n_dof() << " dofs" << std::endl;
    check(n_deref > 0, "derefined parents", n_deref);
    check(std::abs(sum - mass_old) <= 1e-13, "|sum b - int u_old|", std::abs(sum - mass_old));
    check(viol <= 1e-13, "bound violation of the lumped projection", viol);
  }
  std::cout << "solution_transfer_moments_test: passed" << std::endl;
  parmoon::parmoon_finalize();
  return 0;
}
