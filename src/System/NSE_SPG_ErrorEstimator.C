// =============================================================================
// Implementation of NSE_SPG_ErrorEstimator.h, see the header for the formulas.
// =============================================================================
#ifdef __2D__
#include "NSE_SPG_ErrorEstimator.h"
#include <fstream>
#include <iomanip>
#include "NSE_local_assembling_routines.h"
#include "BaseCell.h"
#include "BoundEdge.h"
#include "Collection.h"
#include "Database.h"
#include "FEDatabase.h"
#include "FESpace2D.h"
#include "Joint.h"
#include "QuadratureFormulaDatabase.h"
#include "RefDesc.h"
#include "ShapeDesc.h"
#include "Vertex.h"
#include "Point.h"
#include "MooNMD_Io.h"
#include <algorithm>
#include <cmath>
#include <vector>
#include <map>

namespace
{
  // derivatives needed in the mesh cells: velocity and pressure
  const std::vector<MultiIndex2D> derivatives_u {MultiIndex2D::D00,
                                                 MultiIndex2D::D10,
                                                 MultiIndex2D::D01,
                                                 MultiIndex2D::D20,
                                                 MultiIndex2D::D02};
  const std::vector<MultiIndex2D> derivatives_p {MultiIndex2D::D00,
                                                 MultiIndex2D::D10,
                                                 MultiIndex2D::D01};
  constexpr int max_n_coeffs = 20;


  // descend from cell to the leaf (cell without children) containing point q
  const TBaseCell* leaf_containing(const TBaseCell* c, parmoon::Point q)
  {
    while(c->ExistChildren())
    {
      const TBaseCell* next = nullptr;
      for(int i = 0; i < c->GetN_Children(); ++i)
      {
        if(c->GetChild(i)->PointInCell(q))
        {
          next = c->GetChild(i);
          break;
        }
      }
      if(next == nullptr)
        return nullptr;
      c = next;
    }
    return c;
  }

  // Find the finest-level cell on the other side of an edge of 'cell' with
  // midpoint (xm,ym) and outer unit normal (nx,ny), when the joint of the
  // edge is still attached to an ancestor of 'cell' (this happens for the
  // bisection refinements used in the conforming closure, where a child keeps
  // a whole edge of its parent). The search walks up the cell tree and tests a
  // point slightly outside the edge.
  const TBaseCell* find_leaf_neighbour(const TBaseCell* cell, double xm,
                                       double ym, double nx, double ny,
                                       double hE)
  {
    parmoon::Point q(xm + 1e-3*hE*nx, ym + 1e-3*hE*ny);
    const TBaseCell* p = cell->GetParent();
    while(p != nullptr)
    {
      for(int e = 0; e < p->GetN_Edges(); ++e)
      {
        const TBaseCell* n = p->GetJoint(e)->GetNeighbour(p);
        if(n != nullptr && n->PointInCell(q))
          return leaf_containing(n, q);
      }
      p = p->GetParent();
    }
    return nullptr;
  }

  /// key of an edge independent of its orientation (vertex coordinates of
  /// neighbouring cells are bit-identical in a conforming collection)
  inline std::array<double, 4> edge_key(double xa, double ya, double xb,
                                        double yb)
  {
    if(std::make_pair(xa, ya) > std::make_pair(xb, yb))
      return {{xb, yb, xa, ya}};
    return {{xa, ya, xb, yb}};
  }

  inline double min_positive(double a, double b)
  {
    // minimum where a non-positive (or infinite) argument means "not available"
    bool a_ok = (a > 0. && std::isfinite(a));
    bool b_ok = (b > 0. && std::isfinite(b));
    if(a_ok && b_ok) return std::min(a, b);
    if(a_ok) return a;
    if(b_ok) return b;
    return 0.;
  }
}

ParameterDatabase NSE_SPG_ErrorEstimator::default_spg_estimator_database()
{
  ParameterDatabase db("default SUPG/PSPG/grad-div estimator database");
  db.add("spg_delta0", 0.5, "SUPG/PSPG parameter delta_0, see LocalAssembling",
         0., 100.);
  db.add("spg_mu0", 0.5, "grad-div parameter mu_0, see LocalAssembling",
         0., 100.);
  db.add("spg_estimator_sigma0", 0.,
         "lower bound sigma_0 of the reaction coefficient used in the minima of "
         "eta_{K,res} and eta_F; 0 means that the corresponding terms are "
         "dropped.", 0., 1.e10);
  db.add("problem_type", 3u, "3: Oseen (linear), 5: Navier-Stokes", 0u, 10u);
  db.add("spg_error_quad_degree", 19, "polynomial degree of the quadrature "
         "used for the exact error (solutions with layers need a high degree)",
         1, 19);
  // generic constants (for fitting them; the defaults reproduce the paper)
  const char* terms[5] = {"res", "div", "F", "delta", "mu"};
  for(const char* s : terms)
    db.add(std::string("spg_C_") + s, 1.,
           std::string("multiplier of the whole term eta_") + s
           + "^2 of the estimator (Theorem 1: 1)", 0., 1.e10);
  const char* inner[5] = {"res", "delta", "div", "F", "mu"};
  for(const char* s : inner)
    db.add(std::string("spg_c_") + s, -1.,
           std::string("inner constant of eta_") + s + " (40 in min{.., 40 "
           "delta_K} for res, 40 delta_K for delta, 160 max delta for div, "
           "40/|b|^2 for F, 40 d mu^2/delta^alpha for mu; transient 320, 160, "
           "640, 320, 320); <= 0: the value of the paper", -1., 1.e10);
  db.add("spg_hypothesis_terms", false, "compute the interpolation-error "
         "terms of Hypothesis 1 and of the bound (30) with the nodal "
         "interpolant of the exact solution (Fig. 5 of the paper); needs an "
         "exact solution");
  db.add("spg_div_local", false, "experimental: use the local delta_K instead "
         "of max_K delta_K in eta_{K,div} (equal order: c_div delta_K, inf-sup "
         "stable: c_div delta_K/h_K^2); false reproduces Theorem 1. Not covered "
         "by the reliability proof of the paper.");
  db.add("spg_facet_convective_branch", true, "use the branch c_F/|b|_F^2 "
         "in the weight of eta_F (needs hypothesis (24) of the paper); false: "
         "only the branch of h_K/nu type, which the paper proves without a "
         "hypothesis. true reproduces Theorem 1.");
  db.add("spg_nn_model", "", "if not empty: file with learned per-cell "
         "constants c_i(x_K) of the five terms (written by scripts/"
         "navier_stokes/steady/spg_nn/export_model.py); the constants then "
         "replace 'spg_C_*' in the estimate and in the marking. Needs "
         "spg_div_local: true, all spg_C_* = 1 and the inner constants of the "
         "paper (the setting the constants were learned in); steady Oseen "
         "only. Not covered by the reliability proof of the paper.");
  return db;
}

NSE_SPG_ErrorEstimator::NSE_SPG_ErrorEstimator(const ParameterDatabase& param_db)
 : ErrorEstimator<2>(param_db), eta_res(0.), eta_div(0.), eta_F(0.),
   eta_delta(0.), eta_mu(0.), error_spg(0.), error_parts{{0.,0.,0.,0.,0.}},
   div_uh(0.), h_max(0.), delta_max(0.)
{
  auto local_db = default_spg_estimator_database();
  local_db.merge(param_db, false);
  delta0 = local_db["spg_delta0"];
  mu0 = local_db["spg_mu0"];
  sigma0 = local_db["spg_estimator_sigma0"];
  error_quad_degree = local_db["spg_error_quad_degree"];
  C_out = {{local_db["spg_C_res"], local_db["spg_C_div"], local_db["spg_C_F"],
            local_db["spg_C_delta"], local_db["spg_C_mu"]}};
  div_local = local_db["spg_div_local"];
  hyp_enabled = local_db["spg_hypothesis_terms"];
  facet_convective_branch = local_db["spg_facet_convective_branch"];
  c_in = {{local_db["spg_c_res"], local_db["spg_c_delta"], local_db["spg_c_div"],
           local_db["spg_c_F"], local_db["spg_c_mu"]}};
  is_nse = local_db["problem_type"].is(5);
  std::string nn_file = local_db["spg_nn_model"];
  if(!nn_file.empty())
  {
    if(!div_local)
      ErrThrow("spg_nn_model needs spg_div_local: true");
    if(!facet_convective_branch)
      ErrThrow("spg_nn_model needs spg_facet_convective_branch: true");
    for(int i = 0; i < 5; ++i)
      if(C_out[i] != 1. || c_in[i] > 0.)
        ErrThrow("spg_nn_model needs spg_C_* = 1 and spg_c_* <= 0");
    if(is_nse)
      ErrThrow("spg_nn_model: only for the Oseen problem (problem_type 3)");
    int vs = TDatabase::ParamDB->VELOCITY_SPACE;
    if(vs < 1 || vs > 3)
      ErrThrow("spg_nn_model: learned for VELOCITY_SPACE 1, 2, 3 only, not ", vs);
    nn_velocity_degree = vs;
    read_nn_model(nn_file);
  }
  equal_order = (TDatabase::ParamDB->VELOCITY_SPACE
                 == TDatabase::ParamDB->PRESSURE_SPACE);
  has_exact_solution = false;
  if(is_nse)
    sigma0 = 0.; // Section 5
}

void NSE_SPG_ErrorEstimator::read_nn_model(const std::string& file)
{
  // format of spg_nn/export_model.py:
  //   spg_nn_model 1
  //   name <name>
  //   n_features 13
  //   mean <13 numbers>
  //   std <13 numbers>
  //   logc_clip <min> <max>
  //   n_layers <L>
  //   L times: layer <n_out> <n_in> <tanh 0/1>, then n_out*n_in weights
  //            (row-major) and n_out biases
  std::ifstream in(file);
  if(!in)
    ErrThrow("spg_nn_model: cannot open ", file);
  auto expect = [&](const std::string& key)
  {
    std::string w;
    if(!(in >> w) || w != key)
      ErrThrow("spg_nn_model: ", file, ": expected '", key, "', read '", w, "'");
  };
  int version = 0, nf = 0, nl = 0;
  expect("spg_nn_model");
  in >> version;
  if(version != 1)
    ErrThrow("spg_nn_model: unknown version ", version);
  expect("name");
  in >> nn_name;
  expect("n_features");
  in >> nf;
  if(nf != 13)
    ErrThrow("spg_nn_model: 13 features expected, file has ", nf);
  nn_mean.assign(nf, 0.);
  nn_std.assign(nf, 1.);
  expect("mean");
  for(auto& v : nn_mean) in >> v;
  expect("std");
  for(auto& v : nn_std) in >> v;
  expect("logc_clip");
  in >> nn_logc_min >> nn_logc_max;
  expect("n_layers");
  in >> nl;
  nn_layers.assign(nl, NNLayer());
  int n_prev = nf;
  for(auto& L : nn_layers)
  {
    int t = 0;
    expect("layer");
    in >> L.n_out >> L.n_in >> t;
    if(L.n_in != n_prev || L.n_out <= 0)
      ErrThrow("spg_nn_model: inconsistent layer sizes in ", file);
    L.tanh_after = (t != 0);
    L.W.assign(L.n_out*L.n_in, 0.);
    L.b.assign(L.n_out, 0.);
    for(auto& v : L.W) in >> v;
    for(auto& v : L.b) in >> v;
    n_prev = L.n_out;
  }
  if(!in || n_prev != 5)
    ErrThrow("spg_nn_model: ", file, " is incomplete or has not 5 outputs");
  nn_enabled = true;
  Output::print("NSE_SPG_ErrorEstimator: learned constants '", nn_name,
                "' from ", file, " (", nl, " layers)");
}

std::array<double, 5> NSE_SPG_ErrorEstimator::nn_constants(
  const std::array<double, 13>& x) const
{
  std::vector<double> a(x.begin(), x.end()), z;
  for(int i = 0; i < 13; ++i)
    a[i] = (a[i] - nn_mean[i]) / nn_std[i];
  for(const auto& L : nn_layers)
  {
    z.assign(L.n_out, 0.);
    for(int r = 0; r < L.n_out; ++r)
    {
      double s = L.b[r];
      for(int c = 0; c < L.n_in; ++c)
        s += L.W[r*L.n_in + c] * a[c];
      z[r] = L.tanh_after ? std::tanh(s) : s;
    }
    a.swap(z);
  }
  std::array<double, 5> c;
  for(int i = 0; i < 5; ++i)
    c[i] = std::exp(std::min(std::max(a[i], nn_logc_min), nn_logc_max));
  return c;
}

double NSE_SPG_ErrorEstimator::get_effectivity_index() const
{
  if(!has_exact_solution || error_spg <= 0.)
    return 0.;
  return this->estimated_global_error / error_spg;
}

void NSE_SPG_ErrorEstimator::estimate(const Example_NSE2D& ex,
                                      const TFEVectFunct2D& u,
                                      const TFEFunction2D& p)
{
  const TCollection* coll = u.GetFESpace2D()->GetCollection();
  this->currentCollection = coll;
  const int n_cells = coll->GetN_Cells();
  this->eta_K.assign(n_cells, 0.);
  this->error_K.clear();
  this->maximal_local_error = 0.;
  this->estimated_global_error = 0.;

  const TFESpace2D* fe_space_u = u.GetFESpace2D().get();
  const TFESpace2D* fe_space_p = p.GetFESpace2D().get();
  const double* values_u = u.GetValues();
  const double* values_p = p.GetValues();
  const int length_u = u.GetLength();
  auto u1 = u.GetComponent(0);
  auto u2 = u.GetComponent(1);

  const double nu = ex.get_nu();
  has_exact_solution = (ex.get_exact().size() >= 3 && ex.get_exact(0) != nullptr
                        && ex.get_exact(2) != nullptr);
  auto coeff_fct = ex.get_coeffs();
  if(!coeff_fct)
    ErrThrow("NSE_SPG_ErrorEstimator: the example has no coefficient function");
  // the index of each cell in the collection is needed to evaluate on neighbours
  coll->mark_all_cells();
  for(int i = 0; i < n_cells; ++i)
    coll->GetCell(i)->SetClipBoard(i);

  // ---------------------------------------------------------------------------
  // first pass: h = max h_K, max_K delta_K
  // ---------------------------------------------------------------------------
  h_max = 0.;
  delta_max = 0.;
  for(int i = 0; i < n_cells; ++i)
  {
    double hK = coll->GetCell(i)->GetDiameter();
    double dK, mK;
    // delta_K, mu_K with the cell size the assembly uses (CELL_MEASURE)
    compute_SPG_parameters(
      coll->GetCell(i)->Get_hK(TDatabase::ParamDB->CELL_MEASURE), nu, delta0,
      mu0, equal_order, dK, mK);
    h_max = std::max(h_max, hK);
    delta_max = std::max(delta_max, dK);
  }
  const int alpha = (nu < h_max && equal_order) ? 1 : 0;   // (23)
  // constants of the steady bound (Afzal, Ahmed, John 2026, Theorem 1) and
  // of the transient bound (adaptive SUPG/PSPG/grad-div for time-dependent
  // Navier-Stokes), respectively
  // (parameters 'spg_c_*' > 0 replace them; 'spg_C_*' multiply whole terms)
  const double c_res = (c_in[0] > 0.) ? c_in[0] : (transient ? 320. : 40.);
  const double c_delta = (c_in[1] > 0.) ? c_in[1] : (transient ? 160. : 40.);
  const double c_div = (c_in[2] > 0.) ? c_in[2] : (transient ? 640. : 160.);
  const double c_F = (c_in[3] > 0.) ? c_in[3] : (transient ? 320. : 40.);
  const double c_mu = (c_in[4] > 0.) ? c_in[4] : (transient ? 320. : 40.);
  const double C_res = C_out[0], C_div = C_out[1], C_F = C_out[2],
               C_delta = C_out[3], C_mu = C_out[4];
  cell_rows.clear();
  facet_rows.clear();
  rec_c[0] = c_res; rec_c[1] = c_delta; rec_c[2] = c_div; rec_c[3] = c_F;
  rec_c[4] = c_mu;
  rec_alpha = alpha;
  rec_nu = nu;
  if(nn_enabled && transient)
    ErrThrow("spg_nn_model: the constants were learned for the steady problem");
  const double sigma_0 = transient ? 0. : sigma0;
  const double div_factor = equal_order ? c_div*delta_max
                                        : c_div*delta_max/(h_max*h_max);
  const double dim = 2.;
  const double* values_dt = (time_derivative != nullptr)
                            ? time_derivative->GetValues() : nullptr;
  if(time_derivative != nullptr
     && time_derivative->GetFESpace2D() != u.GetFESpace2D())
    ErrThrow("NSE_SPG_ErrorEstimator: the time derivative must live in the "
             "velocity space");
  std::vector<double> dt1(MaxN_QuadPoints_2D), dt2(MaxN_QuadPoints_2D);

  // ---------------------------------------------------------------------------
  // storage for values at quadrature points
  // ---------------------------------------------------------------------------
  std::vector<double> coeff_storage(MaxN_QuadPoints_2D * max_n_coeffs);
  std::vector<double*> coeffs(MaxN_QuadPoints_2D);
  for(int j = 0; j < MaxN_QuadPoints_2D; ++j)
    coeffs[j] = &coeff_storage[j * max_n_coeffs];
  // [quad point][derivative] for u1, u2, p
  std::vector<std::array<double, 5>> du1(MaxN_QuadPoints_2D), du2(MaxN_QuadPoints_2D);
  std::vector<std::array<double, 3>> dp(MaxN_QuadPoints_2D);
  std::vector<double> FEFunctValues;

  // 1D quadrature on the edges
  int degree_edges = 2 * std::max(fe_space_u->get_fe(0).GetBaseFunct()->GetPolynomialDegree(),
                                  fe_space_p->get_fe(0).GetBaseFunct()->GetPolynomialDegree()) + 2;
  const TQuadFormula* qf1d = QuadratureFormulaDatabase::qf_from_degree(
      degree_edges, BFRefElements::BFUnitLine);
  int n_points_1d;
  const double *weights_1d, *zeta_1d;
  qf1d->GetFormulaData(n_points_1d, weights_1d, zeta_1d);
  std::vector<double> X1d(n_points_1d), Y1d(n_points_1d);

  // high order quadrature on the reference triangle for the exact error
  int err_degree = error_quad_degree;
  const TQuadFormula* qf_err = QuadratureFormulaDatabase::qf_from_degree(
      err_degree, BFRefElements::BFUnitTriangle);
  int n_err_points;
  const double *w_err, *xi_err, *eta_err;
  qf_err->GetFormulaData(n_err_points, w_err, xi_err, eta_err);

  TQuadFormula qf_ref(QuadratureFormula_type::BaryCenterTria); // dummy type
  TQuadFormula qf_orig(qf_ref);
  bool needs_second_derivatives[2] = {true, false};

  // nodal interpolants of the exact solution (Hypothesis 1, Fig. 5)
  const bool hyp = hyp_enabled && has_exact_solution;
  const int length_p = p.GetLength();
  std::vector<double> iu1v(hyp ? length_u : 0), iu2v(hyp ? length_u : 0),
                      ipv(hyp ? length_p : 0);
  std::unique_ptr<TFEFunction2D> Iu1, Iu2, Ip;
  if(hyp)
  {
    Iu1.reset(new TFEFunction2D(u.GetFESpace2D(), "Iu1", iu1v.data()));
    Iu2.reset(new TFEFunction2D(u.GetFESpace2D(), "Iu2", iu2v.data()));
    Ip.reset(new TFEFunction2D(p.GetFESpace2D(), "Ip", ipv.data()));
    Iu1->Interpolate(ex.get_exact(0));
    Iu2->Interpolate(ex.get_exact(1));
    Ip->Interpolate(ex.get_exact(2));
  }
  hyp_terms.fill(0.);
  // delta_K-weighted pressure interpolation sums (weighted hypotheses of the
  // local estimate): w = 1/delta_K and w = h_K^2/delta_K; [0] int w|p-Ip|^2,
  // [1] int w (p-Ip), [2] int w
  std::array<double,3> wsum_eo{}, wsum_th{};
  double max_d_h2 = 0.;

  double sum_res = 0., sum_div = 0., sum_F = 0., sum_delta = 0., sum_mu = 0.;
  double sum_div_uh = 0.;
  error_parts = {{0., 0., 0., 0., 0.}};

  // ---------------------------------------------------------------------------
  // second pass: local contributions
  // ---------------------------------------------------------------------------
  // neighbours across interior edges by geometric edge matching: the cell
  // tree search below relies on TGridCell::PointInCell, whose tolerances are
  // absolute (1e-4 around vertices) and select wrong cells once h_K <~ 1e-4
  std::map<std::array<double, 4>, std::array<int, 2>> edge_cells;
  {
    for(int i = 0; i < n_cells; ++i)
    {
      const TBaseCell* c = coll->GetCell(i);
      const int ne = c->GetN_Edges();
      const int* ev;
      c->GetRefDesc()->GetShapeDesc()->GetEdgeVertex(ev);
      for(int e = 0; e < ne; ++e)
      {
        const TVertex* a0 = c->GetVertex(ev[2*e]);
        const TVertex* a1 = c->GetVertex(ev[2*e+1]);
        auto k = edge_key(a0->GetX(), a0->GetY(), a1->GetX(), a1->GetY());
        auto it = edge_cells.find(k);
        if(it == edge_cells.end())
          edge_cells[k] = {{i, -1}};
        else
          it->second[1] = i;
      }
    }
  }

  for(int cellIdx = 0; cellIdx < n_cells; ++cellIdx)
  {
    TBaseCell* cell = coll->GetCell(cellIdx);
    // h_K of the estimator: the diameter (theory); delta_K, mu_K: with the
    // cell size the assembly uses (TDatabase::ParamDB->CELL_MEASURE)
    const double hK = cell->GetDiameter();
    double deltaK, muK;
    compute_SPG_parameters(cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE), nu,
                           delta0, mu0, equal_order, deltaK, muK);

    const FiniteElement& fe_u = fe_space_u->get_fe(cellIdx);
    const FiniteElement& fe_p = fe_space_p->get_fe(cellIdx);
    std::vector<const FiniteElement*> used_fe {&fe_u, &fe_p};
    // in case of equal order spaces the pressure element is a duplicate and
    // removed in GetOrig, the second derivatives are then taken from the first
    ReferenceTransformation_type ref_trans = FEDatabase::GetOrig(
      used_fe, coll, cell, needs_second_derivatives, qf_ref, qf_orig);
    (void) ref_trans;
    int N_Points;
    const double *weights, *X, *Y;
    qf_orig.GetFormulaData(N_Points, weights, X, Y);

    // velocity values and derivatives
    {
      const BaseFunctions* bf = fe_u.GetBaseFunct();
      int n_dof = fe_u.GetN_DOF();
      const int* DOF = fe_space_u->GetGlobalDOF(cellIdx);
      FEFunctValues.resize(2 * n_dof);
      for(int l = 0; l < n_dof; ++l)
      {
        FEFunctValues[l] = values_u[DOF[l]];
        FEFunctValues[l + n_dof] = values_u[DOF[l] + length_u];
      }
      for(size_t k = 0; k < derivatives_u.size(); ++k)
      {
        double** Orig = FEDatabase::GetOrigElementValues(*bf, derivatives_u[k]);
        for(int j = 0; j < N_Points; ++j)
        {
          double v1 = 0., v2 = 0.;
          for(int l = 0; l < n_dof; ++l)
          {
            v1 += FEFunctValues[l] * Orig[j][l];
            v2 += FEFunctValues[l + n_dof] * Orig[j][l];
          }
          du1[j][k] = v1;
          du2[j][k] = v2;
        }
      }
    }
    // ||Lap(u - I_h u)||^2_K at the FE quadrature points (second derivatives)
    double iu_lap = 0.;
    if(hyp)
    {
      const BaseFunctions* bf = fe_u.GetBaseFunct();
      int n_dof = fe_u.GetN_DOF();
      const int* DOF = fe_space_u->GetGlobalDOF(cellIdx);
      double** O20 = FEDatabase::GetOrigElementValues(*bf, MultiIndex2D::D20);
      double** O02 = FEDatabase::GetOrigElementValues(*bf, MultiIndex2D::D02);
      for(int j = 0; j < N_Points; ++j)
      {
        double l1 = 0., l2 = 0.;
        for(int l = 0; l < n_dof; ++l)
        {
          l1 += iu1v[DOF[l]] * (O20[j][l] + O02[j][l]);
          l2 += iu2v[DOF[l]] * (O20[j][l] + O02[j][l]);
        }
        double e1[10], e2[10];
        ex.get_exact(0)(X[j], Y[j], e1);
        ex.get_exact(1)(X[j], Y[j], e2);
        iu_lap += weights[j] * ((e1[3]-l1)*(e1[3]-l1) + (e2[3]-l2)*(e2[3]-l2));
      }
    }
    // time derivative of the velocity (transient Navier-Stokes)
    if(values_dt != nullptr)
    {
      const BaseFunctions* bf = fe_u.GetBaseFunct();
      int n_dof = fe_u.GetN_DOF();
      const int* DOF = fe_space_u->GetGlobalDOF(cellIdx);
      double** Orig = FEDatabase::GetOrigElementValues(*bf, MultiIndex2D::D00);
      for(int j = 0; j < N_Points; ++j)
      {
        double v1 = 0., v2 = 0.;
        for(int l = 0; l < n_dof; ++l)
        {
          v1 += values_dt[DOF[l]] * Orig[j][l];
          v2 += values_dt[DOF[l] + length_u] * Orig[j][l];
        }
        dt1[j] = v1;
        dt2[j] = v2;
      }
    }
    // pressure values and derivatives
    {
      const BaseFunctions* bf = fe_p.GetBaseFunct();
      int n_dof = fe_p.GetN_DOF();
      const int* DOF = fe_space_p->GetGlobalDOF(cellIdx);
      FEFunctValues.resize(n_dof);
      for(int l = 0; l < n_dof; ++l)
        FEFunctValues[l] = values_p[DOF[l]];
      for(size_t k = 0; k < derivatives_p.size(); ++k)
      {
        double** Orig = FEDatabase::GetOrigElementValues(*bf, derivatives_p[k]);
        for(int j = 0; j < N_Points; ++j)
        {
          double v = 0.;
          for(int l = 0; l < n_dof; ++l)
            v += FEFunctValues[l] * Orig[j][l];
          dp[j][k] = v;
        }
      }
    }
    // coefficients
    coeff_fct(N_Points, X, Y, nullptr, coeffs.data());

    // -------------------------------------------------------------------------
    // mesh cell terms
    // -------------------------------------------------------------------------
    double res_K = 0.;    // ||r_K||^2_K
    double divu_K = 0.;   // ||div u_h||^2_K
    double err_grad = 0., err_sigma = 0., err_div = 0., err_supg = 0., err_p = 0.;
    // interpolation errors on this cell (Hypothesis 1)
    double iu_l2 = 0., iu_grad = 0., iu_bgrad = 0., iu_supg = 0., ip_l2 = 0.;
    double ip_int = 0., area_K = 0.; // int_K (p - I p), |K| (mean correction)
    double iu_div = 0.;              // ||div(u - I u)||^2_K
    double b_max_K = 0., sigma_max_K = 0.; // only recorded
    for(int j = 0; j < N_Points; ++j)
    {
      const double w = weights[j];
      const double* c = coeffs[j];
      double f1 = c[1], f2 = c[2];
      if(values_dt != nullptr)
      {
        f1 -= dt1[j];
        f2 -= dt2[j];
      }
      double b1, b2, sigma;
      if(is_nse)
      {
        b1 = du1[j][0];
        b2 = du2[j][0];
        sigma = 0.;
      }
      else
      {
        b1 = c[4];
        b2 = c[5];
        sigma = c[6];
      }
      // r_K = f + nu Lap u_h - (b.grad)u_h - sigma u_h - grad p_h, (18)/(40)
      double r1 = f1 + nu*(du1[j][3] + du1[j][4]) - (b1*du1[j][1] + b2*du1[j][2])
                  - sigma*du1[j][0] - dp[j][1];
      double r2 = f2 + nu*(du2[j][3] + du2[j][4]) - (b1*du2[j][1] + b2*du2[j][2])
                  - sigma*du2[j][0] - dp[j][2];
      res_K += w * (r1*r1 + r2*r2);
      double divu = du1[j][1] + du2[j][2];
      divu_K += w * divu*divu;
      if(record_cells || nn_enabled)
      {
        b_max_K = std::max(b_max_K, std::sqrt(b1*b1 + b2*b2));
        sigma_max_K = std::max(sigma_max_K, sigma);
      }

    }

    // -------------------------------------------------------------------------
    // exact error on this cell with a high order quadrature (independent of
    // the FE quadrature; layers need many points)
    // -------------------------------------------------------------------------
    if(has_exact_solution)
    {
      double x0 = cell->GetVertex(0)->GetX(), y0 = cell->GetVertex(0)->GetY();
      double x1 = cell->GetVertex(1)->GetX(), y1 = cell->GetVertex(1)->GetY();
      double x2 = cell->GetVertex(2)->GetX(), y2 = cell->GetVertex(2)->GetY();
      if(cell->GetN_Vertices() != 3)
        ErrThrow("NSE_SPG_ErrorEstimator: exact errors only on triangles");
      double detJ = std::abs((x1-x0)*(y2-y0) - (x2-x0)*(y1-y0));
      for(int j = 0; j < n_err_points; ++j)
      {
        double xq = x0 + xi_err[j]*(x1-x0) + eta_err[j]*(x2-x0);
        double yq = y0 + xi_err[j]*(y1-y0) + eta_err[j]*(y2-y0);
        double w = w_err[j]*detJ;
        double v1[3], v2[3], vp[3];
        u1->FindGradientLocal(cell, cellIdx, xq, yq, v1);
        u2->FindGradientLocal(cell, cellIdx, xq, yq, v2);
        p.FindGradientLocal(cell, cellIdx, xq, yq, vp);
        double e1[10], e2[10], ep[10];
        ex.get_exact(0)(xq, yq, e1);
        ex.get_exact(1)(xq, yq, e2);
        ex.get_exact(2)(xq, yq, ep);
        double b1, b2, sigma;
        if(is_nse)
        {
          b1 = v1[0]; b2 = v2[0]; sigma = 0.;
        }
        else
        {
          double cq[max_n_coeffs];
          double* cqp[1] = {cq};
          coeff_fct(1, &xq, &yq, nullptr, cqp);
          b1 = cq[4]; b2 = cq[5]; sigma = cq[6];
        }
        double eu1 = e1[0] - v1[0], eu1x = e1[1] - v1[1], eu1y = e1[2] - v1[2];
        double eu2 = e2[0] - v2[0], eu2x = e2[1] - v2[1], eu2y = e2[2] - v2[2];
        double epv = ep[0] - vp[0], epx = ep[1] - vp[1], epy = ep[2] - vp[2];
        err_grad += w * (eu1x*eu1x + eu1y*eu1y + eu2x*eu2x + eu2y*eu2y);
        err_sigma += w * sigma * (eu1*eu1 + eu2*eu2);
        err_div += w * (eu1x + eu2y)*(eu1x + eu2y);
        err_p += w * epv*epv;
        if(is_nse && !transient)
          err_supg += w * (epx*epx + epy*epy);
        else
        {
          double s1 = b1*eu1x + b2*eu1y + epx;
          double s2 = b1*eu2x + b2*eu2y + epy;
          err_supg += w * (s1*s1 + s2*s2);
        }
        if(hyp)
        {
          double a1[3], a2[3], ap[3];
          Iu1->FindGradientLocal(cell, cellIdx, xq, yq, a1);
          Iu2->FindGradientLocal(cell, cellIdx, xq, yq, a2);
          Ip->FindGradientLocal(cell, cellIdx, xq, yq, ap);
          double i1 = e1[0]-a1[0], i1x = e1[1]-a1[1], i1y = e1[2]-a1[2];
          double i2 = e2[0]-a2[0], i2x = e2[1]-a2[1], i2y = e2[2]-a2[2];
          double ipp = ep[0]-ap[0], ipx = ep[1]-ap[1], ipy = ep[2]-ap[2];
          iu_l2 += w * (i1*i1 + i2*i2);
          iu_grad += w * (i1x*i1x + i1y*i1y + i2x*i2x + i2y*i2y);
          double c1 = b1*i1x + b2*i1y, c2 = b1*i2x + b2*i2y;
          iu_bgrad += w * (c1*c1 + c2*c2);
          iu_supg += w * ((c1+ipx)*(c1+ipx) + (c2+ipy)*(c2+ipy));
          ip_l2 += w * ipp*ipp;
          ip_int += w * ipp;
          iu_div += w * (i1x + i2y)*(i1x + i2y);
          area_K += w;
        }
      }
    }

    // -------------------------------------------------------------------------
    // facet terms
    // -------------------------------------------------------------------------
    double etaF_K = 0.; // sum of (weighted) eta_F^2 of the facets of this cell
    double rF_K = 0.;   // sum of (weighted) ||r_F||^2, only recorded
    const int n_edges = cell->GetN_Edges();
    const int* edge_vertex;
    cell->GetRefDesc()->GetShapeDesc()->GetEdgeVertex(edge_vertex);
    for(int e = 0; e < n_edges; ++e)
    {
      const TJoint* joint = cell->GetJoint(e);
      const TVertex* v0 = cell->GetVertex(edge_vertex[2*e]);
      const TVertex* v1 = cell->GetVertex(edge_vertex[2*e+1]);
      const double x0 = v0->GetX(), y0 = v0->GetY();
      const double x1 = v1->GetX(), y1 = v1->GetY();
      // outer normal (vertices are ordered counterclockwise)
      double nx = y1 - y0, ny = x0 - x1;
      const double hE = std::sqrt(nx*nx + ny*ny);
      nx /= hE;
      ny /= hE;

      bool is_boundary = (joint->GetType() == BoundaryEdge
                          || joint->GetType() == IsoBoundEdge);
      const TBaseCell* neigh = nullptr;
      int neigh_idx = -1;
      double shift_x = 0., shift_y = 0.; // periodic joints
      if(is_boundary)
      {
        const TBoundEdge* bd_edge = static_cast<const TBoundEdge*>(joint);
        double t0, t1;
        bd_edge->GetParameters(t0, t1);
        int comp = bd_edge->GetBoundComp()->GetID();
        BoundCond cond;
        ex.get_bc(0)(comp, 0.5*(t0+t1), cond);
        if(cond == DIRICHLET)
          continue; // r_F = 0 on Dirichlet facets, (19)
        if(cond != NEUMANN)
          ErrThrow("NSE_SPG_ErrorEstimator: unsupported boundary condition");
        // Neumann: r_F = g - (nu grad u_h - p_h I) n, only g = 0 is supported
      }
      else
      {
        if(joint->GetType() != PeriodicJoint)
        {
          auto it = edge_cells.find(edge_key(x0, y0, x1, y1));
          if(it != edge_cells.end())
          {
            const int other = (it->second[0] == cellIdx) ? it->second[1]
                                                          : it->second[0];
            if(other >= 0)
              neigh = coll->GetCell(other);
          }
        }
        else
        {
          // periodic joint: the partner edge lies elsewhere, use the cell tree
          neigh = joint->GetNeighbour(cell);
          if(neigh != nullptr && neigh->ExistChildren())
          {
            parmoon::Point q(0.5*(x0+x1) + 1e-3*hE*nx, 0.5*(y0+y1) + 1e-3*hE*ny);
            neigh = leaf_containing(neigh, q);
          }
          if(neigh == nullptr)
            neigh = find_leaf_neighbour(cell, 0.5*(x0+x1), 0.5*(y0+y1), nx, ny, hE);
        }
        if(neigh == nullptr)
          ErrThrow("NSE_SPG_ErrorEstimator: non-conforming mesh (hanging node) "
                   "found, use 'conforming_closure: true'");
        neigh_idx = neigh->GetClipBoard();
        if(neigh_idx < 0)
          ErrThrow("NSE_SPG_ErrorEstimator: neighbour cell not in collection");
        // periodic joint: the neighbour lies at the opposite side of the
        // domain; it is evaluated at the points shifted by the translation
        // between the two copies of the edge (as in CIP_NSE2D)
        if(joint->GetType() == PeriodicJoint)
        {
          const int* ev_n;
          neigh->GetRefDesc()->GetShapeDesc()->GetEdgeVertex(ev_n);
          bool found = false;
          for(int en = 0; en < neigh->GetN_Edges(); ++en)
          {
            if(neigh->GetJoint(en) == joint)
            {
              const TVertex* w0 = neigh->GetVertex(ev_n[2*en]);
              const TVertex* w1 = neigh->GetVertex(ev_n[2*en+1]);
              shift_x = 0.5*(w0->GetX() + w1->GetX()) - 0.5*(x0 + x1);
              shift_y = 0.5*(w0->GetY() + w1->GetY()) - 0.5*(y0 + y1);
              found = true;
              break;
            }
          }
          if(!found)
            ErrThrow("NSE_SPG_ErrorEstimator: periodic joint without its edge "
                     "in the neighbour cell");
        }
      }

      // quadrature points on the edge
      for(int k = 0; k < n_points_1d; ++k)
      {
        double s = 0.5*(zeta_1d[k] + 1.);
        X1d[k] = x0 + s*(x1 - x0);
        Y1d[k] = y0 + s*(y1 - y0);
      }
      coeff_fct(n_points_1d, X1d.data(), Y1d.data(), nullptr, coeffs.data());

      double rF = 0.;          // ||r_F||^2_F
      double iuF = 0.;         // ||u - I_h u||^2_F (hypothesis terms)
      double b_max_F = 0.;     // ||b||_{L^inf(F)}
      for(int k = 0; k < n_points_1d; ++k)
      {
        double vu1[3], vu2[3], vp[3];
        u1->FindGradientLocal(cell, cellIdx, X1d[k], Y1d[k], vu1);
        u2->FindGradientLocal(cell, cellIdx, X1d[k], Y1d[k], vu2);
        p.FindGradientLocal(cell, cellIdx, X1d[k], Y1d[k], vp);
        // (-nu grad u_h + p_h I) n, components 1 and 2
        double t1 = -nu*(vu1[1]*nx + vu1[2]*ny) + vp[0]*nx;
        double t2 = -nu*(vu2[1]*nx + vu2[2]*ny) + vp[0]*ny;
        double j1, j2;
        if(is_boundary)
        {
          // g - (nu grad u_h - p_h I) n with g = 0
          j1 = t1;
          j2 = t2;
        }
        else
        {
          double nu1[3], nu2[3], np[3];
          const double xn = X1d[k] + shift_x, yn = Y1d[k] + shift_y;
          u1->FindGradientLocal(neigh, neigh_idx, xn, yn, nu1);
          u2->FindGradientLocal(neigh, neigh_idx, xn, yn, nu2);
          p.FindGradientLocal(neigh, neigh_idx, xn, yn, np);
          double s1 = -nu*(nu1[1]*nx + nu1[2]*ny) + np[0]*nx;
          double s2 = -nu*(nu2[1]*nx + nu2[2]*ny) + np[0]*ny;
          j1 = t1 - s1;
          j2 = t2 - s2;
        }
        double w = 0.5*hE*weights_1d[k];
        rF += w * (j1*j1 + j2*j2);
        if(hyp)
        {
          // ||u - I_h u||^2_F for hypothesis (24)
          double e1f[10], e2f[10], a1[3], a2[3];
          ex.get_exact(0)(X1d[k], Y1d[k], e1f);
          ex.get_exact(1)(X1d[k], Y1d[k], e2f);
          Iu1->FindGradientLocal(cell, cellIdx, X1d[k], Y1d[k], a1);
          Iu2->FindGradientLocal(cell, cellIdx, X1d[k], Y1d[k], a2);
          iuF += w * ((e1f[0]-a1[0])*(e1f[0]-a1[0]) + (e2f[0]-a2[0])*(e2f[0]-a2[0]));
        }
        double bb1, bb2;
        if(is_nse)
        {
          bb1 = vu1[0];
          bb2 = vu2[0];
        }
        else
        {
          bb1 = coeffs[k][4];
          bb2 = coeffs[k][5];
        }
        b_max_F = std::max(b_max_F, std::sqrt(bb1*bb1 + bb2*bb2));
      }
      // weight of eta_F^2, Theorem 1 (C = 1)
      double wF;
      if(transient)
      {
        double wb = (b_max_F > 0. && facet_convective_branch)
                    ? c_F/(b_max_F*b_max_F) : 0.;
        wF = min_positive(hE/nu, wb);
      }
      else
      {
        double w1 = min_positive(hK/nu, (sigma_0 > 0.) ? 1./(hK*sigma_0) : 0.);
        double w2 = min_positive(hK/nu, (sigma_0 > 0.) ? 1./std::sqrt(nu*sigma_0) : 0.);
        double wb = (b_max_F > 0. && facet_convective_branch)
                    ? c_F/(b_max_F*b_max_F) : 0.;
        wF = min_positive(w1 + w2, wb);
      }
      double etaF2 = wF * rF;
      if(hyp)  // (24): sum over facets of |b|^2_{L^inf(F)} ||u - I_h u||^2_F
        hyp_terms[17] += (is_boundary ? 1. : 0.5) * b_max_F*b_max_F * iuF;
      // interior facets are shared by two cells
      etaF_K += is_boundary ? etaF2 : 0.5*etaF2;
      if(record_cells)
      {
        // the weight without the convective branch, so that any c_F can be
        // applied later: wF = min_positive(w12, c_F/b_max_F^2)
        double w12;
        if(transient)
          w12 = hE/nu;
        else
          w12 = min_positive(hK/nu, (sigma_0 > 0.) ? 1./(hK*sigma_0) : 0.)
                + min_positive(hK/nu, (sigma_0 > 0.) ? 1./std::sqrt(nu*sigma_0) : 0.);
        double share = is_boundary ? 1. : 0.5;
        rF_K += share*rF;
        facet_rows.push_back({{double(cellIdx), double(neigh_idx), double(e),
                               share, hE, rF, w12, b_max_F, share*etaF2}});
      }
    }

    // -------------------------------------------------------------------------
    // local estimator contributions, Theorem 1 with C = 1
    // -------------------------------------------------------------------------
    double w_res = min_positive(min_positive((sigma_0 > 0.) ? 1./sigma_0 : 0.,
                                             hK*hK/nu), c_res*deltaK);
    double div_w = div_factor;
    if(div_local)
    {
      const double hKa = cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE);
      div_w = equal_order ? c_div*deltaK : c_div*deltaK/(hKa*hKa);
    }
    double w_mu = min_positive(c_mu*dim*muK*muK / ((alpha == 1) ? deltaK : 1.),
                               dim*muK*muK/nu);
    // the five terms with all outer constants 1 (res, div, F, delta, mu)
    const std::array<double, 5> T1 {{w_res * res_K, div_w * divu_K, etaF_K,
                                     c_delta * deltaK * res_K, w_mu * divu_K}};
    std::array<double, 5> Cc {{C_res, C_div, C_F, C_delta, C_mu}};
    if(nn_enabled)
    {
      // features of spg_nn/nn_data.py, features()
      const double tot = T1[0] + T1[1] + T1[2] + T1[3] + T1[4];
      std::array<double, 13> x;
      x[0] = std::log10(std::max(b_max_K*hK/nu, 1.e-8));
      x[1] = std::log10(1. + sigma_max_K*hK*hK/nu);
      x[2] = (sigma_max_K > 0.) ? 1. : 0.;
      x[3] = nn_velocity_degree;
      x[4] = equal_order ? 1. : 0.;
      x[5] = std::log10(std::max(deltaK*nu/(hK*hK), 1.e-30));
      x[6] = std::log10(std::max(deltaK/((delta_max > 0.) ? delta_max : 1.), 1.e-30));
      x[7] = std::log10(hK/h_max);
      for(int i = 0; i < 5; ++i)
        x[8+i] = std::log10(std::max(T1[i]/((tot > 0.) ? tot : 1.), 1.e-12));
      Cc = nn_constants(x);
    }
    double eta_res2 = Cc[0] * T1[0];
    double eta_div2 = Cc[1] * T1[1];
    etaF_K = Cc[2] * T1[2];
    double eta_delta2 = Cc[3] * T1[3];
    double eta_mu2 = Cc[4] * T1[4];

    if(hyp)
    {
      hyp_terms[1] += iu_l2 / deltaK;                          // (21)
      hyp_terms[2] += deltaK * iu_bgrad;
      hyp_terms[3] += deltaK * iu_supg;                        // (25)
      hyp_terms[4] += ip_l2;
      hyp_terms[5] += deltaK / hK * iu_l2;                     // label of Fig. 5
      hyp_terms[6] += 16.*deltaK*nu*nu/(hK*hK)*iu_grad         // terms 6 + 7
                      + 8.*deltaK*nu*nu*iu_lap;                // of (30), C_inv = 1
      hyp_terms[7] += iu_l2;
      hyp_terms[8] += ((alpha == 1) ? deltaK : 1.) * iu_grad;  // (22)
      hyp_terms[9] += ip_int;                                  // int (p - I p)
      hyp_terms[10] += area_K;                                 // |Omega|
      // divergence-only forms of (22): sum delta_K^alpha ||div(u-Iu)||^2_K,
      // sum mu_K ||div(u-Iu)||^2_K
      hyp_terms[15] += ((alpha == 1) ? deltaK : 1.) * iu_div;
      hyp_terms[16] += muK * iu_div;
      {
        const double hKa = cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE);
        const double we = 1./deltaK, wt = hKa*hKa/deltaK;
        wsum_eo[0] += we*ip_l2; wsum_eo[1] += we*ip_int; wsum_eo[2] += we*area_K;
        wsum_th[0] += wt*ip_l2; wsum_th[1] += wt*ip_int; wsum_th[2] += wt*area_K;
        max_d_h2 = std::max(max_d_h2, deltaK/(hKa*hKa));
      }
    }
    sum_res += eta_res2;
    sum_div += eta_div2;
    sum_F += etaF_K;
    sum_delta += eta_delta2;
    sum_mu += eta_mu2;
    sum_div_uh += divu_K;

    double eta_K2 = eta_res2 + eta_div2 + etaF_K + eta_delta2 + eta_mu2;
    this->eta_K[cellIdx] = std::sqrt(eta_K2);
    this->maximal_local_error = std::max(this->maximal_local_error,
                                         this->eta_K[cellIdx]);

    if(has_exact_solution)
    {
      // local error in the norm of error_spg (for checking the indicators)
      double eK2 = nu*err_grad + err_sigma + muK*err_div + deltaK*err_supg;
      if(is_nse && !transient)
        eK2 += nu*err_p;
      if(this->error_K.empty())
        this->error_K.assign(n_cells, 0.);
      this->error_K[cellIdx] = std::sqrt(eK2);
    }
    if(record_cells)
    {
      double xc = 0., yc = 0.;
      const int nv = cell->GetN_Vertices();
      for(int v = 0; v < nv; ++v)
      {
        xc += cell->GetVertex(v)->GetX() / nv;
        yc += cell->GetVertex(v)->GetY() / nv;
      }
      cell_rows.push_back({{double(cellIdx), xc, yc, hK,
        cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE), cell->GetMeasure(),
        deltaK, muK, b_max_K, sigma_max_K, res_K, divu_K, rF_K,
        // with learned constants the terms with constants 1 are recorded
        // (the input of the fit), otherwise the terms as used
        nn_enabled ? T1[0] : eta_res2, nn_enabled ? T1[1] : eta_div2,
        nn_enabled ? T1[2] : etaF_K, nn_enabled ? T1[3] : eta_delta2,
        nn_enabled ? T1[4] : eta_mu2,
        nu*err_grad, err_sigma, muK*err_div, deltaK*err_supg, err_p,
        (sigma_0 > 0.) ? 1./sigma_0 : 0., hK*hK/nu, w_res, w_mu,
        delta_max, h_max}});
    }
    error_parts[0] += nu * err_grad;
    error_parts[1] += err_sigma;
    error_parts[2] += muK * err_div;
    error_parts[3] += deltaK * err_supg;
    error_parts[4] += err_p;
  }

  eta_res = std::sqrt(sum_res);
  eta_div = std::sqrt(sum_div);
  eta_F = std::sqrt(sum_F);
  eta_delta = std::sqrt(sum_delta);
  eta_mu = std::sqrt(sum_mu);
  div_uh = std::sqrt(sum_div_uh);
  this->estimated_global_error = std::sqrt(sum_res + sum_div + sum_F + sum_delta
                                           + sum_mu);
  if(has_exact_solution)
  {
    double e2 = error_parts[0] + error_parts[1] + error_parts[2] + error_parts[3];
    if(is_nse && !transient)
      e2 += nu * error_parts[4]; // nu ||q||^2 in ||.||_{spg,nse}
    error_spg = std::sqrt(e2);
    hyp_terms[0] = e2;
    if(hyp)
    {
      // mean-corrected pressure interpolant I p + c, c = mean(p - I p), which
      // is again in Q_h:  ||p - I p - c||^2 = ||p - I p||^2 - (int (p-Ip))^2/|Omega|
      const double mean_int = hyp_terms[9], area = hyp_terms[10];
      hyp_terms[9] = hyp_terms[4] - mean_int*mean_int/area;
      hyp_terms[10] = h_max;
      // same with the (global) mean correction c: sum w|p-Ip-c|^2
      const double c = mean_int/area;
      hyp_terms[11] = wsum_eo[0] - 2.*c*wsum_eo[1] + c*c*wsum_eo[2];
      hyp_terms[12] = wsum_th[0] - 2.*c*wsum_th[1] + c*c*wsum_th[2];
      hyp_terms[13] = delta_max;
      hyp_terms[14] = max_d_h2;
    }
  }
  else
    error_spg = 0.;
}

void NSE_SPG_ErrorEstimator::write_cell_data(const std::string& prefix) const
{
  if(!record_cells)
    ErrThrow("NSE_SPG_ErrorEstimator::write_cell_data: call "
             "set_record_cells(true) before estimate()");
  std::ofstream c(prefix + "_cells.csv");
  c << std::setprecision(17);
  c << "# nu=" << rec_nu << " alpha=" << rec_alpha << " equal_order=" << equal_order
    << " transient=" << transient << " sigma0=" << sigma0
    << " c_res=" << rec_c[0] << " c_delta=" << rec_c[1] << " c_div=" << rec_c[2]
    << " c_F=" << rec_c[3] << " c_mu=" << rec_c[4]
    << " C_res=" << C_out[0] << " C_div=" << C_out[1] << " C_F=" << C_out[2]
    << " C_delta=" << C_out[3] << " C_mu=" << C_out[4]
    << " delta0=" << delta0 << " mu0=" << mu0 << " div_local=" << div_local
    << " facet_convective_branch=" << facet_convective_branch
    << " nn_model=" << (nn_enabled ? nn_name : std::string("none")) << "\n";
  c << "cell,xc,yc,hK,hK_assembly,area,deltaK,muK,b_max_K,sigma_max_K,res_K,"
       "divu_K,rF_K,eta2_res,eta2_div,eta2_F,eta2_delta,eta2_mu,"
       "err2_grad,err2_sigma,err2_div,err2_supg,err2_p,"
       "inv_sigma0,h2_over_nu,w_res,w_mu,delta_max,h_max\n";
  for(const auto& r : cell_rows)
  {
    c << int(r[0]);
    for(size_t k = 1; k < r.size(); ++k)
      c << "," << r[k];
    c << "\n";
  }
  std::ofstream f(prefix + "_facets.csv");
  f << std::setprecision(17);
  f << "cell,neighbour,edge,share,hE,rF,w12,b_max_F,eta2_F_share\n";
  for(const auto& r : facet_rows)
  {
    f << int(r[0]) << "," << int(r[1]) << "," << int(r[2]);
    for(size_t k = 3; k < r.size(); ++k)
      f << "," << r[k];
    f << "\n";
  }
}

void NSE_SPG_ErrorEstimator::info()
{
  Output::print("SUPG/PSPG/grad-div residual estimator (Afzal, Ahmed, John 2026)");
  Output::print("  pairs: ", equal_order ? "equal order" : "inf-sup stable",
                ", problem: ", is_nse ? (transient ? "transient Navier-Stokes"
                                                   : "Navier-Stokes") : "Oseen",
                ", h = ", h_max, ", max delta_K = ", delta_max);
  Output::print("  eta        = ", std::setprecision(10), this->estimated_global_error);
  Output::print("  eta_K,res  = ", eta_res);
  Output::print("  eta_K,div  = ", eta_div);
  Output::print("  eta_F      = ", eta_F);
  Output::print("  eta_K,delta= ", eta_delta);
  Output::print("  eta_K,mu   = ", eta_mu);
  Output::print("  ||div u_h|| = ", div_uh);
  if(has_exact_solution)
  {
    Output::print("  error_spg  = ", error_spg,
                  "  (nu|grad e|^2: ", error_parts[0], ", |sigma^1/2 e|^2: ",
                  error_parts[1], ", mu|div e|^2: ", error_parts[2],
                  ", delta|supg|^2: ", error_parts[3], ", |e_p|^2: ",
                  error_parts[4], ")");
    Output::print("  effectivity index = ", get_effectivity_index());
  }
  Output::print("  max local eta_K = ", this->maximal_local_error);
}
#endif // __2D__
