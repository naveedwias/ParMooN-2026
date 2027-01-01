#include "AuxiliaryProblemCheck.h"
#include "BaseCell.h"
#include "BoundEdge.h"
#include "Joint.h"
#include "RefDesc.h"
#include "Vertex.h"
#include "Database.h"
#include "MooNMD_Io.h"
#include "NSE_local_assembling_routines.h"
#include "QuadFormula.h"
#include "QuadratureFormulaDatabase.h"
#include "SolutionTransfer.h"
#include "Solver.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <memory>

namespace
{
  // calls of the estimator and lines written so far; not members, since the
  // adaptive time loop creates a new system after every change of the mesh
  size_t n_calls = 0;
  size_t n_lines = 0;
}

ParameterDatabase AuxiliaryProblemCheck::default_aux_check_database()
{
  ParameterDatabase db("check of the auxiliary problem");
  db.add("tnse_aux_check_every", 0u, "check the assumptions on the auxiliary "
         "problem of the estimator with a reference solution at every n-th call "
         "of the estimator; 0: off", 0u, 1000000000u);
  db.add("tnse_aux_check_order_increment", 2u, "m: the reference solution is "
         "computed with P_{k+m}/P_{k+m-1}, k the order of the velocity; 0: the "
         "pair of the computation (self-test)", 0u, 4u);
  db.add("tnse_aux_check_refinements", 0u, "additional uniform refinements for "
         "the reference solution (uniform meshes only)", 0u, 5u);
  db.add("tnse_aux_check_delta0", 0.05, "delta_0 for the reference solution "
         "(smaller than for the computation, since the constant of the inverse "
         "inequality grows with the order)", 0., 1.e10);
  db.add("tnse_aux_check_file", "tnse_aux_check.txt", "file for the results");
  return db;
}

AuxiliaryProblemCheck::AuxiliaryProblemCheck(const TDomain& domain,
  const ParameterDatabase& param_db, MassAssembler mass)
 : domain(domain), db(param_db), fine_db(TDomain::default_domain_parameters()),
   assemble_mass(mass)
{
  auto local = default_aux_check_database();
  local.merge(param_db, false);
  every = local["tnse_aux_check_every"];
  order_increment = (int) local["tnse_aux_check_order_increment"].get<size_t>();
  n_refinements = (int) local["tnse_aux_check_refinements"].get<size_t>();
  file_name = local["tnse_aux_check_file"].value_as_string();
  // delta_0 of the computation (norm) and of the reference problem
  param_delta0 = param_db["spg_delta0"];
  if(order_increment > 0)
    db["spg_delta0"] = (double) local["tnse_aux_check_delta0"];
  if(every > 0 && n_refinements > 0 && (bool) param_db["adaptive_mesh"])
    ErrThrow("tnse_aux_check_refinements > 0 needs a uniform mesh "
             "(adaptive_mesh: false)");
  fine_db.merge(param_db, true);
  if(n_refinements > 0)
    fine_db["refinement_n_initial_steps"]
      = param_db["refinement_n_initial_steps"].get<size_t>() + n_refinements;
}

namespace
{
  // affine map of a triangle: x = x0 + xi (x1-x0) + zeta (x2-x0)
  struct Affine
  {
    double x0, y0, ax, ay, bx, by, det;
    explicit Affine(const TBaseCell* cell)
    {
      if(cell->GetN_Vertices() != 3)
        ErrThrow("AuxiliaryProblemCheck: only triangles are supported");
      x0 = cell->GetVertex(0)->GetX();
      y0 = cell->GetVertex(0)->GetY();
      ax = cell->GetVertex(1)->GetX() - x0;
      ay = cell->GetVertex(1)->GetY() - y0;
      bx = cell->GetVertex(2)->GetX() - x0;
      by = cell->GetVertex(2)->GetY() - y0;
      det = ax*by - bx*ay;
    }
    double x(double xi, double zeta) const { return x0 + xi*ax + zeta*bx; }
    double y(double xi, double zeta) const { return y0 + xi*ay + zeta*by; }
    void inverse(double px, double py, double& xi, double& zeta) const
    {
      xi = ((px-x0)*by - bx*(py-y0))/det;
      zeta = (ax*(py-y0) - (px-x0)*ay)/det;
    }
  };

  // basis functions of a space (the same element on all cells) and their
  // derivatives at the points of a quadrature formula on the unit triangle
  struct BasisTable
  {
    int n_dof, n_points;
    std::vector<double> v[6]; // 1, xi, zeta, xixi, xizeta, zetazeta
    BasisTable(const TFESpace2D& space, int n_points, const double* xi,
               const double* zeta)
     : n_dof(space.get_fe(0).GetN_DOF()), n_points(n_points)
    {
      const MultiIndex2D d[6] = {MultiIndex2D::D00, MultiIndex2D::D10,
        MultiIndex2D::D01, MultiIndex2D::D20, MultiIndex2D::D11,
        MultiIndex2D::D02};
      const BaseFunctions* bf = space.get_fe(0).GetBaseFunct();
      for(int i = 0; i < 6; ++i)
      {
        v[i].resize(n_points*n_dof);
        for(int j = 0; j < n_points; ++j)
          bf->GetDerivatives(d[i], xi[j], zeta[j], &v[i][j*n_dof]);
      }
    }
    // value, x-, y-derivative and Laplacian of a function at point j of cell c
    void evaluate(const TFEFunction2D& f, int c, const Affine& m, int j,
                  double* r) const
    {
      const int* dof = f.GetFESpace2D()->GetGlobalDOF(c);
      const double* x = f.GetValues();
      double s[6] = {0., 0., 0., 0., 0., 0.};
      for(int i = 0; i < 6; ++i)
        for(int l = 0; l < n_dof; ++l)
          s[i] += x[dof[l]]*v[i][j*n_dof + l];
      const double xx = m.by/m.det, xy = -m.bx/m.det;
      const double zx = -m.ay/m.det, zy = m.ax/m.det;
      r[0] = s[0];
      r[1] = s[1]*xx + s[2]*zx;
      r[2] = s[1]*xy + s[2]*zy;
      r[3] = s[3]*(xx*xx + xy*xy) + 2.*s[4]*(xx*zx + xy*zy)
             + s[5]*(zx*zx + zy*zy);
    }
  };

  const TQuadFormula* triangle_formula()
  {
    return QuadratureFormulaDatabase::qf_from_degree(
      19, BFRefElements::BFUnitTriangle);
  }

  // f <- f - mean value
  void subtract_mean(TFEFunction2D& f)
  {
    int n;
    const double *w, *xi, *zeta;
    triangle_formula()->GetFormulaData(n, w, xi, zeta);
    auto space = f.GetFESpace2D();
    const BasisTable table(*space, n, xi, zeta);
    double integral = 0., area = 0., r[4];
    for(int c = 0; c < space->GetCollection()->GetN_Cells(); ++c)
    {
      const Affine m(space->GetCollection()->GetCell(c));
      for(int j = 0; j < n; ++j)
      {
        table.evaluate(f, c, m, j, r);
        integral += w[j]*std::abs(m.det)*r[0];
        area += w[j]*std::abs(m.det);
      }
    }
    // Lagrange elements: the constant function has the coefficients 1
    for(int i = 0; i < space->get_n_dof(); ++i)
      f.GetValues()[i] -= integral/area;
  }
}

void AuxiliaryProblemCheck::quasi_interpolate(const TFEFunction2D& f,
  TFEFunction2D& coarse, const std::vector<int>& parent)
{
  int n;
  const double *w, *xi, *zeta;
  triangle_formula()->GetFormulaData(n, w, xi, zeta);
  auto space = coarse.GetFESpace2D();
  auto space_f = f.GetFESpace2D();
  const TCollection* coll = space->GetCollection();
  const TCollection* coll_f = space_f->GetCollection();
  const int nd = space->get_fe(0).GetN_DOF();
  const BaseFunctions* bf = space->get_fe(0).GetBaseFunct();
  const BasisTable table(*space_f, n, xi, zeta);
  // local mass matrices and right-hand sides, scaled with 1/|det|
  std::vector<double> A(coll->GetN_Cells()*nd*nd, 0.), b(coll->GetN_Cells()*nd, 0.);
  std::vector<double> phi(nd);
  for(int c = 0; c < coll_f->GetN_Cells(); ++c)
  {
    const int K = parent[c];
    const Affine m(coll_f->GetCell(c)), M(coll->GetCell(K));
    const double scale = std::abs(m.det/M.det);
    for(int j = 0; j < n; ++j)
    {
      double r[4], a, z;
      table.evaluate(f, c, m, j, r);
      M.inverse(m.x(xi[j], zeta[j]), m.y(xi[j], zeta[j]), a, z);
      bf->GetDerivatives(MultiIndex2D::D00, a, z, phi.data());
      for(int i = 0; i < nd; ++i)
      {
        b[K*nd + i] += scale*w[j]*r[0]*phi[i];
        for(int l = 0; l < nd; ++l)
          A[(K*nd + i)*nd + l] += scale*w[j]*phi[i]*phi[l];
      }
    }
  }
  std::vector<double> sum(space->get_n_dof(), 0.);
  std::vector<int> count(space->get_n_dof(), 0);
  for(int K = 0; K < coll->GetN_Cells(); ++K)
  {
    // Gaussian elimination, the matrix is symmetric positive definite
    double* a = &A[K*nd*nd];
    double* x = &b[K*nd];
    for(int i = 0; i < nd; ++i)
      for(int l = i+1; l < nd; ++l)
      {
        const double q = a[l*nd + i]/a[i*nd + i];
        for(int s = i; s < nd; ++s)
          a[l*nd + s] -= q*a[i*nd + s];
        x[l] -= q*x[i];
      }
    for(int i = nd-1; i >= 0; --i)
    {
      for(int l = i+1; l < nd; ++l)
        x[i] -= a[i*nd + l]*x[l];
      x[i] /= a[i*nd + i];
    }
    const int* dof = space->GetGlobalDOF(K);
    for(int i = 0; i < nd; ++i)
    {
      sum[dof[i]] += x[i];
      count[dof[i]]++;
    }
  }
  const int n_active = space->get_n_active();
  for(int i = 0; i < n_active; ++i)
    coarse.GetValues()[i] = sum[i]/count[i];
}

bool AuxiliaryProblemCheck::is_due()
{
  return every > 0 && (++n_calls) % every == 0;
}

void AuxiliaryProblemCheck::check(double t, const Example_NSE2D& example,
  const TFEVectFunct2D& u, const TFEFunction2D& p, const TFEVectFunct2D& ud,
  double eta)
{
  // global state which the reference problem changes
  const int k = TDatabase::ParamDB->VELOCITY_SPACE;
  const int l = TDatabase::ParamDB->PRESSURE_SPACE;
  const double cap = get_SPG_delta_cap();
  const bool equal_order = (k == l);
  const double nu = example.get_nu();

  auto snap_u = SolutionTransfer::record(u);
  auto snap_p = SolutionTransfer::record(p);
  auto snap_ud = SolutionTransfer::record(ud);

  std::unique_ptr<TDomain> fine;
  if(n_refinements > 0)
  {
    fine.reset(new TDomain(fine_db));
    fine->refine_and_get_hierarchy_of_collections(fine_db);
  }
  const bool self_test = (order_increment == 0);
  TDatabase::ParamDB->VELOCITY_SPACE = k + order_increment;
  TDatabase::ParamDB->PRESSURE_SPACE = self_test ? l : k + order_increment - 1;
  if(!self_test)
    set_SPG_delta_cap(0.);
  {
    NavierStokes<2> ref(fine ? *fine : domain, db, example);
    const size_t n_u = ref.get_velocity_space()->get_n_dof();
    BlockVector& sol = ref.get_solution();
    // (U, P) and Ud in the reference space (exact, the spaces are nested)
    BlockVector discrete(sol), deriv(sol);
    discrete.reset();
    deriv.reset();
    TFEVectFunct2D U(ref.get_velocity_space(), "U", discrete.get_entries(), 2);
    TFEFunction2D P(ref.get_pressure_space(), "P", discrete.get_entries() + 2*n_u);
    TFEVectFunct2D Ud(ref.get_velocity_space(), "Ud", deriv.get_entries(), 2);
    SolutionTransfer::apply(U, snap_u);
    SolutionTransfer::apply(P, snap_p);
    SolutionTransfer::apply(Ud, snap_ud);
    // A^U (ur, pr) = L^U - M^U Ud
    sol = discrete;
    ref.assemble_linear_terms();
    BlockFEMatrix M(BlockFEMatrix::NSE2D_Type14(ref.get_velocity_space(),
                                                ref.get_pressure_space()));
    assemble_mass(ref, M, db);
    BlockVector rhs(ref.get_rhs());
    M.apply_scaled_add(deriv, rhs, -1.);
    rhs.copy_nonactive(ref.get_rhs());
    sol.copy_nonactive(rhs);
    Solver<BlockFEMatrix, BlockVector> solver(db);
    solver.solve(ref.get_matrix(), rhs, sol);
    if(ref.get_matrix().pressure_projection_enabled())
      ref.get_pressure().project_into_L20();

    // --- integrals -----------------------------------------------------------
    const bool has_exact = example.has_exact_solution(3);
    const TQuadFormula* qf = QuadratureFormulaDatabase::qf_from_degree(
      19, BFRefElements::BFUnitTriangle);
    int n_points;
    const double *w_ref, *xi, *zeta;
    qf->GetFormulaData(n_points, w_ref, xi, zeta);
    const TCollection* coll = ref.get_velocity_space()->GetCollection();
    auto U1 = U.GetComponent(0), U2 = U.GetComponent(1);
    auto r1 = ref.get_velocity().GetComponent(0);
    auto r2 = ref.get_velocity().GetComponent(1);
    const TFEFunction2D& pr = ref.get_pressure();
    const double h_factor = std::pow(2., n_refinements);
    // sums: nu |grad|^2, mu |div|^2, delta |(U.grad) + grad p|^2
    double aux[3] = {0., 0., 0.}, neg[3] = {0., 0., 0.}, err[3] = {0., 0., 0.};
    double conv = 0., div_U = 0.;
    // parameters of the computation, not of the reference problem
    set_SPG_delta_cap(cap);
    const double delta0 = param_delta0, mu0 = db["spg_mu0"];
    for(int c = 0; c < coll->GetN_Cells(); ++c)
    {
      const TBaseCell* cell = coll->GetCell(c);
      if(cell->GetN_Vertices() != 3)
        ErrThrow("AuxiliaryProblemCheck: only triangles are supported");
      double delta_K, mu_K;
      compute_SPG_parameters(
        h_factor*cell->Get_hK(TDatabase::ParamDB->CELL_MEASURE), nu, delta0,
        mu0, equal_order, delta_K, mu_K);
      const double x0 = cell->GetVertex(0)->GetX(), y0 = cell->GetVertex(0)->GetY();
      const double x1 = cell->GetVertex(1)->GetX(), y1 = cell->GetVertex(1)->GetY();
      const double x2 = cell->GetVertex(2)->GetX(), y2 = cell->GetVertex(2)->GetY();
      const double det = std::abs((x1-x0)*(y2-y0) - (x2-x0)*(y1-y0));
      for(int j = 0; j < n_points; ++j)
      {
        const double x = x0 + xi[j]*(x1-x0) + zeta[j]*(x2-x0);
        const double y = y0 + xi[j]*(y1-y0) + zeta[j]*(y2-y0);
        const double w = w_ref[j]*det;
        double a1[3], a2[3], ap[3], b1[3], b2[3], bp[3];
        U1->FindGradientLocal(cell, c, x, y, a1);
        U2->FindGradientLocal(cell, c, x, y, a2);
        P.FindGradientLocal(cell, c, x, y, ap);
        r1->FindGradientLocal(cell, c, x, y, b1);
        r2->FindGradientLocal(cell, c, x, y, b2);
        pr.FindGradientLocal(cell, c, x, y, bp);
        auto add = [&](double* s, const double* v1, const double* v2,
                       const double* vp, const double* z1, const double* z2,
                       const double* zp)
        {
          const double g1x = v1[1]-z1[1], g1y = v1[2]-z1[2];
          const double g2x = v2[1]-z2[1], g2y = v2[2]-z2[2];
          const double s1 = a1[0]*g1x + a2[0]*g1y + vp[1]-zp[1];
          const double s2 = a1[0]*g2x + a2[0]*g2y + vp[2]-zp[2];
          s[0] += w*nu*(g1x*g1x + g1y*g1y + g2x*g2x + g2y*g2y);
          s[1] += w*mu_K*(g1x + g2y)*(g1x + g2y);
          s[2] += w*delta_K*(s1*s1 + s2*s2);
        };
        add(aux, b1, b2, bp, a1, a2, ap);
        const double dU = a1[1] + a2[2];
        const double e1 = b1[0]-a1[0], e2 = b2[0]-a2[0];
        conv += w*dU*(e1*e1 + e2*e2);
        div_U += w*dU*dU;
        if(has_exact)
        {
          double u1[10], u2[10], up[10];
          example.get_exact(0)(x, y, u1);
          example.get_exact(1)(x, y, u2);
          example.get_exact(2)(x, y, up);
          add(neg, u1, u2, up, b1, b2, bp);
          add(err, u1, u2, up, a1, a2, ap);
        }
      }
    }
    const double aux2 = aux[0] + aux[1] + aux[2];
    const double H0 = (aux2 > 0.) ? 2.*conv/aux2 : 0.;
    const double kappa = std::sqrt(div_U)/(4.*M_PI*nu);

    // --- hypotheses (H1)-(H5) ------------------------------------------------
    std::vector<double> hyp; // columns of qi_, ni_, repro
    {
      const TCollection* coarse_coll = u.GetFESpace2D()->GetCollection();
      std::vector<int> parent(coll->GetN_Cells());
      for(int c = 0; c < coll->GetN_Cells(); ++c)
      {
        const Affine m(coll->GetCell(c));
        parent[c] = snap_u[0].find_cell(m.x(1./3., 1./3.), m.y(1./3., 1./3.));
      }
      double h_max = 0., delta_max = 0.;
      for(int c = 0; c < coarse_coll->GetN_Cells(); ++c)
      {
        double dK, mK;
        compute_SPG_parameters(coarse_coll->GetCell(c)->Get_hK(
          TDatabase::ParamDB->CELL_MEASURE), nu, delta0, mu0, equal_order, dK, mK);
        h_max = std::max(h_max, coarse_coll->GetCell(c)->GetDiameter());
        delta_max = std::max(delta_max, dK);
      }
      const bool alpha = (nu < h_max && equal_order);
      const double gamma = equal_order ? 1. : 1./(h_max*h_max);
      const BasisTable table_u(*ref.get_velocity_space(), n_points, xi, zeta);
      const BasisTable table_p(*ref.get_pressure_space(), n_points, xi, zeta);
      const auto snap_r = SolutionTransfer::record(ref.get_velocity());
      const auto snap_pr = SolutionTransfer::record(pr);
      // 1d formula for the facets, composite on the facets of the coarse mesh
      const TQuadFormula* qf1 = QuadratureFormulaDatabase::qf_from_degree(
        15, BFRefElements::BFUnitLine);
      int n1;
      const double *w1, *z1;
      qf1->GetFormulaData(n1, w1, z1);
      const int n_sub = 1 << n_refinements;
      auto Ud1 = Ud.GetComponent(0), Ud2 = Ud.GetComponent(1);
      auto coeff_fct = example.get_coeffs();
      const BaseFunctions* bf_c = u.GetFESpace2D()->get_fe(0).GetBaseFunct();
      const int nd_c = u.GetFESpace2D()->get_fe(0).GetN_DOF();
      double Aee = 0.;
      const size_t nc_u = u.GetFESpace2D()->get_n_dof();
      const size_t nc_p = p.GetFESpace2D()->get_n_dof();
      for(int op = 0; op < 2; ++op)
      {
        // I ur, I pr in the spaces of the computation, Dirichlet values of U
        std::vector<double> iu(u.GetValues(), u.GetValues() + 2*nc_u);
        std::vector<double> ip(nc_p, 0.);
        TFEVectFunct2D Iu(u.GetFESpace2D(), "Iu", iu.data(), 2);
        TFEFunction2D Ip(p.GetFESpace2D(), "Ip", ip.data());
        if(op == 0)
        {
          quasi_interpolate(*r1, *Iu.GetComponent(0), parent);
          quasi_interpolate(*r2, *Iu.GetComponent(1), parent);
          quasi_interpolate(pr, Ip, parent);
        }
        else
        {
          SolutionTransfer::apply(Iu, snap_r);
          SolutionTransfer::apply(Ip, snap_pr);
        }
        if(ref.get_matrix().pressure_projection_enabled())
          subtract_mean(Ip);
        // eta_u, eta_p in the reference spaces
        BlockVector diff(sol);
        TFEVectFunct2D Du(ref.get_velocity_space(), "Du", diff.get_entries(), 2);
        TFEFunction2D Dp(ref.get_pressure_space(), "Dp", diff.get_entries() + 2*n_u);
        const auto snap_Iu = SolutionTransfer::record(Iu);
        SolutionTransfer::apply(Du, snap_Iu);
        SolutionTransfer::apply(Dp, SolutionTransfer::record(Ip));
        for(size_t i = 0; i < diff.length(); ++i)
          diff.get_entries()[i] = sol.get_entries()[i] - diff.get_entries()[i];
        auto D1 = Du.GetComponent(0), D2 = Du.GetComponent(1);
        double H1 = 0., H2 = 0., H3 = 0., H4 = 0., nu2 = 0., np2 = 0.;
        double th1 = 0., th2 = 0., H2d = 0.;
        double T[5] = {0., 0., 0., 0., 0.}, W[5] = {0., 0., 0., 0., 0.};
        const double exponent = alpha ? 1. : 0.;
        for(int c = 0; c < coll->GetN_Cells(); ++c)
        {
          const TBaseCell* K = coarse_coll->GetCell(parent[c]);
          const double hK = K->GetDiameter();
          double dK, mK;
          compute_SPG_parameters(K->Get_hK(TDatabase::ParamDB->CELL_MEASURE),
                                 nu, delta0, mu0, equal_order, dK, mK);
          const Affine m(coll->GetCell(c));
          for(int j = 0; j < n_points; ++j)
          {
            const double w = w_ref[j]*std::abs(m.det);
            double d1[4], d2[4], dp[4], v1[4], v2[4];
            table_u.evaluate(*D1, c, m, j, d1);
            table_u.evaluate(*D2, c, m, j, d2);
            table_p.evaluate(Dp, c, m, j, dp);
            table_u.evaluate(*U1, c, m, j, v1);
            table_u.evaluate(*U2, c, m, j, v2);
            const double l2 = d1[0]*d1[0] + d2[0]*d2[0];
            const double g2 = d1[1]*d1[1] + d1[2]*d1[2] + d2[1]*d2[1] + d2[2]*d2[2];
            const double s1 = v1[0]*d1[1] + v2[0]*d1[2] + dp[1];
            const double s2 = v1[0]*d2[1] + v2[0]*d2[2] + dp[2];
            H1 += w*l2/dK;
            H2 += w*g2*(alpha ? dK : 1.);
            H4 += w*dK*(s1*s1 + s2*s2);
            nu2 += w*l2;
            np2 += w*dp[0]*dp[0];
            th1 += 16.*w*dK*nu*nu/(hK*hK)*g2;
            th2 += 16.*w*dK*nu*nu*(d1[3]*d1[3] + d2[3]*d2[3]);
            const double div_eta = d1[1] + d2[2];
            H2d += w*mK*div_eta*div_eta;
            // residual r_K of the computation
            double t1[4], t2[4], q[4], coeff[20];
            double *coeffs[1] = {coeff};
            const double X = m.x(xi[j], zeta[j]), Y = m.y(xi[j], zeta[j]);
            coeff_fct(1, &X, &Y, nullptr, coeffs);
            table_u.evaluate(*Ud1, c, m, j, t1);
            table_u.evaluate(*Ud2, c, m, j, t2);
            table_p.evaluate(P, c, m, j, q);
            const double R1 = coeff[1] - t1[0] + nu*v1[3]
                              - (v1[0]*v1[1] + v2[0]*v1[2]) - q[1];
            const double R2 = coeff[2] - t2[0] + nu*v2[3]
                              - (v1[0]*v2[1] + v2[0]*v2[2]) - q[2];
            const double div = v1[1] + v2[2], R = R1*R1 + R2*R2;
            T[0] += w*(R1*d1[0] + R2*d2[0]);
            T[1] -= w*div*dp[0];
            T[3] += w*dK*(R1*s1 + R2*s2);
            T[4] -= w*mK*div*div_eta;
            W[0] += w*std::min(hK*hK/(8.*nu), 40.*dK)*R;
            W[1] += w*80.*gamma*delta_max*div*div;
            W[3] += w*20.*dK*R;
            W[4] += w*std::min(80.*mK*mK/std::pow(dK, exponent),
                               2.*mK*mK/(8.*nu))*div*div;
            if(op == 0)
            {
              double g1[4], g2[4], gp[4];
              table_u.evaluate(*r1, c, m, j, g1);
              table_u.evaluate(*r2, c, m, j, g2);
              table_p.evaluate(pr, c, m, j, gp);
              for(int i = 0; i < 4; ++i)
              {
                g1[i] -= v1[i];
                g2[i] -= v2[i];
                gp[i] -= q[i];
              }
              const double c1 = v1[0]*g1[1] + v2[0]*g1[2];
              const double c2 = v1[0]*g2[1] + v2[0]*g2[2];
              Aee += w*(nu*(g1[1]*g1[1] + g1[2]*g1[2] + g2[1]*g2[1] + g2[2]*g2[2])
                        + c1*g1[0] + c2*g2[0] + mK*std::pow(g1[1] + g2[2], 2)
                        + dK*((c1 + gp[1] - nu*g1[3])*(c1 + gp[1])
                              + (c2 + gp[2] - nu*g2[3])*(c2 + gp[2])));
            }
          }
        }
        // facets of the coarse mesh; interior ones are visited twice
        for(int c = 0; c < coarse_coll->GetN_Cells(); ++c)
        {
          const TBaseCell* K = coarse_coll->GetCell(c);
          const int* edge_vertex;
          K->GetRefDesc()->GetShapeDesc()->GetEdgeVertex(edge_vertex);
          for(int e = 0; e < 3; ++e)
          {
            const TVertex* A = K->GetVertex(edge_vertex[2*e]);
            const TVertex* B = K->GetVertex(edge_vertex[2*e+1]);
            const double ex = B->GetX() - A->GetX(), ey = B->GetY() - A->GetY();
            const double length = std::sqrt(ex*ex + ey*ey);
            double u_max2 = 0., l2 = 0., jump2 = 0.;
            // outer normal, sign from the third vertex
            double nx = ey/length, ny = -ex/length;
            const TVertex* C = nullptr;
            for(int i = 0; i < 3; ++i)
              if(K->GetVertex(i) != A && K->GetVertex(i) != B)
                C = K->GetVertex(i);
            if(nx*(C->GetX() - A->GetX()) + ny*(C->GetY() - A->GetY()) > 0.)
            {
              nx = -nx;
              ny = -ny;
            }
            const TJoint* joint = K->GetJoint(e);
            const bool inner = joint->InnerJoint();
            int other = -1;
            if(inner)
            {
              const double d = 1.e-6*length;
              other = snap_u[0].find_cell(0.5*(A->GetX() + B->GetX()) + d*nx,
                                          0.5*(A->GetY() + B->GetY()) + d*ny);
            }
            // boundary facets contribute if they carry a Neumann condition
            bool neumann = false;
            int bd_comp = -1;
            double bd_t0 = 0., bd_t1 = 0.;
            if(joint->GetType() == BoundaryEdge || joint->GetType() == IsoBoundEdge)
            {
              const TBoundEdge* bd_edge = static_cast<const TBoundEdge*>(joint);
              bd_edge->GetParameters(bd_t0, bd_t1);
              bd_comp = bd_edge->GetBoundComp()->GetID();
              BoundCond cond;
              example.get_bc(0)(bd_comp, 0.5*(bd_t0 + bd_t1), cond);
              neumann = (cond == NEUMANN);
            }
            // nu grad(U) n on the facet from cell 'cell_no'
            auto flux = [&](int cell_no, double x, double y, double* r)
            {
              const Affine m(coarse_coll->GetCell(cell_no));
              double a, z;
              m.inverse(x, y, a, z);
              std::vector<double> pa(nd_c), pz(nd_c);
              bf_c->GetDerivatives(MultiIndex2D::D10, a, z, pa.data());
              bf_c->GetDerivatives(MultiIndex2D::D01, a, z, pz.data());
              const int* dof = u.GetFESpace2D()->GetGlobalDOF(cell_no);
              const double qa = (nx*m.by - ny*m.bx)/m.det;
              const double qz = (-nx*m.ay + ny*m.ax)/m.det;
              r[0] = r[1] = 0.;
              for(int i = 0; i < nd_c; ++i)
              {
                r[0] += nu*(qa*pa[i] + qz*pz[i])*u.GetValues()[dof[i]];
                r[1] += nu*(qa*pa[i] + qz*pz[i])*u.GetValues()[dof[i] + nc_u];
              }
            };
            for(int q = 0; q < n_sub; ++q)
              for(int j = 0; j < n1; ++j)
              {
                const double s = (q + 0.5*(1. + z1[j]))/n_sub;
                const double x = A->GetX() + s*ex, y = A->GetY() + s*ey;
                const double v1 = snap_u[0].evaluate(x, y);
                const double v2 = snap_u[1].evaluate(x, y);
                const double d1 = snap_r[0].evaluate(x, y) - snap_Iu[0].evaluate(x, y);
                const double d2 = snap_r[1].evaluate(x, y) - snap_Iu[1].evaluate(x, y);
                u_max2 = std::max(u_max2, v1*v1 + v2*v2);
                const double w = 0.5*w1[j]*length/n_sub;
                l2 += w*(d1*d1 + d2*d2);
                if(inner)
                {
                  // r_F = [-nu grad U] n, the pressure is continuous
                  double f1[2], f2[2];
                  flux(c, x, y, f1);
                  flux(other, x, y, f2);
                  jump2 += w*(std::pow(f1[0]-f2[0], 2) + std::pow(f1[1]-f2[1], 2));
                  T[2] -= w*(f1[0]*d1 + f1[1]*d2);
                }
                else if(neumann)
                {
                  // r_F = g - (nu grad U - P I) n
                  double f1[2], g1, g2;
                  flux(c, x, y, f1);
                  const double t_bd = bd_t0 + s*(bd_t1 - bd_t0);
                  example.get_bd(0)(bd_comp, t_bd, g1);
                  example.get_bd(1)(bd_comp, t_bd, g2);
                  const double P_F = snap_p.evaluate(x, y);
                  const double R1 = g1 - f1[0] + P_F*nx;
                  const double R2 = g2 - f1[1] + P_F*ny;
                  jump2 += w*(R1*R1 + R2*R2);
                  T[2] += w*(R1*d1 + R2*d2);
                }
              }
            H3 += (inner ? 0.5 : 1.)*u_max2*l2;
            if(inner || neumann)
              W[2] += (inner ? 0.5 : 1.)*jump2
                      *std::min(length/(8.*nu), 40./std::max(u_max2, 1.e-300));
          }
        }
        for(double v : {H1/aux2, H2/aux2, H3/aux2, H4/aux2,
                        std::sqrt(np2/(gamma*nu2)), np2/(gamma*delta_max*aux2),
                        th1/aux2, th2/aux2, H2d/aux2})
          hyp.push_back(v);
        for(double v : T)
          hyp.push_back(v/aux2);
        for(int i = 0; i < 5; ++i)
          hyp.push_back(std::abs(T[i])/(W[i] + aux2/40.));
      }
      // reproduction of discrete functions by the quasi-interpolant
      std::vector<double> iu(u.GetValues(), u.GetValues() + 2*nc_u);
      TFEVectFunct2D Iu(u.GetFESpace2D(), "Iu", iu.data(), 2);
      quasi_interpolate(*U1, *Iu.GetComponent(0), parent);
      quasi_interpolate(*U2, *Iu.GetComponent(1), parent);
      double num = 0., den = 0.;
      for(size_t i = 0; i < 2*nc_u; ++i)
      {
        num += std::pow(iu[i] - u.GetValues()[i], 2);
        den += std::pow(u.GetValues()[i], 2);
      }
      hyp.push_back(den > 0. ? std::sqrt(num/den) : 0.);
      hyp.push_back(Aee/aux2);
    }
    auto norm = [&](const double* s)
    { return has_exact ? std::sqrt(s[0] + s[1] + s[2]) : -1.; };
    Output::print("auxiliary problem, t = ", t, ": ||e||_spg = ",
                  std::sqrt(aux2), ", H0 = ", H0, ", kappa = ", kappa,
                  ", neglected part = ", norm(neg), ", error = ", norm(err),
                  ", eta = ", eta, ", dofs of the reference = ", sol.length());
    const bool first = (n_lines++ == 0);
    std::ofstream out(file_name, first ? std::ios::trunc : std::ios::app);
    if(!out)
      ErrThrow("AuxiliaryProblemCheck: cannot write ", file_name);
    if(first)
      out << "# t  aux  aux_grad  aux_div  aux_supg  conv  H0  kappa  neglected"
             "  error  eta  dofs_ref"
             "  qi_H1  qi_H2  qi_H3  qi_H4  qi_H5  qi_H15  qi_Th1  qi_Th2"
             "  qi_H2d  qi_T1  qi_T2  qi_T3  qi_T4  qi_T5  qi_M1  qi_M2  qi_M3"
             "  qi_M4  qi_M5"
             "  ni_H1  ni_H2  ni_H3  ni_H4  ni_H5  ni_H15  ni_Th1  ni_Th2"
             "  ni_H2d  ni_T1  ni_T2  ni_T3  ni_T4  ni_T5  ni_M1  ni_M2  ni_M3"
             "  ni_M4  ni_M5"
             "  repro  Aee\n";
    out << std::scientific << std::setprecision(6) << t << " " << std::sqrt(aux2)
        << " " << std::sqrt(aux[0]) << " " << std::sqrt(aux[1]) << " "
        << std::sqrt(aux[2]) << " " << conv << " " << H0 << " " << kappa << " "
        << norm(neg) << " " << norm(err) << " " << eta << " " << sol.length();
    for(double v : hyp)
      out << " " << v;
    out << "\n";
  }
  TDatabase::ParamDB->VELOCITY_SPACE = k;
  TDatabase::ParamDB->PRESSURE_SPACE = l;
  set_SPG_delta_cap(cap);
}
