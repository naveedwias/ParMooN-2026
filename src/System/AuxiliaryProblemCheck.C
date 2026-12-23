#include "AuxiliaryProblemCheck.h"
#include "BaseCell.h"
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
    const bool has_exact = (example.get_exact().size() >= 3
                            && example.get_exact(0) != nullptr
                            && example.get_exact(2) != nullptr);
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
             "  error  eta  dofs_ref\n";
    out << std::scientific << std::setprecision(6) << t << " " << std::sqrt(aux2)
        << " " << std::sqrt(aux[0]) << " " << std::sqrt(aux[1]) << " "
        << std::sqrt(aux[2]) << " " << conv << " " << H0 << " " << kappa << " "
        << norm(neg) << " " << norm(err) << " " << eta << " " << sol.length()
        << "\n";
  }
  TDatabase::ParamDB->VELOCITY_SPACE = k;
  TDatabase::ParamDB->PRESSURE_SPACE = l;
  set_SPG_delta_cap(cap);
}
