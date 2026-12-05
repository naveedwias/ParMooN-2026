// =============================================================================
// Time-dependent Navier-Stokes equations with cGP(k) / dG(k) in time and the
// SUPG/PSPG/grad-div method in space, adaptive in space (estimator of Afzal, Ahmed,
// John 2026 in transient mode, refinement and coarsening) and in time
// (post-processing indicator of cGP / dG, controllers PC11 / PID / elementary).
// See TimeNavierStokes_Variational.h and VariationalAdaptiveTimeLoop.h.
//
// Parameters: vtnse_* (scheme, Picard iteration, cGP pressure rows), vtsupg_* of the
// loop (time adaptivity: vtsupg_adaptive_time, vtsupg_tolt, vtsupg_controller, ...),
// adaptive_* (mesh), spg_* (stabilisation and estimator), tnse_initial_value,
// tnse_dt_alpha, vtnse_table_file (all columns per accepted step).
// With adaptive_mesh: false and vtsupg_adaptive_time: false the program runs a fixed
// mesh with a fixed step (time_step_length).
// Required: NSTYPE 14, space_discretization_type supg_pspg_graddiv, problem_type 5,
// conforming triangular meshes, Example_TimeNSE2D (e.g. 23, 28, 32, 35, 36, 37).
// =============================================================================
#include "Database.h"
#include "Domain.h"
#include "Example_TimeNSE2D.h"
#include "MooNMD_Io.h"
#include "NSE_SPG_ErrorEstimator.h"
#include "ParMooN.h"
#include "TimeNavierStokes_Variational.h"
#include "VariationalAdaptiveTimeLoop.h"

#include <chrono>
#include <fstream>
#include <iomanip>

int main(int argc, char* argv[])
{
  ParameterDatabase defaults("TNSE2D variational adaptive defaults");
  defaults.add("vtnse_table_file", "", "table with all columns per accepted step (empty: none)");
  defaults.add("vtnse_nodal_output", "", "file x y u1 u2 0 per velocity dof at the final time");
  defaults.add("vtnse_reference_nodal", "",
               "file of vtnse_nodal_output of a reference run on the same mesh (e.g. a small "
               "step): prints the L2 norm of u_h - u_ref at the final time (the time error "
               "without the spatial error)");
  defaults.merge(NavierStokes<2>::default_nse_database(), true);
  defaults.merge(NSE_SPG_ErrorEstimator::default_spg_estimator_database(), true);
  defaults.merge(TimeNavierStokes_Variational::default_database(), true);
  defaults.merge(VariationalAdaptiveTimeLoop::default_database(), true);
  defaults["vtadapt_vtk_name"].set<std::string>("tnse2d_vt", false);
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);
  defaults.merge(parmoon_db, true);
  parmoon_db = defaults;

  TDatabase::ParamDB->RE_NR = parmoon_db["reynolds_number"];
  TDatabase::ParamDB->INTERNAL_PROBLEM_LINEAR = 0;
  TDatabase::ParamDB->FLOW_PROBLEM_TYPE = 5;
  parmoon_db["problem_type"] = 5;
  if(!parmoon_db["space_discretization_type"].is("supg_pspg_graddiv"))
    ErrThrow("space_discretization_type must be supg_pspg_graddiv");
  if(TDatabase::ParamDB->NSTYPE != 14)
    ErrThrow("NSTYPE must be 14");

  TDomain domain(parmoon_db);
  check_parameters_consistency_NSE(parmoon_db);
  Example_TimeNSE2D example(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);
  NSE_SPG_ErrorEstimator estimator(parmoon_db);
  VariationalTimeScheme scheme(parmoon_db["vtnse_scheme"].get<std::string>());
  if(scheme.is_cgp() && scheme.degree() < 1)
    ErrThrow("cGP(k) needs k >= 1");
  Output::print("time discretisation ", scheme.name());

  auto table = std::make_shared<TimeNavierStokes_Variational::Table>();
  std::string tf = parmoon_db["vtnse_table_file"];
  if(!tf.empty())
    table->os.open(tf);

  auto t0 = std::chrono::steady_clock::now();
  VariationalAdaptiveTimeLoop loop(
    domain, parmoon_db, estimator,
    [&](TDomain& dom) -> std::unique_ptr<AdaptiveVariationalSystem>
    {
      return std::unique_ptr<AdaptiveVariationalSystem>(
        new TimeNavierStokes_Variational(dom, parmoon_db, example, scheme, table));
    },
    scheme);
  loop.run();
  double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  auto& sys = loop.get_system();
  auto e = sys.errors();
  Output::print(std::setprecision(10), "VariationalNSE result at t = ", sys.get_time(), " (",
                scheme.name(), ")");
  Output::print(std::setprecision(10), "  L2(u)     : ", e[0]);
  Output::print(std::setprecision(10), "  H1(u)     : ", e[1]);
  Output::print(std::setprecision(10), "  L2(p)     : ", e[2]);
  Output::print(std::setprecision(10), "  L2(div u) : ", e[3]);
  Output::print(std::setprecision(10), "  E_kin     : ", e[5]);
  Output::print("  steps ", loop.accepted(), " accepted, ", loop.rejected(), " rejected; cells ",
                sys.get_collection()->GetN_Cells(), ", dofs ", sys.get_n_dofs(),
                "; sum of dofs over the steps ", loop.dof_steps());
  Output::print("  solve time ", wall, " s");
  std::string ref = parmoon_db["vtnse_reference_nodal"];
  if(!ref.empty())
  {
    auto* vt = dynamic_cast<TimeNavierStokes_Variational*>(&sys);
    std::ifstream is(ref);
    if(!is)
      ErrThrow("cannot read ", ref);
    std::vector<double> u1, u2;
    double x, y, a, b, z;
    while(is >> x >> y >> a >> b >> z)
    {
      u1.push_back(a);
      u2.push_back(b);
    }
    const size_t n_u = u1.size();
    std::vector<double> diff(vt->state());
    if(diff.size() < 2 * n_u)
      ErrThrow("vtnse_reference_nodal: the reference has more dofs than this run");
    for(size_t i = 0; i < n_u; ++i)
    {
      diff[i] -= u1[i];
      diff[n_u + i] -= u2[i];
    }
    Output::print(std::setprecision(10), "  reference difference L2(u) ", vt->l2_velocity(diff.data()));
  }
  std::string nodal = parmoon_db["vtnse_nodal_output"];
  if(!nodal.empty())
    sys.write_nodal(nodal);
  Output::print("\n", loop.get_table());
  parmoon::parmoon_finalize();
}
