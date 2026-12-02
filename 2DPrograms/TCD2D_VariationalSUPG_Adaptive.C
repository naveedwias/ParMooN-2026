// =============================================================================
// SUPG with cGP(k) / dG(k) in time (Ahmed & Matthies, JSC 67 (2016)) for the
// time-dependent convection-diffusion-reaction equation, adaptive in space
// (John-Novo estimator, refinement and coarsening, as in de Frutos,
// Garcia-Archilla, John, Novo, CMAME 273 (2014)) and in time (post-processing
// indicator of cGP / dG). See TimeConvectionDiffusion_VariationalSUPG.h and
// VariationalAdaptiveTimeLoop.h. Parameters: vtsupg_* (scheme, time
// adaptivity), adaptive_* (mesh), tcd_estimator_mu0, vtsupg_nodal_output.
// With adaptive_mesh: false and vtsupg_adaptive_time: false the program runs
// SUPG / cGP(k), dG(k) on a fixed mesh with a fixed step.
// =============================================================================
#include "CDErrorEstimator.h"
#include "Database.h"
#include "Domain.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"
#include "TimeConvectionDiffusion_VariationalSUPG.h"
#include "VariationalAdaptiveTimeLoop.h"

#include <chrono>
#include <iomanip>

int main(int argc, char* argv[])
{
  ParameterDatabase defaults("TCD2D variational SUPG adaptive defaults");
  defaults.add("tcd_estimator_mu0", 0., "lower bound mu_0 of c - div(b)/2 in the estimator",
               0., 1.e10);
  defaults.add("vtsupg_nodal_output", "", "file for x y u m at the final time (P1)");
  defaults.merge(TimeConvectionDiffusion_VariationalSUPG::default_database(), true);
  defaults.merge(VariationalAdaptiveTimeLoop::default_database(), true);
  defaults.merge(ErrorEstimator<2>::default_error_estimator_database(), true);
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);
  defaults.merge(parmoon_db, true);
  parmoon_db = defaults;
  parmoon_db["estimator_type"] = 5;  // John-Novo SUPG estimator
  TDatabase::ParamDB->INTERNAL_COERCIVITY = parmoon_db["tcd_estimator_mu0"];

  TDomain domain(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);
  Example_TimeCD2D example(parmoon_db);
  VariationalTimeScheme scheme(parmoon_db["vtsupg_scheme"].get<std::string>());
  CDErrorEstimator<2> estimator(parmoon_db);
  auto t0 = std::chrono::steady_clock::now();
  VariationalAdaptiveTimeLoop loop(
    domain, parmoon_db, estimator,
    [&]() { return std::unique_ptr<TimeConvectionDiffusion_VariationalSUPG>(
              new TimeConvectionDiffusion_VariationalSUPG(domain, parmoon_db, example, scheme)); },
    scheme);
  loop.run();
  double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  auto& sys = loop.get_system();
  auto e = sys.errors();
  Output::print(std::setprecision(10), "VariationalSUPG result at t = ", sys.get_time(),
                " (", scheme.name(), ")");
  Output::print(std::setprecision(10), "  L2      : ", e[0]);
  Output::print(std::setprecision(10), "  H1-semi : ", e[1]);
  Output::print(std::setprecision(10), "  SUPG    : ", e[2]);
  Output::print(std::setprecision(10), "  min u   : ", e[3], "   max u: ", e[4],
                "   integral: ", e[5]);
  Output::print("  steps ", loop.accepted(), " accepted, ", loop.rejected(), " rejected; cells ",
                sys.get_collection()->GetN_Cells(), ", dofs ", sys.get_n_dofs(),
                "; sum of dofs over the steps ", loop.dof_steps());
  Output::print("  solve time ", wall, " s");
  std::string nodal = parmoon_db["vtsupg_nodal_output"];
  if(!nodal.empty())
    sys.write_nodal(nodal);
  parmoon::parmoon_finalize();
}
