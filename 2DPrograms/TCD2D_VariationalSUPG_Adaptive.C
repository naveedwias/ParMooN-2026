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
// vtadapt_discretisation: afc replaces SUPG by the algebraic stabilisation of
// SpaceTimeAFC with the options vtafc_* (e.g. AFC S2-MR: vtafc_limiting
// spacetime, vtafc_relax smooth1, vtafc_gamma_t 4, vtafc_mass consistent,
// vtafc_relax_space smooth), see TimeConvectionDiffusion_AdaptiveAFC.h; the time
// scheme is then vtafc_scheme. Defaults of this program for afc: vtafc_solver hybrid,
// vtafc_newton_stall 0 (Anderson acceleration from the start; tcd2d_vtafc keeps Newton).
// =============================================================================
#include "CDErrorEstimator.h"
#include "Database.h"
#include "Domain.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"
#include "TimeConvectionDiffusion_AdaptiveAFC.h"
#include "TimeConvectionDiffusion_VariationalSUPG.h"
#include "VariationalAdaptiveTimeLoop.h"

#include <chrono>
#include <fstream>
#include <iomanip>

int main(int argc, char* argv[])
{
  ParameterDatabase defaults("TCD2D variational SUPG adaptive defaults");
  defaults.add("tcd_estimator_mu0", 0., "lower bound mu_0 of c - div(b)/2 in the estimator",
               0., 1.e10);
  defaults.add("vtsupg_nodal_output", "", "file for x y u m at the final time (P1)");
  defaults.add("vtsupg_reference_nodal", "",
               "file x y u m of a reference solution at the final time on the same mesh (e.g. "
               "vtsupg_nodal_output of a run with a small step): prints the L2 and SUPG norm of "
               "u_h - u_ref (time error with the spatial error removed)");
  defaults.add("vtadapt_discretisation", "supg",
               "discretisation in space: supg, or afc (SpaceTimeAFC with the vtafc_* options)",
               {"supg", "afc"});
  defaults.merge(TimeConvectionDiffusion_VariationalSUPG::default_database(), true);
  defaults.merge(TimeConvectionDiffusion_VariationalAFC<2>::default_database(), true);
  defaults.merge(VariationalAdaptiveTimeLoop::default_database(), true);
  defaults.merge(ErrorEstimator<2>::default_error_estimator_database(), true);
  // AFC on adaptive meshes: Anderson acceleration with the low-order slab matrix instead of
  // Newton (3-5x faster for the rotating bodies at the same residual tolerance, see
  // scripts/convection_diffusion/time_dependent/variational_time/README.md); an input file may still set vtafc_solver: newton
  defaults["vtafc_solver"].set<std::string>("hybrid");
  defaults["vtafc_newton_stall"] = (size_t)0;
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);
  defaults.merge(parmoon_db, true);
  parmoon_db = defaults;
  parmoon_db["estimator_type"] = 5;  // John-Novo SUPG estimator
  TDatabase::ParamDB->INTERNAL_COERCIVITY = parmoon_db["tcd_estimator_mu0"];

  TDomain domain(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);
  Example_TimeCD2D example(parmoon_db);
  const bool use_afc = parmoon_db["vtadapt_discretisation"].is("afc");
  // example 20 with afc: the convection is separable, b = s(t) b_0, and the AFC operator is
  // scaled by s(t_i) at the time nodes (Example_TimeCD2D::convection_time_factor)
  VariationalTimeScheme scheme(
    parmoon_db[use_afc ? "vtafc_scheme" : "vtsupg_scheme"].get<std::string>());
  CDErrorEstimator<2> estimator(parmoon_db);
  auto t0 = std::chrono::steady_clock::now();
  VariationalAdaptiveTimeLoop loop(
    domain, parmoon_db, estimator,
    [&](TDomain& dom) -> std::unique_ptr<AdaptiveVariationalSystem>
    {
      if(use_afc)
        return std::unique_ptr<AdaptiveVariationalSystem>(
          new TimeConvectionDiffusion_AdaptiveAFC(dom, parmoon_db, example));
      return std::unique_ptr<AdaptiveVariationalSystem>(
        new TimeConvectionDiffusion_VariationalSUPG(dom, parmoon_db, example, scheme));
    },
    scheme);
  loop.run();
  double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  auto& sys = loop.get_system();
  auto e = sys.errors();
  Output::print(std::setprecision(10), use_afc ? "VariationalAFC (adaptive) result at t = "
                                               : "VariationalSUPG result at t = ", sys.get_time(),
                " (", scheme.name(), ")");
  Output::print(std::setprecision(10), "  L2      : ", e[0]);
  Output::print(std::setprecision(10), "  H1-semi : ", e[1]);
  Output::print(std::setprecision(10), use_afc ? "  d_h     : " : "  SUPG    : ", e[2]);
  Output::print(std::setprecision(10), "  min u   : ", e[3], "   max u: ", e[4],
                "   integral: ", e[5]);
  Output::print("  steps ", loop.accepted(), " accepted, ", loop.rejected(), " rejected; cells ",
                sys.get_collection()->GetN_Cells(), ", dofs ", sys.get_n_dofs(),
                "; sum of dofs over the steps ", loop.dof_steps());
  Output::print("  solve time ", wall, " s");
  std::string ref = parmoon_db["vtsupg_reference_nodal"];
  if(!ref.empty())
  {
    auto* supg = dynamic_cast<TimeConvectionDiffusion_VariationalSUPG*>(&sys);
    if(!supg)
      ErrThrow("vtsupg_reference_nodal needs vtadapt_discretisation: supg");
    std::ifstream is(ref);
    if(!is)
      ErrThrow("cannot read ", ref);
    std::vector<double> v;
    double x, y, uu, m;
    while(is >> x >> y >> uu >> m)
      v.push_back(uu);
    auto d = supg->difference_norms(v);
    Output::print(std::setprecision(10), "  reference difference L2 ", d[0], " SUPG ", d[1]);
  }
  std::string nodal = parmoon_db["vtsupg_nodal_output"];
  if(!nodal.empty())
    sys.write_nodal(nodal);
  parmoon::parmoon_finalize();
}
