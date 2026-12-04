// =============================================================================
// SUPG in space with cGP(k) / dG(k) in time (Ahmed & Matthies, JSC 67 (2016)) for the
// time-dependent convection-diffusion-reaction equation in 3D, on a fixed mesh, with the
// adaptive time step control of Ahmed & John, CMAME 285 (2015) (post-processing indicator,
// PC11 or PID controller). The 3D counterpart of tcd2d_vtsupg without mesh adaptivity
// (adaptive_mesh: false). For Q2 on hexahedra the slab systems are solved with GMRES
// (vtsupg_solver gmres). vtsupg_probe (with vtsupg_probe_x, _y, _z) writes u_h at that point into the table of the
// accepted steps (adaptive_table_file, last column), e.g. the centre of the outlet
// (1, 0.4375, 0.5625) of Example 2 of Ahmed & John (2015) (example 0 of Example_TimeCD3D).
// Input file: data/input_files/tcd3d_vtsupg_aj2015_ex2.dat
// =============================================================================
#include "Database.h"
#include "Domain.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"
#include "TimeConvectionDiffusion_VariationalSUPG.h"
#include "VariationalAdaptiveTimeLoop.h"

#include <chrono>
#include <iomanip>

namespace
{
/// the time loop needs an estimator object; in 3D the mesh is not adapted
class NoEstimator : public ErrorEstimator<3>
{
  public:
    explicit NoEstimator(const ParameterDatabase& db) : ErrorEstimator<3>(db) {}
    void info() override {}
};
} // namespace

int main(int argc, char* argv[])
{
  ParameterDatabase defaults("TCD3D variational SUPG defaults");
  defaults.add("vtsupg_nodal_output", "", "file for x y z u m at the final time");
  defaults.merge(TimeConvectionDiffusion_VariationalSUPG::default_database(), true);
  defaults.merge(VariationalAdaptiveTimeLoop::default_database(), true);
  defaults.merge(ErrorEstimator<3>::default_error_estimator_database(), true);
  defaults["adaptive_mesh"] = false;
  defaults["vtsupg_solver"].set<std::string>("gmres");
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);
  defaults.merge(parmoon_db, true);
  parmoon_db = defaults;

  TDomain domain(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);
  Example_TimeCD3D example(parmoon_db);
  VariationalTimeScheme scheme(parmoon_db["vtsupg_scheme"].get<std::string>());
  NoEstimator estimator(parmoon_db);
  auto t0 = std::chrono::steady_clock::now();
  TimeConvectionDiffusion_VariationalSUPG* last = nullptr;
  VariationalAdaptiveTimeLoop loop(
    domain, parmoon_db, estimator,
    [&]() -> std::unique_ptr<AdaptiveVariationalSystem>
    {
      last = new TimeConvectionDiffusion_VariationalSUPG(domain, parmoon_db, example, scheme);
      return std::unique_ptr<AdaptiveVariationalSystem>(last);
    },
    scheme);
  Output::print("TCD3D variational SUPG: ", last->get_n_dofs(), " dofs, ",
                last->get_collection()->GetN_Cells(), " cells, scheme ", scheme.name());
  loop.run();
  double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  auto e = last->errors();
  Output::print(std::setprecision(10), "VariationalSUPG 3D result at t = ", last->get_time(),
                " (", scheme.name(), ")");
  Output::print(std::setprecision(10), "  L2 norm of u_h: ", e[0], "   min u: ", e[3],
                "   max u: ", e[4]);
  Output::print("  steps ", loop.accepted(), " accepted, ", loop.rejected(), " rejected; dofs ",
                last->get_n_dofs(), "; GMRES iterations ", last->gmres_iterations());
  Output::print("  solve time ", wall, " s");
  std::string nodal = parmoon_db["vtsupg_nodal_output"];
  if(!nodal.empty())
    last->write_nodal(nodal);
  parmoon::parmoon_finalize();
}
