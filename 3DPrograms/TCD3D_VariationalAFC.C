// Time-dependent convection-diffusion-reaction, P1 on tetrahedra, with the variational time
// discretisations cGP(k) / dG(k) and algebraic stabilisations in space and time (stage 1, stage
// 2 = space-time AFC, relaxations, consistent-mass correction, limiting towards a low-order
// solution). See TimeConvectionDiffusion_VariationalAFC.h and SpaceTimeAFC.h; input file:
// data/input_files/tcd3d_variational_afc.dat
#include "Database.h"
#include "Domain.h"
#include "ParMooN.h"
#include "TimeConvectionDiffusion_VariationalAFC.h"

int main(int argc, char* argv[])
{
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);
  TDomain domain(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);
  Example_TimeCD3D example(parmoon_db);
  TimeConvectionDiffusion_VariationalAFC<3> tcd(domain, parmoon_db, example);
  tcd.solve();
  tcd.output();
  parmoon::parmoon_finalize();
}
