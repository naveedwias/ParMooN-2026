// =============================================================================
// Check (not part of a study): the residual estimator for AFC of CDErrorEstimator_AFC
// (estimator_type 0, energy norm, with the term of the AFC stabilisation) and the SUPG-norm
// estimator of John & Novo (CDErrorEstimator, estimator_type 5) applied to the same steady AFC
// solution, against the true errors, for an example with a known solution on one mesh.
//
// Prints one line
//   ESTCHECK dofs h L2 H1 SD energy eta_el eta_edge eta_afc eta_full eta_jn
//            eff_el eff_full eff_jn jaccard
// with energy = (eps |e|_1^2 + c ||e||_2^2)^(1/2) (c the reaction at the centre of the domain),
// eta_el, eta_edge, eta_afc the cell-residual, jump and AFC parts of CDErrorEstimator_AFC,
// eta_full its global value (= (eta_el^2 + eta_edge^2 + eta_afc^2)^(1/2), all three enter
// eta_K), eta_jn the John-Novo estimator,
// eff_* = eta / energy (eta_jn / SD), and jaccard the overlap of the cells marked by bulk
// marking (theta 0.5) with the eta_K of the two estimators.
// CDErrorEstimator_AFC::info() writes its global value into
// TDatabase::ParamDB->INTERNAL_COERCIVITY (mu_0 of the John-Novo weights); it is restored here.
// Usage: parmoon_cd2d_afc_estimator_check <input file>
// =============================================================================
#include "CDErrorEstimator.h"
#include "CDErrorEstimator_AFC.h"
#include "ConvectionDiffusion_AFC.h"
#include "Database.h"
#include "Domain.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <set>

namespace
{
std::set<int> bulk(const std::vector<double>& eta, double theta)
{
  std::vector<int> order(eta.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) { return eta[a] > eta[b]; });
  double total = 0.0, cum = 0.0;
  for(double e : eta)
    total += e * e;
  std::set<int> m;
  for(int c : order)
  {
    if(cum >= theta * total)
      break;
    cum += eta[c] * eta[c];
    m.insert(c);
  }
  return m;
}
} // namespace

int main(int argc, char* argv[])
{
  parmoon::parmoon_initialize(argc, argv);
  ParameterDatabase parmoon_db = ParameterDatabase::parmoon_default_database();
  parmoon_db.merge(ErrorEstimator<2>::default_error_estimator_database());
  parmoon_db.read(argv[1]);
  TDomain domain(parmoon_db);
  domain.refine_and_get_hierarchy_of_collections(parmoon_db);

  ConvectionDiffusion_AFC<2> cd2d(domain, parmoon_db);
  cd2d.assemble_poisson();
  cd2d.solve_poisson();
  cd2d.assemble(0);
  cd2d.solve(0);
  if(cd2d.get_db()["algebraic_flux_correction"].is("afc"))
  {
    size_t max_it = cd2d.get_db()["afc_nonlinloop_maxit"];
    for(unsigned int k = 1;; k++)
      if(cd2d.solve(k) || k >= max_it)
        break;
  }
  cd2d.output();   // computes the errors (output_compute_errors)

  const double mu0 = TDatabase::ParamDB->INTERNAL_COERCIVITY;
  ParameterDatabase db_afc(parmoon_db);
  db_afc["estimator_type"] = 0;
  CDErrorEstimator_AFC<2> est_afc(db_afc);
  est_afc.estimate(cd2d.get_example(), cd2d.get_function(), cd2d.get_afc_D_entries(),
                   cd2d.get_afc_alphas(), cd2d.get_initial_fe_function());
  est_afc.info();
  TDatabase::ParamDB->INTERNAL_COERCIVITY = mu0;   // info() overwrites mu_0

  ParameterDatabase db_jn(parmoon_db);
  db_jn["estimator_type"] = 5;
  CDErrorEstimator<2> est_jn(db_jn);
  est_jn.estimate(cd2d.get_example(), cd2d.get_function());

  // reaction at the centre of the domain for the energy norm
  double x = 0.5, y = 0.5;
  std::vector<double> store(20, 0.0);
  double* cf[1] = {store.data()};
  cd2d.get_example().get_coeffs()(1, &x, &y, nullptr, cf);
  const double eps = cf[0][0], c = cf[0][3];
  const double L2 = cd2d.get_L2_error(), H1 = cd2d.get_H1_semi_error(), SD = cd2d.get_SD_error();
  const double energy = std::sqrt(eps * H1 * H1 + c * L2 * L2);
  const double el = est_afc.get_estimated_element_error(), ed = est_afc.get_estimated_edge_error(),
               af = est_afc.get_estimated_afc_error();
  const double full = est_afc.get_estimated_global_error();
  const double jn = est_jn.get_estimated_global_error();
  auto ma = bulk(est_afc.get_eta_K(), 0.5), mj = bulk(est_jn.get_eta_K(), 0.5);
  std::vector<int> inter;
  std::set_intersection(ma.begin(), ma.end(), mj.begin(), mj.end(), std::back_inserter(inter));
  const double jac = (double)inter.size() / (ma.size() + mj.size() - inter.size());
  const TCollection* coll = cd2d.get_space()->GetCollection();
  double h = 0.0;
  for(int i = 0; i < coll->GetN_Cells(); ++i)
    h = std::max(h, coll->GetCell(i)->GetDiameter());
  Output::print(std::setprecision(6), "ESTCHECK ", cd2d.get_space()->get_n_dof(), " ", h, " ", L2,
                " ", H1, " ", SD, " ", energy, " ", el, " ", ed, " ", af, " ", full, " ", jn, " ",
                el / energy, " ", full / energy, " ", jn / SD, " ", jac);
  parmoon::parmoon_finalize();
}
