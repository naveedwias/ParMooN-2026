/**
 * Test of the adaptive time loop (AdaptiveTimeLoop with TrapezoidalAB2) without a flow problem.
 * The system is the scalar equation u' = cos(t+1), and the indicators are a given function of the
 * mesh, eta_K = 32 h_K^2 exp(-|x_K - m(t)|^2/0.02) with a moving centre m(t). One regular
 * refinement divides them by about four.
 *  1. Initial mesh: TOL_2 is close to TOL_1, so the rule eta_K < TOL_2 would coarsen the cells
 *     which were refined one step before, and the mesh would oscillate. With
 *     adaptive_coarsening_parent_factor it has to settle with no cell above TOL_1.
 *  2. Time loop: the mesh follows the centre, and the domain must not collect the grids of all
 *     mesh changes.
 *  3. A step whose result is NaN has to stop the loop (the time would become NaN as well, and the
 *     loop would never end).
 *  4. Special cases of TDomain::delete_grid_collection and Example2D::has_exact_solution.
 */
#include "AdaptiveTimeLoop.h"
#include "BaseCell.h"
#include "Collection.h"
#include "Database.h"
#include "Domain.h"
#include "ErrorEstimator.h"
#include "Example2D.h"
#include "MainUtilities.h"
#include "MooNMD_Io.h"
#include "ParMooN.h"
#include "Vertex.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>

namespace
{
const double tol1 = 0.1, tol2 = 0.08;
const int initial_level = 3, max_level = 7;

void check(bool ok, const std::string& what, double value)
{
  std::cout << (ok ? "  ok    " : "  FAIL  ") << what << ": " << value << std::endl;
  if(!ok)
    ErrThrow("adaptive_time_loop_test: ", what);
}

class GivenIndicators : public ErrorEstimator<2>
{
  public:
    explicit GivenIndicators(const ParameterDatabase& db) : ErrorEstimator<2>(db) {}
    void info() override {}
    int n_estimates = 0;
    int n_above_tol1 = 0; // of the last estimate, without the cells on the finest level

    void estimate(const TCollection* coll, double t)
    {
      ++n_estimates;
      n_above_tol1 = 0;
      currentCollection = coll;
      eta_K.assign(coll->GetN_Cells(), 0.);
      estimated_global_error = maximal_local_error = 0.;
      for(int c = 0; c < coll->GetN_Cells(); ++c)
      {
        const TBaseCell* cell = coll->GetCell(c);
        double x = 0., y = 0.;
        for(int k = 0; k < 3; ++k)
        {
          x += cell->GetVertex(k)->GetX()/3.;
          y += cell->GetVertex(k)->GetY()/3.;
        }
        const double h = cell->GetDiameter();
        const double r2 = std::pow(x - 0.3 - 0.4*t, 2) + std::pow(y - 0.5, 2);
        eta_K[c] = 32.*h*h*std::exp(-r2/0.02);
        estimated_global_error += eta_K[c]*eta_K[c];
        maximal_local_error = std::max(maximal_local_error, eta_K[c]);
        if(eta_K[c] > tol1 && coll->GetCell(c)->GetGeoLevel() < max_level)
          ++n_above_tol1;
      }
      estimated_global_error = std::sqrt(estimated_global_error);
    }
};

class ScalarSystem : public AdaptiveTimeSystem
{
  public:
    struct State { double t, u, d, d_old, u_saved, d_saved, u_p; };
    State s = {0., 0., 0., 0., 0., 0., 0.};
    const TCollection* coll;
    static int n_systems, n_steps, nan_step;

    explicit ScalarSystem(const TDomain& domain)
     : coll(domain.get_grid_collections().front()) { ++n_systems; }

    static double f(double t) { return std::cos(t + 1.); }
    void step(double t, double k, bool be)
    {
      if(++n_steps > 2000) // not a runtime_error: the test fails instead of running forever
        throw std::logic_error("adaptive_time_loop_test: the loop does not end");
      s.t = t + k;
      s.u = s.u_saved + (be ? k*f(t+k) : 0.5*k*(f(t+k) + s.d_saved));
      s.d = be ? f(t+k) : 2./k*(s.u - s.u_saved) - s.d_saved;
      if(be)
        s.d_old = s.d;
      if(n_steps == nan_step)
        s.u = std::numeric_limits<double>::quiet_NaN();
    }
    // --- TrapezoidalAB2_System
    void save_state() override { s.u_saved = s.u; s.d_saved = s.d; }
    void restore_state() override { s.u = s.u_saved; s.d = s.d_saved; }
    void predict(double k, double r) override
    { s.u_p = s.u + 0.5*k*((2. + r)*s.d - r*s.d_old); }
    void tr_step(double t, double k) override { step(t, k, false); }
    void be_step(double t, double k) override { step(t, k, true); }
    double predictor_difference_norm() override { return std::abs(s.u - s.u_p); }
    void average_with_saved(double t_mid) override
    { s.t = t_mid; s.u = 0.5*(s.u + s.u_saved); s.d = 0.5*(s.d + s.d_saved); }
    void shift_derivative() override { s.d_old = s.d_saved; }
    // --- AdaptiveTimeSystem
    void initialize() override { s.d = s.d_old = f(0.); }
    void estimate(ErrorEstimator<2>& est) override
    { dynamic_cast<GivenIndicators&>(est).estimate(coll, s.t); }
    const TCollection* get_collection() const override { return coll; }
    int get_n_dofs() const override { return 1; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override { return {}; }
    void apply_state(const std::vector<SolutionTransfer::Snapshot>&) override {}
    void copy_time_state(const AdaptiveTimeSystem& old) override
    { s = dynamic_cast<const ScalarSystem&>(old).s; }
    double exact_error() const override
    { return std::abs(s.u - (std::sin(s.t + 1.) - std::sin(1.))); }
    void output(int) override {}
};
int ScalarSystem::n_systems = 0;
int ScalarSystem::n_steps = 0;
int ScalarSystem::nan_step = -1;

void known(double x, double y, double* values)
{
  values[0] = x*y;
  values[1] = y;
  values[2] = x;
  values[3] = 0.;
}

/// run f, return true if it throws a runtime_error (ErrThrow)
template <class F>
bool throws(F f)
{
  try { f(); }
  catch(const std::runtime_error&) { return true; }
  return false;
}
} // namespace

int main(int, char**)
{
  parmoon::parmoon_initialize();
  Output::setVerbosity(1);
  ParameterDatabase db = ParameterDatabase::parmoon_default_database();
  db.merge(TDomain::default_domain_parameters(), true);
  db.merge(AdaptiveTimeLoop::default_database(), true);
  db["boundary_file"].set<std::string>("Default_UnitSquare", false);
  db["geo_file"].set<std::string>("TwoTriangles", false);
  db["refinement_n_initial_steps"] = initial_level;
  db["conforming_closure"] = true;
  db["adaptive_mesh"] = true;
  db["adaptive_coarsening"] = true;
  db["adaptive_tol1"] = tol1;
  db["adaptive_tol2"] = tol2;
  db["adaptive_max_cell_level"] = max_level;
  db["adaptive_coarsening_parent_factor"] = 7.;
  db["adaptive_write_mesh"] = false;
  if(db.contains("output_write_ps"))
    db["output_write_ps"] = false;
  db["time_end"] = 1.;
  db["trab2_dt0"] = 1e-2;
  db["trab2_dt_max"] = 5e-2;
  db["trab2_tolt"] = 1e-3;

  // ---- 1. and 2. ---------------------------------------------------------------------------------
  {
    TDomain domain(db);
    domain.refine_and_get_hierarchy_of_collections(db);
    const size_t n_grids = domain.get_grid_collections().size();
    GivenIndicators estimator(db);
    AdaptiveTimeLoop loop(domain, db, estimator, [&]()
      { return std::unique_ptr<AdaptiveTimeSystem>(new ScalarSystem(domain)); });
    check(estimator.n_above_tol1 == 0, "initial mesh: cells above TOL_1", estimator.n_above_tol1);
    check(estimator.n_estimates <= 5, "initial mesh: number of steps", estimator.n_estimates);

    ScalarSystem::n_systems = 0;
    loop.run();
    check(ScalarSystem::n_systems >= 10, "time loop: mesh changes", ScalarSystem::n_systems);
    check(domain.get_grid_collections().size() == n_grids,
          "time loop: collections added to the domain",
          double(domain.get_grid_collections().size()) - double(n_grids));
    check(loop.get_system().get_collection() == domain.get_grid_collections().front(),
          "time loop: the system uses the grid of the domain", 1.);
    check(loop.get_system().exact_error() < 1e-2, "time loop: error at the final time",
          loop.get_system().exact_error());

    // ---- 4. --------------------------------------------------------------------------------------
    check(throws([&]() { domain.delete_grid_collection(domain.get_grid_collections().front()); }),
          "the finest grid cannot be deleted", 1.);
    check(!domain.delete_grid_collection(nullptr), "an unknown grid is ignored", 1.);
  }
  {
    auto known_components = [](const std::vector<DoubleFunct2D*>& exact, unsigned int n)
    { return Example2D(exact, {}, {}, CoeffFct2D()).has_exact_solution(n); };
    DoubleFunct2D* const no = unknown_solution_2d;
    check(known_components({known, known, known}, 3), "exact solution known", 1.);
    check(!known_components({no, no, no}, 3), "exact solution: placeholder", 0.);
    check(!known_components({known, known}, 3), "exact solution: pressure missing", 0.);
    check(known_components({known, known, nullptr}, 2), "exact solution: velocity only", 1.);
  }

  // ---- 3. ----------------------------------------------------------------------------------------
  for(bool adaptive_steps : {true, false})
  {
    db["adaptive_mesh"] = false;
    db["trab2_adaptive"] = adaptive_steps;
    TDomain domain(db);
    domain.refine_and_get_hierarchy_of_collections(db);
    GivenIndicators estimator(db);
    ScalarSystem::n_steps = 0;
    ScalarSystem::nan_step = 10;
    AdaptiveTimeLoop loop(domain, db, estimator, [&]()
      { return std::unique_ptr<AdaptiveTimeSystem>(new ScalarSystem(domain)); });
    const bool stopped = throws([&]() { loop.run(); });
    check(stopped && ScalarSystem::n_steps == 10, "NaN stops the loop in step",
          ScalarSystem::n_steps);
  }

  std::cout << "adaptive_time_loop_test: all tests passed" << std::endl;
  parmoon::parmoon_finalize();
  return 0;
}
