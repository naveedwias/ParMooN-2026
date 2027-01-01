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
 *  5. Options for the step after a mesh change (trab2_restart_...) and trab2_stop_factor, without a
 *     mesh: order of the steps, damping of the part of u^n that violates a constraint, estimate
 *     after the step, control of its error, and the stop of a solution that blows up at the lower
 *     bound of the step size.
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

/// u' = cos(t+1) + lambda (u - U(t)) with the solution U(t) = sin(t+1) - sin(1). The second component
/// v' = -1e8 v, with the solution 0, stands for the part of a velocity that violates the discrete
/// constraint: an implicit step removes it from v, and the derivative contains it divided by k.
class ScalarSystem : public AdaptiveTimeSystem
{
  public:
    struct Pair { double u, v; };
    struct State { double t; Pair y, d, d_old, y_saved, d_saved, d_old_saved, y_p; };
    State s = {0., {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}, {0., 0.}};
    const TCollection* coll;
    double sigma_S = 0.; ///< factor of the derivative in the last implicit step
    static int n_systems, n_steps, nan_step;
    static double lambda, lower_bound;

    explicit ScalarSystem(const TDomain& domain)
     : coll(domain.get_grid_collections().front()) { ++n_systems; }

    static double solution(double t) { return std::sin(t + 1.) - std::sin(1.); }
    static double f(double t) { return std::cos(t + 1.); }
    static Pair combine(double a, Pair x, double b, Pair y)
    { return {a*x.u + b*y.u, a*x.v + b*y.v}; }
    static double norm(Pair x) { return std::hypot(x.u, x.v); }
    /// implicit step to time t with the derivative d = sigma (y - base) - c d^n
    void solve(double t, Pair base, double sigma, double c)
    {
      if(++n_steps > 20000) // not a runtime_error: the test fails instead of running forever
        throw std::logic_error("adaptive_time_loop_test: the loop does not end");
      const Pair w = combine(sigma, base, c, s.d_saved);
      sigma_S = sigma;
      s.t = t;
      s.y.u = (w.u + f(t) - lambda*solution(t))/(sigma - lambda);
      s.y.v = w.v/(sigma + 1e8);
      s.d = combine(sigma, s.y, -1., w);
      if(n_steps == nan_step)
        s.y.u = std::numeric_limits<double>::quiet_NaN();
    }
    // --- TrapezoidalAB2_System
    void save_state() override { s.y_saved = s.y; s.d_saved = s.d; s.d_old_saved = s.d_old; }
    void restore_state() override { s.y = s.y_saved; s.d = s.d_saved; s.d_old = s.d_old_saved; }
    void predict(double k, double r) override
    { s.y_p = combine(1., s.y, 0.5*k, combine(2. + r, s.d, -r, s.d_old)); }
    void tr_step(double t, double k) override { solve(t + k, s.y_saved, 2./k, 1.); }
    void be_step(double t, double k) override
    { solve(t + k, s.y_saved, 1./k, 0.); s.d_old = s.d; }
    void restart_step(double t, double k, RestartStep kind) override
    {
      if(kind == RestartStep::backward_euler)
        return be_step(t, k);
      const double theta = restart_theta();
      const bool second_order = (kind == RestartStep::second_order);
      const double k1 = second_order ? theta*k : 0.5*k;
      solve(t + k1, s.y_saved, 1./k1, 0.);
      const Pair y1 = s.y;
      if(second_order)
        solve(t + k, y1, 1./((1. - 2.*theta)*k), theta/(1. - 2.*theta));
      else
        solve(t + k, y1, 1./(k - k1), 0.);
      s.d_old = s.d;
    }
    double derivative_difference_norm(double r, bool filter) override
    {
      const Pair e = combine(1., combine(1., s.d, -(1. + r), s.d_saved), r, s.d_old_saved);
      // (sigma - A)^{-1} sigma e with A = diag(lambda, -1e8)
      return filter ? norm({sigma_S/(sigma_S - lambda)*e.u, sigma_S/(sigma_S + 1e8)*e.v}) : norm(e);
    }
    double predictor_difference_norm() override { return norm(combine(1., s.y, -1., s.y_p)); }
    void average_with_saved(double t_mid) override
    {
      s.t = t_mid;
      s.y = combine(0.5, s.y, 0.5, s.y_saved);
      s.d = combine(0.5, s.d, 0.5, s.d_saved);
    }
    void shift_derivative() override { s.d_old = s.d_saved; }
    double minimal_step() const override { return lower_bound; }
    // --- AdaptiveTimeSystem
    void initialize() override { s.d = s.d_old = {f(0.), 0.}; }
    void estimate(ErrorEstimator<2>& est) override
    { dynamic_cast<GivenIndicators&>(est).estimate(coll, s.t); }
    const TCollection* get_collection() const override { return coll; }
    int get_n_dofs() const override { return 1; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override { return {}; }
    void apply_state(const std::vector<SolutionTransfer::Snapshot>&) override {}
    void copy_time_state(const AdaptiveTimeSystem& old) override
    { s = dynamic_cast<const ScalarSystem&>(old).s; }
    double exact_error() const override { return std::abs(s.y.u - solution(s.t)); }
    void output(int) override {}
};
int ScalarSystem::n_systems = 0;
int ScalarSystem::n_steps = 0;
int ScalarSystem::nan_step = -1;
double ScalarSystem::lambda = 0.;
double ScalarSystem::lower_bound = 0.;

/// result of a run on [0,1] with a mesh change after every m-th step, which adds 'violation' to the
/// second component
struct Run { double error, derivative_v, estimate_ratio, largest_restart_estimate; int n_steps; };
Run run_scalar(const TDomain& domain, ParameterDatabase db, int m, double violation)
{
  ScalarSystem::n_steps = 0;
  ScalarSystem system(domain);
  system.initialize();
  TrapezoidalAB2 integrator(db);
  Run r = {0., 0., 0., 0., 0};
  bool after_restart = false;
  for(int n = 1; !integrator.finished(); ++n)
  {
    const int n_be = integrator.n_be_steps();
    const double e = system.s.y.u - ScalarSystem::solution(system.s.t);
    const double estimate = integrator.advance(system);
    const double local_error = std::abs(system.s.y.u - ScalarSystem::solution(system.s.t) - e);
    const bool restart = integrator.n_be_steps() > n_be;
    if(restart)
    {
      r.derivative_v = std::max(r.derivative_v, std::abs(system.s.d.v));
      r.largest_restart_estimate = std::max(r.largest_restart_estimate, estimate);
    }
    // of the last trapezoidal step that follows a restart step (true error for lambda = 0)
    if(after_restart && !restart && !integrator.finished())
      r.estimate_ratio = estimate/local_error;
    after_restart = restart;
    if(m > 0 && n % m == 0)
    {
      system.s.y.v += violation;
      integrator.restart_averaging();
    }
  }
  r.error = system.exact_error();
  r.n_steps = integrator.n_accepted_steps();
  return r;
}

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

  // ---- 5. ----------------------------------------------------------------------------------------
  {
    ScalarSystem::nan_step = -1;
    db["adaptive_mesh"] = false;
    TDomain domain(db);
    domain.refine_and_get_hierarchy_of_collections(db);
    ParameterDatabase tdb = TrapezoidalAB2::default_database();
    tdb["trab2_first_step"] = "backward_euler";
    tdb["trab2_be_after_mesh_change"] = true;
    const std::vector<std::string> kinds = {"backward_euler", "two_backward_euler", "second_order"};

    // a restart step in every step, fixed step size: order and damping
    tdb["trab2_adaptive"] = false;
    ScalarSystem::lambda = -3.;
    const double violation = 1e-3, k = 0.05;
    std::vector<double> error;
    for(size_t i = 0; i < 3; ++i)
    {
      tdb["trab2_restart_step"] = kinds[i];
      tdb["time_step_length"] = k;
      const Run r = run_scalar(domain, tdb, 1, violation);
      tdb["time_step_length"] = 0.5*k;
      const double ratio = r.error/run_scalar(domain, tdb, 1, violation).error;
      const double expected = (i == 2) ? 4. : 2.;
      check(std::abs(ratio - expected) < 0.25*expected, kinds[i] + ": error quotient for k, k/2", ratio);
      const double d_v = r.derivative_v*k/violation;
      check(i == 0 ? std::abs(d_v - 1.) < 1e-3 : d_v < 1e-3,
            kinds[i] + ": violation of the constraint in the derivative, times k", d_v);
      error.push_back(r.error);
    }
    check(std::abs(error[1]/error[0] - 0.5) < 0.05, "two steps of half the length: error quotient",
          error[1]/error[0]);
    check(error[2] < 0.05*error[0], "second order step: error quotient", error[2]/error[0]);

    // adaptive steps, mesh change after every third step
    ScalarSystem::lambda = 0.;
    tdb["trab2_adaptive"] = true;
    tdb["trab2_tolt"] = 1e-5;
    tdb["trab2_dt0"] = 1e-3;
    tdb["trab2_dt_max"] = 0.1;
    tdb["trab2_restart_step"] = "backward_euler";
    const Run reference = run_scalar(domain, tdb, 3, 0.);
    check(reference.estimate_ratio > 10., "default: estimate/error after the restart step",
          reference.estimate_ratio);
    tdb["trab2_restart_history"] = true;
    for(size_t i = 0; i < 3; ++i)
    {
      tdb["trab2_restart_step"] = kinds[i];
      tdb["trab2_restart_control"] = false;
      const double q = run_scalar(domain, tdb, 3, 0.).estimate_ratio;
      check(q > 0.5 && q < 2., kinds[i] + ", history: estimate/error after the restart step", q);
      tdb["trab2_restart_control"] = true;
      const Run r = run_scalar(domain, tdb, 3, (i == 0) ? 0. : violation);
      check(r.largest_restart_estimate <= 1e-5, kinds[i] + ", control: largest estimate",
            r.largest_restart_estimate);
      check(r.error < 0.1*reference.error, kinds[i] + ", control: error/error of the default",
            r.error/reference.error);
      check(r.n_steps < 200, kinds[i] + ", control: number of steps", r.n_steps);
    }

    // mesh changes with a violation of 5 TOLT. After one backward Euler step, the derivative
    // contains violation/k, the trapezoidal rule carries this term on with alternating sign, and
    // the step size becomes very small. The other two steps do not have this problem
    for(size_t i = 0; i < 3; ++i)
    {
      tdb["trab2_restart_step"] = kinds[i];
      tdb["trab2_restart_control"] = false;
      bool stalls = false;
      int n_steps = 0;
      try { n_steps = run_scalar(domain, tdb, 3, 5e-5).n_steps; }
      catch(const std::logic_error&) { stalls = true; }
      check(stalls == (i == 0), kinds[i] + ", violation of 5 TOLT: number of steps (0: does not end)",
            n_steps);
    }
    tdb["trab2_restart_control"] = true;
    // a mesh change after the step size has become much too large: the restart step is shortened
    // by the estimate, also if the derivatives of the last steps say nothing about it
    for(size_t i = 0; i < 3; ++i)
    {
      tdb["trab2_restart_step"] = kinds[i];
      ScalarSystem system(domain);
      system.initialize();
      TrapezoidalAB2 integrator(tdb);
      for(int n = 0; n < 5; ++n)
        integrator.advance(system);
      system.s.d_old = system.s.d;
      integrator.set_step(0.3);
      integrator.restart_averaging();
      const int n_rejected = integrator.n_rejected_steps();
      const double estimate = integrator.advance(system);
      check(integrator.n_rejected_steps() > n_rejected && estimate > 0. && estimate <= 1e-5,
            kinds[i] + ", control: step shortened from 0.3 to", integrator.get_previous_step());
    }
    // a violation of 100 TOLT does not change the step: the estimate is filtered. Without the filter,
    // the estimate would be larger than TOLT for every step size
    for(size_t i = 0; i < 3; ++i)
    {
      tdb["trab2_restart_step"] = kinds[i];
      double step[2];
      for(int j = 0; j < 2; ++j)
      {
        ScalarSystem system(domain);
        system.initialize();
        TrapezoidalAB2 integrator(tdb);
        for(int n = 0; n < 5; ++n)
          integrator.advance(system);
        system.s.y.v = j*1e-3;
        system.s.d.v = j*1e-1;
        integrator.restart_averaging();
        check(integrator.advance(system) <= 1e-5, kinds[i] + ", control, violation of 100 TOLT: rejections",
              integrator.n_rejected_steps());
        step[j] = integrator.get_previous_step();
      }
      check(std::abs(step[1]/step[0] - 1.) < 1e-3, kinds[i] + ", control: step size with/without violation",
            step[1]/step[0]);
    }

    // growing solution, step size at the lower bound (1/k - lambda must not vanish)
    ScalarSystem::lambda = 15.;
    ScalarSystem::lower_bound = 0.05;
    check(!throws([&]() { run_scalar(domain, tdb, 0, 0.); }), "blow-up, trab2_stop_factor 0: runs on", 0.);
    tdb["trab2_stop_factor"] = 1e3;
    check(throws([&]() { run_scalar(domain, tdb, 0, 0.); }), "blow-up, trab2_stop_factor 1e3: stops in step",
          ScalarSystem::n_steps);
    // the same if every step follows a mesh change, without control of these steps
    tdb["trab2_restart_control"] = false;
    for(const std::string& kind : kinds)
    {
      tdb["trab2_restart_step"] = kind;
      tdb["trab2_stop_factor"] = 0.;
      check(!throws([&]() { run_scalar(domain, tdb, 1, 0.); }),
            kind + " in every step, blow-up, trab2_stop_factor 0: runs on", 0.);
      tdb["trab2_stop_factor"] = 1e3;
      check(throws([&]() { run_scalar(domain, tdb, 1, 0.); }),
            kind + " in every step, blow-up, trab2_stop_factor 1e3: stops, number of solves",
            ScalarSystem::n_steps);
    }
    ScalarSystem::lambda = ScalarSystem::lower_bound = 0.;
    for(const bool control : {true, false})
    {
      tdb["trab2_restart_control"] = control;
      check(!throws([&]() { run_scalar(domain, tdb, 3, 0.); }),
            "regular solution, trab2_stop_factor 1e3, control", control);
    }
  }

  std::cout << "adaptive_time_loop_test: all tests passed" << std::endl;
  parmoon::parmoon_finalize();
  return 0;
}
