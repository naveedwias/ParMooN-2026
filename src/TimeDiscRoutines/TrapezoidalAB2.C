#include "TrapezoidalAB2.h"
#include "MooNMD_Io.h"
#include <algorithm>
#include <cmath>

ParameterDatabase TrapezoidalAB2::default_database()
{
  ParameterDatabase db("TR-AB2 time integrator database");
  db.add("time_start", 0., "start time", -1.e10, 1.e10);
  db.add("time_end", 1., "end time", -1.e10, 1.e10);
  db.add("time_step_length", 0.01, "step length if trab2_adaptive is false",
         0., 1.e10);
  db.add("trab2_adaptive", true, "variable step size control (AB2 estimate)");
  db.add("trab2_tolt", 1.e-5, "tolerance TOLT of the error estimate", 0., 1.);
  db.add("trab2_dt0", 1.e-10, "initial step (adaptive mode)", 0., 1.e10);
  db.add("trab2_dt_min", 1.e-12, "minimal step (no rejection below)", 0., 1.e10);
  db.add("trab2_dt_max", 0.1, "maximal step", 0., 1.e10);
  db.add("trab2_factor", 0.85, "safety factor of the step size update", 0., 1.);
  db.add("trab2_averaging_steps", 10, "average every n* steps (0: off)",
         0, 1000000);
  db.add("trab2_averaging", "periodic", "periodic: every n* steps as in "
         "Gresho et al. 2008 and de Frutos et al. 2014; on_demand: n* steps "
         "after the start and after mesh changes only (a variant, not from the "
         "literature)", {"periodic", "on_demand"});
  db.add("trab2_first_step", "semidiscrete", "first step: semidiscrete (TR with "
         "the time derivative from the semidiscrete problem at time_start) or "
         "backward_euler (a backward Euler step, no initial time derivative "
         "needed; damps inconsistent initial data)",
         {"semidiscrete", "backward_euler"});
  db.add("trab2_be_after_mesh_change", false, "take a backward Euler step "
         "after every mesh change as well");
  return db;
}

TrapezoidalAB2::TrapezoidalAB2(const ParameterDatabase& param_db)
{
  ParameterDatabase db = default_database();
  db.merge(param_db, false);
  t = db["time_start"];
  t_end = db["time_end"];
  fixed_step = !db["trab2_adaptive"];
  k = fixed_step ? (double) db["time_step_length"] : (double) db["trab2_dt0"];
  k_old = k;
  tolt = db["trab2_tolt"];
  k_min = db["trab2_dt_min"];
  k_max = db["trab2_dt_max"];
  factor = db["trab2_factor"];
  n_star = db["trab2_averaging_steps"];
  periodic_averaging = db["trab2_averaging"].is("periodic");
  averaging_pending = true;
  be_pending = db["trab2_first_step"].is("backward_euler");
  be_after_mesh_change = db["trab2_be_after_mesh_change"];
  n_accepted = n_rejected = n_since_avg = n_be = 0;
  first_step = true;
  Output::print<2>("TR-AB2: ", fixed_step ? "fixed step " : "adaptive, TOLT = ",
                   fixed_step ? k : tolt, ", averaging after ", n_star, " steps (",
                   periodic_averaging ? "periodic" : "on demand", ")");
}

double TrapezoidalAB2::advance(TrapezoidalAB2_System& sys)
{
  double err = 0.;
  // lower bound of the step size from the discretization (adaptive mode)
  const double k_low = fixed_step ? 0. : std::max(k_min, sys.minimal_step());
  if(!fixed_step && k < k_low)
    k = k_low;
  if(fixed_step && sys.minimal_step() > 0. && k < sys.minimal_step()
     && n_accepted == 0)
    Output::warn("TR-AB2", "fixed step ", k, " is below the lower bound ",
                 sys.minimal_step(), " of the discretization");
  if(be_pending)
  {
    // backward Euler step: accepted without an error estimate, the proposed
    // step size is kept; the system restarts the derivative history itself
    // (d_old = d), so shift_derivative() is not called
    k = std::min(k, t_end - t);
    sys.save_state();
    sys.predict(k, 1.);        // only the initial iterate of the step
    sys.be_step(t, k);
    t += k;
    n_accepted++;
    n_be++;
    k_old = k;
    first_step = false;
    n_since_avg = 0;
    averaging_pending = false; // replaces a pending (on-demand) averaging
    be_pending = false;
    Output::print("TR-AB2: t = ", t, " (step ", n_accepted, ", backward Euler, "
                  "next dt = ", k, ")");
    return 0.;
  }
  while(true)
  {
    k = std::min(k, t_end - t);
    double r = first_step ? 1. : k/k_old;
    sys.save_state();
    sys.predict(k, r);
    sys.tr_step(t, k);
    err = sys.predictor_difference_norm()/(3.*(1. + 1./r));
    // NaN would pass the test below as a small error, make k and t NaN, and the
    // time loop would never end
    if(!std::isfinite(err))
      ErrThrow("TR-AB2: the error estimate of the step from t = ", t, " with dt = ",
               k, " is not finite (", err, "). The solution has blown up or the "
               "linear system could not be solved.");
    if(!fixed_step && err > tolt && k > k_low*(1. + 1e-12))
    {
      sys.restore_state();
      n_rejected++;
      k = std::max(factor*k*std::cbrt(tolt/err), k_low);
      Output::print<2>("TR-AB2: step rejected, |e| = ", err, ", new dt = ", k);
      continue;
    }
    break;
  }
  n_accepted++;
  n_since_avg++;
  t += k;
  double k_eff = k;
  if(!fixed_step && n_star > 0 && n_since_avg >= n_star
     && (periodic_averaging || averaging_pending))
  {
    averaging_pending = false;
    t -= 0.5*k;
    sys.average_with_saved(t);
    k_eff = 0.5*k;
    n_since_avg = 0;
  }
  sys.shift_derivative();
  k_old = k_eff;
  first_step = false;
  if(!fixed_step)
    k = std::max(std::min(factor*k*std::cbrt(tolt/std::max(err, 1e-300)), k_max),
                 k_low);
  Output::print("TR-AB2: t = ", t, " (step ", n_accepted, ", |e| = ", err,
                ", next dt = ", k, ")");
  return err;
}
