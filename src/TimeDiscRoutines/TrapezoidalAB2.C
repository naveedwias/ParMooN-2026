#include "TrapezoidalAB2.h"
#include "MooNMD_Io.h"
#include <algorithm>
#include <cmath>
#include <sstream>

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
         "needed; damps inconsistent initial data) or two_backward_euler (two "
         "backward Euler steps of half the length: also the time derivative and "
         "the pressure are then free of the inconsistent part)",
         {"semidiscrete", "backward_euler", "two_backward_euler"});
  db.add("trab2_be_after_mesh_change", false, "take a backward Euler step "
         "after every mesh change as well");
  db.add("trab2_restart_step", "backward_euler", "the step after a mesh change "
         "(with trab2_be_after_mesh_change): backward_euler (one step), "
         "two_backward_euler (two steps of half the length; half the error, and "
         "the time derivative and the pressure do not contain the part of the "
         "old velocity that violates the discrete constraint) or second_order "
         "(a backward Euler stage and a second stage, with the same property)",
         {"backward_euler", "two_backward_euler", "second_order"});
  db.add("trab2_restart_control", false, "estimate the error of the step after "
         "a mesh change and shorten or repeat it like a trapezoidal step; not "
         "recommended with trab2_restart_step backward_euler, whose time "
         "derivative contains the violation of the constraint divided by the "
         "step size");
  db.add("trab2_restart_history", false, "use the time derivative before the "
         "step after a mesh change in the AB2 predictor of the next step; "
         "false: the new derivative is used twice, and the next estimate is "
         "much larger than the error");
  db.add("trab2_stop_factor", 0., "stop the program if an accepted step has an "
         "estimate larger than this factor times trab2_tolt (0: never). This is "
         "possible at the lower bound of the step size and after a mesh change; "
         "with this option the step after a mesh change has an estimate also "
         "without trab2_restart_control", 0., 1.e100);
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
  be_pending = !db["trab2_first_step"].is("semidiscrete");
  be_after_mesh_change = db["trab2_be_after_mesh_change"];
  typedef TrapezoidalAB2_System::RestartStep RestartStep;
  auto kind = [&](const char* name)
  {
    return db[name].is("second_order") ? RestartStep::second_order
           : (db[name].is("two_backward_euler") ? RestartStep::two_backward_euler
                                                : RestartStep::backward_euler);
  };
  start_kind = kind("trab2_first_step");
  restart_kind = kind("trab2_restart_step");
  restart_control = db["trab2_restart_control"];
  restart_history = db["trab2_restart_history"];
  stop_factor = db["trab2_stop_factor"];
  if(be_after_mesh_change && restart_control
     && restart_kind == RestartStep::backward_euler)
    Output::warn("TR-AB2", "trab2_restart_control with one backward Euler step: "
                 "its time derivative contains the violation of the discrete "
                 "constraint divided by dt, and the step size can become very "
                 "small; use trab2_restart_step two_backward_euler or "
                 "second_order");
  n_accepted = n_rejected = n_since_avg = n_be = 0;
  first_step = true;
  Output::print<2>("TR-AB2: ", fixed_step ? "fixed step " : "adaptive, TOLT = ",
                   fixed_step ? k : tolt, ", averaging after ", n_star, " steps (",
                   periodic_averaging ? "periodic" : "on demand", ")");
}

void TrapezoidalAB2::check_estimate(double err, bool accepted) const
{
  // NaN would pass the test of the step control as a small error, make k and t
  // NaN, and the time loop would never end
  if(!std::isfinite(err))
    ErrThrow("TR-AB2: the error estimate of the step from t = ", t, " with dt = ",
             k, " is not finite (", err, "). The solution has blown up or the "
             "linear system could not be solved.");
  if(accepted && !fixed_step && stop_factor > 0.
     && err > std::max(stop_factor, 1.)*tolt)
    ErrThrow("TR-AB2: the error estimate ", err, " of the step from t = ", t,
             " with dt = ", k, " is larger than trab2_stop_factor * trab2_tolt = ",
             stop_factor*tolt, ", and the step is not repeated (dt is at its "
             "lower bound, or it is the step after a mesh change). The solution "
             "probably blows up. With residual-based stabilization this happens "
             "if dt is much smaller than delta_K: increase tnse_dt_alpha or set "
             "spg_delta_dt_limit.");
}

double TrapezoidalAB2::restart(TrapezoidalAB2_System& sys, double k_low)
{
  typedef TrapezoidalAB2_System::RestartStep RestartStep;
  // in the first step there is no time derivative: no estimate, no history
  const bool derivative_known = !first_step;
  const RestartStep kind = first_step ? start_kind : restart_kind;
  const bool second_order = (kind == RestartStep::second_order);
  const bool control = restart_control && !fixed_step && derivative_known;
  // without control the estimate is used only to stop a blow-up
  const bool estimate = control || (stop_factor > 0. && !fixed_step
                                    && derivative_known);
  // BE steps of length k/n_sub: error k^2/(2 n_sub) |u''|
  const double n_sub = (kind == RestartStep::two_backward_euler) ? 2. : 1.;
  const double k_proposed = k; // by the last step, for a trapezoidal step
  double err = 0., err_rejected = 0., k_rejected = 0.;
  bool k_matters = true;       // see below
  if(control && !second_order)
  {
    // |u''| from the last two derivatives; avoids most rejections
    sys.save_state();
    const double d2 = sys.derivative_difference_norm(1.)/k_old;
    if(d2 > 0.)
      k = std::max(std::min(k, factor*std::sqrt(2.*n_sub*tolt/d2)), k_low);
  }
  while(true)
  {
    k = std::min(k, t_end - t);
    sys.save_state();
    sys.predict(k, 1.);        // only the initial iterate of the step
    sys.restart_step(t, k, kind);
    if(!estimate)
      break;
    const double r = k/k_old;
    err = second_order
          ? 0.5*k*sys.derivative_difference_norm(r)/(3.*(1. + 1./r))
          : 0.5*k/n_sub*sys.derivative_difference_norm(0.);
    check_estimate(err, !control);
    if(!control)
      break;
    // The estimate is O(k^2) for BE steps and O(k^3) for the second order step.
    // If a rejection has reduced it with less than half of this order, it
    // measures the part of u^n that violates the discrete constraint on the new
    // mesh. This part does not depend on k, and smaller steps would only
    // increase the error of the pressure (violation/k): accept the step
    if(k_rejected > 0.)
      k_matters = err < err_rejected
                        *std::pow(k/k_rejected, second_order ? 1.5 : 1.);
    if(err > tolt && k > k_low*(1. + 1e-12) && k_matters)
    {
      sys.restore_state();
      n_rejected++;
      err_rejected = err;
      k_rejected = k;
      k = std::max(factor*k*(second_order ? std::cbrt(tolt/err)
                                          : std::sqrt(tolt/err)), k_low);
      Output::print<2>("TR-AB2: restart step rejected, |e| = ", err,
                       ", new dt = ", k);
      continue;
    }
    check_estimate(err, true);
    break;
  }
  // the system has set d_old = d
  if(restart_history && derivative_known)
    sys.shift_derivative();
  t += k;
  n_accepted++;
  n_be++;
  k_old = k;
  first_step = false;
  n_since_avg = 0;
  averaging_pending = false; // replaces a pending (on-demand) averaging
  be_pending = false;
  // without an estimate the proposed step size is kept. The limit of a BE step
  // says nothing about the trapezoidal step that follows
  if(control)
    k = (second_order && k_matters)
        ? std::max(std::min(factor*k*std::cbrt(tolt/std::max(err, 1e-300)),
                            k_max), k_low)
        : k_proposed;
  std::ostringstream text;
  if(kind == RestartStep::two_backward_euler)
    text << ", two half steps";
  else if(second_order)
    text << " and second order stage";
  if(estimate)
    text << ", |e| = " << err
         << (k_matters ? "" : " (a smaller step does not reduce it)");
  Output::print("TR-AB2: t = ", t, " (step ", n_accepted, ", backward Euler",
                text.str(), ", next dt = ", k, ")");
  return err;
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
    return restart(sys, k_low);
  while(true)
  {
    k = std::min(k, t_end - t);
    double r = first_step ? 1. : k/k_old;
    sys.save_state();
    sys.predict(k, r);
    sys.tr_step(t, k);
    err = sys.predictor_difference_norm()/(3.*(1. + 1./r));
    check_estimate(err, false);
    if(!fixed_step && err > tolt && k > k_low*(1. + 1e-12))
    {
      sys.restore_state();
      n_rejected++;
      k = std::max(factor*k*std::cbrt(tolt/err), k_low);
      Output::print<2>("TR-AB2: step rejected, |e| = ", err, ", new dt = ", k);
      continue;
    }
    check_estimate(err, true);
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
