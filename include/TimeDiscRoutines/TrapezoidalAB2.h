// =============================================================================
// Variable step trapezoidal rule with AB2 error estimation and stabilization
// (Gresho, Griffiths, Silvester, SIAM J. Sci. Comput. 30 (2008) 2018-2054),
// as used by de Frutos, Garcia-Archilla, John, Novo (CMAME 273 (2014),
// Section 3.3) and by the adaptive SUPG/PSPG/grad-div Navier-Stokes scheme.
//
// For a system M u' + A u = f carrying the discrete time derivative d = u':
//   TR:    (2/k M + A) u^{n+1} = f + M (2/k u^n + d^n),  d^{n+1} = 2/k (u^{n+1}-u^n) - d^n
//   AB2:   u_p = u^n + k/2 [(2 + r) d^n - r d^{n-1}],  r = k/k_old
//   LTE:   e = (u^{n+1} - u_p)/(3 (1 + 1/r)), accepted if |e| <= TOLT
//   step:  k_new = factor * k (TOLT/|e|)^{1/3} (factor 0.85: de Frutos et al.),
//          rejected steps are repeated with the reduced step; an estimate that
//          is not finite (NaN, inf) stops the program with an error
//   first step (trab2_first_step): 'semidiscrete' starts TR with d^0 from the
//          semidiscrete problem (system's initialize()); 'backward_euler'
//          takes a backward Euler step instead, which needs no d^0 and damps
//          the part of the initial value in the stiff modes (Rannacher's
//          smoothing idea); trab2_be_after_mesh_change: also the first step
//          after every mesh change. A BE step is accepted without an error
//          estimate and keeps the proposed step size.
//   options for these steps (not in the literature above, all off by default):
//     two_backward_euler (trab2_first_step, and trab2_restart_step for the step
//          after a mesh change): two BE steps of length k/2. After one BE step,
//          d^{n+1} = (u^{n+1}-u^n)/k and the pressure contain the part of u^n that
//          violates the discrete constraint, divided by k; the second step starts
//          from a value without this part.
//     trab2_restart_step second_order: with theta = 1 - 1/sqrt(2)
//            u_1     = u^n + theta k d_1                        (BE stage),
//            u^{n+1} = u_1 + k (theta d^n + (1-2 theta) d^{n+1}).
//          The step has order 2, is A-stable, |R(-inf)| = theta/(1-2 theta) =
//          1/sqrt(2), and u^n enters only through the BE stage, i.e. without the
//          part that violates the constraint. d^n is the derivative transferred
//          to the new mesh (at the start it is not known). Steps of this form
//          with the weights b_0 (d^n), b_2 (d^{n+1}) have order 2 for every theta
//          if b_2 = 1/2 - theta^2, b_0 = 1 - theta - b_2. This theta gives the
//          smallest |R(-inf)| = b_0/b_2 among them.
//     The stages of both steps are shorter than the step (k/2 or theta k = 0.29 k),
//          but the lower bound of the step size holds for k. Equal-order pairs,
//          which are unstable for dt << delta_K, had pressure peaks in such steps
//          at the lower bound (TimeNavierStokesSPG prints a warning).
//     trab2_restart_control: local error of the step after a mesh change from the
//          derivatives, k/2 |d^{n+1}-d^n| (BE), k/4 |d^{n+1}-d^n| (two BE steps) or
//          the AB2 estimate in the form k/2 |(d^{n+1}-d^n) - r (d^n-d^{n-1})| /
//          (3 (1+1/r)) (second_order, where it is an upper bound: the error
//          constants of the two terms of third order are 0.64 and 0.79 times
//          those of TR). Before the norm is taken, the difference e of the
//          derivatives is filtered, e_f = (sigma M + A)^{-1} sigma M e with the
//          matrix of the last stage. This is a BE step with the initial value e.
//          It removes the stiff components that come from the change of the mesh,
//          e.g. the part of the old solution that violates the discrete constraint
//          on the new mesh. They do not decrease with k. Without the filter, k can
//          therefore decrease to its lower bound. The step is rejected as above,
//          with the exponent 1/2 for BE steps. If the mesh changes after every
//          step, the estimate of a BE step gives the size of the next BE step.
//     trab2_restart_history: d^n instead of d^{n+1} is d_old in the first TR step
//          after the restart step. Otherwise this step has a predictor of order
//          one, and its estimate is O(k^2) instead of O(k^3).
//     trab2_stop_factor: stop if the estimate of an accepted step exceeds this
//          factor times TOLT (blow-up). This is possible at the lower bound of
//          the step size and after a mesh change. The step after a mesh change
//          then has an estimate also without trab2_restart_control.
//   stabilization: every n* accepted steps u^{n+1} <- (u^{n+1}+u^n)/2,
//          d^{n+1} <- (d^{n+1}+d^n)/2, t <- t - k/2, k_old <- k/2
//          ('periodic', GGS 2008 and de Frutos et al. 2014), or the same only
//          if the state has been perturbed since the last averaging, i.e.
//          after the start and after mesh changes ('on_demand', see
//          restart_averaging()).
//
// Why averaging: TR is A-stable but not L-stable; a component of the initial
// value (or of a state interpolated to a new mesh) in a stiff mode, e.g. the
// part of an interpolated velocity which is not discretely divergence-free,
// is carried on with amplification factor ~ -1. The AB2 estimate then sees a
// k-independent error, the step size can only grow slowly and with small
// TOLT the control stalls. Averaging two consecutive states removes the
// alternating component. Each averaging is a local O(k^2) perturbation, so
// periodic averaging costs accuracy for smooth problems whose start is
// consistent; 'on_demand' averages once after each perturbation.
//
// The class owns the time, the step sizes and the counters; the discrete
// vectors (u, d, d_old and the saved previous values) are owned by a system
// implementing TrapezoidalAB2_System, which also knows how to assemble and
// solve one TR step and which norm to use for the error estimate.
// =============================================================================
#ifndef TRAPEZOIDALAB2_H
#define TRAPEZOIDALAB2_H

#include "MooNMD_Io.h"
#include "ParameterDatabase.h"
#include <cmath>

class TrapezoidalAB2_System
{
  public:
    /// @brief step at the start (trab2_first_step) and after mesh changes
    /// (trab2_restart_step)
    enum class RestartStep { backward_euler, two_backward_euler, second_order };
    /// @brief theta = 1 - 1/sqrt(2) of the second order restart step: it
    /// minimizes |R(-inf)| among the steps of this form
    static double restart_theta() { return 1. - std::sqrt(0.5); }

    virtual ~TrapezoidalAB2_System() = default;
    /// @brief save u, d (for a possible rejection and for the AB2 predictor);
    /// systems with restart_step() save d_old as well
    virtual void save_state() = 0;
    /// @brief restore the saved values (rejected step)
    virtual void restore_state() = 0;
    /// @brief AB2 predictor into a member vector: u_p = u + k/2 [(2+r) d - r d_old]
    virtual void predict(double k, double r) = 0;
    /// @brief one TR step of length k from time t: assemble, solve, update u
    /// and d (the saved state holds u^n, d^n)
    virtual void tr_step(double t, double k) = 0;
    /// @brief one backward Euler step of length k from time t (the saved state
    /// holds u^n; d^n is not used): u^{n+1} from M (u^{n+1}-u^n)/k + A u^{n+1}
    /// = f^{n+1}, d^{n+1} = (u^{n+1}-u^n)/k, and the derivative history of the
    /// AB2 predictor restarts (d_old = d^{n+1}); systems without such a step
    /// keep this default
    virtual void be_step(double, double)
    { ErrThrow("this system has no backward Euler step"); }
    /// @brief restart step of the given kind and of length k from time t (the
    /// saved state holds u^n, d^n); d_old = d^{n+1} afterwards as in be_step()
    virtual void restart_step(double t, double k, RestartStep kind)
    {
      if(kind != RestartStep::backward_euler)
        ErrThrow("this system has only the backward Euler step as restart step");
      be_step(t, k);
    }
    /// @brief L2 norm of (d - d^n) - r (d^n - d^{n-1}) with the saved values d^n
    /// and d^{n-1} (d_old); estimate of the restart step. With the filter, the
    /// norm of the solution e_f of S e_f = sigma M e for this difference e, where
    /// S = sigma M + A is the matrix of the last implicit stage
    virtual double derivative_difference_norm(double, bool)
    { ErrThrow("this system cannot estimate the error of a restart step"); }
    /// @brief L2 norm of u - u_p (the AB2 error estimate before scaling)
    virtual double predictor_difference_norm() = 0;
    /// @brief u <- (u + u_saved)/2, d <- (d + d_saved)/2; the averaged state
    /// belongs to the midpoint t_mid of the last step, which the system must
    /// take as its current time (data, boundary values, estimator, output)
    virtual void average_with_saved(double t_mid) = 0;
    /// @brief d_old <- d_saved (after an accepted step)
    virtual void shift_derivative() = 0;
    /// @brief lower bound of the step size required by the discretization
    /// (e.g. dt >= alpha min_K delta_K for residual-based pressure
    /// stabilization); 0 if there is none. Applied in the adaptive mode only.
    virtual double minimal_step() const { return 0.; }
};

class TrapezoidalAB2
{
  public:
    static ParameterDatabase default_database();

    explicit TrapezoidalAB2(const ParameterDatabase& db);

    /// @brief current time
    double get_time() const { return t; }
    void set_time(double time) { t = time; }
    /// @brief next step size (proposal), previous accepted (effective) step
    double get_step() const { return k; }
    double get_previous_step() const { return k_old; }
    void set_step(double step) { k = step; }
    void set_previous_step(double step) { k_old = step; }
    bool is_fixed_step() const { return fixed_step; }
    int n_accepted_steps() const { return n_accepted; }
    /// @brief number of backward Euler steps (included in n_accepted_steps())
    int n_be_steps() const { return n_be; }
    int n_rejected_steps() const { return n_rejected; }
    double get_end_time() const { return t_end; }
    bool finished() const { return t >= t_end - 1e-12; }

    /// @brief the state has been perturbed (e.g. transferred to a new mesh):
    /// in 'on_demand' mode the next averaging (after n* steps) is enabled; with
    /// trab2_be_after_mesh_change the next step is a backward Euler step
    /// (be_step = false: the perturbation needs no backward Euler step)
    void restart_averaging(bool be_step = true)
    {
      averaging_pending = true;
      if(be_after_mesh_change && be_step)
        be_pending = true;
    }

    /// @brief kind of the first step if it is not a trapezoidal step
    /// (trab2_first_step; also used for the trial step of the initial mesh)
    TrapezoidalAB2_System::RestartStep get_start_step() const
    { return start_kind; }

    /** @brief advance the system by one accepted step (possibly after
     * rejections). Returns the error estimate of the accepted step; the
     * effective step length of the accepted step is get_previous_step()
     * afterwards (half the step if the step was averaged). */
    double advance(TrapezoidalAB2_System& sys);

  protected:
    double t, t_end, k, k_old;
    double tolt, k_min, k_max, factor;
    int n_star, n_accepted, n_rejected, n_since_avg, n_be;
    bool fixed_step, first_step, periodic_averaging, averaging_pending;
    /// the next step is a backward Euler step (trab2_first_step
    /// backward_euler, or after a mesh change with trab2_be_after_mesh_change)
    bool be_pending, be_after_mesh_change;
    /// trab2_first_step, trab2_restart_step
    TrapezoidalAB2_System::RestartStep start_kind, restart_kind;
    /// trab2_restart_control, trab2_restart_history
    bool restart_control, restart_history;
    /// size of the next backward Euler step if it follows such a step directly
    /// (trab2_restart_control), 0 after a trapezoidal step
    double k_restart;
    /// trab2_stop_factor
    double stop_factor;

    /// @brief the step at the start or after a mesh change, see advance()
    double restart(TrapezoidalAB2_System& sys, double k_low);
    /// @brief throw if the estimate is not finite, or if it is larger than
    /// stop_factor*tolt (only possible at the lower bound of the step size)
    void check_estimate(double err, bool accepted) const;
};

#endif // TRAPEZOIDALAB2_H
