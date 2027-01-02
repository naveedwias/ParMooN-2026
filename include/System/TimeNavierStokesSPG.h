// =============================================================================
// SUPG/PSPG/grad-div semidiscretization of the time-dependent Navier-Stokes
// equations for the TR-AB2 integrator and the adaptive time loop (adaptive
// extension of Afzal, Ahmed, John 2026):
//   (d_t U, v) + sum_K delta_K (d_t U, (U.grad)v + grad q)_K + A^U((U,P),(v,q)) = L^U(v,q).
// TR step with the SUPG/PSPG mass matrix M^b and the steady matrix A^b, b the
// current Picard iterate:
//   (2/k M^{U} + A^{U})(U^{n+1},P^{n+1}) = L^{U} + M^{U}(2/k U^n + Ud^n),
//   Ud^{n+1} = 2/k (U^{n+1} - U^n) - Ud^n;
// the steps at the start and after mesh changes are described in TrapezoidalAB2.h;
// (Ud^0, P^0) solve the semidiscrete problem at t = 0 (linear). The error
// estimator (NSE_SPG_ErrorEstimator, transient mode) gets Ud^{n+1}.
// NavierStokes<2> provides spaces, A^b, L^b, Dirichlet data, pressure
// projection and output; requires NSTYPE 14 and space_discretization_type
// supg_pspg_graddiv.
// =============================================================================
#ifndef TIMENAVIERSTOKESSPG_H
#define TIMENAVIERSTOKESSPG_H

#include "AdaptiveTimeLoop.h"
#include "AuxiliaryProblemCheck.h"
#include "BlockFEMatrix.h"
#include "BlockVector.h"
#include "Example_NSE2D.h"
#include "Example_TimeNSE2D.h"
#include "NavierStokes.h"
#include "Solver.h"

class TimeNavierStokesSPG : public AdaptiveTimeSystem
{
  public:
    /// @brief system on the finest grid of the domain for a time-dependent
    /// example; initialize() sets the initial velocity (from the example's
    /// initial condition) and computes (Ud^0, P^0) from the semidiscrete
    /// problem
    TimeNavierStokesSPG(const TDomain& domain, const ParameterDatabase& db,
                        const Example_TimeNSE2D& example);

    void initialize() override;
    // TrapezoidalAB2_System
    void save_state() override;
    void restore_state() override;
    void predict(double k, double r) override;
    void tr_step(double t, double k) override;
    /// @brief backward Euler step; restarts the derivative history of the
    /// AB2 predictor (Ud_old = Ud)
    void be_step(double t, double k) override;
    bool has_be_step() const override { return true; }
    /// @brief restart step with one or two stages, see TrapezoidalAB2.h; each
    /// stage is an implicit problem with its own Picard iteration, and
    /// spg_delta_dt_limit bounds delta_K by the length of the stage
    void restart_step(double t, double k, RestartStep kind) override;
    double derivative_difference_norm(double r, bool filter) override;
    double predictor_difference_norm() override;
    void average_with_saved(double t_mid) override;
    void shift_derivative() override;
    // AdaptiveTimeSystem
    void estimate(ErrorEstimator<2>& estimator) override;
    const TCollection* get_collection() const override;
    int get_n_dofs() const override { return (int) ns.get_size(); }
    std::vector<SolutionTransfer::Snapshot> record_state() const override;
    void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps) override;
    void copy_time_state(const AdaptiveTimeSystem& old) override;
    double exact_error() const override { return last_error; }
    double estimate_time() const override { return last_estimate_t; }
    /// @brief alpha min_K delta_K (tnse_dt_alpha), the lower bound of the step
    /// size for residual-based pressure stabilization (manuscript, Section 4)
    double minimal_step() const override { return dt_alpha*min_delta; }
    /// @brief L2(u), H1(u) (seminorm), L2(div u), L2(p) at the current time,
    /// the contributions of the estimator (eta_res, eta_div, eta_F, eta_delta,
    /// eta_mu), the parts of the error in the SPG norm of the last estimate and
    /// the flow quantities (see flow_quantities()); -1 in every column that
    /// needs the exact solution if it is not known
    std::vector<std::pair<std::string, double>> error_columns() override;
    /// @brief vtk output through NavierStokes (velocity, pressure) plus the
    /// discrete time derivative
    void output(int index) override;

    NavierStokes<2>& get_navier_stokes() { return ns; }
    const BlockVector& get_time_derivative() const { return ud; }
    double get_time() const { return t; }
    int get_n_picard() const { return n_picard; }

  protected:
    /// the domain (the Galerkin divergence matrix for the initial derivative
    /// with outflow boundaries is assembled on its finest grid)
    const TDomain& domain;
    /// the time-dependent example: initial condition, data
    const Example_TimeNSE2D& time_example;
    /// the same functions as a stationary example for NavierStokes<2> (must be
    /// declared before ns, which is initialized with it)
    Example_NSE2D steady_example;
    NavierStokes<2> ns;
    BlockFEMatrix M, S;
    BlockVector ud, ud_old, u_saved, ud_saved, ud_old_saved, u_pred, rhs;
    std::unique_ptr<TFEVectFunct2D> ud_fct;
    Solver<BlockFEMatrix, BlockVector> solver;
    ParameterDatabase db;
    double t, last_error, nonlin_tol;
    double last_estimate_t, dt_alpha, min_delta;
    // state before the last averaging step: the estimator is evaluated with
    // the non-averaged pair (U^{n+1}, Ud^{n+1}), which solves the discrete
    // auxiliary problem; the averaged pair does not (manuscript, Remark on
    // the mesh transfer)
    BlockVector est_sol, est_ud;
    double est_t;
    bool has_est;
    std::vector<std::pair<std::string, double>> cached_columns;
    std::vector<std::pair<std::string, double>> compute_error_columns();
    /// @brief drag and lift on the boundary components tnse_obstacle_component, ...,
    /// tnse_obstacle_component + tnse_obstacle_n_components - 1 (default 1 component)
    /// (off if absent or negative) by the volume formula with the discrete time
    /// derivative, times tnse_force_scale; pdiff = p(x1, y1) - p(x2, y2) if
    /// tnse_pdiff_x1, _y1, _x2, _y2 are given. Columns drag, lift (, pdiff).
    void obstacle_quantities(std::vector<std::pair<std::string, double>>& cols);
    /// @brief quantities of interest by quadrature (degree
    /// spg_error_quad_degree), discrete and exact on the same points:
    /// kinetic energy 1/2 ||u||^2, enstrophy 1/2 ||omega||^2, ||omega_h -
    /// omega||, min/max of omega, the |omega|-weighted centroid (position of a
    /// vortex) and its distance to the exact one
    void flow_quantities(std::vector<std::pair<std::string, double>>& cols);
    void l2_projection_of_initial_velocity();
    /// contributions of the last estimate (name, value)
    std::vector<std::pair<std::string, double>> last_contributions;
    unsigned int maxit;
    int n_picard;
    /// @brief factor of the mass matrix in S (last implicit step or stage)
    double sigma_S;
    size_t n_u, n_p, n_active_u;

    /// @brief trapezoidal (be = false) or backward Euler (be = true) step of
    /// length k from 'time' with Picard iteration: sigma = 2/k or 1/k,
    ///   (sigma M^U + A^U)(U, P) = L^U + M^U (sigma U^n + [Ud^n for TR]),
    ///   Ud = 2/k (U - U^n) - Ud^n  or  (U - U^n)/k
    void implicit_step(double time, double k, bool be);
    /// @brief Picard iteration for (sigma M^U + A^U)(U, P) = L^U + M^U w at time
    /// t_new, starting from u_pred; k: step length for spg_delta_dt_limit
    void solve_implicit(double t_new, double k, double sigma,
                        const BlockVector& w);
    void assemble_mass(BlockFEMatrix& Mat, const ParameterDatabase& la_db)
    { assemble_mass(ns, Mat, la_db); }
    /// @brief SUPG/PSPG mass matrix of a system for its current velocity
    static void assemble_mass(NavierStokes<2>& sys, BlockFEMatrix& Mat,
                              const ParameterDatabase& la_db);
    /// numerical check of (H0) with a reference solution of the auxiliary
    /// problem (tnse_aux_check_every > 0)
    AuxiliaryProblemCheck aux_check;
    double l2_norm_velocity(const BlockVector& v);
    void zero_velocity_dirichlet(BlockVector& v);
    /// @brief velocity Dirichlet entries of v <- boundary data at 'time'
    void set_dirichlet_values(double time, BlockVector& v);
    /// @brief velocity Dirichlet entries of v <- time derivative of the
    /// boundary data at 'time' (central difference quotient, exact zero for
    /// time-independent data)
    void set_dirichlet_time_derivative(double time, BlockVector& v);
    void initial_time_derivative(double time);
    void project_pressure();
};

#endif // TIMENAVIERSTOKESSPG_H
