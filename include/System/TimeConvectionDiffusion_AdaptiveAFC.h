// =============================================================================
// Algebraic stabilisation with cGP(k) / dG(k) in time (SpaceTimeAFC, e.g. AFC
// S2-MR: space-time limiting, relaxed bounds, consistent-mass correction) on the
// current adaptive mesh, for VariationalAdaptiveTimeLoop (2D, P1).
//
//   - the slab is solved by SpaceTimeAFC::Runner::step with the options vtafc_*
//     of TimeConvectionDiffusion_VariationalAFC (all six spatial methods, stage 1,
//     stage 2, low); the global bounds G and the bounds of the statistics are those
//     of the initial data (or vtafc_bound_lo / hi) and are kept on every mesh;
//   - the history [u_n, u_{n-1}, u_{n-2}] of the smoothness relaxation is
//     transferred with the solution after a mesh change, vtafc_transfer:
//       conservative (default): FCT-constrained L2 projection. Exact moments
//         b_i = int u_old phi_i (SolutionTransfer::p1_moments, intersection of the
//         two meshes), low order u^L = M_L^{-1} b, high order u^H = M_C^{-1} b,
//         u = u^L + M_L^{-1} sum_j alpha_ij f_ij, f_ij = m_ij (u^H_i - u^H_j),
//         alpha_ij by Zalesak's limiter (iterated) with the range of u_old on the
//         support of phi_i as bounds: int u_h is conserved (up to the Dirichlet
//         values, which are re-imposed) and u stays in the local range of u_old;
//         u = u_old where the new mesh only refines the old one (u^H = u_old is
//         then within the bounds and the iterated limiter accepts it, checked);
//       interpolation: nodal interpolation (not conservative);
//   - time indicator as for SUPG (post-processing of Ahmed & Matthies applied to
//     the discrete solution): dG: the jump, a = (U^0 - u_h(t^+)) / (tau/2 zhat(-1));
//     cGP: the residual at the end of the slab, a = M_C^{-1} (F - K(U^q) U^q -
//     M_C u_h'); eta_t = tau/2 ||a|| rms(zhat). For a limited solution this is an
//     indicator (no theory);
//   - spatial indicator: the John-Novo residual estimator (CDErrorEstimator
//     type 5) with the time derivative u_h'(t) of the last slab (before the first
//     slab: d = M_L^{-1} (F - K(u) u)). For AFC this is a heuristic refinement
//     indicator, the same one as for SUPG, so that both refine by the same
//     criterion.
// =============================================================================
#ifndef TIMECONVECTIONDIFFUSION_ADAPTIVEAFC_H
#define TIMECONVECTIONDIFFUSION_ADAPTIVEAFC_H

#include "AdaptiveVariationalSystem.h"
#include "Domain.h"
#include "Example_CD2D.h"
#include "Example_TimeCD2D.h"
#include "ParameterDatabase.h"
#include "SpaceTimeAFC.h"
#include "TimeConvectionDiffusion_VariationalAFC.h"

#include <memory>
#include <vector>

class TimeConvectionDiffusion_AdaptiveAFC : public AdaptiveVariationalSystem
{
  public:
    TimeConvectionDiffusion_AdaptiveAFC(const TDomain& domain, const ParameterDatabase& db,
                                        const Example_TimeCD2D& example);
    void initialize(double t) override;
    void solve_slab(double t, double tau) override;
    double time_indicator() const override { return eta_t; }
    void accept() override;
    void estimate(ErrorEstimator<2>& estimator) override;
    const TCollection* get_collection() const override;
    int get_n_dofs() const override { return N; }
    double get_time() const override { return t; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override;
    void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps, double t) override;
    void copy_from(const AdaptiveVariationalSystem& old) override;
    std::array<double, 6> errors() const override;
    void write_nodal(const std::string& file) const override;
    void print_statistics() const override;
    const std::vector<double>& solution() const override { return u; }
    int slab_iterations() const override { return last_iterations; }
    const int* cell_dofs(int c, int& n_local) const override;
    /// for adaptive_tol_speed_exponent (only the ratio to the first call is used): the factor
    /// s(t) of a separable convection, 1 for a time-independent one
    double convection_max(double time) const override { return afc->conv_factor(time); }
    const SpaceTimeAFC::RunResult& statistics() const { return res; }

  private:
    const Example_TimeCD2D& example;
    Example_CD2D steady_example;
    std::unique_ptr<TimeConvectionDiffusion_VariationalAFC<2>> afc;
    std::unique_ptr<SpaceTimeAFC::Runner> runner;
    int N;
    std::vector<double> u, m;                       ///< solution, lumped mass
    std::vector<std::vector<double>> history;       ///< [u_n, u_{n-1}, u_{n-2}]
    std::vector<std::vector<double>> U;             ///< levels of the last slab
    double t = 0.0, tau_last = 0.0, eta_t = 0.0;
    bool have_slab = false;
    SpaceTimeAFC::RunResult res;                    ///< statistics over all meshes
    int n_steps = 0;
    int last_iterations = 0;                        ///< nonlinear iterations of the last slab
    /// verification of eta_t (vtsupg_check_time_error): every check_every-th slab, the
    /// local error of u_h against the same AFC method with check_sub and 2 check_sub substeps
    bool check_time = false;
    int check_every = 1, check_sub = 20, n_solves = 0;
    void check_time_error(const std::vector<double>& a);
    std::shared_ptr<SpaceTimeAFC::SparseLU> mass_lu;
    bool conservative_transfer = true;
    double transfer_mass_change = 0.0;   ///< sum over the remeshings of int u_new - int u_old
    double transfer_max_rel = 0.0;       ///< largest |int u_new - int u_old| / |int u_old|
    int n_transfers = 0;
    /// the conservative transfer of one snapshot (Dirichlet values not yet imposed)
    /// the FCT-constrained L2 projection from the moments b and the bounds lo, hi
    std::vector<double> conservative(const std::vector<double>& b, const std::vector<double>& lo,
                                     const std::vector<double>& hi,
                                     const SpaceTimeAFC::SparseLU& mass_lu_full);
    double l2_norm(const std::vector<double>& v) const;
};

#endif // TIMECONVECTIONDIFFUSION_ADAPTIVEAFC_H
