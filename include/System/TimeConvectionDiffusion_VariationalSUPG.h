// =============================================================================
// SUPG in space with the variational time discretisations cGP(k) / dG(k)
// (Ahmed & Matthies, J. Sci. Comput. 67 (2016)) for the time-dependent
// convection-diffusion-reaction equation, 2D, on the finest grid of a domain:
//
//   M_s u' + A_s u = f_s,   M_s = (u, v) + (u, delta b.grad v)_h,
//   A_s = a_SUPG, f_s = (f, v) + (f, delta b.grad v)_h,
//
// assembled as in TimeConvectionDiffusionTR (time-independent delta_K). On a slab
// (t, t + tau] the q nodal vectors U^1..U^q solve
//   sum_j alpha_ij M_s U^j + tau/2 A_s U^i = tau/2 F_i + tau/2 betaF_i (F_0 - A_s U^0)
// (one linear block system, UMFPACK; the matrix is factorised once per step
// length and mesh). With vtsupg_time_dependent_coefficients (b, c, delta_K, f depending on
// t; set automatically for example 20) M_s, A_s, F are assembled at every node t_{n,j} and
// the slab equations are those of the quadrature,
//   sum_j [D1_ij M_s(t_i) + D0_ij M_s(t_0)] U^j + tau/2 A_s(t_i) U^i
//     = tau/2 F_i + tau/2 betaF_i (F_0 - A_s(t_0) U^0),   D1_ij = phi_j'(s_i), D0 = alpha - D1,
// (the D0 part is the cGP term of the node t_0 resp. the dG jump at t_n), the slab matrix is
// factorised every step and the post-processing uses M_s(t_{n+1}), A_s(t_{n+1}).
// This is the (k+1)-point Gauss-Lobatto (cGP) / right Radau (dG)
// quadrature of the variational form; the term -tau/2 betaF_i A_s U^0 is missing in
// eq. (8) of Ahmed & John, CMAME 285 (2015), which without it is inconsistent
// (sum_j alpha_ij = 0, so a steady state solves it only if betaF_i = 0; cGP(1) would not
// be Crank-Nicolson). Without vtsupg_time_dependent_coefficients M_s, A_s are assembled once
// at time_start (the right-hand side may still depend on t). For b = b(t) the quadrature
// gives sum_j [phi_j'(s_i) C(t_i) + beta_i phi_j'(-1) C(t_0)] U^j for the SUPG mass part
// (cGP; dG: beta_i phi_j(-1) C(t_n) in place of beta_i phi_j'(-1) C(t_0)), not alpha_ij C(t_j)
// as written in that paper.
//
// Time error indicator (post-processing, Ahmed & Matthies, Sect. 5, Theorem 5):
//   Pi u = u_h + a zeta,  zeta(t) = tau/2 zhat(s),
//   cGP: a = M_s^{-1} (F(t+tau) - A_s U^q - M_s u_h'(t+tau)) (residual at the
//        end of the slab), dG: a = (U^0 - u_h(t^+)) / (tau/2 zhat(-1)) (the jump);
//   eta_t = || Pi u - u_h ||_{L2(Omega)}, root mean square over the slab
//         = tau/2 ||a||_{L2(Omega)} rms(zhat).
// Pi u converges one order faster than u_h (Theorem 5), so eta_t is an
// asymptotically exact estimate of the root-mean-square error in time of u_h
// for smooth solutions (to be checked numerically, see the test program).
//
// Space: the discrete time derivative d = M_s^{-1} (F_s(t) - A_s u_h(t)) (equal
// to (Pi u)'(t) at the end of a cGP slab), with which u_h(t) is the SUPG
// solution of the steady problem with the right-hand side f - d, so that the
// estimator of John & Novo (CDErrorEstimator type 5) applies as in de Frutos,
// Garcia-Archilla, John, Novo, CMAME 273 (2014).
// =============================================================================
#ifndef TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H
#define TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H

#include "AdaptiveVariationalSystem.h"
#include "Domain.h"
#include "ErrorEstimator.h"
#ifdef __3D__
#include "TetP2Tools.h"
#include "Example_TimeCD3D.h"
#include "FEFunction3D.h"
#include "FESpace3D.h"
#else
#include "Example_CD2D.h"
#include "Example_TimeCD2D.h"
#include "FEFunction2D.h"
#endif
#include "ParameterDatabase.h"
#include "SolutionTransfer.h"
#include "SpaceTimeAFC.h"
#include "VariationalSlabSolver.h"
#include "VariationalTimeScheme.h"

#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

class TimeConvectionDiffusion_VariationalSUPG : public AdaptiveVariationalSystem
{
  public:
#ifdef __3D__
    using FESpaceD = TFESpace3D;
    using FEFunctionD = TFEFunction3D;
    using ExampleTimeD = Example_TimeCD3D;
#else
    using FESpaceD = TFESpace2D;
    using FEFunctionD = TFEFunction2D;
    using ExampleTimeD = Example_TimeCD2D;
#endif
    static ParameterDatabase default_database();
    TimeConvectionDiffusion_VariationalSUPG(const TDomain& domain,
                                            const ParameterDatabase& db,
                                            const ExampleTimeD& example,
                                            const VariationalTimeScheme& scheme);
    /// interpolated initial condition, Dirichlet values g(t)
    void initialize(double t) override;
    /// solve the slab (t, t + tau] from the current solution (not accepted yet)
    void solve_slab(double t, double tau) override;
    /// the time indicator eta_t of the last slab
    double time_indicator() const override { return eta_t; }
    /// accept the last slab: u = U^q, time t + tau
    void accept() override;
    /// d = M_s^{-1} (F_s - A_s u) at the current time (Dirichlet rows: g'(t))
    void compute_time_derivative();
    /// John-Novo estimator with u_h and d (calls compute_time_derivative)
    void estimate(ErrorEstimator<VT_DIM>& estimator) override;
    /// u_h at the point x (FindGradient; NaN outside the domain)
    double point_value(const std::array<double, 3>& x) const override;
    double streamline_error() const { return last_streamline_error; }
    void transfer_from(const AdaptiveVariationalSystem& old, double time) override;
    void set_transfer_step(double tau) override { tau_last = tau; }
    void write_samples(const std::string& file, int n) const override;
    void write_vtk_3d(const std::string& file, const std::vector<double>* eta) const override;
    /// number of slab solves / GMRES iterations of the iterative solver (vtsupg_solver gmres)
    long gmres_iterations() const { return n_gmres; }

    const TCollection* get_collection() const override;
    int get_n_dofs() const override { return N; }
    double get_time() const override { return t; }
    std::vector<SolutionTransfer::Snapshot> record_state() const override;
    /// u from the old mesh, Dirichlet values re-imposed
    void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps, double time) override;

    /// errors at the current time: L2, H1-semi, SUPG norm (quadrature of ParMooN);
    /// min, max of u_h and the integral of u_h (P1: exact)
    std::array<double, 6> errors() const override;
    /// x y u m per vertex (P1; m = lumped mass weight, area of the patch / 3)
    void write_nodal(const std::string& file) const override;
    /// L2 and SUPG norm of u_h - v, v given at the dofs of the current space
    std::array<double, 2> difference_norms(const std::vector<double>& v) const;
    void copy_from(const AdaptiveVariationalSystem& old) override
    {
      if(auto* o = dynamic_cast<const TimeConvectionDiffusion_VariationalSUPG*>(&old))
      {
        n_solves = o->n_solves;
        n_gmres = o->n_gmres;
        tau_last = o->tau_last;   // damping of vtsupg_transfer ritz
      }
    }
    const std::vector<double>& solution() const override { return u; }
    const int* cell_dofs(int c, int& n_local) const override
    {
      n_local = space->get_n_local_dof(c);
      return space->GetGlobalDOF(c);
    }
    const FEFunctionD& get_function() const { return *u_fct; }
#ifndef __3D__
    double value_in_cell(int c, double x, double y) const override
    {
      double v[3];
      u_fct->FindValueLocal(get_collection()->GetCell(c), c, x, y, v);
      return v[0];
    }
#endif
    double convection_max(double time) const override;
    /// |||u_h||| = (eps |u_h|_1^2 + c ||u_h||^2 + sum_K delta_K ||b . grad u_h||_K^2)^(1/2)
    double estimator_norm() const override;

  private:
    std::shared_ptr<const FESpaceD> space;
    const ExampleTimeD& example;
#ifdef __2D__
    Example_CD2D steady_example;
#endif
    ParameterDatabase db;
    const VariationalTimeScheme& sch;
    int N;                                      ///< dofs
    std::vector<char> isfree;
    std::unique_ptr<SpaceTimeAFC::FreeIndex> fi;
    SpaceTimeAFC::Csr M, A;                     ///< SUPG mass and stiffness (natural rows)
    std::vector<double> F_static;               ///< f_s at the start (f = 0: zero)
    bool static_rhs;
    std::vector<double> u, d;                   ///< current solution, time derivative
    std::vector<std::vector<double>> U;         ///< levels of the last slab (0..q)
    double t = 0.0, tau_last = 0.0, eta_t = 0.0;
    int n_solves = 0;   ///< slabs solved (for vtsupg_check_every), carried over by copy_from
    std::unique_ptr<FEFunctionD> u_fct, d_fct;
    std::map<long long, std::shared_ptr<VariationalSlab::Solver>> slab_lu;
    std::shared_ptr<VariationalSlab::Solver> mass_lu;
    bool iterative = false;   ///< vtsupg_solver gmres
    /// 3D: (sum_K delta_K ||b . grad(u - u_h)||_K^2)^(1/2) of the last errors() call
    mutable double last_streamline_error = -1.0;
#ifdef __3D__
    /// 3D adaptivity (P1 / P2 on tetrahedra): geometry, dofs and a point locator, built lazily
    mutable std::unique_ptr<TetP2::Mesh> tmesh;
    mutable std::unique_ptr<TetP2::Locator> tlocator;
    const TetP2::Mesh& tet_mesh() const;
    const TetP2::Locator& tet_locator() const;
#endif
    long n_gmres = 0;         ///< GMRES iterations of all solves
    /// M, A restricted to the free dofs (vtsupg_solver gmres, constant coefficients)
    std::shared_ptr<SpaceTimeAFC::Csr> Mf_shared, Af_shared;
    SpaceTimeAFC::Csr restricted(const SpaceTimeAFC::Csr& C) const;
    bool time_dep = false;   ///< coefficients depend on t: matrices at every time node
    bool ritz_transfer = false; ///< vtsupg_transfer: ritz
    bool paper_mass = false; ///< vtsupg_paper_mass_form: alpha_ij M(t_j) (Ahmed & John 2015)

    /// M_s, A_s (if Mo, Ao) and F (if F) at the given time
    void assemble(double time, SpaceTimeAFC::Csr* Mo, SpaceTimeAFC::Csr* Ao,
                  std::vector<double>* F);
    /// matrices and loads at the nodes t_{n,j}, j = 0..q, of a slab (time_dep: M, A per node)
    struct NodeData
    {
      std::vector<SpaceTimeAFC::Csr> M, A;
      std::vector<std::vector<double>> F;
    };
    void node_data(const VariationalTimeScheme& sc, double t0, double tau, NodeData& nd);
    const SpaceTimeAFC::Csr& Mn(const NodeData& nd, int j) const { return time_dep ? nd.M[j] : M; }
    const SpaceTimeAFC::Csr& An(const NodeData& nd, int j) const { return time_dep ? nd.A[j] : A; }
    /// the slab matrix of sc (restricted to the free dofs)
    std::shared_ptr<VariationalSlab::Solver> slab_matrix(const VariationalTimeScheme& sc,
                                                        double tau, const NodeData& nd);
    /// V[1..q] of a slab of sc from V[0] (Dirichlet values set here)
    void solve_levels(const VariationalTimeScheme& sc, double t0, double tau, const NodeData& nd,
                      VariationalSlab::Solver& lu, std::vector<std::vector<double>>& V);
    std::vector<double> load(double time);
    void dirichlet_values(double time, std::vector<double>& v) const;
    void dirichlet_time_derivative(double time, std::vector<double>& v) const;
    /// x = Mx^{-1} r on the free dofs (Dirichlet entries of x unchanged); Mx = M_s (the
    /// factorisation is kept) or the mass matrix at another time (time_dep)
    void mass_solve(const SpaceTimeAFC::Csr& Mx, const std::vector<double>& r,
                    std::vector<double>& x);
    double l2_norm(const std::vector<double>& v) const;
    /// verification: nsub slabs of the scheme sc over (t0, t0 + length] from w
    std::vector<double> levels_with(const VariationalTimeScheme& sc, double t0, double length,
                                    int nsub, std::vector<double> w);
};

#endif // TIMECONVECTIONDIFFUSION_VARIATIONALSUPG_H
