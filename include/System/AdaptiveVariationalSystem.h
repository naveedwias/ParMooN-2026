// =============================================================================
// Interface of a discretisation with cGP(k) / dG(k) in time for the space-time
// adaptive loop VariationalAdaptiveTimeLoop: a system lives on one mesh (the
// finest collection of the domain); after a mesh change the loop creates a new
// system, copies the time-stepping state (copy_from) and transfers the solution
// (record_state / apply_state). Implementations: TimeConvectionDiffusion_
// VariationalSUPG (SUPG, linear) and TimeConvectionDiffusion_AdaptiveAFC
// (algebraic stabilisation, e.g. AFC S2-MR).
// =============================================================================
#ifndef ADAPTIVEVARIATIONALSYSTEM_H
#define ADAPTIVEVARIATIONALSYSTEM_H

#include "ErrorEstimator.h"
#include "SolutionTransfer.h"

#include <array>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

class TCollection;

/// dimension of the library this is compiled into (the 3D library has no mesh adaptivity)
#ifdef __3D__
constexpr int VT_DIM = 3;
#else
constexpr int VT_DIM = 2;
#endif

class AdaptiveVariationalSystem
{
  public:
    virtual ~AdaptiveVariationalSystem() = default;
    /// interpolated initial condition at time t
    virtual void initialize(double t) = 0;
    /// solve the slab (t, t + tau] from the current solution (not accepted yet)
    virtual void solve_slab(double t, double tau) = 0;
    /// time indicator of the last slab
    virtual double time_indicator() const = 0;
    /// accept the last slab
    virtual void accept() = 0;
    /// spatial estimator / indicator at the current time
    virtual void estimate(ErrorEstimator<VT_DIM>& estimator) = 0;
    virtual const TCollection* get_collection() const = 0;
    virtual int get_n_dofs() const = 0;
    virtual double get_time() const = 0;
    virtual std::vector<SolutionTransfer::Snapshot> record_state() const = 0;
    virtual void apply_state(const std::vector<SolutionTransfer::Snapshot>& maps, double t) = 0;
    /// copy the time-stepping state (bounds, statistics) of the system on the old mesh
    virtual void copy_from(const AdaptiveVariationalSystem&) {}
    /// L2, H1-semi, a third norm (or -1), min, max, integral of u_h at the current time
    virtual std::array<double, 6> errors() const = 0;
    /// x y u m per vertex (P1, m the lumped mass weight)
    virtual void write_nodal(const std::string& file) const = 0;
    /// final statistics (Newton iterations, bound violations, ...)
    virtual void print_statistics() const {}
    /// nonlinear iterations of the last solve_slab (0 for a linear method)
    virtual int slab_iterations() const { return 0; }
    /// max over the mesh vertices of |b(t, x)| (Euclidean), or a negative value if unknown
    virtual double convection_max(double) const { return -1.0; }
    /// the norm of u_h in which the estimator measures the error (SUPG norm), or a negative
    /// value if not available (needed by the bulk marking with a relative tolerance)
    virtual double estimator_norm() const { return -1.0; }
    /// coefficient vector of u_h at the current time and the global dofs of cell c of
    /// get_collection() (n_local of them; P1: local dof k is vertex k), for the VTK output
    virtual const std::vector<double>& solution() const = 0;
    virtual const int* cell_dofs(int c, int& n_local) const = 0;
    /// u_h(x, y) in cell c of get_collection() (2D), for the VTK output of higher-order spaces
    /// (values at the mesh vertices); NaN if not available
    virtual double value_in_cell(int, double, double) const
    { return std::numeric_limits<double>::quiet_NaN(); }
    /// 3D adaptivity: u_h from a system on another (unrelated) mesh, by point location,
    /// Dirichlet values at time t re-imposed
    virtual void transfer_from(const AdaptiveVariationalSystem&, double)
    { throw std::runtime_error("transfer_from: not implemented for this system"); }
    /// the step length that the next transfer_from uses (Ritz damping sigma = damping / tau);
    /// adaptive3d_replay sets that of the replayed run
    virtual void set_transfer_step(double) {}
    /// 3D: legacy VTK file with the mesh (tetrahedra or hexahedra), u_h at the vertices and the
    /// cell data eta_K (if given) and the mean edge length
    virtual void write_vtk_3d(const std::string&, const std::vector<double>*) const {}
    /// 3D: u_h on the regular grid of n^3 points of the unit cube, lines x y z u 0 (the format
    /// of write_nodal, read by scripts/convection_diffusion/time_dependent/variational_time/ex3d_slices.py)
    virtual void write_samples(const std::string&, int) const {}
    /// value of u_h at a point of the domain (NaN if not available or outside)
    virtual double point_value(const std::array<double, 3>&) const
    { return std::numeric_limits<double>::quiet_NaN(); }
};

#endif // ADAPTIVEVARIATIONALSYSTEM_H
