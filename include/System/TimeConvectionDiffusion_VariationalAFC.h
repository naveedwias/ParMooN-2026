#ifndef __SYSTEM_TIMECONVECTIONDIFFUSION_VARIATIONALAFC_H__
#define __SYSTEM_TIMECONVECTIONDIFFUSION_VARIATIONALAFC_H__

/** @brief time-dependent convection-diffusion-reaction problems, P1 on simplices, with the
 * variational time discretisations cGP(k) / dG(k) and algebraic stabilisations in space and in
 * time (SpaceTimeAFC: stage 1, stage 2, relaxations, consistent-mass correction, limiting towards
 * a low-order solution).
 *
 * This class is the ParMooN glue: it builds the P1 space of the example's boundary conditions,
 * assembles the Galerkin matrix A with natural boundary conditions on all vertices (real rows at
 * the Dirichlet vertices, as for ParMooN's AFC), the consistent mass matrix and the load vector,
 * and provides the Dirichlet values, the initial value and the errors. The algorithms are in
 * SpaceTimeAFC.h. Parameters: see default_database(); every parameter starts with "vtafc_".
 */

#include "ParameterDatabase.h"
#include "SpaceTimeAFC.h"
#include "VariationalTimeScheme.h"
#include "templateNames.h"
#ifdef __2D__
#include "Example_TimeCD2D.h"
#include "FEFunction2D.h"
#else
#include "Example_TimeCD3D.h"
#include "FEFunction3D.h"
#endif

#include <array>
#include <memory>
#include <string>
#include <vector>

class TDomain;

template <int d>
class TimeConvectionDiffusion_VariationalAFC
{
  public:
    using FEFunction = typename Template_names<d>::FEFunction;
    using FESpace = typename Template_names<d>::FESpace;
    using Example_TimeCD = typename Template_names<d>::Example_TimeCD;

    static ParameterDatabase default_database();

    TimeConvectionDiffusion_VariationalAFC(const TDomain& domain,
                                           const ParameterDatabase& param_db,
                                           const Example_TimeCD& example);
    /// on a given mesh (adaptive meshes: the finest collection of the domain)
    TimeConvectionDiffusion_VariationalAFC(const TCollection* coll,
                                           const ParameterDatabase& param_db,
                                           const Example_TimeCD& example);

    /// time stepping on [time_start, time_end] with time_step_length
    void solve();
    /// errors at the final time (L2, H1-semi, max at the vertices, AFC norm) and statistics
    void output();
    /// errors at the final time: L2, H1-semi, max at the vertices, d_h(u_h; e, e)^(1/2) with
    /// e = I_h u - u_h
    std::array<double, 4> errors() const;

    const SpaceTimeAFC::RunResult& result() const { return res; }
    /// a Runner of this mesh (load and Dirichlet data of the example), for slab-wise stepping
    std::unique_ptr<SpaceTimeAFC::Runner> make_runner();
    /// interpolated initial condition at time t (Dirichlet dofs: boundary data)
    std::vector<double> initial_value(double t) const;
    /// set the solution and its time (for errors(), output())
    void set_solution(const std::vector<double>& uh, double t)
    { u = uh; t_end = t; }
    std::shared_ptr<const FESpace> get_space() const { return space; }
    const SpaceTimeAFC::P1Mesh& get_mesh() const { return mesh; }
    const SpaceTimeAFC::Csr& get_mass() const { return Mc; }
    SpaceTimeAFC::AlgebraicStabilisation& get_stabilisation() { return *op; }
    const VariationalTimeScheme& get_scheme() const { return *scheme; }
    const SpaceTimeAFC::RunOptions& get_options() const { return opt; }
    void load(double t, std::vector<double>& F) const;
    void dirichlet(double t, std::vector<double>& g) const;
    /// K(t) = conv_factor(t) K for a separable convection (example's convection_time_factor,
    /// relative to the time of the assembly of A); 1 otherwise
    double conv_factor(double t) const;
    bool time_dependent_convection() const { return (bool)example.convection_time_factor; }
    const std::vector<double>& solution() const { return u; }
    int n_dof() const { return mesh.N; }

  private:
    ParameterDatabase db;
    Example_TimeCD example;
    std::shared_ptr<const FESpace> space;
    SpaceTimeAFC::P1Mesh mesh;
    SpaceTimeAFC::Csr A, Mc;
    std::vector<char> isfree;
    std::unique_ptr<SpaceTimeAFC::AlgebraicStabilisation> op;
    std::unique_ptr<VariationalTimeScheme> scheme;
    SpaceTimeAFC::RunOptions opt;
    SpaceTimeAFC::RunResult res;
    std::vector<double> u;
    double t_end = 0.0;
    double t_assembly = 0.0;   ///< time at which A is assembled

    void build_mesh();
    void assemble_matrices();
    void read_options();
    void init(const TCollection* coll);
};

#endif // __SYSTEM_TIMECONVECTIONDIFFUSION_VARIATIONALAFC_H__
