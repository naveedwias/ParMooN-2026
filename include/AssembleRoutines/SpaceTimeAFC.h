#ifndef __SPACETIMEAFC__
#define __SPACETIMEAFC__

/** @file SpaceTimeAFC.h
 * @brief Algebraic stabilisations of P1 convection-diffusion-reaction problems combined with the
 * variational time discretisations cGP(k) / dG(k): spatial limiting at every time node
 * (stage 1), space-time algebraic flux correction (stage 2), smoothness-based relaxations of the
 * local bounds in time and in space, the consistent-mass correction, and the "limit to low order"
 * variant.
 *
 * This is a reimplementation of the methods of galerkit (Python, branch
 * feature/afc-variational-time: afc.py, afc_time.py, afc_spacetime.py, afc_limit_low.py), following
 * the handoff document docs/convection_diffusion/afc_cgp_dg_handoff_parmoon.md of galerkit. Every
 * quantity is algebraic (vertices and edges of a P1 mesh); the ParMooN glue (mesh, assembly,
 * boundary data, errors) is in TimeConvectionDiffusion_VariationalAFC.
 *
 * Conventions
 *  - N vertices = P1 degrees of freedom; edges e = (I, J), I < J, from the sparsity pattern of A.
 *  - A: the Galerkin matrix (diffusion + convection + reaction) assembled with natural boundary
 *    conditions on all vertices (real rows also at Dirichlet vertices), M_C the consistent mass
 *    matrix, m_a = sum_b (M_C)_ab the lumped mass.
 *  - Dirichlet vertices are set strongly; residuals and Jacobians are taken on the free vertices.
 *  - Spatial methods: B(u) is a graph Laplacian with edge weights b_e(u) <= 0, i.e. the
 *    stabilised operator is K(u) u = A u + B(u) u with (B(u) u)_a = sum_b b_ab (u_a - u_b).
 */

#include <functional>
#include <map>
#include <memory>
#include <limits>
#include <string>
#include <vector>

class VariationalTimeScheme;

namespace SpaceTimeAFC
{
constexpr double inf = std::numeric_limits<double>::infinity();

// --------------------------------------------------------------------------------------------
// basic linear algebra
// --------------------------------------------------------------------------------------------
/// compressed sparse row matrix (square or rectangular)
struct Csr
{
  int nrows = 0, ncols = 0;
  std::vector<int> ptr, col;
  std::vector<double> val;
  /// entry (i, j), 0 if not stored (columns sorted)
  double get(int i, int j) const;
  /// position of (i, j) in val, -1 if not stored
  int find(int i, int j) const;
  /// y = this * x
  void mult(const double* x, double* y) const;
  /// build from triplets (duplicates are summed); columns sorted
  static Csr from_triplets(int nr, int nc, const std::vector<int>& r,
                           const std::vector<int>& c, const std::vector<double>& v);
};

/// sparse LU factorisation (UMFPACK)
/// accumulated wall times (s) of the parts of the nonlinear solver (printed with VTAFC_PROFILE)
struct Profile
{
  double setup = 0, estimate = 0, step = 0, jacobian = 0, symbolic = 0, numeric = 0, solve = 0, residual = 0, transfer = 0;
  long n_jacobian = 0, n_symbolic = 0, n_numeric = 0, n_solve = 0, n_residual = 0;
  static Profile& get();
  void print() const;
};
double wall_time();

class SparseLU
{
  public:
    explicit SparseLU(const Csr& A);
    ~SparseLU();
    SparseLU(const SparseLU&) = delete;
    SparseLU& operator=(const SparseLU&) = delete;
    bool ok() const { return status_ok; }
    /// x = A^{-1} b; returns false if the factorisation failed. refine = false: no iterative
    /// refinement (inside nonlinear iterations, which correct the error by the next residual)
    bool solve(const double* b, double* x, bool refine = true) const;
  private:
    Csr At;  ///< the matrix (its CSR arrays are passed to UMFPACK as CSC of A^T)
    void* symbolic = nullptr;
    void* numeric = nullptr;
    bool status_ok = false;
};

// --------------------------------------------------------------------------------------------
// mesh (geometry of the P1 vertices)
// --------------------------------------------------------------------------------------------
struct P1Mesh
{
  int dim = 2;
  int N = 0;                       ///< vertices
  std::vector<double> X;           ///< coordinates, N x dim
  std::vector<int> cells;          ///< n_cells x (dim + 1) vertex numbers (simplices)
  std::vector<char> boundary;      ///< vertex lies on the boundary of the domain
  std::vector<int> vc_ptr, vc_idx; ///< vertex -> cells
  int n_cells() const { return cells.size() / (dim + 1); }
  void build_vertex_cells();
  /// gradients of the barycentric coordinates of cell c: G[k * dim + l] = d lambda_k / d x_l
  void grad_lambda(int c, double* G) const;
};

// --------------------------------------------------------------------------------------------
// edge graph of the P1 matrix
// --------------------------------------------------------------------------------------------
struct EdgeGraph
{
  int N = 0, nE = 0;
  std::vector<int> I, J;              ///< edges, I < J
  std::vector<int> nptr, nidx, nedge; ///< neighbours S_a (CSR) and the edge of each entry
  explicit EdgeGraph(const Csr& A);
  EdgeGraph() = default;
  /// vertices at graph distance <= r of a (a included), sorted
  std::vector<int> ball(int a, int r) const;
};

/** reflected values u_ij of Knobloch (2023), eq. (60), on the directed edges e = 0..2 nE - 1
 * (e < nE: (s, l) = (I_e, J_e); else (J, I)): u_sl = u_s + grad u_h|_T . (x_s - x_l), T the simplex of
 * the patch of x_s entered by the half line x_s + t (x_s - x_l), t > 0; u_sl = u_s if the half line
 * leaves the domain (hit = false). Stored as a sparse row per directed edge. */
struct Reflection
{
  std::vector<int> ptr, idx;
  std::vector<double> val;
  std::vector<char> hit;
  Reflection(const EdgeGraph& g, const P1Mesh& mesh, double tol = 1e-12);
  Reflection() = default;
  double apply(int e, const double* u) const
  {
    double s = 0.0;
    for(int k = ptr[e]; k < ptr[e + 1]; ++k)
      s += val[k] * u[idx[k]];
    return s;
  }
};

// --------------------------------------------------------------------------------------------
// spatial algebraic stabilisation (stationary form)
// --------------------------------------------------------------------------------------------
enum class Method { BJK, KUZMIN, MC, MUAS, SMUAS, BBK, NONE };
Method method_from_string(const std::string& name);
std::string to_string(Method m);

/** b_e(u) of one of the six methods (handoff Sect. 2):
 *  bjk     Barrenechea, John & Knobloch (2017), gamma_i of (6.5), modification (2.4) for d only;
 *  kuzmin  Kuzmin (2007), limited at the upwind vertex, raw A;
 *  mc      monolithic convex limiting (Kuzmin 2020) as in Ahmed & Jha (2027), eq. (8);
 *  muas    John & Knobloch (2022);
 *  smuas   Knobloch (2023), weights (67) and reflected values;
 *  bbk     Barrenechea, Burman & Karakatsani (2017) in the form of Ahmed & Jha, eq. (7), p = 10.
 * R = 1 at Dirichlet vertices (kuzmin, muas, smuas; bjk takes alpha~ of the free end; bbk sets
 * xi = 0 at Dirichlet vertices). Relaxation of the local bounds (handoff Sect. 7) with rho per
 * vertex and the global bounds G (set_relaxation). */
class AlgebraicStabilisation
{
  public:
    AlgebraicStabilisation(const Csr& A, const std::vector<char>& isfree, const P1Mesh& mesh,
                           Method method, double bbk_p = 10.0, double gamma_scale = 1.0);
    Method method() const { return m; }
    int N() const { return g.N; }
    const EdgeGraph& graph() const { return g; }
    const Csr& matrix() const { return A; }
    const std::vector<char>& isfree() const { return free; }
    const std::vector<double>& d() const { return d_e; }
    const std::vector<double>& gamma() const { return gam; }
    const Reflection& reflection() const;   ///< built on first use

    /// b_e(u), size nE
    void b_edges(const double* u, double* b) const;
    /// (A + B) u with the edge values b, all vertices
    void apply_K(const double* u, const double* b, double* Ku) const;
    /// K = A + graph Laplacian of b (all vertices)
    Csr K_matrix(const double* b) const;
    /// row sums of A
    const std::vector<double>& row_sums() const { return s_row; }

    /// relaxation of the local bounds: rho (size N) and the global bounds; empty rho: none
    void set_relaxation(const std::vector<double>& rho, double G_lo, double G_hi);
    void clear_relaxation() { relax.clear(); }
    /// b_h(u; z, z) = sum_e |b_e(u)| (z_J - z_I)^2
    double bh(const double* u, const double* z) const;
    /// d (K(u) u) / du on all vertices (N x N), exact on the current smooth branch of the limiter
    /// (a generalised Jacobian; galerkit AFCOperator.jacobian with the opposite sign)
    Csr jacobian_Ku(const double* u) const;

  private:
    const Csr& A;
    std::vector<char> free;
    const P1Mesh& mesh;
    Method m;
    EdgeGraph g;
    std::vector<double> raw_aij, raw_aji, aij, aji, d_e, sum_d, gam, s_row;
    // directed edges for muas / smuas
    std::vector<double> p_w, q_w;
    double bbk_p;
    std::vector<double> relax;
    double G_lo = -inf, G_hi = inf;
    mutable std::vector<Reflection> refl_cache; // 0 or 1 entries
    void extrema(const double* u, std::vector<double>& umax, std::vector<double>& umin) const;
    void relaxed_extrema(std::vector<double>& umax, std::vector<double>& umin) const;
    void relax_shift(const double* u, std::vector<double>& cp, std::vector<double>& cm) const;
};

/// gamma_i of BJK17 (6.5); Neumann vertices (on the boundary, free): distance to the hull facets
/// that do not pass through x_i ("hull" rule of galerkit)
std::vector<double> gamma_bjk(const P1Mesh& mesh, const EdgeGraph& g,
                              const std::vector<char>& isfree);

/// min{1, Q/P} clipped to [0, 1], 1 where P = 0
inline double ratio(double Q, double P)
{
  if(P == 0.0)
    return 1.0;
  double r = Q / P;
  if(r > 1.0)
    r = 1.0;
  if(r < 0.0)
    r = 0.0;
  return r;
}

// --------------------------------------------------------------------------------------------
// smoothness-based relaxation (handoff Sect. 5)
// --------------------------------------------------------------------------------------------
enum class Indicator { GRAPH, REFLECT, LSQ, REFLECT_LSQ };
Indicator indicator_from_string(const std::string& name);

/** second differences L_x of u at the vertices: graph, reflect, lsq (least-squares Hessian on the
 * 2-ring, 3- or 4-ring where needed; L = 0 unless definite and smooth, zeta = 0.5), reflect+lsq */
class SecondDifference
{
  public:
    SecondDifference(const AlgebraicStabilisation& op, const P1Mesh& mesh, Indicator kind,
                     double zeta = 0.5);
    void apply(const double* u, double* L) const;
  private:
    struct Fit
    {
      int x = -1;
      bool ok = false;
      std::vector<int> R;             ///< ring vertices (x excluded)
      std::vector<double> Ph;         ///< (nq x |R|) physical Hessian entries from b = u_R - u_x
      std::vector<double> Pr;         ///< (|R| x |R|) residual map I - B P
      std::vector<double> Pq;         ///< (|R| x |R|) quadratic part Q P[d:]
      std::vector<double> Vbar;       ///< d x d, mean of v v^T over the 1-ring
    };
    const AlgebraicStabilisation& op;
    int dim;
    Indicator kind;
    double zeta;
    std::vector<double> deg_inv;      ///< graph: 1 / |S_x|
    std::vector<double> nh_inv;       ///< reflect: 1 / (number of reflected edges), 0 if none
    std::vector<int> lsq_at;          ///< vertices with an lsq fit
    std::vector<Fit> fits;
};

struct RelaxationOptions
{
  std::string kind = "";           ///< "", "smooth", "smooth1"
  double omega = 1.0;
  Indicator indicator = Indicator::REFLECT_LSQ;
  bool flat_range = true;          ///< flat = "range"
  bool floor = false;
  double floor_c = 1.0, floor_s = 1.5;
};

/** rho_a = omega max{rho_s, rho_t, rho_1, rho_range}, max with the floor c span (h_a / l)^s;
 * history = [u_n, u_{n-1}, u_{n-2}] (newest first, u_n = U^0 of the step) */
class SmoothnessRelaxation
{
  public:
    SmoothnessRelaxation(const AlgebraicStabilisation& op, const P1Mesh& mesh,
                         const RelaxationOptions& opt);
    std::vector<double> rho(const std::vector<std::vector<double>>& history) const;
  private:
    const AlgebraicStabilisation& op;
    RelaxationOptions opt;
    SecondDifference L;
    std::vector<double> hloc;
    void minmod(const std::vector<double>& v, std::vector<double>& out) const;
};

// --------------------------------------------------------------------------------------------
// slab systems and the nonlinear solver
// --------------------------------------------------------------------------------------------
/** a nonlinear slab problem in the unknowns x (levels 1..q at the free vertices, x[i nf + k]) */
class SlabProblem
{
  public:
    virtual ~SlabProblem() = default;
    virtual int size() const = 0;
    /// R(x) = LHS(x) - RHS (the residual of the free rows)
    virtual void residual(const std::vector<double>& x, std::vector<double>& R) = 0;
    /// frozen matrix P(x) of the fixed-point step dx = -P^{-1} R (limiters and B frozen at x)
    virtual Csr frozen_matrix(const std::vector<double>& x) = 0;
    /// exact (generalised) Jacobian dR/dx; false if not available
    virtual bool jacobian(const std::vector<double>&, Csr&) { return false; }
};

/** Jacobian by coloured finite differences: row (i, a) depends on the columns (j, b) with b at
 * graph distance <= 2 of a (paths through Dirichlet vertices included), all levels j. */
class FDJacobian
{
  public:
    FDJacobian(const EdgeGraph& g, const std::vector<int>& free_idx, int q);
    Csr compute(SlabProblem& p, const std::vector<double>& x, const std::vector<double>& R0);
    int colours() const { return ncolours; }
  private:
    int q, nf, ncolours;
    std::vector<int> colour;          ///< per free vertex
    std::vector<int> pptr, pidx;      ///< pattern: free row -> free columns (distance <= 2)
};

struct NewtonOptions
{
  double tol = 1e-10;
  int maxiter = 50;
  double min_step = 1e-4;
  std::string solver = "newton";   ///< "newton" or "hybrid"
  int stall = 15;                  ///< hybrid: Newton iterations before Anderson
  int anderson_maxiter = 500, anderson_depth = 10;
  /// hybrid: preconditioner of Anderson: "low" (low-order slab matrix, factorised once per step
  /// length) or "frozen" (limiters frozen at the iterate after the Newton steps, per slab)
  std::string anderson_matrix = "low";
  bool exact_jacobian = true;      ///< false: coloured finite differences
  /// modified Newton: > 0 keeps the factorised Jacobian as long as the full step with it reduces
  /// the residual at least by this factor (|R_new| <= reuse |R|), otherwise a new Jacobian is
  /// computed; maxiter then counts the Jacobians, at most 10 maxiter steps. 0: Newton
  double reuse = 0.0;
};

struct NewtonStats
{
  int iterations = 0, fixed_point_steps = 0, anderson_steps = 0, anderson_its = 0;
  int jacobians = 0;   ///< Jacobians computed and factorised
  double residual = 0.0;
};

/// Newton's method (Jacobian of jac, Armijo line search, frozen fixed-point step on failure)
void newton(SlabProblem& p, FDJacobian& jac, std::vector<double>& x, const NewtonOptions& o,
            NewtonStats& st);
/// Anderson acceleration of x <- x - P^{-1} R(x), P a fixed factorised matrix; best iterate
void anderson(SlabProblem& p, const SparseLU& P, std::vector<double>& x, const NewtonOptions& o,
              NewtonStats& st);

/// data of one slab I_n = (t, t + tau]
struct SlabData
{
  double tau = 0.0;
  std::vector<double> U0;                 ///< u_h(t_n^-), all vertices
  std::vector<std::vector<double>> F;     ///< loads at the q + 1 nodes, all vertices
  std::vector<std::vector<double>> Ub;    ///< q levels, Dirichlet values (other entries unused)
  /// factors of the spatial operator at the q + 1 nodes, K(t_i; u) = s_i K(u) (convection
  /// b = s(t) b_0, c = 0; the stabilisations are homogeneous of degree 1 in A); empty: all 1
  std::vector<double> s;
  double sf(int i) const { return s.empty() ? 1.0 : s[i]; }
};

/// the free vertex numbering
struct FreeIndex
{
  std::vector<int> idx;     ///< free vertices
  std::vector<int> pos;     ///< vertex -> position in idx, -1 for Dirichlet
  explicit FreeIndex(const std::vector<char>& isfree);
  int nf() const { return idx.size(); }
};

/** stage 1 (handoff Sect. 3): spatial limiting at every time node,
 *   sum_j alpha_ij M U^j + tau/2 K(U^i) U^i = tau/2 F_i + tau/2 betaF_i (F_0 - K(U^0) U^0),
 * M = M_L (lumped) or M_C. */
class Stage1Slab : public SlabProblem
{
  public:
    Stage1Slab(const AlgebraicStabilisation& op, const VariationalTimeScheme& sch,
               const FreeIndex& fi, const Csr* Mc, const std::vector<double>& m,
               const SlabData& data);
    int size() const override;
    void residual(const std::vector<double>& x, std::vector<double>& R) override;
    Csr frozen_matrix(const std::vector<double>& x) override;
    bool jacobian(const std::vector<double>& x, Csr& J) override;
    /// the full levels (q + 1) x N of the unknowns x
    std::vector<std::vector<double>> levels(const std::vector<double>& x) const;
  private:
    const AlgebraicStabilisation& op;
    const VariationalTimeScheme& sch;
    const FreeIndex& fi;
    const Csr* Mc;                 ///< nullptr: lumped
    const std::vector<double>& m;
    const SlabData& data;
    std::vector<std::vector<double>> base;
    void apply_M(const double* u, double* y) const;
};

struct SpaceTimeOptions
{
  double gamma_t = 1.0;
  bool limit_time = true;
  bool low = false;               ///< theta = 0 (tests)
  bool node_theta = false;        ///< time_theta = "node"
  double reg = 0.0;               ///< delta of the C^1 regularisation, 0: none
  bool consistent_mass = false;
};

/** stage 2 (handoff Sect. 4 and 6): space-time AFC with the lumped mass, the time fluxes limited
 * by a Zalesak / BJK type limiter per space-time node; optional consistent-mass fluxes; the local
 * bounds relaxed by rho (set_relaxation) and clipped to G. */
class SpaceTimeSlab : public SlabProblem
{
  public:
    SpaceTimeSlab(const AlgebraicStabilisation& op, const VariationalTimeScheme& sch,
                  const FreeIndex& fi, const std::vector<double>& m, const Csr* Mc,
                  const SlabData& data, const SpaceTimeOptions& opt);
    void set_relaxation(const std::vector<double>& rho, double G_lo, double G_hi);
    int size() const override;
    void residual(const std::vector<double>& x, std::vector<double>& R) override;
    Csr frozen_matrix(const std::vector<double>& x) override;
    bool jacobian(const std::vector<double>& x, Csr& J) override;
    /// the constant low-order slab matrix (alpha^L m, -d_i0, tau/2 (A + D)) for Anderson
    Csr low_order_matrix() const;
    std::vector<std::vector<double>> levels(const std::vector<double>& x) const;
  private:
    const AlgebraicStabilisation& op;
    const VariationalTimeScheme& sch;
    const FreeIndex& fi;
    const std::vector<double>& m;
    const SlabData& data;
    SpaceTimeOptions opt;
    int q, N;
    std::vector<double> kIJ, kJI;                       ///< A + B(U^0) per edge, both directions
    std::vector<std::vector<double>> c0, d0, rhs, qw;   ///< per level, per vertex
    std::vector<std::vector<double>> eI, eJ;            ///< data fluxes per level (cGP), per edge
    std::vector<char> has_e;
    std::vector<double> mE;                             ///< consistent mass per edge (or empty)
    std::vector<double> data_max, data_min;
    std::vector<double> rho;
    double G_lo = -inf, G_hi = inf;
    std::vector<std::vector<double>> bs_cache;          ///< b_e(U^i) of the last residual
    struct LimiterState
    {
      std::vector<std::vector<double>> Rp, Rm, Pp, Pm, Qp, Qm;  ///< per level, per vertex
      std::vector<std::vector<double>> rmax, rmin, umax, umin;  ///< raw and relaxed extrema
      std::vector<std::vector<double>> mf;                      ///< mass fluxes per level, edge
      std::vector<double> tn;                                   ///< node theta
      std::vector<int> kn;                                      ///< key of the node theta
    };
    void limited_sum(const std::vector<std::vector<double>>& U,
                     std::vector<std::vector<double>>& S, LimiterState* st = nullptr) const;
};

/** "limit to low order" (handoff Sect. 8): high- and low-order slab matrices of one step length,
 * factorised on the free vertices; the limited slab solution is the high-order one clipped to the
 * extrema of the low-order one over the space-time patches (relaxed by rho, clipped to G). */
class SlabPair
{
  public:
    /// s: the factors of the spatial operator at the q + 1 nodes (empty: 1), as SlabData::s
    SlabPair(const AlgebraicStabilisation& op, const VariationalTimeScheme& sch,
             const FreeIndex& fi, const std::vector<double>& m, const Csr* Mc, double tau,
             const std::vector<double>& s = {});
    /// high- and low-order solutions, (q + 1) x N each (row 0 = U^0)
    void solve(const SlabData& data, std::vector<std::vector<double>>& UH,
               std::vector<std::vector<double>>& UL) const;
  private:
    const AlgebraicStabilisation& op;
    const VariationalTimeScheme& sch;
    const FreeIndex& fi;
    const std::vector<double>& m;
    const Csr* Mc;
    double tau;
    std::vector<double> s;
    Csr Hf, Lf;                      ///< full block matrices (q N x q N)
    std::vector<std::vector<double>> d0;
    std::vector<SparseLU*> lus;      ///< H, L on the free rows / columns
    Csr Hff, Lff;
  public:
    ~SlabPair();
    SlabPair(const SlabPair&) = delete;
    SlabPair& operator=(const SlabPair&) = delete;
};

/// extrema of the low-order solution over the space-time patches, q x N each
void local_bounds(const EdgeGraph& g, const std::vector<std::vector<double>>& UL, bool cgp,
                  std::vector<std::vector<double>>& umax, std::vector<std::vector<double>>& umin);

// --------------------------------------------------------------------------------------------
// time stepping driver (galerkit run_afc_variational, run_afc_spacetime, run_afc_limit_low)
// --------------------------------------------------------------------------------------------
struct RunOptions
{
  std::string limiting = "space";  ///< "space" (stage 1), "spacetime" (stage 2), "low"
  std::string mass = "lumped";     ///< "lumped" or "consistent"
  double gamma_t = 1.0;
  bool limit_time = true;
  std::string time_theta = "pair"; ///< "pair" or "node"
  double reg = 0.0;
  RelaxationOptions relax;         ///< time relaxation (relax.kind = "" : none)
  std::string relax_space = "";    ///< "", "smooth", "smooth1" (same indicator, flat, floor, omega)
  std::string high = "galerkin";   ///< low: "galerkin" or "afc"
  bool limit = true;               ///< low: false returns the high-order solution
  bool bounds_given = false;
  double lo = 0.0, hi = 1.0;
  NewtonOptions newton;
};

struct RunResult
{
  std::vector<double> u;           ///< u_h(T)
  double t = 0.0;
  int steps = 0;
  double lo = 0.0, hi = 0.0;       ///< bounds of the violation statistics
  double max_overshoot = 0.0, max_undershoot = 0.0;          ///< over all time nodes
  double max_overshoot_tn = 0.0, max_undershoot_tn = 0.0;    ///< at t_n only
  int newton_total = 0, newton_max = 0, fixed_point_steps = 0, jacobians = 0;
  int anderson_steps = 0, anderson_its = 0;
  double residual_max = 0.0;
  std::vector<int> not_converged;
  double theta_min = 1.0, limited_fraction = 0.0, low_order_violation = 0.0;
  double solve_time = 0.0;
  int jacobian_colours = 0;
};

class Runner
{
  public:
    /// op: the spatial stabilisation (its matrix A and graph); Mc: consistent mass matrix
    Runner(AlgebraicStabilisation& op, const P1Mesh& mesh, const Csr& Mc,
           const VariationalTimeScheme& sch, const RunOptions& opt);
    /// load vector F(t) on all vertices
    std::function<void(double, std::vector<double>&)> load;
    /// Dirichlet values g(t) on all vertices (only the Dirichlet entries are used)
    std::function<void(double, std::vector<double>&)> dirichlet;
    /// f = 0 and no Neumann data: the global bounds G are the data range
    bool f_zero = true;
    /// factor s(t) of the spatial operator for a separable convection b(x, t) = s(t) b(x, t_A)
    /// (c = 0; t_A the time of the assembly of A): K(t; u) = s(t) K(u). Empty: s = 1. With it
    /// the slab matrices are not cached (they change with t)
    std::function<double(double)> speed;
    /// callback(step, t, u) at t = 0 and after every step
    std::function<void(int, double, const std::vector<double>&)> callback;
    RunResult run(std::vector<double> u, double dt, double T);
    /// global bounds G and the bounds of the statistics (default: from the data at begin())
    void set_bounds(double lo, double hi, double G_lo, double G_hi);
    double bound_lo() const { return lo_; }
    double bound_hi() const { return hi_; }
    double G_lo() const { return G_lo_; }
    double G_hi() const { return G_hi_; }
    /// set up bounds, relaxations and the Jacobian colouring (called by run and step)
    void begin(const std::vector<double>& u0);
    /// one slab (t, t + h] from u with history [u_n, u_{n-1}, u_{n-2}]: the levels (q + 1) x N;
    /// statistics are accumulated in res (n: the step number for res.not_converged)
    std::vector<std::vector<double>> step(double t, double h, const std::vector<double>& u,
                                          const std::vector<std::vector<double>>& history,
                                          RunResult& res, int n = 0);
  private:
    AlgebraicStabilisation& op;
    const P1Mesh& mesh;
    const Csr& Mc;
    const VariationalTimeScheme& sch;
    RunOptions opt;
    std::vector<double> m;
    std::unique_ptr<FreeIndex> fi_;
    std::unique_ptr<SmoothnessRelaxation> trel_, srel_;
    std::unique_ptr<FDJacobian> jac_;
    std::map<long long, std::shared_ptr<SparseLU>> lowlu_;
    std::map<long long, std::shared_ptr<SlabPair>> pairs_;
    double lo_ = 0.0, hi_ = 0.0, G_lo_ = -inf, G_hi_ = inf;
    bool bounds_set_ = false;
    long n_lim_ = 0, n_tot_ = 0;
};

/// the graph-Laplacian matrix of the edge weights w (off-diagonal w_e, row sums zero), N x N
Csr graph_laplacian(const EdgeGraph& g, const double* w);
/// C = alpha A + beta B (same size; union pattern)
Csr add(const Csr& A, double alpha, const Csr& B, double beta);
/// block matrix of q x q blocks restricted to the free rows / columns:
/// block (i, j) = diag(dg[i][j]) + coef[i][j] * Mat_j(i) ... built by the callers
Csr restrict_blocks(const std::vector<std::vector<const Csr*>>& blocks,
                    const std::vector<std::vector<double>>& coef,
                    const std::vector<std::vector<const std::vector<double>*>>& diag,
                    const FreeIndex& fi);
} // namespace SpaceTimeAFC

#endif // __SPACETIMEAFC__
