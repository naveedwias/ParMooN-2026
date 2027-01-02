// =======================================================================
// Time-fractional convection-diffusion-reaction equation in 2D
//
//   D_t^alpha (u - u_0) - eps Delta u + b . grad u + sigma u = f,  0<alpha<1,
//
// with the Caputo derivative, homogeneous Dirichlet conditions, the
// discontinuous Galerkin method dG(k) in time on arbitrary (graded) time
// meshes and the local projection stabilization (LPS) of the streamline
// derivative in space,
//
//   S_h(u,v) = sum_K mu_0 h_K (kappa_K(b.grad u), kappa_K(b.grad v))_K.
//
// The mass matrix, the stiffness matrix, the load vectors and the errors
// are computed with the standard routines of ParMooN. The time stepping
// with memory is done in this file, the time coefficients are provided by
// the class FractionalDG.
//
// Parameters (all in the input file):
//   frac_example        1: smooth solution, 2: boundary layers,
//                       3: block and cone (nonsmooth initial data, f=0)
//   frac_alpha          order of the time derivative (alpha = 1: classical
//                       dG(k), only for example 3)
//   frac_dg_order       polynomial degree k in time
//   frac_n_steps        number of time steps N
//   frac_grading        t_n = T (n/N)^g
//   frac_eps            diffusion coefficient
//   frac_mu0            LPS parameter mu_0
//   frac_time_error_only 1: data are replaced such that u_h = phi(t) w_h,
//                       only the error in time is measured (example 1)
//   frac_energy_error   1: compute the error in the energy norm (example 1)
//   frac_cdf_file       table of the distribution function of the Wright
//                       function (reference solution of example 3)
//   frac_solution_file  if not empty, the solution at t=T is written there
//                       (three vertices per cell: x, y, value, exact value)
//   frac_cut_file       if not empty, the solution at t=T along the lines
//                       y = 0.1 + x/2 and x = 0.45 is written there
//   ANSATZ_ORDER        100: P1+bubble/P0, 201: P2+bubbles/P1disc
// =======================================================================
#include <Database.h>
#include <Domain.h>
#include "MainUtilities.h"
#include <TimeConvectionDiffusion.h>
#include <TimeDiscRout.h>
#include <LocalProjection.h>
#include <ConvDiff.h>
#include <AuxParam2D.h>
#include <FEFunction2D.h>
#include <SquareMatrix2D.h>
#include <FractionalDG.h>
#include <BaseCell.h>
#include <Collection.h>
#include <Vertex.h>
#include "ParMooN.h"
#include "umfpack.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <vector>

namespace frac
{
int example = 1;
double alpha = 0.5;
double eps = 1e-7;
double b1 = 1., b2 = -1., sigma = 1.;
// which function is returned as right-hand side by the coefficient function
// 0: zero, 1: w, 2: L w, 3: initial data
int load = 0;
// restrict the computation of errors to (0,3/4)^2
bool interior_only = false;
// table of the distribution function of M_alpha (example 3)
std::vector<double> cdf_theta, cdf_value;

const double Pi = 3.14159265358979323846;

double ex(double z) { return std::exp(std::max(z, -700.)); }

// spatial profile w and its gradient
void profile(double x, double y, double& w, double& wx, double& wy)
{
  if(example == 1)
  {
    w = std::sin(2*Pi*x)*std::sin(2*Pi*y);
    wx = 2*Pi*std::cos(2*Pi*x)*std::sin(2*Pi*y);
    wy = 2*Pi*std::sin(2*Pi*x)*std::cos(2*Pi*y);
  }
  else
  {
    double E1 = ex(2*(x-1)/eps), E2 = ex(3*(y-1)/eps);
    w = x*y*y - y*y*E1 - x*E2 + E1*E2;
    wx = y*y - y*y*(2/eps)*E1 - E2 + (2/eps)*E1*E2;
    wy = 2*x*y - 2*y*E1 - x*(3/eps)*E2 + (3/eps)*E1*E2;
  }
}

// L w = -eps Delta w + b . grad w + sigma w
double operator_profile(double x, double y)
{
  double w, wx, wy;
  profile(x, y, w, wx, wy);
  if(example == 1)
    return (8*Pi*Pi*eps+sigma)*w + b1*wx + b2*wy;
  double E1 = ex(2*(x-1)/eps), E2 = ex(3*(y-1)/eps);
  return -2*eps*x + 2*y*y + 6*x*y + w - ((-2*eps+6*y)*E1 + 2*E2);
}

// example 3: block and cone
const double BL[4] = {0.1, 0.3, 0.1, 0.3};
const double CO[3] = {0.2, 0.55, 0.15};
double cone(double x, double y)
{
  return std::max(0., 1.-std::hypot(x-CO[0], y-CO[1])/CO[2]);
}
double block_cone(double x, double y)
{
  double v = cone(x, y);
  if(x > BL[0] && x < BL[1] && y > BL[2] && y < BL[3])
    v += 1.;
  return v;
}
// distribution function of theta t^alpha, P(theta t^alpha < s)
double cdf(double s, double t)
{
  double q = s/std::pow(t, alpha);
  if(q <= 0.)
    return 0.;
  if(q >= cdf_theta.back())
    return 1.;
  double h = cdf_theta[1]-cdf_theta[0];
  size_t i = std::min(static_cast<size_t>(q/h), cdf_theta.size()-2);
  double r = (q-cdf_theta[i])/h;
  return (1.-r)*cdf_value[i] + r*cdf_value[i+1];
}
// exact solution of example 3 for eps = 0 by subordination
double block_cone_exact(double t, double x, double y)
{
  if(t <= 0.)
    return block_cone(x, y);
  if(alpha >= 1.)
    return block_cone(x-b1*t, y-b2*t);
  double lo = std::max((x-BL[1])/b1, (y-BL[3])/b2);
  double hi = std::min((x-BL[0])/b1, (y-BL[2])/b2);
  lo = std::max(lo, 0.);
  double R = 0.;
  if(hi > lo)
    R = cdf(hi, t) - cdf(std::min(lo, hi), t);
  const int n = 40;
  double bb = b1*b1 + b2*b2, dx = x-CO[0], dy = y-CO[1];
  double p = (dx*b1 + dy*b2)/bb, d2 = dx*dx + dy*dy - p*p*bb;
  double L = std::sqrt(std::max(CO[2]*CO[2]-d2, 0.)/bb);
  double a = std::max(p-L, 0.), b = std::max(p+L, 0.);
  double g0 = cdf(a, t);
  for(int i = 0; i < n; ++i)
  {
    double s0 = a+(b-a)*i/n, s1 = a+(b-a)*(i+1)/n, sm = (s0+s1)/2;
    double g1 = cdf(s1, t);
    R += (g1-g0)*cone(x-b1*sm, y-b2*sm);
    g0 = g1;
  }
  return R;
}

// factor in time of the exact solution
double phi(double t)
{
  if(example == 1)
    return std::pow(t, alpha+1.) + std::pow(t, alpha);
  return 1. + std::pow(t, alpha);
}

void Exact(double x, double y, double *values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  if(example == 3)
  {
    values[0] = block_cone_exact(t, x, y);
    values[1] = values[2] = values[3] = 0.;
    return;
  }
  double w, wx, wy, p = phi(t);
  profile(x, y, w, wx, wy);
  values[0] = p*w;
  values[1] = p*wx;
  values[2] = p*wy;
  values[3] = 0.;
}

void BoundCondition(int, double, BoundCond &cond) { cond = DIRICHLET; }
void BoundValue(int, double, double &value) { value = 0.; }

double initial(double x, double y)
{
  if(example == 1)
    return 0.;
  if(example == 3)
    return block_cone(x, y);
  double w, wx, wy;
  profile(x, y, w, wx, wy);
  return w;
}
void InitialCondition(double x, double y, double *values)
{
  values[0] = initial(x, y);
}

void BilinearCoeffs(int n_points, const double *X, const double *Y,
                    const double *const*, double **coeffs)
{
  for(int i = 0; i < n_points; i++)
  {
    double *coeff = coeffs[i];
    coeff[0] = eps;
    coeff[1] = b1;
    coeff[2] = b2;
    coeff[3] = sigma;
    double w, wx, wy;
    switch(load)
    {
      case 1: profile(X[i], Y[i], w, wx, wy); coeff[4] = w; break;
      case 2: coeff[4] = operator_profile(X[i], Y[i]); break;
      case 3: coeff[4] = initial(X[i], Y[i]); break;
      default: coeff[4] = 0.;
    }
    coeff[5] = coeff[4];
  }
}

// L2 and H1 errors, optionally restricted to the quadrature points in
// (0,3/4)^2
void l2_h1_error(int N_Points, std::array<const double*, 2> xy,
                 const double *AbsDetjk, const double *Weights, double,
                 const double *const* Der, const double *const* Exact,
                 const double *const*, double *LocError)
{
  LocError[0] = 0.;
  LocError[1] = 0.;
  for(int i = 0; i < N_Points; i++)
  {
    if(interior_only && !(xy[0][i] < 0.75 && xy[1][i] < 0.75))
      continue;
    double w = Weights[i]*AbsDetjk[i];
    double e0 = Der[i][0]-Exact[i][0];
    double e1 = Der[i][1]-Exact[i][1];
    double e2 = Der[i][2]-Exact[i][2];
    LocError[0] += w*e0*e0;
    LocError[1] += w*(e1*e1+e2*e2);
  }
}
} // namespace frac

/// sparse matrix restricted to the active degrees of freedom (CSR)
struct ActiveMatrix
{
  int n = 0;
  std::vector<int> row, col;
  std::vector<double> val;

  void set(const FEMatrix& A, int n_active)
  {
    n = n_active;
    const int *rp = A.get_row_ptr(), *kc = A.get_vector_columns();
    const double *en = A.GetEntries();
    row.assign(1, 0); col.clear(); val.clear();
    for(int i = 0; i < n; ++i)
    {
      for(int p = rp[i]; p < rp[i+1]; ++p)
      {
        if(kc[p] < n)
        {
          col.push_back(kc[p]);
          val.push_back(en[p]);
        }
      }
      row.push_back(static_cast<int>(col.size()));
    }
  }
  void multiply(const double* x, double* y) const
  {
    for(int i = 0; i < n; ++i)
    {
      double s = 0.;
      for(int p = row[i]; p < row[i+1]; ++p)
        s += val[p]*x[col[p]];
      y[i] = s;
    }
  }
};

/// direct solver (UMFPACK) for a matrix given in CSR format
class Factorization
{
  public:
    Factorization() = default;
    ~Factorization() { clear(); }
    Factorization(const Factorization&) = delete;
    Factorization& operator=(const Factorization&) = delete;

    void clear()
    {
      if(numeric)
        umfpack_di_free_numeric(&numeric);
      numeric = nullptr;
    }
    void factorize(int n_, const std::vector<int>& row_,
                   const std::vector<int>& col_,
                   const std::vector<double>& val_)
    {
      clear();
      n = n_; row = row_; col = col_; val = val_;
      void *symbolic = nullptr;
      int s = umfpack_di_symbolic(n, n, row.data(), col.data(), val.data(),
                                  &symbolic, nullptr, nullptr);
      if(s != UMFPACK_OK)
        ErrThrow("umfpack_di_symbolic failed, status ", s);
      s = umfpack_di_numeric(row.data(), col.data(), val.data(), symbolic,
                             &numeric, nullptr, nullptr);
      umfpack_di_free_symbolic(&symbolic);
      if(s != UMFPACK_OK)
        ErrThrow("umfpack_di_numeric failed, status ", s);
    }
    /// solve A x = b. The matrix is stored row-wise, which is the
    /// column-wise storage of its transpose.
    void solve(const double* b, double* x) const
    {
      int s = umfpack_di_solve(UMFPACK_Aat, row.data(), col.data(),
                               val.data(), x, b, numeric, nullptr, nullptr);
      if(s != UMFPACK_OK)
        ErrThrow("umfpack_di_solve failed, status ", s);
    }
  private:
    int n = 0;
    std::vector<int> row, col;
    std::vector<double> val;
    void *numeric = nullptr;
};

/// block matrix sum_{ij} (G_ij M + D_i delta_ij A) for the unknowns of one
/// time step, ordered as (U_0, ..., U_k)
void block_system(const ActiveMatrix& M, const ActiveMatrix& A,
                  const std::vector<double>& G, const std::vector<double>& D,
                  int K, std::vector<int>& row, std::vector<int>& col,
                  std::vector<double>& val)
{
  const int n = M.n;
  row.assign(1, 0); col.clear(); val.clear();
  std::map<int, double> entries;
  for(int i = 0; i < K; ++i)
  {
    for(int r = 0; r < n; ++r)
    {
      entries.clear();
      for(int j = 0; j < K; ++j)
      {
        for(int p = M.row[r]; p < M.row[r+1]; ++p)
          entries[j*n+M.col[p]] += G[i*K+j]*M.val[p];
      }
      for(int p = A.row[r]; p < A.row[r+1]; ++p)
        entries[i*n+A.col[p]] += D[i]*A.val[p];
      for(const auto& e : entries)
      {
        col.push_back(e.first);
        val.push_back(e.second);
      }
      row.push_back(static_cast<int>(col.size()));
    }
  }
}

int main(int argc, char* argv[])
{
  auto parmoon_db = parmoon::parmoon_initialize(argc, argv);

  // =========================================================================
  // parameters
  // =========================================================================
  ParameterDatabase db = parmoon_db;
  ParameterDatabase fdb("fractional dG");
  fdb.add("frac_example", 1, "1: smooth, 2: layers, 3: block and cone", 1, 3);
  fdb.add("frac_alpha", 0.5, "order of the time derivative", 0., 1.);
  fdb.add("frac_dg_order", 1, "polynomial degree in time", 0, 10);
  fdb.add("frac_n_steps", 16, "number of time steps", 1, 100000);
  fdb.add("frac_grading", 1., "exponent of the graded time mesh", 1., 1000.);
  fdb.add("frac_eps", 1e-7, "diffusion coefficient", 0., 1e10);
  fdb.add("frac_mu0", 0.1, "LPS parameter", 0., 1e10);
  fdb.add("frac_time_error_only", 0, "measure only the error in time", 0, 1);
  fdb.add("frac_energy_error", 0, "compute the energy error", 0, 1);
  fdb.add("frac_cdf_file", std::string(""), "table for example 3");
  fdb.add("frac_solution_file", std::string(""), "output of the solution");
  fdb.add("frac_cut_file", std::string(""), "output of two cuts");
  fdb.merge(db, false);

  frac::example = fdb["frac_example"];
  frac::alpha = fdb["frac_alpha"];
  frac::eps = fdb["frac_eps"];
  const int k = fdb["frac_dg_order"];
  const int N = fdb["frac_n_steps"];
  const double grading = fdb["frac_grading"];
  const double mu0 = fdb["frac_mu0"];
  const bool time_error_only = (fdb["frac_time_error_only"].get<int>() == 1);
  const bool energy_error = (fdb["frac_energy_error"].get<int>() == 1);
  const std::string cdf_file = fdb["frac_cdf_file"];
  const std::string solution_file = fdb["frac_solution_file"];
  const std::string cut_file = fdb["frac_cut_file"];
  const double T = 1.;
  const int K = k+1;
  switch(frac::example)
  {
    case 1: frac::b1 = 1.; frac::b2 = -1.; frac::sigma = 1.; break;
    case 2: frac::b1 = 2.; frac::b2 = 3.; frac::sigma = 1.; break;
    case 3: frac::b1 = 0.2; frac::b2 = 0.1; frac::sigma = 0.; break;
  }
  const bool integer_order = (frac::alpha >= 1.);
  if(integer_order && frac::example != 3)
    ErrThrow("alpha = 1 is only implemented for example 3");
  if(frac::example == 3 && !integer_order)
  {
    std::ifstream in(cdf_file);
    if(!in)
      ErrThrow("example 3 needs the table frac_cdf_file");
    double th, F;
    while(in >> th >> F)
    {
      frac::cdf_theta.push_back(th);
      frac::cdf_value.push_back(F);
    }
  }
  Output::print("fractional dG: example ", frac::example, ", alpha ",
                frac::alpha, ", k ", k, ", N ", N, ", grading ", grading,
                ", eps ", frac::eps, ", mu0 ", mu0);

  // =========================================================================
  // mesh, finite element space, matrices
  // =========================================================================
  TDomain Domain(db);
  Domain.refine_and_get_hierarchy_of_collections(db);

  Example_TimeCD2D example({frac::Exact}, {frac::BoundCondition},
                           {frac::BoundValue}, frac::BilinearCoeffs, true,
                           false, {frac::InitialCondition});
  TDatabase::TimeDB->CURRENTTIME = 0.;
  TimeConvectionDiffusion<2> tcd(Domain, db, example);
  TimeDiscretization& tss = tcd.get_time_stepping_scheme();
  tss.current_step_ = 0;
  tss.set_time_disc_parameters();

  auto space = tcd.get_space();
  const int n_dof = space->get_n_dof();
  const int n = space->get_n_active();

  // load vectors are obtained from the assembling routine of ParMooN by
  // switching the right-hand side function
  auto load_vector = [&](int which)
  {
    frac::load = which;
    tcd.assemble_initial_time();
    const double *r = tcd.get_rhs().get_entries();
    frac::load = 0;
    return std::vector<double>(r, r+n);
  };
  std::vector<double> load_w, load_Lw, load_u0;
  if(frac::example != 3)
  {
    load_w = load_vector(1);
    load_Lw = load_vector(2);
  }
  if(frac::example != 1)
    load_u0 = load_vector(3);
  else
    tcd.assemble_initial_time();

  ActiveMatrix M, A, S;
  auto stiff = tcd.get_stiff_matrix().get_blocks_uniquely().at(0);
  auto mass = tcd.get_mass_matrix().get_blocks_uniquely().at(0);
  M.set(*mass, n);
  A.set(*stiff, n);
  // local projection stabilization of the streamline derivative
  S = A;
  if(mu0 > 0.)
  {
    TDatabase::ParamDB->LP_STREAMLINE = 1;
    TDatabase::ParamDB->LP_COEFF_TYPE = 0;
    TDatabase::ParamDB->LP_STREAMLINE_COEFF = mu0;
    TDatabase::ParamDB->LP_STREAMLINE_EXPONENT = 1.;
    TDatabase::ParamDB->LP_STREAMLINE_ORDER_DIFFERENCE = 1;
    TDatabase::ParamDB->LP_CROSSWIND = 0;
    TDatabase::ParamDB->CELL_MEASURE = 0;
    UltraLocalProjectionStreamlinePLaplacian(
      reinterpret_cast<TSquareMatrix2D*>(stiff.get()), nullptr,
      frac::BilinearCoeffs);
    A.set(*stiff, n);
  }
  for(size_t p = 0; p < S.val.size(); ++p)
    S.val[p] = A.val[p] - S.val[p];
  if(S.col != A.col)
    ErrThrow("the stabilization changed the sparsity pattern");

  double h_max = 0.;
  auto coll = space->GetCollection();
  for(int i = 0; i < coll->GetN_Cells(); ++i)
    h_max = std::max(h_max, coll->GetCell(i)->GetDiameter());
  Output::print("cells ", coll->GetN_Cells(), ", dofs ", n_dof, ", active ",
                n, ", h ", h_max);

  // =========================================================================
  // initial data and right-hand side
  // =========================================================================
  Factorization mass_solver;
  mass_solver.factorize(n, M.row, M.col, M.val);
  std::vector<double> u0(n, 0.), Mu0(n, 0.), wh(n, 0.);
  if(frac::example != 1)
  {
    // L2 projection of the initial data
    mass_solver.solve(load_u0.data(), u0.data());
    Mu0 = load_u0;
  }
  // f = sum_i coef_i t^{beta_i} load_i
  struct Term { double beta, coef; std::vector<double> load; };
  std::vector<Term> rhs_terms;
  const double al = frac::alpha;
  if(frac::example != 3)
  {
    std::vector<double> a = load_w, b = load_Lw;
    if(time_error_only)
    {
      // data such that u_h = phi(t) w_h with the L2 projection w_h of w
      mass_solver.solve(load_w.data(), wh.data());
      b.assign(n, 0.);
      A.multiply(wh.data(), b.data());
    }
    if(frac::example == 1)
    {
      rhs_terms.push_back({1., std::tgamma(al+2.), a});
      rhs_terms.push_back({0., std::tgamma(al+1.), a});
      rhs_terms.push_back({al+1., 1., b});
      rhs_terms.push_back({al, 1., b});
    }
    else
    {
      rhs_terms.push_back({0., std::tgamma(al+1.), a});
      rhs_terms.push_back({0., 1., b});
      rhs_terms.push_back({al, 1., b});
    }
  }

  // =========================================================================
  // errors
  // =========================================================================
  std::vector<double> values(n_dof, 0.);
  TFEFunction2D u_h(space, "u", values.data());
  const TFESpace2D* space_ptr = space.get();
  // L2 error and H1 seminorm error with respect to the exact solution at t
  auto errors = [&](const double* c, double t, double& l2, double& h1)
  {
    std::copy(c, c+n, values.begin());
    TDatabase::TimeDB->CURRENTTIME = t;
    double err[6] = {0., 0., 0., 0., 0., 0.};
    TAuxParam2D aux;
    MultiIndex2D all_derivatives[3] = {MultiIndex2D::D00, MultiIndex2D::D10,
                                       MultiIndex2D::D01};
    u_h.GetErrors(frac::Exact, 3, all_derivatives, 2, frac::l2_h1_error,
                  frac::BilinearCoeffs, &aux, 1, &space_ptr, err);
    l2 = err[0];
    h1 = err[1];
  };
  std::vector<double> tmp(n), tmp2(n);
  // discrete L2 norm of c - phi(t) w_h
  auto time_error = [&](const double* c, double t)
  {
    double p = frac::phi(t);
    for(int i = 0; i < n; ++i)
      tmp[i] = c[i] - p*wh[i];
    M.multiply(tmp.data(), tmp2.data());
    double s = 0.;
    for(int i = 0; i < n; ++i)
      s += tmp[i]*tmp2[i];
    return std::sqrt(std::max(s, 0.));
  };

  // =========================================================================
  // time stepping
  // =========================================================================
  std::vector<double> t = FractionalDG::graded_mesh(N, T, grading);
  // for alpha = 1 the time coefficients of the classical dG(k) method are
  // used, the object dg then only provides the mesh and the mass matrix
  FractionalDG dg(k, integer_order ? 0.5 : al, t);
  // int phi_i phi_j' dt + phi_i(0) phi_j(0) and the values phi_i(0)
  std::vector<double> G1(K*K), m1(K);
  for(int i = 0; i < K; ++i)
  {
    m1[i] = (i % 2) ? -1. : 1.;
    for(int j = 0; j < K; ++j)
      G1[i*K+j] = ((j > i && (i+j) % 2) ? 2. : 0.)
                  + ((i % 2) ? -1. : 1.)*((j % 2) ? -1. : 1.);
  }
  // U[m*K+j] is the coefficient of phi_j on the interval I_m
  std::vector<std::vector<double>> U(N*K, std::vector<double>(n, 0.));
  Factorization step_solver;
  double h_factorized = -1.;
  std::vector<int> brow, bcol;
  std::vector<double> bval;
  std::vector<double> r(K*n), x(K*n), H(n), MH(n), c(n);
  const double xs[4] = {0.05, 0.35, 0.7, 1.};
  const double gauss_x[3] = {0.5-std::sqrt(0.15), 0.5, 0.5+std::sqrt(0.15)};
  const double gauss_w[3] = {5./18., 8./18., 5./18.};
  double max_error = 0., last_error = 0., energy = 0.;

  for(int m = 0; m < N; ++m)
  {
    const double h = dg.step(m);
    std::fill(r.begin(), r.end(), 0.);
    for(const auto& term : rhs_terms)
    {
      auto mom = dg.power_moments(m, term.beta);
      for(int i = 0; i < K; ++i)
        for(int q = 0; q < n; ++q)
          r[i*n+q] += term.coef*mom[i]*term.load[q];
    }
    if(integer_order)
    {
      // value at the end of the previous interval
      std::vector<double> prev(u0);
      if(m > 0)
      {
        std::fill(prev.begin(), prev.end(), 0.);
        for(int j = 0; j < K; ++j)
          for(int q = 0; q < n; ++q)
            prev[q] += U[(m-1)*K+j][q];
      }
      M.multiply(prev.data(), MH.data());
      for(int i = 0; i < K; ++i)
        for(int q = 0; q < n; ++q)
          r[i*n+q] += m1[i]*MH[q];
    }
    else if(frac::example != 1)
    {
      auto mom = dg.power_moments(m, -al);
      for(int i = 0; i < K; ++i)
        for(int q = 0; q < n; ++q)
          r[i*n+q] += mom[i]/std::tgamma(1.-al)*Mu0[q];
    }
    // history
    if(m > 0 && !integer_order)
    {
      std::vector<FractionalDG::Mat> B(m);
      for(int l = 0; l < m; ++l)
        B[l] = dg.history_block(m, l);
      for(int i = 0; i < K; ++i)
      {
        std::fill(H.begin(), H.end(), 0.);
        for(int l = 0; l < m; ++l)
          for(int j = 0; j < K; ++j)
          {
            const double f = B[l][i*K+j];
            const double *u = U[l*K+j].data();
            for(int q = 0; q < n; ++q)
              H[q] += f*u[q];
          }
        M.multiply(H.data(), MH.data());
        for(int q = 0; q < n; ++q)
          r[i*n+q] -= MH[q];
      }
    }
    if(std::abs(h-h_factorized) > 1e-12*h)
    {
      block_system(M, A, integer_order ? G1 : dg.diagonal_block(m),
                   dg.mass(m), K, brow, bcol, bval);
      step_solver.factorize(K*n, brow, bcol, bval);
      h_factorized = h;
    }
    step_solver.solve(r.data(), x.data());
    for(int j = 0; j < K; ++j)
      std::copy(x.begin()+j*n, x.begin()+(j+1)*n, U[m*K+j].begin());

    // errors at four points of the interval
    if(frac::example == 1 || (frac::example == 3 && time_error_only))
    {
      for(double xi : xs)
      {
        auto p = FractionalDG::basis(k, xi);
        std::fill(c.begin(), c.end(), 0.);
        for(int j = 0; j < K; ++j)
          for(int q = 0; q < n; ++q)
            c[q] += p[j]*U[m*K+j][q];
        double l2, h1, tt = t[m]+h*xi;
        if(time_error_only)
          l2 = time_error(c.data(), tt);
        else
          errors(c.data(), tt, l2, h1);
        max_error = std::max(max_error, l2);
        last_error = l2;
      }
    }
    if(energy_error)
    {
      for(int g = 0; g < 3; ++g)
      {
        auto p = FractionalDG::basis(k, gauss_x[g]);
        std::fill(c.begin(), c.end(), 0.);
        for(int j = 0; j < K; ++j)
          for(int q = 0; q < n; ++q)
            c[q] += p[j]*U[m*K+j][q];
        double l2, h1;
        errors(c.data(), t[m]+h*gauss_x[g], l2, h1);
        S.multiply(c.data(), tmp.data());
        double s = 0.;
        for(int q = 0; q < n; ++q)
          s += c[q]*tmp[q];
        energy += h*gauss_w[g]*(frac::eps*h1*h1 + l2*l2 + s);
      }
    }
    Output::print<2>("step ", m+1, " of ", N, ", t = ", t[m+1]);
  }

  // =========================================================================
  // results at the final time
  // =========================================================================
  std::fill(c.begin(), c.end(), 0.);
  for(int j = 0; j < K; ++j)
    for(int q = 0; q < n; ++q)
      c[q] += U[(N-1)*K+j][q];
  double l2_T, h1_T;
  if(time_error_only)
    l2_T = time_error(c.data(), T);
  else
    errors(c.data(), T, l2_T, h1_T);
  Output::print(std::setprecision(10), "RESULT h ", h_max);
  Output::print(std::setprecision(10), "RESULT dofs ", n);
  Output::print(std::setprecision(10), "RESULT l2_T ", l2_T);
  if(frac::example == 1)
  {
    Output::print(std::setprecision(10), "RESULT l2_max ", max_error);
    Output::print(std::setprecision(10), "RESULT l2_last ", last_error);
  }
  if(energy_error)
    Output::print(std::setprecision(10), "RESULT energy ", std::sqrt(energy));
  if(frac::example == 2)
  {
    frac::interior_only = true;
    double l2_in, h1_in;
    errors(c.data(), T, l2_in, h1_in);
    frac::interior_only = false;
    Output::print(std::setprecision(10), "RESULT l2_interior ", l2_in);
  }
  // extrema on a lattice in each cell and at the vertices
  std::copy(c.begin(), c.end(), values.begin());
  {
    const int lat = 6;
    double vmin = 1e300, vmax = -1e300, nmin = 1e300, nmax = -1e300;
    std::ofstream out;
    if(!solution_file.empty())
    {
      out.open(solution_file);
      out << std::setprecision(12);
    }
    for(int i = 0; i < coll->GetN_Cells(); ++i)
    {
      const TBaseCell *cell = coll->GetCell(i);
      double X[3], Y[3];
      for(int v = 0; v < 3; ++v)
      {
        X[v] = cell->GetVertex(v)->GetX();
        Y[v] = cell->GetVertex(v)->GetY();
      }
      for(int a = 0; a <= lat; ++a)
        for(int b = 0; b <= lat-a; ++b)
        {
          double l0 = double(a)/lat, l1 = double(b)/lat, l2 = 1.-l0-l1;
          double px = l0*X[0]+l1*X[1]+l2*X[2], py = l0*Y[0]+l1*Y[1]+l2*Y[2];
          double val[3];
          u_h.FindValueLocal(cell, i, px, py, val);
          vmin = std::min(vmin, val[0]);
          vmax = std::max(vmax, val[0]);
          bool vertex = (a == lat) || (b == lat) || (a == 0 && b == 0);
          if(vertex)
          {
            nmin = std::min(nmin, val[0]);
            nmax = std::max(nmax, val[0]);
          }
        }
      if(out.is_open())
      {
        for(int v = 0; v < 3; ++v)
        {
          double val[3];
          u_h.FindValueLocal(cell, i, X[v], Y[v], val);
          out << X[v] << " " << Y[v] << " " << val[0] << " "
              << (frac::example == 3 ? frac::block_cone_exact(T, X[v], Y[v])
                                     : 0.) << "\n";
        }
      }
    }
    Output::print(std::setprecision(10), "RESULT min ", vmin);
    Output::print(std::setprecision(10), "RESULT max ", vmax);
    Output::print(std::setprecision(10), "RESULT vertex_min ", nmin);
    Output::print(std::setprecision(10), "RESULT vertex_max ", nmax);
  }

  if(!cut_file.empty())
  {
    std::ofstream out(cut_file);
    out << std::setprecision(12);
    TDatabase::TimeDB->CURRENTTIME = T;
    const int n_cut = 400;
    for(int i = 0; i <= n_cut; ++i)
    {
      double z = std::min(std::max(double(i)/n_cut, 1e-9), 1.-1e-9);
      double val[3], ex[4];
      out << z;
      // along the flow through the center of the block, then x = 0.45
      const double px[2] = {z, 0.45}, py[2] = {0.1+z/2., z};
      for(int l = 0; l < 2; ++l)
      {
        u_h.FindGradient(px[l], py[l], val);
        frac::Exact(px[l], py[l], ex);
        out << " " << val[0] << " " << ex[0];
      }
      out << "\n";
    }
  }

  parmoon::parmoon_finalize();
}
