#ifndef __FRACTIONAL_DG__
#define __FRACTIONAL_DG__

#include <vector>

/** @brief time coefficients of the discontinuous Galerkin method dG(k) for
 *  the Caputo derivative of order alpha in (0,1) on an arbitrary time mesh.
 *
 *  On each interval I_n=(t_{n-1},t_n] the discrete solution is expanded in
 *  the shifted Legendre polynomials phi_j(x)=P_j(2x-1), x=(t-t_{n-1})/tau_n.
 *  With D^alpha(u-u_0) in the Riemann-Liouville form the scheme reads
 *
 *    sum_{m<=n} B^{n,m} M U^m + Mt^n A U^n = F^n + c^n M u_0,
 *
 *  where B^{n,m}_{ij} = int_{I_n} phi_i D^alpha(phi_j 1_{I_m}) dt. This class
 *  computes B^{n,m}, the moments c^n of t^{-alpha}/Gamma(1-alpha) and the
 *  moments of powers of t that are needed for the right-hand side.
 *
 *  The singular integrals are computed with Gauss-Jacobi rules and with
 *  Gauss-Legendre rules on panels that are refined geometrically towards
 *  the singularity.
 */
class FractionalDG
{
  public:
    typedef std::vector<double> Vec;
    /// dense matrix of size (k+1) x (k+1), stored row-wise
    typedef std::vector<double> Mat;

    /** @param k polynomial degree in time
     *  @param alpha order of the derivative, 0 < alpha < 1
     *  @param t time mesh t_0=0 < t_1 < ... < t_N */
    FractionalDG(int k, double alpha, const std::vector<double>& t);

    int degree() const { return k; }
    int n_steps() const { return static_cast<int>(t.size()) - 1; }
    double step(int n) const { return t[n+1] - t[n]; }
    double time(int n) const { return t[n]; }
    double order() const { return alpha; }

    /// B^{n,n}, the factor tau_n^{1-alpha} is included (n is 0-based)
    Mat diagonal_block(int n) const;
    /// B^{n,m} for m < n (0-based intervals)
    Mat history_block(int n, int m) const;
    /// int_{I_n} phi_i(t) t^beta dt, beta > -1
    Vec power_moments(int n, double beta) const;
    /// int_{I_n} phi_i(t) phi_j(t) dt (diagonal), returned as vector
    Vec mass(int n) const;

    /// values phi_0(x),...,phi_k(x) for x in [0,1]
    static Vec basis(int k, double x);
    /// graded mesh t_n = T (n/N)^g
    static std::vector<double> graded_mesh(int N, double T, double g);

  private:
    int k;
    double alpha;
    std::vector<double> t;
    /// monomial coefficients of phi_j, C[j*(k+1)+m]
    Mat C;
    /// reference block, without the factor tau^{1-alpha}
    Mat G;
    /// Gauss-Legendre rule on [-1,1]
    Vec gx, gw;
    /// Gauss-Jacobi rule on [0,1] with weight x^{-alpha}
    Vec jx, jw;

    /// composite rule on [0,1] for a singularity at distance d left of 0
    void panels(double d, Vec& x, Vec& w) const;
};

#endif
