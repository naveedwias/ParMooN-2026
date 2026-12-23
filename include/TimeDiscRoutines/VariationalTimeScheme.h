#ifndef __VARIATIONALTIMESCHEME__
#define __VARIATIONALTIMESCHEME__

#include <string>
#include <vector>

/** @brief reference data of the variational time discretisations cGP(k) and dG(k)
 *
 * Ahmed & Matthies, J. Sci. Comput. 67 (2016); Matthies & Schieweck (2011). On the slab
 * I_n = (t_n, t_{n+1}], tau = t_{n+1} - t_n, reference interval [-1, 1], the solution is
 * u(t) = sum_j U^j phi_j(s), phi_j the Lagrange basis of the nodes s_j; U^0 is the value carried
 * in. With M constant in time the slab equations read, for i = 1..q,
 *
 *   sum_{j=0..q} alpha_ij M U^j + tau/2 A U^i = tau/2 F(t_{n,i})
 *                                    + tau/2 betaF_i (F(t_{n,0}) - A U^0),
 *
 * t_{n,i} = t_n + tau (s_i + 1) / 2.
 *  - cGP(k), k >= 1: s_0 = -1 < ... < s_k = 1 the (k+1) Gauss-Lobatto points, q = k,
 *    D1_ij = phi_j'(s_i), D0_ij = beta_i phi_j'(-1), beta_i = w_0 psi_i(-1) / w_i,
 *    alpha = D1 + D0, betaF = beta.
 *  - dG(k), k >= 0: s_1 < ... < s_{k+1} = 1 the right Gauss-Radau points (s_0 = -1 only labels
 *    U^0), q = k + 1, D1_ij = phi_j'(s_i), D0_ij = beta_i phi_j(-1) (j >= 1), D0_i0 = -beta_i,
 *    beta_i = phi_i(-1) / w_i, alpha = D1 + D0, betaF = 0.
 * dG(0) is backward Euler, cGP(1) is Crank-Nicolson.
 *
 * The low-order time coupling of the space-time AFC scheme is also provided:
 * d_ij = -max{alpha_ij, 0, alpha_ji} (1 <= i < j <= q) and alpha^L = alpha[:, 1:] + D^t, which has
 * non-positive off-diagonal entries and the row sums of alpha.
 */
class VariationalTimeScheme
{
  public:
    /// name: "cgp<k>" or "dg<k>" (also "cGP(k)", "dG(k)", "be" = dg0, "cn" = cgp1)
    explicit VariationalTimeScheme(const std::string& name);
    VariationalTimeScheme(bool cgp, int k);

    bool is_cgp() const { return cgp; }
    int degree() const { return k; }
    /// Gauss-Legendre points x and weights w on [-1, 1], n points (exact up to degree 2n-1)
    static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w);
    /// number of unknown time levels per slab
    int q() const { return n_levels; }
    std::string name() const;

    /// nodes s_0 = -1, s_1, ..., s_q on [-1, 1]
    const std::vector<double>& nodes() const { return s; }
    /// alpha_ij, i = 1..q (row i-1), j = 0..q
    double alpha(int i, int j) const { return a[(i - 1) * (n_levels + 1) + j]; }
    /// betaF_i, i = 1..q (zero for dG)
    double betaF(int i) const { return bF[i - 1]; }
    /// alpha^L_ij, i, j = 1..q
    double alphaL(int i, int j) const { return aL[(i - 1) * n_levels + j - 1]; }
    /// time diffusion d_ij <= 0 between unknown levels 1 <= i < j <= q (0 if no coupling)
    double d_time(int i, int j) const;

    /// expected nodal order for smooth data: 2k (cGP), 2k+1 (dG)
    int nodal_order() const { return cgp ? 2 * k : 2 * k + 1; }

    /// Lagrange basis phi_j(s) of the solution on the slab, j = 0..q (dG: phi_0 = 0, the
    /// basis of the nodes s_1..s_q), and its derivative d phi_j / ds
    double basis(int j, double s) const;
    double basis_derivative(int j, double s) const;
    /// post-processing polynomial zhat in P_{k+1} (Ahmed & Matthies 2016, Sect. 5): zero at the
    /// nodes of the solution (cGP: s_0..s_q, dG: s_1..s_q), zhat'(1) = 1
    double pp_value(double s) const;
    /// (1/2 int_{-1}^{1} zhat^2 ds)^(1/2), the root mean square of zhat on the reference slab
    double pp_rms() const;

    /// print nodes, alpha, betaF, alpha^L and d_ij
    void print() const;

  private:
    void setup();
    bool cgp;
    int k;
    int n_levels;
    std::vector<double> s;   ///< q + 1 nodes
    std::vector<double> a;   ///< q x (q + 1), row major
    std::vector<double> bF;  ///< q
    std::vector<double> aL;  ///< q x q
    std::vector<double> dt;  ///< q x q, d_ij for i < j (symmetric storage)
};

#endif // __VARIATIONALTIMESCHEME__
