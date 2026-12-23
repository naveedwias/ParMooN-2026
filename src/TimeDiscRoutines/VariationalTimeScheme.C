#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <functional>
#include <iomanip>
#include <sstream>

namespace
{
// Legendre polynomial P_n(x)
double legendre(int n, double x)
{
  if(n == 0)
    return 1.0;
  double p0 = 1.0, p1 = x;
  for(int m = 2; m <= n; ++m)
  {
    double p2 = ((2 * m - 1) * x * p1 - (m - 1) * p0) / m;
    p0 = p1;
    p1 = p2;
  }
  return p1;
}

// P_n'(x), |x| < 1, by the recurrence (1 - x^2) P_n' = n (P_{n-1} - x P_n); at x = +-1 by
// the closed form n (n + 1) / 2 (+-1)^(n-1)
double legendre_derivative(int n, double x)
{
  if(n == 0)
    return 0.0;
  if(std::abs(std::abs(x) - 1.0) < 1e-300)
    return 0.5 * n * (n + 1) * (x > 0 ? 1.0 : (n % 2 ? 1.0 : -1.0));
  return n * (legendre(n - 1, x) - x * legendre(n, x)) / (1.0 - x * x);
}

// all simple roots of f in (lo, hi), found by sign changes on a fine grid and bisection
std::vector<double> roots(const std::function<double(double)>& f, double lo, double hi,
                          int expected)
{
  std::vector<double> r;
  const int ngrid = 200000;
  double x0 = lo, f0 = f(x0);
  for(int g = 1; g <= ngrid; ++g)
  {
    double x1 = lo + (hi - lo) * g / ngrid, f1 = f(x1);
    if(f0 == 0.0)
      r.push_back(x0);
    else if(f0 * f1 < 0.0)
    {
      double a = x0, b = x1, fa = f0;
      for(int it = 0; it < 200; ++it)
      {
        double c = 0.5 * (a + b), fc = f(c);
        if(fc == 0.0 || b - a < 1e-17)
        {
          a = b = c;
          break;
        }
        if(fa * fc < 0.0)
          b = c;
        else
        {
          a = c;
          fa = fc;
        }
      }
      r.push_back(0.5 * (a + b));
    }
    x0 = x1;
    f0 = f1;
  }
  if((int)r.size() != expected)
    ErrThrow("VariationalTimeScheme: found ", r.size(), " roots, expected ", expected);
  return r;
}

// weights of the interpolatory quadrature on [-1, 1] with the nodes x (exact for P_{n-1})
std::vector<double> weights(const std::vector<double>& x)
{
  int n = x.size();
  // V[l][j] = P_l(x_j), V w = (2, 0, ..., 0)
  std::vector<double> V(n * n), rhs(n, 0.0);
  rhs[0] = 2.0;
  for(int l = 0; l < n; ++l)
    for(int j = 0; j < n; ++j)
      V[l * n + j] = legendre(l, x[j]);
  // Gaussian elimination with partial pivoting
  for(int c = 0; c < n; ++c)
  {
    int p = c;
    for(int r = c + 1; r < n; ++r)
      if(std::abs(V[r * n + c]) > std::abs(V[p * n + c]))
        p = r;
    if(p != c)
    {
      for(int j = 0; j < n; ++j)
        std::swap(V[c * n + j], V[p * n + j]);
      std::swap(rhs[c], rhs[p]);
    }
    for(int r = c + 1; r < n; ++r)
    {
      double f = V[r * n + c] / V[c * n + c];
      for(int j = c; j < n; ++j)
        V[r * n + j] -= f * V[c * n + j];
      rhs[r] -= f * rhs[c];
    }
  }
  std::vector<double> w(n);
  for(int r = n - 1; r >= 0; --r)
  {
    double s = rhs[r];
    for(int j = r + 1; j < n; ++j)
      s -= V[r * n + j] * w[j];
    w[r] = s / V[r * n + r];
  }
  return w;
}

// Lagrange basis polynomial j of the nodes z at x, and its derivative
double lagrange(const std::vector<double>& z, int j, double x)
{
  double v = 1.0;
  for(int m = 0; m < (int)z.size(); ++m)
    if(m != j)
      v *= (x - z[m]) / (z[j] - z[m]);
  return v;
}

double lagrange_derivative(const std::vector<double>& z, int j, double x)
{
  double sum = 0.0;
  for(int l = 0; l < (int)z.size(); ++l)
  {
    if(l == j)
      continue;
    double v = 1.0 / (z[j] - z[l]);
    for(int m = 0; m < (int)z.size(); ++m)
      if(m != j && m != l)
        v *= (x - z[m]) / (z[j] - z[m]);
    sum += v;
  }
  return sum;
}
} // namespace

VariationalTimeScheme::VariationalTimeScheme(bool cgp_, int k_)
 : cgp(cgp_), k(k_)
{
  setup();
}

VariationalTimeScheme::VariationalTimeScheme(const std::string& name_in)
{
  std::string n;
  for(char c : name_in)
    if(c != '(' && c != ')' && c != '-' && c != '_' && c != ' ')
      n.push_back(std::tolower(c));
  if(n == "be")
    n = "dg0";
  if(n == "cn")
    n = "cgp1";
  std::string digits;
  if(n.compare(0, 3, "cgp") == 0)
  {
    cgp = true;
    digits = n.substr(3);
  }
  else if(n.compare(0, 2, "dg") == 0)
  {
    cgp = false;
    digits = n.substr(2);
  }
  else
    ErrThrow("unknown variational time scheme '", name_in, "' (cgp<k>, dg<k>, be, cn)");
  if(digits.empty() || !std::all_of(digits.begin(), digits.end(), ::isdigit))
    ErrThrow("unknown variational time scheme '", name_in, "'");
  k = std::stoi(digits);
  setup();
}

std::string VariationalTimeScheme::name() const
{
  return (cgp ? "cGP(" : "dG(") + std::to_string(k) + ")";
}

void VariationalTimeScheme::setup()
{
  if(cgp && k < 1)
    ErrThrow("cGP(k) needs k >= 1");
  if(!cgp && k < 0)
    ErrThrow("dG(k) needs k >= 0");
  n_levels = cgp ? k : k + 1;
  int q = n_levels;
  a.assign(q * (q + 1), 0.0);
  bF.assign(q, 0.0);
  if(cgp)
  {
    // Gauss-Lobatto: -1, the roots of P_k', 1
    s.clear();
    s.push_back(-1.0);
    if(k > 1)
    {
      auto r = roots([this](double x) { return legendre_derivative(k, x); }, -1.0, 1.0,
                     k - 1);
      s.insert(s.end(), r.begin(), r.end());
    }
    s.push_back(1.0);
    std::vector<double> w = weights(s);
    std::vector<double> s1(s.begin() + 1, s.end());
    std::vector<double> beta(q);
    for(int i = 1; i <= q; ++i)
      beta[i - 1] = w[0] * lagrange(s1, i - 1, -1.0) / w[i];
    for(int i = 1; i <= q; ++i)
    {
      for(int j = 0; j <= q; ++j)
        a[(i - 1) * (q + 1) + j] = lagrange_derivative(s, j, s[i])
                                   + beta[i - 1] * lagrange_derivative(s, j, -1.0);
      bF[i - 1] = beta[i - 1];
    }
  }
  else
  {
    // right Gauss-Radau: the roots of P_k - P_{k+1} (the last one is 1)
    std::vector<double> r;
    if(k > 0)
      r = roots([this](double x) { return legendre(k, x) - legendre(k + 1, x); }, -1.0,
                1.0 - 1e-13, k);
    r.push_back(1.0);
    std::vector<double> w = weights(r);
    s.clear();
    s.push_back(-1.0);
    s.insert(s.end(), r.begin(), r.end());
    for(int i = 1; i <= q; ++i)
    {
      double beta = lagrange(r, i - 1, -1.0) / w[i - 1];
      a[(i - 1) * (q + 1) + 0] = -beta;
      for(int j = 1; j <= q; ++j)
        a[(i - 1) * (q + 1) + j] = (k > 0 ? lagrange_derivative(r, j - 1, r[i - 1]) : 0.0)
                                   + beta * lagrange(r, j - 1, -1.0);
    }
  }
  // low-order time coupling
  dt.assign(q * q, 0.0);
  aL.assign(q * q, 0.0);
  for(int i = 1; i <= q; ++i)
    for(int j = 1; j <= q; ++j)
      aL[(i - 1) * q + j - 1] = alpha(i, j);
  for(int i = 1; i <= q; ++i)
    for(int j = i + 1; j <= q; ++j)
    {
      double d = -std::max(std::max(alpha(i, j), 0.0), alpha(j, i));
      if(d == 0.0)
        continue;
      dt[(i - 1) * q + j - 1] = dt[(j - 1) * q + i - 1] = d;
      aL[(i - 1) * q + j - 1] += d;
      aL[(j - 1) * q + i - 1] += d;
      aL[(i - 1) * q + i - 1] -= d;
      aL[(j - 1) * q + j - 1] -= d;
    }
}

double VariationalTimeScheme::d_time(int i, int j) const
{
  if(i == j)
    return 0.0;
  return dt[(i - 1) * n_levels + j - 1];
}

void VariationalTimeScheme::print() const
{
  int q = n_levels;
  std::ostringstream os;
  os << std::setprecision(6) << name() << ": nodes";
  for(double x : s)
    os << " " << x;
  Output::print(os.str());
  for(int i = 1; i <= q; ++i)
  {
    std::ostringstream r;
    r << std::setprecision(6) << "  alpha_" << i << " =";
    for(int j = 0; j <= q; ++j)
      r << " " << alpha(i, j);
    r << "   betaF = " << betaF(i) << "   alphaL =";
    for(int j = 1; j <= q; ++j)
      r << " " << alphaL(i, j);
    Output::print(r.str());
  }
  for(int i = 1; i <= q; ++i)
    for(int j = i + 1; j <= q; ++j)
      if(d_time(i, j) != 0.0)
        Output::print("  d_", i, j, " = ", d_time(i, j));
}

double VariationalTimeScheme::basis(int j, double s_) const
{
  if(cgp)
    return lagrange(s, j, s_);
  if(j == 0)
    return 0.0;
  std::vector<double> r(s.begin() + 1, s.end());
  return lagrange(r, j - 1, s_);
}

double VariationalTimeScheme::basis_derivative(int j, double s_) const
{
  if(cgp)
    return lagrange_derivative(s, j, s_);
  if(j == 0)
    return 0.0;
  std::vector<double> r(s.begin() + 1, s.end());
  return lagrange_derivative(r, j - 1, s_);
}

double VariationalTimeScheme::pp_value(double x) const
{
  // zhat(s) = prod_j (s - s_j) / c, c = d/ds prod_j (s - s_j) at s = 1 (s = 1 is a node)
  int first = cgp ? 0 : 1;
  double p = 1.0, c = 1.0;
  for(int j = first; j < (int)s.size(); ++j)
  {
    p *= x - s[j];
    if(std::abs(s[j] - 1.0) > 1e-14)
      c *= 1.0 - s[j];
  }
  return p / c;
}

double VariationalTimeScheme::pp_rms() const
{
  // Gauss-Legendre with 8 points (exact for zhat^2 up to degree 15, i.e. k <= 6)
  static const double x[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
                              -0.1834346424956498, 0.1834346424956498, 0.5255324099163290,
                              0.7966664774136267, 0.9602898564975363};
  static const double w[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
                              0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
                              0.2223810344533745, 0.1012285362903763};
  double sum = 0.0;
  for(int g = 0; g < 8; ++g)
    sum += w[g] * pp_value(x[g]) * pp_value(x[g]);
  return std::sqrt(0.5 * sum);
}

// Gauss-Legendre points and weights on [-1, 1] (Newton for the roots of P_n)
void VariationalTimeScheme::gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w)
{
  x.assign(n, 0.0);
  w.assign(n, 0.0);
  for(int i = 0; i < n; ++i)
  {
    double z = std::cos(M_PI * (i + 0.75) / (n + 0.5)), dp = 1.0;
    for(int it = 0; it < 100; ++it)
    {
      double p0 = 1.0, p1 = z;
      for(int k = 2; k <= n; ++k)
      {
        double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
        p0 = p1;
        p1 = p2;
      }
      if(n == 1)
        p0 = 1.0;
      dp = n * (z * p1 - p0) / (z * z - 1.0);
      double dz = p1 / dp;
      z -= dz;
      if(std::abs(dz) < 1e-16)
        break;
    }
    x[i] = -z;
    w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
  }
}

