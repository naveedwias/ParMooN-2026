// =============================================================================
// Random Oseen problems with manufactured solutions (example 25): the mathematics.
// Self-contained (no ParMooN headers), so that it can be unit-tested on its own
// (scripts/navier_stokes/steady/spg_nn/test_oseen_random.C).
//
// Stream function, u = curl(psi) = (psi_y, -psi_x) (divergence-free):
//   psi = A0 sin(k1 pi x + f1) sin(k2 pi y + f2)                       smooth part
//       + sum_{j < nb} A_j sin(m_j pi t_j + g_j) G_{eps_j}(d_j)         boundary layers
//       + AI sin(pi x) sin(pi y) L_{epsI}(nx x + ny y - c)              interior layer
// with d_j the distance to side s_j (0: y=0, 1: x=1, 2: y=1, 3: x=0), t_j the
// coordinate along that side,
//   G_eps(d) = d - eps (1 - exp(-d/eps))   (G' = 1 - exp(-d/eps): the tangential
//              velocity grows from 0 at the wall to O(1) over a width eps),
//   L_eps(z) = eps log cosh(z/eps)        (L' = tanh(z/eps): a jump of the
//              velocity across the line nx x + ny y = c over a width eps).
// Pressure p = P1 cos(m1 pi x) cos(n1 pi y) + P2 cos(m2 pi x) cos(n2 pi y), integers
// >= 1, so int p = 0. Convection: constant b = b0 (cos th, sin th), or rotating
// b = om (-(y - y0), x - x0) (both divergence-free). Reaction sigma >= 0 (constant).
// All parameters come from one string (database parameter 'random_oseen_params',
// written by spg_nn/sample_problems.py), see RandomOseen::parse.
// =============================================================================
#ifndef OSEEN_RANDOM_MATH_H
#define OSEEN_RANDOM_MATH_H

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>

namespace RandomOseen
{
/// value and all partial derivatives up to order 3 of a function of (x, y)
struct J
{
  double v = 0, x = 0, y = 0, xx = 0, xy = 0, yy = 0, xxx = 0, xxy = 0, xyy = 0, yyy = 0;
};

inline J var_x(double x) { J r; r.v = x; r.x = 1.; return r; }
inline J var_y(double y) { J r; r.v = y; r.y = 1.; return r; }
inline J cst(double c) { J r; r.v = c; return r; }

inline J operator+(const J& a, const J& b)
{
  J r;
  r.v = a.v + b.v; r.x = a.x + b.x; r.y = a.y + b.y;
  r.xx = a.xx + b.xx; r.xy = a.xy + b.xy; r.yy = a.yy + b.yy;
  r.xxx = a.xxx + b.xxx; r.xxy = a.xxy + b.xxy; r.xyy = a.xyy + b.xyy;
  r.yyy = a.yyy + b.yyy;
  return r;
}
inline J operator*(double s, const J& a)
{
  J r;
  r.v = s*a.v; r.x = s*a.x; r.y = s*a.y; r.xx = s*a.xx; r.xy = s*a.xy;
  r.yy = s*a.yy; r.xxx = s*a.xxx; r.xxy = s*a.xxy; r.xyy = s*a.xyy;
  r.yyy = s*a.yyy;
  return r;
}
inline J operator-(const J& a, const J& b) { return a + (-1.)*b; }
/// Leibniz rule up to order 3
inline J operator*(const J& f, const J& g)
{
  J r;
  r.v = f.v*g.v;
  r.x = f.x*g.v + f.v*g.x;
  r.y = f.y*g.v + f.v*g.y;
  r.xx = f.xx*g.v + 2*f.x*g.x + f.v*g.xx;
  r.xy = f.xy*g.v + f.x*g.y + f.y*g.x + f.v*g.xy;
  r.yy = f.yy*g.v + 2*f.y*g.y + f.v*g.yy;
  r.xxx = f.xxx*g.v + 3*f.xx*g.x + 3*f.x*g.xx + f.v*g.xxx;
  r.xxy = f.xxy*g.v + f.xx*g.y + 2*f.xy*g.x + 2*f.x*g.xy + f.y*g.xx + f.v*g.xxy;
  r.xyy = f.xyy*g.v + f.yy*g.x + 2*f.xy*g.y + 2*f.y*g.xy + f.x*g.yy + f.v*g.xyy;
  r.yyy = f.yyy*g.v + 3*f.yy*g.y + 3*f.y*g.yy + f.v*g.yyy;
  return r;
}
/// h(f) for a univariate h with h0 = h(f.v), h1 = h'(f.v), h2 = h'', h3 = h'''
inline J compose(const J& f, double h0, double h1, double h2, double h3)
{
  J r;
  r.v = h0;
  r.x = h1*f.x;
  r.y = h1*f.y;
  r.xx = h2*f.x*f.x + h1*f.xx;
  r.xy = h2*f.x*f.y + h1*f.xy;
  r.yy = h2*f.y*f.y + h1*f.yy;
  r.xxx = h3*f.x*f.x*f.x + 3*h2*f.x*f.xx + h1*f.xxx;
  r.xxy = h3*f.x*f.x*f.y + h2*(2*f.x*f.xy + f.xx*f.y) + h1*f.xxy;
  r.xyy = h3*f.x*f.y*f.y + h2*(2*f.y*f.xy + f.yy*f.x) + h1*f.xyy;
  r.yyy = h3*f.y*f.y*f.y + 3*h2*f.y*f.yy + h1*f.yyy;
  return r;
}
inline J sin(const J& f)
{ double s = std::sin(f.v), c = std::cos(f.v); return compose(f, s, c, -s, -c); }
inline J cos(const J& f)
{ double s = std::sin(f.v), c = std::cos(f.v); return compose(f, c, -s, -c, s); }
/// G_eps(d) = d - eps (1 - exp(-d/eps)), d >= 0
inline J layer_G(const J& d, double eps)
{
  double e = std::exp(-d.v/eps);
  return compose(d, d.v - eps*(1. - e), 1. - e, e/eps, -e/(eps*eps));
}
/// L_eps(z) = eps log cosh(z/eps), evaluated without overflow
inline J layer_L(const J& z, double eps)
{
  double a = std::abs(z.v)/eps;
  double lc = a - std::log(2.) + std::log1p(std::exp(-2.*a)); // log cosh
  double t = std::tanh(z.v/eps);
  double s2 = 1. - t*t;
  return compose(z, eps*lc, t, s2/eps, -2.*t*s2/(eps*eps));
}

struct Params
{
  double A0 = 1, k1 = 1, f1 = 0, k2 = 1, f2 = 0;
  int nb = 0;
  int side[2] = {0, 0};
  double A[2] = {0, 0}, m[2] = {1, 1}, g[2] = {0, 0}, eps[2] = {1, 1};
  double AI = 0, nx = 1, ny = 0, c = 0.5, epsI = 1;
  int btype = 0;
  double b0 = 1, th = 0, om = 1, x0 = 0.5, y0 = 0.5;
  double sigma = 0;
  double P1 = 0, P2 = 0;
  int m1 = 1, n1 = 1, m2 = 1, n2 = 1;
};

/// parameter string: A0 k1 f1 k2 f2  nb  (side A m g eps) x 2  AI nx ny c epsI
///                   btype b0 th om x0 y0  sigma  P1 m1 n1 P2 m2 n2   (34 numbers)
inline Params parse(const std::string& s0)
{
  // any character that cannot be part of a number separates numbers, so that
  // the input file can carry e.g. "r,0.3,1,0.2,..." (a string, not a number)
  std::string s = s0;
  for(char& ch : s)
    if(!((ch >= '0' && ch <= '9') || ch == '.' || ch == 'e' || ch == 'E'
         || ch == '+' || ch == '-'))
      ch = ' ';
  std::istringstream in(s);
  Params p;
  double nb, side0, side1, btype, m1, n1, m2, n2;
  in >> p.A0 >> p.k1 >> p.f1 >> p.k2 >> p.f2 >> nb
     >> side0 >> p.A[0] >> p.m[0] >> p.g[0] >> p.eps[0]
     >> side1 >> p.A[1] >> p.m[1] >> p.g[1] >> p.eps[1]
     >> p.AI >> p.nx >> p.ny >> p.c >> p.epsI
     >> btype >> p.b0 >> p.th >> p.om >> p.x0 >> p.y0
     >> p.sigma >> p.P1 >> m1 >> n1 >> p.P2 >> m2 >> n2;
  if(in.fail())
    throw std::runtime_error("random_oseen_params: expected 34 numbers, got '" + s + "'");
  p.nb = int(nb); p.side[0] = int(side0); p.side[1] = int(side1); p.btype = int(btype);
  p.m1 = int(m1); p.n1 = int(n1); p.m2 = int(m2); p.n2 = int(n2);
  if(p.nb < 0 || p.nb > 2 || p.eps[0] <= 0 || p.eps[1] <= 0 || p.epsI <= 0
     || p.sigma < 0)
    throw std::runtime_error("random_oseen_params: invalid values in '" + s + "'");
  return p;
}

/// the stream function with derivatives up to order 3
inline J psi(const Params& p, double xv, double yv)
{
  const J x = var_x(xv), y = var_y(yv);
  const double pi = M_PI;
  J r = p.A0 * (sin((p.k1*pi)*x + cst(p.f1)) * sin((p.k2*pi)*y + cst(p.f2)));
  for(int j = 0; j < p.nb; ++j)
  {
    J d, t;
    switch(p.side[j])
    {
      case 0: d = y; t = x; break;                  // y = 0
      case 1: d = cst(1.) - x; t = y; break;        // x = 1
      case 2: d = cst(1.) - y; t = x; break;        // y = 1
      default: d = x; t = y; break;                 // x = 0
    }
    r = r + p.A[j] * (sin((p.m[j]*pi)*t + cst(p.g[j])) * layer_G(d, p.eps[j]));
  }
  if(p.AI != 0.)
  {
    J z = p.nx*x + p.ny*y - cst(p.c);
    r = r + p.AI * (sin(pi*x) * sin(pi*y) * layer_L(z, p.epsI));
  }
  return r;
}

/// values[0] = u_i, [1] = d/dx, [2] = d/dy, [3] = Laplacian
inline void velocity(const Params& p, double x, double y, double* u1, double* u2)
{
  J s = psi(p, x, y);
  u1[0] = s.y;   u1[1] = s.xy;  u1[2] = s.yy;  u1[3] = s.xxy + s.yyy;
  u2[0] = -s.x;  u2[1] = -s.xx; u2[2] = -s.xy; u2[3] = -(s.xxx + s.xyy);
}

inline void pressure(const Params& p, double x, double y, double* v)
{
  const double pi = M_PI;
  double a1 = p.m1*pi, c1 = p.n1*pi, a2 = p.m2*pi, c2 = p.n2*pi;
  double t1 = p.P1*std::cos(a1*x)*std::cos(c1*y), t2 = p.P2*std::cos(a2*x)*std::cos(c2*y);
  v[0] = t1 + t2;
  v[1] = -p.P1*a1*std::sin(a1*x)*std::cos(c1*y) - p.P2*a2*std::sin(a2*x)*std::cos(c2*y);
  v[2] = -p.P1*c1*std::cos(a1*x)*std::sin(c1*y) - p.P2*c2*std::cos(a2*x)*std::sin(c2*y);
  v[3] = -(a1*a1 + c1*c1)*t1 - (a2*a2 + c2*c2)*t2;
}

inline void convection(const Params& p, double x, double y, double& b1, double& b2)
{
  if(p.btype == 0)
  {
    b1 = p.b0*std::cos(p.th);
    b2 = p.b0*std::sin(p.th);
  }
  else
  {
    b1 = -p.om*(y - p.y0);
    b2 = p.om*(x - p.x0);
  }
}
} // namespace RandomOseen
#endif
