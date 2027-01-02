#include "FractionalDG.h"
#include <cmath>
#include <stdexcept>

namespace
{
// eigenvalues and first components of the eigenvectors of a symmetric
// tridiagonal matrix (implicit QL method), used for the Golub-Welsch
// algorithm. d: diagonal, e: off-diagonal (e[i] couples i and i+1).
void tridiagonal_ql(std::vector<double>& d, std::vector<double>& e,
                    std::vector<double>& z)
{
  const int n = static_cast<int>(d.size());
  z.assign(n, 0.); z[0] = 1.;
  e.resize(n, 0.);
  for(int l = 0; l < n; ++l)
  {
    int iter = 0, m;
    do
    {
      for(m = l; m < n-1; ++m)
      {
        double dd = std::abs(d[m]) + std::abs(d[m+1]);
        if(std::abs(e[m]) <= 1e-16*dd)
          break;
      }
      if(m != l)
      {
        if(++iter > 200)
          throw std::runtime_error("FractionalDG: QL iteration failed");
        double g = (d[l+1]-d[l])/(2.*e[l]);
        double r = std::hypot(g, 1.);
        g = d[m]-d[l]+e[l]/(g+(g >= 0 ? std::abs(r) : -std::abs(r)));
        double s = 1., c = 1., p = 0.;
        int i;
        for(i = m-1; i >= l; --i)
        {
          double f = s*e[i], b = c*e[i];
          r = std::hypot(f, g);
          e[i+1] = r;
          if(r == 0.)
          {
            d[i+1] -= p; e[m] = 0.;
            break;
          }
          s = f/r; c = g/r;
          g = d[i+1]-p;
          r = (d[i]-g)*s+2.*c*b;
          p = s*r;
          d[i+1] = g+p;
          g = c*r-b;
          f = z[i+1];
          z[i+1] = s*z[i]+c*f;
          z[i] = c*z[i]-s*f;
        }
        if(r == 0. && i >= l)
          continue;
        d[l] -= p; e[l] = g; e[m] = 0.;
      }
    } while(m != l);
  }
}

// Gauss-Jacobi rule on [-1,1] for the weight (1-x)^a (1+x)^b
void gauss_jacobi(int n, double a, double b, std::vector<double>& x,
                  std::vector<double>& w)
{
  std::vector<double> d(n), e(n, 0.), z;
  for(int i = 0; i < n; ++i)
  {
    double s = 2.*i+a+b;
    d[i] = (i == 0) ? (b-a)/(a+b+2.) : (b*b-a*a)/(s*(s+2.));
    if(i > 0)
    {
      double num = 4.*i*(i+a)*(i+b)*(i+a+b);
      double den = s*s*(s+1.)*(s-1.);
      if(i == 1)
      {
        num = 4.*(1.+a)*(1.+b);
        den = (2.+a+b)*(2.+a+b)*(3.+a+b);
      }
      e[i-1] = std::sqrt(num/den);
    }
  }
  tridiagonal_ql(d, e, z);
  double mu0 = std::pow(2., a+b+1.)*std::tgamma(a+1.)*std::tgamma(b+1.)
               /std::tgamma(a+b+2.);
  x = d;
  w.resize(n);
  for(int i = 0; i < n; ++i)
    w[i] = mu0*z[i]*z[i];
}
} // namespace

FractionalDG::FractionalDG(int k_, double alpha_, const std::vector<double>& t_)
 : k(k_), alpha(alpha_), t(t_)
{
  if(k < 0 || alpha <= 0. || alpha >= 1. || t.size() < 2)
    throw std::runtime_error("FractionalDG: invalid arguments");
  const int K = k+1;
  // monomial coefficients of P_j(2x-1)
  C.assign(K*K, 0.);
  for(int j = 0; j < K; ++j)
  {
    for(int m = 0; m <= j; ++m)
    {
      // (-1)^{j+m} binom(j,m) binom(j+m,m)
      double b1 = 1., b2 = 1.;
      for(int i = 1; i <= m; ++i)
      {
        b1 *= double(j-m+i)/i;
        b2 *= double(j+i)/i;
      }
      C[j*K+m] = (((j+m) % 2) ? -1. : 1.)*b1*b2;
    }
  }
  // reference diagonal block G = C D C^T
  Mat D(K*K);
  for(int p = 0; p < K; ++p)
    for(int q = 0; q < K; ++q)
      D[p*K+q] = std::tgamma(q+1.)/std::tgamma(q+1.-alpha)/(p+q+1.-alpha);
  G.assign(K*K, 0.);
  for(int i = 0; i < K; ++i)
    for(int j = 0; j < K; ++j)
    {
      double s = 0.;
      for(int p = 0; p < K; ++p)
        for(int q = 0; q < K; ++q)
          s += C[i*K+p]*D[p*K+q]*C[j*K+q];
      G[i*K+j] = s;
    }
  gauss_jacobi(14, 0., 0., gx, gw);
  Vec z, wz;
  gauss_jacobi(k+4, 0., -alpha, z, wz);
  jx.resize(z.size()); jw.resize(z.size());
  for(size_t i = 0; i < z.size(); ++i)
  {
    jx[i] = (z[i]+1.)/2.;
    jw[i] = wz[i]/std::pow(2., 1.-alpha);
  }
}

FractionalDG::Vec FractionalDG::basis(int k, double x)
{
  Vec p(k+1);
  double s = 2.*x-1.;
  p[0] = 1.;
  if(k > 0)
    p[1] = s;
  for(int j = 1; j < k; ++j)
    p[j+1] = ((2.*j+1.)*s*p[j]-j*p[j-1])/(j+1.);
  return p;
}

std::vector<double> FractionalDG::graded_mesh(int N, double T, double g)
{
  std::vector<double> t(N+1);
  for(int n = 0; n <= N; ++n)
    t[n] = T*std::pow(double(n)/N, g);
  return t;
}

void FractionalDG::panels(double d, Vec& x, Vec& w) const
{
  std::vector<double> e(1, 1.);
  while(e.back() > d && e.size() < 60)
    e.push_back(e.back()*0.35);
  e.push_back(0.);
  x.clear(); w.clear();
  for(int i = static_cast<int>(e.size())-1; i > 0; --i)
  {
    double a = e[i], b = e[i-1];
    for(size_t q = 0; q < gx.size(); ++q)
    {
      x.push_back(a+(b-a)*(gx[q]+1.)/2.);
      w.push_back((b-a)*gw[q]/2.);
    }
  }
}

FractionalDG::Mat FractionalDG::diagonal_block(int n) const
{
  Mat B(G);
  double f = std::pow(step(n), 1.-alpha);
  for(auto& b : B)
    b *= f;
  return B;
}

FractionalDG::Vec FractionalDG::mass(int n) const
{
  Vec m(k+1);
  for(int i = 0; i <= k; ++i)
    m[i] = step(n)/(2.*i+1.);
  return m;
}

FractionalDG::Mat FractionalDG::history_block(int n, int m) const
{
  const int K = k+1;
  const double tn = step(n), tm = step(m), gap = t[n]-t[m+1];
  const double c = -alpha/std::tgamma(1.-alpha);
  Mat R(K*K, 0.);
  if(m < n-1)
  {
    Vec x, wx, y, wy;
    panels(gap/tn, x, wx);
    panels(gap/tm, y, wy);
    // y is the distance from the right end point of I_m
    std::vector<Vec> px(x.size()), py(y.size());
    for(size_t a = 0; a < x.size(); ++a) px[a] = basis(k, x[a]);
    for(size_t b = 0; b < y.size(); ++b) py[b] = basis(k, 1.-y[b]);
    Vec row(K);
    for(size_t a = 0; a < x.size(); ++a)
    {
      for(int j = 0; j < K; ++j) row[j] = 0.;
      for(size_t b = 0; b < y.size(); ++b)
      {
        double kern = wy[b]*std::pow(gap+tn*x[a]+tm*y[b], -1.-alpha);
        for(int j = 0; j < K; ++j)
          row[j] += kern*py[b][j];
      }
      for(int i = 0; i < K; ++i)
        for(int j = 0; j < K; ++j)
          R[i*K+j] += wx[a]*px[a][i]*row[j];
    }
  }
  else
  {
    // neighbouring intervals, the kernel is singular at the common point
    Vec s1, w1, s2, w2;
    panels(tn/tm, s1, w1);
    panels(tm/tn, s2, w2);
    for(size_t q = 0; q < jx.size(); ++q)
    {
      const double xx = jx[q], w = jw[q];
      Vec pi = basis(k, xx), pj = basis(k, 1.-xx);
      Vec a(K, 0.), b(K, 0.);
      for(size_t s = 0; s < s1.size(); ++s)
      {
        Vec p = basis(k, 1.-xx*s1[s]);
        double f = w1[s]*std::pow(tn+tm*s1[s], -1.-alpha);
        for(int j = 0; j < K; ++j) a[j] += f*p[j];
      }
      for(size_t s = 0; s < s2.size(); ++s)
      {
        Vec p = basis(k, xx*s2[s]);
        double f = w2[s]*std::pow(tn*s2[s]+tm, -1.-alpha);
        for(int i = 0; i < K; ++i) b[i] += f*p[i];
      }
      for(int i = 0; i < K; ++i)
        for(int j = 0; j < K; ++j)
          R[i*K+j] += w*(pi[i]*a[j]+b[i]*pj[j]);
    }
  }
  for(auto& r : R)
    r *= c*tn*tm;
  return R;
}

FractionalDG::Vec FractionalDG::power_moments(int n, double beta) const
{
  const int K = k+1;
  const double a = t[n], h = step(n);
  Vec r(K, 0.);
  if(n == 0)
  {
    for(int i = 0; i < K; ++i)
    {
      double s = 0.;
      for(int p = 0; p < K; ++p)
        s += C[i*K+p]/(p+1.+beta);
      r[i] = std::pow(h, 1.+beta)*s;
    }
    return r;
  }
  Vec x, w;
  panels(a/h, x, w);
  for(size_t q = 0; q < x.size(); ++q)
  {
    Vec p = basis(k, x[q]);
    double f = h*w[q]*std::pow(a+h*x[q], beta);
    for(int i = 0; i < K; ++i)
      r[i] += f*p[i];
  }
  return r;
}
