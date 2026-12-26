// Unit test of include/Examples/NSE_2D/Oseen_random_math.h (example 25):
// derivatives of the stream function against finite differences, div u = 0,
// Laplacian and pressure derivatives, int p = 0.
//   g++ -O2 -std=c++17 -I../../../../include/Examples/NSE_2D test_oseen_random.C -o test_oseen_random
//   ./test_oseen_random            -> prints the worst relative errors, ends with TEST OK
#include "Oseen_random_math.h"
#include <cstdio>
#include <random>
#include <algorithm>

using namespace RandomOseen;

static double rel(double a, double b, double scale)
{ return std::abs(a - b) / std::max(scale, 1e-12); }

int main()
{
  // moderately thin layers so that central differences with h = 1e-5 are accurate
  const char* cases[] = {
    "0.7 2 0.3 1 1.1  2  1 1.3 2 0.4 0.05  2 -0.8 1 0.2 0.08  0.6 0.8 0.6 0.7 0.04  0 1.2 0.5 1 0.5 0.5  0.3  1.5 1 2 -0.7 3 1",
    "0.2 1 0 3 0.5  1  3 2.0 1 0.0 0.03  0 0 1 0 1  0 1 0 0.5 1  1 1 0 1.5 0.3 0.6  0  4 2 1 0.5 1 1",
    "1.0 1 0 1 0  0  0 0 1 0 1  0 0 1 0 1  1.5 -0.6 0.8 0.1 0.03  0 2 2.1 1 0.5 0.5  1.2  0.1 1 1 0 1 1"};
  double worst = 0.;
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> U(0.05, 0.95);
  for(const char* c : cases)
  {
    Params p = parse(c);
    double w_d1 = 0, w_d2 = 0, w_d3 = 0, w_div = 0, w_lap = 0, w_p = 0;
    for(int k = 0; k < 200; ++k)
    {
      double x = U(gen), y = U(gen), h = 1e-5;
      J s = psi(p, x, y);
      J sxp = psi(p, x + h, y), sxm = psi(p, x - h, y);
      J syp = psi(p, x, y + h), sym = psi(p, x, y - h);
      double sc1 = std::max({std::abs(s.x), std::abs(s.y), 1.});
      w_d1 = std::max({w_d1, rel(s.x, (sxp.v - sxm.v)/(2*h), sc1),
                       rel(s.y, (syp.v - sym.v)/(2*h), sc1)});
      double sc2 = std::max({std::abs(s.xx), std::abs(s.xy), std::abs(s.yy), 1.});
      w_d2 = std::max({w_d2, rel(s.xx, (sxp.x - sxm.x)/(2*h), sc2),
                       rel(s.xy, (syp.x - sym.x)/(2*h), sc2),
                       rel(s.yy, (syp.y - sym.y)/(2*h), sc2)});
      double sc3 = std::max({std::abs(s.xxx), std::abs(s.xxy), std::abs(s.xyy),
                             std::abs(s.yyy), 1.});
      w_d3 = std::max({w_d3, rel(s.xxx, (sxp.xx - sxm.xx)/(2*h), sc3),
                       rel(s.xxy, (syp.xx - sym.xx)/(2*h), sc3),
                       rel(s.xyy, (sxp.yy - sxm.yy)/(2*h), sc3),
                       rel(s.yyy, (syp.yy - sym.yy)/(2*h), sc3)});
      double u1[4], u2[4];
      velocity(p, x, y, u1, u2);
      w_div = std::max(w_div, std::abs(u1[1] + u2[2]) / std::max(std::abs(u1[1]), 1.));
      // Laplacian of u by second differences of the velocity
      double a[4], b[4], c1[4], d[4], e1[4], f1[4], g1[4], h1[4];
      double H = 1e-4;
      velocity(p, x + H, y, a, b); velocity(p, x - H, y, c1, d);
      velocity(p, x, y + H, e1, f1); velocity(p, x, y - H, g1, h1);
      double lap1 = (a[0] + c1[0] + e1[0] + g1[0] - 4*u1[0])/(H*H);
      double lap2 = (b[0] + d[0] + f1[0] + h1[0] - 4*u2[0])/(H*H);
      double scl = std::max({std::abs(u1[3]), std::abs(u2[3]), 1.});
      w_lap = std::max({w_lap, rel(u1[3], lap1, scl), rel(u2[3], lap2, scl)});
      double q[4], qx1[4], qx2[4], qy1[4], qy2[4];
      pressure(p, x, y, q); pressure(p, x + h, y, qx1); pressure(p, x - h, y, qx2);
      pressure(p, x, y + h, qy1); pressure(p, x, y - h, qy2);
      double scp = std::max({std::abs(q[1]), std::abs(q[2]), 1.});
      w_p = std::max({w_p, rel(q[1], (qx1[0] - qx2[0])/(2*h), scp),
                      rel(q[2], (qy1[0] - qy2[0])/(2*h), scp)});
    }
    // mean of p (midpoint rule, 400^2 points)
    double mean = 0.; int n = 400;
    for(int i = 0; i < n; ++i) for(int j = 0; j < n; ++j)
    { double q[4]; pressure(p, (i + .5)/n, (j + .5)/n, q); mean += q[0]; }
    mean /= n*n;
    std::printf("d1 %.1e d2 %.1e d3 %.1e div %.1e lap %.1e dp %.1e mean(p) %.1e\n",
                w_d1, w_d2, w_d3, w_div, w_lap, w_p, std::abs(mean));
    worst = std::max({worst, w_d1, w_d2, w_d3, w_div, w_lap, w_p, std::abs(mean)});
  }
  std::printf("worst %.2e\n", worst);
  if(worst < 1e-4) { std::printf("TEST OK\n"); return 0; }
  std::printf("TEST FAILED\n");
  return 1;
}
