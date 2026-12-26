// Exact solution of a random Oseen problem (example 25) on an n x n grid of the
// unit square, for the figures of the NN study.
//   g++ -O2 -std=c++17 -I../../../../include/Examples/NSE_2D sample_exact.C -o sample_exact
//   ./sample_exact "<random_oseen_params>" n out.bin
// out.bin: float32 arrays psi, u1, u2, p, b1, b2 (each n*n, row index = y, column = x).
#include "Oseen_random_math.h"
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace RandomOseen;

int main(int argc, char** argv)
{
  if(argc != 4)
  {
    std::fprintf(stderr, "usage: sample_exact <params> <n> <out.bin>\n");
    return 1;
  }
  Params p = parse(argv[1]);
  int n = std::atoi(argv[2]);
  std::vector<float> out(6 * size_t(n) * n);
  for(int j = 0; j < n; ++j)
    for(int i = 0; i < n; ++i)
    {
      double x = double(i) / (n - 1), y = double(j) / (n - 1);
      double u1[4], u2[4], pv[4], b1, b2;
      velocity(p, x, y, u1, u2);
      pressure(p, x, y, pv);
      convection(p, x, y, b1, b2);
      size_t k = size_t(j) * n + i, s = size_t(n) * n;
      out[k] = psi(p, x, y).v;
      out[s + k] = u1[0];
      out[2*s + k] = u2[0];
      out[3*s + k] = pv[0];
      out[4*s + k] = b1;
      out[5*s + k] = b2;
    }
  FILE* f = std::fopen(argv[3], "wb");
  if(!f) return 1;
  std::fwrite(out.data(), sizeof(float), out.size(), f);
  std::fclose(f);
  return 0;
}
