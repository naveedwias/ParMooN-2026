#include <cmath>
#include <vector>
#include <cstdio>
namespace{
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w)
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
}}
int main(){for(int n=1;n<=6;n++){std::vector<double>x,w;gauss_legendre(n,x,w);double sw=0,m8=0;for(int i=0;i<n;i++){sw+=w[i];m8+=w[i]*pow(x[i],2*n-2);}printf("n=%d sum w %.15f int x^%d %.15f exact %.15f  x0 %.15f\n",n,sw,2*n-2,m8,2.0/(2*n-1),x[0]);}}
