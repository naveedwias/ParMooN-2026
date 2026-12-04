#include "VariationalSlabSolver.h"
#include "MooNMD_Io.h"

#include <algorithm>
#include <cmath>

namespace VariationalSlab
{
using SpaceTimeAFC::Csr;

ILU0::ILU0(const Csr& A) : LU(A), dpos(A.nrows, -1)
{
  const int n = LU.nrows;
  std::vector<int> where(n, -1);   // column -> position in the current row
  for(int i = 0; i < n; ++i)
  {
    for(int k = LU.ptr[i]; k < LU.ptr[i + 1]; ++k)
    {
      where[LU.col[k]] = k;
      if(LU.col[k] == i)
        dpos[i] = k;
    }
    if(dpos[i] < 0)
      ErrThrow("ILU0: no diagonal entry in row ", i);
    // eliminate with the rows m < i (columns sorted: the lower part comes first)
    for(int k = LU.ptr[i]; k < LU.ptr[i + 1] && LU.col[k] < i; ++k)
    {
      const int m = LU.col[k];
      const double lik = LU.val[k] / LU.val[dpos[m]];
      LU.val[k] = lik;
      for(int l = dpos[m] + 1; l < LU.ptr[m + 1]; ++l)
      {
        const int w = where[LU.col[l]];
        if(w >= 0)
          LU.val[w] -= lik * LU.val[l];
      }
    }
    if(LU.val[dpos[i]] == 0.0)
      ErrThrow("ILU0: zero pivot in row ", i);
    for(int k = LU.ptr[i]; k < LU.ptr[i + 1]; ++k)
      where[LU.col[k]] = -1;
  }
}

void ILU0::apply(const double* r, double* z) const
{
  const int n = LU.nrows;
  for(int i = 0; i < n; ++i)
  {
    double s = r[i];
    for(int k = LU.ptr[i]; k < dpos[i]; ++k)
      s -= LU.val[k] * z[LU.col[k]];
    z[i] = s;
  }
  for(int i = n - 1; i >= 0; --i)
  {
    double s = z[i];
    for(int k = dpos[i] + 1; k < LU.ptr[i + 1]; ++k)
      s -= LU.val[k] * z[LU.col[k]];
    z[i] = s / LU.val[dpos[i]];
  }
}

BlockGMRES::BlockGMRES(int q_, int n_, std::vector<Term> t, const std::vector<Csr>& diag_blocks,
                       double rel_tol, int restart_, int max_iter_)
 : q(q_), n(n_), terms(std::move(t)), tol(rel_tol), restart(restart_), max_iter(max_iter_)
{
  if((int)diag_blocks.size() != q)
    ErrThrow("BlockGMRES: ", diag_blocks.size(), " diagonal blocks for q = ", q);
  ilu.reserve(q);
  for(const Csr& D : diag_blocks)
    ilu.emplace_back(D);
}

void BlockGMRES::apply(const double* x, double* y) const
{
  std::fill(y, y + (size_t)q * n, 0.0);
  std::vector<double> tmp(n);
  for(const Term& tr : terms)
  {
    tr.C->mult(x + (size_t)tr.j * n, tmp.data());
    double* yi = y + (size_t)tr.i * n;
    for(int a = 0; a < n; ++a)
      yi[a] += tr.c * tmp[a];
  }
}

void BlockGMRES::precondition(const double* r, double* z) const
{
  // block forward Gauss-Seidel: D_i z_i = r_i - sum_{j < i} B_ij z_j, D_i ~ ILU(0)
  std::vector<double> rhs(n), tmp(n);
  for(int i = 0; i < q; ++i)
  {
    std::copy(r + (size_t)i * n, r + (size_t)(i + 1) * n, rhs.begin());
    for(const Term& tr : terms)
      if(tr.i == i && tr.j < i)
      {
        tr.C->mult(z + (size_t)tr.j * n, tmp.data());
        for(int a = 0; a < n; ++a)
          rhs[a] -= tr.c * tmp[a];
      }
    ilu[i].apply(rhs.data(), z + (size_t)i * n);
  }
}

bool BlockGMRES::solve(const double* b, double* x)
{
  const size_t N = (size_t)q * n;
  auto dot = [N](const double* u, const double* v)
  {
    double s = 0.0;
    for(size_t a = 0; a < N; ++a)
      s += u[a] * v[a];
    return s;
  };
  const double bnorm = std::sqrt(dot(b, b));
  last_iterations = 0;
  last_residual = 0.0;
  if(bnorm == 0.0)
  {
    std::fill(x, x + N, 0.0);
    return true;
  }
  const int m = restart;
  std::vector<std::vector<double>> V(m + 1, std::vector<double>(N)), Z(m, std::vector<double>(N));
  std::vector<double> H((m + 1) * m), cs(m), sn(m), g(m + 1), r(N), w(N);
  int it = 0;
  while(it < max_iter)
  {
    apply(x, r.data());
    for(size_t a = 0; a < N; ++a)
      r[a] = b[a] - r[a];
    double beta = std::sqrt(dot(r.data(), r.data()));
    last_residual = beta / bnorm;
    if(last_residual <= tol)
      break;
    for(size_t a = 0; a < N; ++a)
      V[0][a] = r[a] / beta;
    std::fill(g.begin(), g.end(), 0.0);
    g[0] = beta;
    int k = 0;
    for(; k < m && it < max_iter; ++k, ++it)
    {
      precondition(V[k].data(), Z[k].data());
      apply(Z[k].data(), w.data());
      for(int l = 0; l <= k; ++l)   // modified Gram-Schmidt
      {
        double h = dot(w.data(), V[l].data());
        H[l * m + k] = h;
        for(size_t a = 0; a < N; ++a)
          w[a] -= h * V[l][a];
      }
      double hn = std::sqrt(dot(w.data(), w.data()));
      H[(k + 1) * m + k] = hn;
      if(hn > 0.0)
        for(size_t a = 0; a < N; ++a)
          V[k + 1][a] = w[a] / hn;
      for(int l = 0; l < k; ++l)   // previous Givens rotations
      {
        double h1 = H[l * m + k], h2 = H[(l + 1) * m + k];
        H[l * m + k] = cs[l] * h1 + sn[l] * h2;
        H[(l + 1) * m + k] = -sn[l] * h1 + cs[l] * h2;
      }
      double h1 = H[k * m + k], h2 = H[(k + 1) * m + k], d = std::hypot(h1, h2);
      cs[k] = d > 0.0 ? h1 / d : 1.0;
      sn[k] = d > 0.0 ? h2 / d : 0.0;
      H[k * m + k] = d;
      H[(k + 1) * m + k] = 0.0;
      g[k + 1] = -sn[k] * g[k];
      g[k] = cs[k] * g[k];
      last_residual = std::abs(g[k + 1]) / bnorm;
      if(last_residual <= tol || hn == 0.0)
      {
        ++k;
        ++it;
        break;
      }
    }
    // y = H^{-1} g (upper triangular k x k), x += Z y
    std::vector<double> y(k);
    for(int l = k - 1; l >= 0; --l)
    {
      double s = g[l];
      for(int j = l + 1; j < k; ++j)
        s -= H[l * m + j] * y[j];
      y[l] = s / H[l * m + l];
    }
    for(int l = 0; l < k; ++l)
      for(size_t a = 0; a < N; ++a)
        x[a] += y[l] * Z[l][a];
    if(last_residual <= tol)
      break;
  }
  last_iterations = it;
  // true residual
  apply(x, r.data());
  for(size_t a = 0; a < N; ++a)
    r[a] = b[a] - r[a];
  last_residual = std::sqrt(dot(r.data(), r.data())) / bnorm;
  return last_residual <= 10.0 * tol;
}
} // namespace VariationalSlab
