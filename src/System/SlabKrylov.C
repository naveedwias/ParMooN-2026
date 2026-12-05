#include "SlabKrylov.h"
#include "MooNMD_Io.h"

#include "umfpack.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace SlabKrylov
{
// --------------------------------------------------------------------------------------------
// complex LU
// --------------------------------------------------------------------------------------------
ComplexSparseLU::ComplexSparseLU(const Csr& Ar, const std::vector<double>& ai)
 : At(Ar), Az(ai)
{
  // the CSR arrays of A are the CSC arrays of A^T (array transpose, not conjugate)
  const int n = At.nrows;
  double Control[UMFPACK_CONTROL];
  umfpack_zi_defaults(Control);
  int e = umfpack_zi_symbolic(n, n, At.ptr.data(), At.col.data(), At.val.data(), Az.data(),
                              &symbolic, Control, nullptr);
  if(e != UMFPACK_OK)
    return;
  e = umfpack_zi_numeric(At.ptr.data(), At.col.data(), At.val.data(), Az.data(), symbolic,
                         &numeric, Control, nullptr);
  status_ok = (e == UMFPACK_OK);
}

ComplexSparseLU::~ComplexSparseLU()
{
  if(symbolic)
    umfpack_zi_free_symbolic(&symbolic);
  if(numeric)
    umfpack_zi_free_numeric(&numeric);
}

bool ComplexSparseLU::solve(const double* br, const double* bi, double* xr, double* xi) const
{
  if(!status_ok)
    return false;
  double Control[UMFPACK_CONTROL];
  umfpack_zi_defaults(Control);
  Control[UMFPACK_IRSTEP] = 0;
  // UMFPACK_Aat: solve with the array transpose of the stored matrix (A^T), i.e. with A
  int e = umfpack_zi_solve(UMFPACK_Aat, At.ptr.data(), At.col.data(), At.val.data(),
                           Az.data(), xr, xi, br, bi, numeric, Control, nullptr);
  return e == UMFPACK_OK;
}

// --------------------------------------------------------------------------------------------
// small dense eigenproblem
// --------------------------------------------------------------------------------------------
namespace
{
/// solve the dense complex system A x = b (n x n, row major), partial pivoting
bool dense_solve(int n, std::vector<cplx> A, std::vector<cplx>& b)
{
  for(int k = 0; k < n; ++k)
  {
    int p = k;
    for(int i = k + 1; i < n; ++i)
      if(std::abs(A[i * n + k]) > std::abs(A[p * n + k]))
        p = i;
    if(std::abs(A[p * n + k]) == 0.0)
      return false;
    if(p != k)
    {
      for(int j = 0; j < n; ++j)
        std::swap(A[k * n + j], A[p * n + j]);
      std::swap(b[k], b[p]);
    }
    for(int i = k + 1; i < n; ++i)
    {
      cplx f = A[i * n + k] / A[k * n + k];
      for(int j = k; j < n; ++j)
        A[i * n + j] -= f * A[k * n + j];
      b[i] -= f * b[k];
    }
  }
  for(int i = n - 1; i >= 0; --i)
  {
    for(int j = i + 1; j < n; ++j)
      b[i] -= A[i * n + j] * b[j];
    b[i] /= A[i * n + i];
  }
  return true;
}
} // namespace

bool eigen(int n, const std::vector<double>& D, std::vector<cplx>& lam, std::vector<cplx>& V,
           std::vector<cplx>& Vinv)
{
  // characteristic polynomial (Faddeev-LeVerrier): p(x) = x^n + c_1 x^{n-1} + ... + c_n
  std::vector<double> c(n + 1, 0.0), Mk(n * n, 0.0), AM(n * n);
  c[0] = 1.0;
  for(int k = 1; k <= n; ++k)
  {
    // M_k = D M_{k-1} + c_{k-1} I, c_k = -tr(D M_k) / k
    std::vector<double> Mn(n * n, 0.0);
    for(int i = 0; i < n; ++i)
      for(int j = 0; j < n; ++j)
      {
        double s = 0.0;
        for(int l = 0; l < n; ++l)
          s += D[i * n + l] * Mk[l * n + j];
        Mn[i * n + j] = s + (i == j ? c[k - 1] : 0.0);
      }
    Mk = Mn;
    double tr = 0.0;
    for(int i = 0; i < n; ++i)
      for(int l = 0; l < n; ++l)
        tr += D[i * n + l] * Mk[l * n + i];
    c[k] = -tr / k;
  }
  auto p = [&](cplx x)
  {
    cplx v = 1.0;
    for(int k = 1; k <= n; ++k)
      v = v * x + c[k];
    return v;
  };
  auto dp = [&](cplx x)
  {
    cplx v = (double)n;
    for(int k = 1; k < n; ++k)
      v = v * x + (double)(n - k) * c[k];
    return v;
  };
  // roots: Durand-Kerner, then Newton
  double R = 0.0;
  for(int k = 1; k <= n; ++k)
    R = std::max(R, std::abs(c[k]));
  R = 1.0 + R;
  std::vector<cplx> z(n);
  for(int k = 0; k < n; ++k)
    z[k] = std::polar(0.5 * R, 0.4 + 2.0 * M_PI * k / n);
  for(int it = 0; it < 500; ++it)
  {
    double ch = 0.0;
    for(int k = 0; k < n; ++k)
    {
      cplx den = 1.0;
      for(int l = 0; l < n; ++l)
        if(l != k)
          den *= z[k] - z[l];
      cplx dz = p(z[k]) / den;
      z[k] -= dz;
      ch = std::max(ch, std::abs(dz));
    }
    if(ch < 1e-15 * R)
      break;
  }
  for(int k = 0; k < n; ++k)
    for(int it = 0; it < 3; ++it)
    {
      cplx d = dp(z[k]);
      if(std::abs(d) > 0)
        z[k] -= p(z[k]) / d;
    }
  // separation
  double scale = 0.0;
  for(auto& x : z)
    scale = std::max(scale, std::abs(x));
  for(int k = 0; k < n; ++k)
    for(int l = k + 1; l < n; ++l)
      if(std::abs(z[k] - z[l]) < 1e-6 * scale)
        return false;
  // order: real ones, complex pairs (positive imaginary part first, then its conjugate)
  lam.clear();
  for(auto& x : z)
  {
    if(std::abs(x.imag()) <= 1e-10 * scale)
      lam.push_back(cplx(x.real(), 0.0));
    else if(x.imag() > 0)
    {
      lam.push_back(x);
      lam.push_back(std::conj(x));
    }
  }
  if((int)lam.size() != n)
    return false;
  // eigenvectors by inverse iteration
  V.assign(n * n, 0.0);
  for(int l = 0; l < n; ++l)
  {
    if(l > 0 && lam[l] == std::conj(lam[l - 1]) && lam[l].imag() < 0)
    {
      for(int i = 0; i < n; ++i)
        V[i * n + l] = std::conj(V[i * n + l - 1]);
      continue;
    }
    cplx mu = lam[l] + 1e-9 * scale;
    std::vector<cplx> A(n * n), v(n, 1.0);
    for(int i = 0; i < n; ++i)
      for(int j = 0; j < n; ++j)
        A[i * n + j] = D[i * n + j] - (i == j ? mu : 0.0);
    for(int it = 0; it < 3; ++it)
    {
      if(!dense_solve(n, A, v))
        return false;
      double nv = 0.0;
      for(auto& x : v)
        nv += std::norm(x);
      nv = std::sqrt(nv);
      for(auto& x : v)
        x /= nv;
    }
    if(lam[l].imag() == 0.0)
    {
      // real eigenvector: remove the phase
      int m = 0;
      for(int i = 1; i < n; ++i)
        if(std::abs(v[i]) > std::abs(v[m]))
          m = i;
      cplx ph = std::abs(v[m]) / v[m];
      for(auto& x : v)
        x = cplx((x * ph).real(), 0.0);
    }
    for(int i = 0; i < n; ++i)
      V[i * n + l] = v[i];
  }
  // V^{-1} column by column
  Vinv.assign(n * n, 0.0);
  for(int j = 0; j < n; ++j)
  {
    std::vector<cplx> e(n, 0.0);
    e[j] = 1.0;
    if(!dense_solve(n, V, e))
      return false;
    for(int i = 0; i < n; ++i)
      Vinv[i * n + j] = e[i];
  }
  // checks: residual of D V = V Lambda, condition of V
  double res = 0.0, nV = 0.0, nVi = 0.0;
  for(int i = 0; i < n; ++i)
    for(int l = 0; l < n; ++l)
    {
      cplx s = 0.0;
      for(int k = 0; k < n; ++k)
        s += D[i * n + k] * V[k * n + l];
      res = std::max(res, std::abs(s - V[i * n + l] * lam[l]));
      nV = std::max(nV, std::abs(V[i * n + l]));
      nVi = std::max(nVi, std::abs(Vinv[i * n + l]));
    }
  return res < 1e-9 * scale && nV * nVi < 1e8;
}

// --------------------------------------------------------------------------------------------
// FGMRES
// --------------------------------------------------------------------------------------------
int fgmres(const Csr& A, const std::vector<double>& b, std::vector<double>& x,
           const std::function<void(const double*, double*)>& prec, double abs_tol,
           int restart, int maxit, double* res, bool* converged)
{
  const size_t N = b.size();
  auto dot = [&](const std::vector<double>& u, const std::vector<double>& v)
  {
    double s = 0.0;
    for(size_t i = 0; i < N; ++i)
      s += u[i] * v[i];
    return s;
  };
  std::vector<std::vector<double>> Vb(restart + 1, std::vector<double>(N)),
    Z(restart, std::vector<double>(N));
  std::vector<double> H((restart + 1) * restart), cs(restart), sn(restart), g(restart + 1),
    w(N);
  int its = 0;
  *converged = false;
  double beta = 0.0;
  while(true)
  {
    A.mult(x.data(), w.data());
    for(size_t i = 0; i < N; ++i)
      Vb[0][i] = b[i] - w[i];
    beta = std::sqrt(dot(Vb[0], Vb[0]));
    if(beta <= abs_tol)
    {
      *converged = true;
      break;
    }
    if(its >= maxit)
      break;
    for(size_t i = 0; i < N; ++i)
      Vb[0][i] /= beta;
    std::fill(g.begin(), g.end(), 0.0);
    g[0] = beta;
    int k = 0;
    for(; k < restart && its < maxit; ++k)
    {
      ++its;
      prec(Vb[k].data(), Z[k].data());
      A.mult(Z[k].data(), w.data());
      // modified Gram-Schmidt (twice)
      for(int pass = 0; pass < 2; ++pass)
        for(int j = 0; j <= k; ++j)
        {
          double hj = dot(w, Vb[j]);
          if(pass == 0)
            H[j * restart + k] = hj;
          else
            H[j * restart + k] += hj;
          for(size_t i = 0; i < N; ++i)
            w[i] -= hj * Vb[j][i];
        }
      double hk = std::sqrt(dot(w, w));
      H[(k + 1) * restart + k] = hk;
      if(hk > 0)
        for(size_t i = 0; i < N; ++i)
          Vb[k + 1][i] = w[i] / hk;
      for(int j = 0; j < k; ++j)
      {
        double t0 = H[j * restart + k], t1 = H[(j + 1) * restart + k];
        H[j * restart + k] = cs[j] * t0 + sn[j] * t1;
        H[(j + 1) * restart + k] = -sn[j] * t0 + cs[j] * t1;
      }
      double a = H[k * restart + k], bb = H[(k + 1) * restart + k];
      double r = std::hypot(a, bb);
      cs[k] = r > 0 ? a / r : 1.0;
      sn[k] = r > 0 ? bb / r : 0.0;
      H[k * restart + k] = r;
      H[(k + 1) * restart + k] = 0.0;
      g[k + 1] = -sn[k] * g[k];
      g[k] = cs[k] * g[k];
      if(std::abs(g[k + 1]) <= abs_tol || hk == 0.0)
      {
        ++k;
        break;
      }
    }
    // x += Z y, H y = g (upper triangular, k x k)
    std::vector<double> y(k);
    for(int i = k - 1; i >= 0; --i)
    {
      double s = g[i];
      for(int j = i + 1; j < k; ++j)
        s -= H[i * restart + j] * y[j];
      y[i] = s / H[i * restart + i];
    }
    for(int j = 0; j < k; ++j)
      for(size_t i = 0; i < N; ++i)
        x[i] += y[j] * Z[j][i];
  }
  *res = beta;
  return its;
}

// --------------------------------------------------------------------------------------------
// preconditioners
// --------------------------------------------------------------------------------------------
namespace
{
class LUPrec : public Preconditioner
{
  public:
    explicit LUPrec(const Csr& A) : lu(A), n(A.nrows)
    {
      if(!lu.ok())
        ErrThrow("SlabKrylov: LU of the slab matrix failed");
    }
    void apply(const double* r, double* z) const override
    {
      if(!lu.solve(r, z, false))
        ErrThrow("SlabKrylov: LU solve failed");
    }
    std::string describe() const override
    {
      return "LU of the slab matrix (" + std::to_string(n) + " rows)";
    }
  private:
    SpaceTimeAFC::SparseLU lu;
    int n;
};

class KronPrec : public Preconditioner
{
  public:
    KronPrec(int q_, size_t Nn_, size_t n_vel_, const std::vector<double>& D,
             const std::vector<double>& E, double h, const Csr& M, const Csr& S,
             const std::vector<char>& unit, const std::string& pairs)
     : q(q_), Nn(Nn_), n_vel(n_vel_), presb(pairs == "presb")
    {
      if(!eigen(q, D, lam, V, Vinv))
        ErrThrow("SlabKrylov: the time matrix is not diagonalisable with a well conditioned "
                 "eigenvector matrix; use vtnse_slab_preconditioner lu");
      // E^{-1}
      std::vector<cplx> Ec(q * q);
      for(int i = 0; i < q * q; ++i)
        Ec[i] = E[i];
      Einv.assign(q * q, 0.0);
      for(int j = 0; j < q; ++j)
      {
        std::vector<cplx> e(q, 0.0);
        e[j] = 1.0;
        if(!dense_solve(q, Ec, e))
          ErrThrow("SlabKrylov: the pressure coupling E is singular");
        for(int i = 0; i < q; ++i)
          Einv[i * q + j] = e[i].real();
      }
      // M' (velocity columns, zero unit rows), pattern of the single-level matrices
      std::vector<int> rr, cc;
      std::vector<double> vm, vs;
      for(size_t r = 0; r < Nn; ++r)
      {
        if(unit[r])
        {
          rr.push_back(r);
          cc.push_back(r);
          vm.push_back(0.0);
          vs.push_back(1.0);
          continue;
        }
        for(int k = M.ptr[r]; k < M.ptr[r + 1]; ++k)
          if((size_t)M.col[k] < n_vel)
          {
            rr.push_back(r);
            cc.push_back(M.col[k]);
            vm.push_back(M.val[k]);
            vs.push_back(0.0);
          }
        for(int k = S.ptr[r]; k < S.ptr[r + 1]; ++k)
        {
          rr.push_back(r);
          cc.push_back(S.col[k]);
          vm.push_back(0.0);
          vs.push_back(h * S.val[k]);
        }
      }
      Mp = Csr::from_triplets((int)Nn, (int)Nn, rr, cc, vm);
      hS = Csr::from_triplets((int)Nn, (int)Nn, rr, cc, vs);
      if(Mp.ptr != hS.ptr || Mp.col != hS.col)
        ErrThrow("SlabKrylov: pattern mismatch");
      for(int l = 0; l < q; ++l)
      {
        if(lam[l].imag() < 0)
        {
          slot.push_back(-1);
          continue;
        }
        const double a = lam[l].real(), b = lam[l].imag();
        Csr K = hS;
        if(b == 0.0 || presb)
        {
          // real: lambda M' + h S; pair (presb): (a + b) M' + h S
          for(size_t k = 0; k < K.val.size(); ++k)
            K.val[k] += (a + b) * Mp.val[k];
          real_lu.emplace_back(new SpaceTimeAFC::SparseLU(K));
          if(!real_lu.back()->ok())
            ErrThrow("SlabKrylov: LU of a single-level matrix failed");
          slot.push_back((int)real_lu.size() - 1);
        }
        else
        {
          for(size_t k = 0; k < K.val.size(); ++k)
            K.val[k] += a * Mp.val[k];
          std::vector<double> ai(Mp.val.size());
          for(size_t k = 0; k < ai.size(); ++k)
            ai[k] = b * Mp.val[k];
          cplx_lu.emplace_back(new ComplexSparseLU(K, ai));
          if(!cplx_lu.back()->ok())
            ErrThrow("SlabKrylov: complex LU of a single-level matrix failed");
          slot.push_back((int)cplx_lu.size() - 1);
        }
      }
    }

    void apply(const double* r, double* z) const override
    {
      std::vector<double> wr(Nn), wi(Nn), yr(Nn), yi(Nn), s(Nn), t(Nn);
      std::fill(z, z + q * Nn, 0.0);
      for(int l = 0; l < q; ++l)
      {
        if(slot[l] < 0)
          continue;
        // w_l = sum_i Vinv_li r_i
        std::fill(wr.begin(), wr.end(), 0.0);
        std::fill(wi.begin(), wi.end(), 0.0);
        for(int i = 0; i < q; ++i)
        {
          const cplx v = Vinv[l * q + i];
          const double* ri = r + i * Nn;
          for(size_t k = 0; k < Nn; ++k)
          {
            wr[k] += v.real() * ri[k];
            wi[k] += v.imag() * ri[k];
          }
        }
        const double b = lam[l].imag();
        if(b == 0.0)
        {
          real_lu[slot[l]]->solve(wr.data(), yr.data(), false);
          std::fill(yi.begin(), yi.end(), 0.0);
        }
        else if(presb)
        {
          // [[A, -B], [B, A + 2B]] [yr; yi] = [wr; wi], B = b M':
          // s = (A+B)^{-1}(wr + wi), yi = (A+B)^{-1}(wi - B s), yr = s - yi
          for(size_t k = 0; k < Nn; ++k)
            t[k] = wr[k] + wi[k];
          real_lu[slot[l]]->solve(t.data(), s.data(), false);
          Mp.mult(s.data(), t.data());
          for(size_t k = 0; k < Nn; ++k)
            t[k] = wi[k] - b * t[k];
          real_lu[slot[l]]->solve(t.data(), yi.data(), false);
          for(size_t k = 0; k < Nn; ++k)
            yr[k] = s[k] - yi[k];
        }
        else
          cplx_lu[slot[l]]->solve(wr.data(), wi.data(), yr.data(), yi.data());
        // Y_i += V_il y_l (+ conjugate: 2 Re)
        const double f = b == 0.0 ? 1.0 : 2.0;
        for(int i = 0; i < q; ++i)
        {
          const cplx v = V[i * q + l];
          double* zi = z + i * Nn;
          for(size_t k = 0; k < Nn; ++k)
            zi[k] += f * (v.real() * yr[k] - v.imag() * yi[k]);
        }
      }
      // pressure: P = E^{-1} P~
      if(q > 1)
      {
        std::vector<double> pt(q);
        for(size_t k = n_vel; k < Nn; ++k)
        {
          for(int i = 0; i < q; ++i)
            pt[i] = z[i * Nn + k];
          for(int i = 0; i < q; ++i)
          {
            double sum = 0.0;
            for(int j = 0; j < q; ++j)
              sum += Einv[i * q + j] * pt[j];
            z[i * Nn + k] = sum;
          }
        }
      }
      else
        for(size_t k = n_vel; k < Nn; ++k)
          z[k] *= Einv[0];
    }

    std::string describe() const override
    {
      std::ostringstream os;
      os << "decoupled: eigenvalues of the time matrix";
      for(auto& x : lam)
        os << " " << x.real() << (x.imag() >= 0 ? "+" : "") << x.imag() << "i";
      os << "; " << real_lu.size() << " real and " << cplx_lu.size()
         << " complex LU of size " << Nn << (presb ? " (complex pairs: PRESB)" : "");
      return os.str();
    }

  private:
    int q;
    size_t Nn, n_vel;
    bool presb;
    std::vector<cplx> lam, V, Vinv;
    std::vector<double> Einv;
    Csr Mp, hS;
    std::vector<int> slot;
    std::vector<std::unique_ptr<SpaceTimeAFC::SparseLU>> real_lu;
    std::vector<std::unique_ptr<ComplexSparseLU>> cplx_lu;
};
} // namespace

std::unique_ptr<Preconditioner> make_lu(const Csr& A)
{
  return std::unique_ptr<Preconditioner>(new LUPrec(A));
}

std::unique_ptr<Preconditioner> make_kron(int q, size_t Nn, size_t n_vel,
                                          const std::vector<double>& D,
                                          const std::vector<double>& E, double h,
                                          const Csr& M, const Csr& S,
                                          const std::vector<char>& unit,
                                          const std::string& complex_pairs)
{
  return std::unique_ptr<Preconditioner>(
    new KronPrec(q, Nn, n_vel, D, E, h, M, S, unit, complex_pairs));
}
} // namespace SlabKrylov
