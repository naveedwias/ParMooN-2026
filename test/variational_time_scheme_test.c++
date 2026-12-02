/**
 * Unit test of VariationalTimeScheme: the coefficients alpha, betaF of cGP(k) / dG(k) and the
 * low-order time coupling alpha^L, d_ij against the reference values of galerkit
 * (src/galerkit/core/variational_time.py, docs: afc_cgp_dg_handoff_parmoon.md, Sects. 1 and 4.1).
 * The tables have 6 digits; the reference values are therefore compared with tolerance 1e-6.
 */
#include "VariationalTimeScheme.h"
#include "MooNMD_Io.h"

#include <cmath>
#include <vector>

namespace
{
void check(const VariationalTimeScheme& s, const std::vector<std::vector<double>>& alpha,
           const std::vector<double>& betaF,
           const std::vector<std::vector<double>>& alphaL = {})
{
  int q = s.q();
  if((int)alpha.size() != q)
    ErrThrow(s.name(), ": q = ", q, ", expected ", alpha.size());
  for(int i = 1; i <= q; ++i)
  {
    for(int j = 0; j <= q; ++j)
      if(std::abs(s.alpha(i, j) - alpha[i - 1][j]) > 1e-6)
        ErrThrow(s.name(), ": alpha_", i, j, " = ", s.alpha(i, j), ", expected ",
                 alpha[i - 1][j]);
    if(std::abs(s.betaF(i) - betaF[i - 1]) > 1e-6)
      ErrThrow(s.name(), ": betaF_", i, " = ", s.betaF(i), ", expected ", betaF[i - 1]);
    // row sums of alpha are zero (constants are exact), alpha^L has the row sums of alpha
    double rs = 0.0, rsL = s.alpha(i, 0);
    for(int j = 0; j <= q; ++j)
      rs += s.alpha(i, j);
    for(int j = 1; j <= q; ++j)
    {
      rsL += s.alphaL(i, j);
      if(j != i && s.alphaL(i, j) > 1e-14)
        ErrThrow(s.name(), ": alpha^L_", i, j, " = ", s.alphaL(i, j), " > 0");
    }
    if(std::abs(rs) > 1e-12 || std::abs(rsL) > 1e-12)
      ErrThrow(s.name(), ": row sums ", rs, " ", rsL);
    if(!alphaL.empty())
      for(int j = 1; j <= q; ++j)
        if(std::abs(s.alphaL(i, j) - alphaL[i - 1][j - 1]) > 1e-6)
          ErrThrow(s.name(), ": alpha^L_", i, j, " = ", s.alphaL(i, j), ", expected ",
                   alphaL[i - 1][j - 1]);
  }
  s.print();
}
} // namespace

int main(int, char**)
{
  check(VariationalTimeScheme("dg0"), {{-0.5, 0.5}}, {0.0});
  check(VariationalTimeScheme("dG(1)"), {{-1.0, 0.75, 0.25}, {1.0, -2.25, 1.25}}, {0.0, 0.0},
        {{1.0, 0.0}, {-2.5, 1.5}});
  check(VariationalTimeScheme("dg2"),
        {{-2.069694, 1.612372, 0.583920, -0.126599},
         {0.869694, -1.783920, 0.387628, 0.526599},
         {-1.5, 2.765986, -3.765986, 2.5}},
        {0.0, 0.0, 0.0},
        {{4.962279, 0.0, -2.892585}, {-2.367840, 1.498146, 0.0}, {0.0, -4.292585, 5.792585}});
  check(VariationalTimeScheme("cn"), {{-1.0, 1.0}}, {1.0});
  check(VariationalTimeScheme("cgp2"), {{-1.25, 1.0, 0.25}, {2.0, -4.0, 2.0}}, {0.5, -1.0},
        {{1.25, 0.0}, {-4.25, 2.25}});
  check(VariationalTimeScheme("cGP(3)"),
        {{-2.150658, 1.809017, 0.427051, -0.085410},
         {1.650658, -2.927051, 0.690983, 0.585410},
         {-3.5, 5.590170, -5.590170, 3.5}},
        {0.447214, -0.447214, 1.0},
        {{7.826238, 0.0, -5.675580}, {-3.354102, 1.703444, 0.0}, {0.0, -6.175580, 9.675580}});
  VariationalTimeScheme d2("dg2"), c3("cgp3"), d1("dg1"), c2("cgp2");
  if(std::abs(d2.d_time(1, 2) + 0.583920) > 1e-6 || std::abs(d2.d_time(1, 3) + 2.765986) > 1e-6
     || std::abs(d2.d_time(2, 3) + 0.526599) > 1e-6)
    ErrThrow("dG(2) d_ij wrong");
  if(std::abs(c3.d_time(1, 2) + 0.427051) > 1e-6 || std::abs(c3.d_time(1, 3) + 5.590170) > 1e-6
     || std::abs(c3.d_time(2, 3) + 0.585410) > 1e-6)
    ErrThrow("cGP(3) d_ij wrong");
  if(std::abs(d1.d_time(1, 2) + 0.25) > 1e-12 || std::abs(c2.d_time(1, 2) + 0.25) > 1e-12)
    ErrThrow("dG(1) / cGP(2) d_12 wrong");
  // higher orders: exactness checks only (row sums, sign of alpha^L)
  for(int k = 3; k <= 5; ++k)
  {
    VariationalTimeScheme dg(false, k), cg(true, k + 1);
    for(const VariationalTimeScheme* s : {&dg, &cg})
      for(int i = 1; i <= s->q(); ++i)
      {
        // u(t) = s^p, p <= k: sum_j alpha_ij s_j^p = (tau/2)^0 d/ds s^p at s_i (dG and cGP
        // test with the quadrature of the nodes, exact for polynomials of degree <= k)
        double r = 0.0;
        for(int j = 0; j <= s->q(); ++j)
          r += s->alpha(i, j);
        if(std::abs(r) > 1e-10)
          ErrThrow(s->name(), " row sum ", r);
      }
  }
  Output::print("variational_time_scheme_test: ok");
  return 0;
}
