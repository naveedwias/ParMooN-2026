#include "Constants.h"
#include "MooNMD_Io.h"
#include <cstdio>
#include <cmath>
static ParamDBT pdb{1.e4, 5}; static TimeDBT tdb{0.};
ParamDBT* TDatabase::ParamDB = &pdb; TimeDBT* TDatabase::TimeDB = &tdb;
namespace va {
#define TNSE_LAYER_SWITCH_VARIANT 1
#include "TNSE_2D/TNSE_layer_switch.h"
#undef TNSE_LAYER_SWITCH_VARIANT
}
namespace vb {
#define TNSE_LAYER_SWITCH_VARIANT 2
#include "TNSE_2D/TNSE_layer_switch.h"
#undef TNSE_LAYER_SWITCH_VARIANT
}
namespace aaj {
#include "NSE_2D/Oseen_AAJ_layers.h"
}
int main(int argc, char** argv)
{
  // print u1, u2, p (4 values each) and f (LinCoeffs) at given points and times, for both variants
  const double pts[][2] = {{0.3,0.7},{0.95,0.98},{0.02,0.04},{0.97,0.03},{0.5,0.5},{0.999,0.2}};
  const double times[] = {0.0, 0.35, 0.45, 0.5, 0.55, 0.65, 1.0};
  for(int var = 0; var < 2; ++var)
    for(double t : times)
      for(auto& q : pts)
      {
        tdb.CURRENTTIME = t;
        double u1[4], u2[4], p[4], c[7]; double* cc = c;
        if(var == 0) { va::ExactU1(q[0],q[1],u1); va::ExactU2(q[0],q[1],u2); va::ExactP(q[0],q[1],p); va::LinCoeffs(1,&q[0],&q[1],nullptr,&cc); }
        else         { vb::ExactU1(q[0],q[1],u1); vb::ExactU2(q[0],q[1],u2); vb::ExactP(q[0],q[1],p); vb::LinCoeffs(1,&q[0],&q[1],nullptr,&cc); }
        printf("%d %.17g %.17g %.17g", var, t, q[0], q[1]);
        for(int i=0;i<4;++i) printf(" %.17g", u1[i]);
        for(int i=0;i<4;++i) printf(" %.17g", u2[i]);
        for(int i=0;i<4;++i) printf(" %.17g", p[i]);
        printf(" %.17g %.17g %.17g\n", c[1], c[2], c[3]);
      }
  // NSE1 part (t = 0, before the switch) against Oseen_AAJ_layers.h
  tdb.CURRENTTIME = 0.0; double md = 0;
  for(auto& q : pts) { double a[4], b[4];
    for(int k=0;k<3;++k){ void (*fa)(double,double,double*) = k==0? va::ExactU1 : k==1? va::ExactU2 : va::ExactP;
      void (*fb)(double,double,double*) = k==0? aaj::ExactU1 : k==1? aaj::ExactU2 : aaj::ExactP;
      fa(q[0],q[1],a); fb(q[0],q[1],b); for(int i=0;i<4;++i) md = std::max(md, std::abs(a[i]-b[i])/(1+std::abs(b[i]))); } }
  fprintf(stderr, "NSE1 vs Oseen_AAJ_layers.h: max relative difference %.2e\n", md);
  // boundary values
  double mb = 0; for(double tt : times) { tdb.CURRENTTIME = tt; for(int j=0;j<=200;++j){ double s=j/200.; double bx[4][2]={{s,0},{1,s},{s,1},{0,s}};
    for(auto& q: bx){ double u[4],v[4]; va::ExactU1(q[0],q[1],u); va::ExactU2(q[0],q[1],v); mb=std::max({mb,std::abs(u[0]),std::abs(v[0])});
      vb::ExactU1(q[0],q[1],u); vb::ExactU2(q[0],q[1],v); mb=std::max({mb,std::abs(u[0]),std::abs(v[0])}); } } }
  fprintf(stderr, "max |u| on the boundary (both variants, all test times): %.2e\n", mb);
  // a bad parameter set must be rejected
  try { va::set_layer_switch_parameters(0.5,0.75,true,0.5,0.3,0.5,0.7); fprintf(stderr,"bad parameters NOT rejected\n"); } catch(...) { fprintf(stderr,"bad parameters rejected\n"); }
}
