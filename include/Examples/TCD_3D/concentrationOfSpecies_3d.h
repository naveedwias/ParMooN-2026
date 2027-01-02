// ==========================================================================
// instationary problem
// ==========================================================================

//===========================================================================
// example file
// =========================================================================
#include <MooNMD_Io.h>

double diffusionCoefficient;

void ExampleFile()
{
  Output::print("concentrationOfSpecies_3d.h");
}

// inflow profile u_in(t) (0 for t < 0 and t > 3) and its derivative
double inflow(double t, double* derivative = nullptr)
{
  double v = 0.0, dv = 0.0;
  if(t >= 0 && t <= 1)
  {
    v = std::sin(M_PI * t / 2.0);
    dv = M_PI / 2.0 * std::cos(M_PI * t / 2.0);
  }
  else if(t > 1 && t <= 2)
    v = 1.0;
  else if(t > 2 && t <= 3)
  {
    v = std::sin(M_PI * (t - 1) / 2.0);
    dv = M_PI / 2.0 * std::cos(M_PI * (t - 1) / 2.0);
  }
  if(derivative)
    *derivative = dv;
  return v;
}

// "exact" solution: the solution of the reduced problem (eps = 0), by characteristics. The
// characteristics are parallel to b = (1, -1/4, -1/8) and to the axis of the reaction tube; every
// point of the inlet has distance <= sqrt(2)/16 = 0.088 < 0.1 from the axis, so sigma = 1 along
// all characteristics from the inlet, and they leave the cube exactly through the outlet:
//   u0(t, x, y, z) = exp(-x) u_in(t - x) if (y + x/4, z + x/8) lies in the inlet square
//   (5/8, 6/8)^2, and 0 otherwise.
// u0 jumps across the lateral surface of the plume (the solution for eps > 0 has a layer of width
// about sqrt(eps x) there): the L2 error and the streamline derivative b . grad(u - u_h) (b is
// tangent to the lateral surface) are meaningful, the gradient below is the gradient away from
// the jump. values: u, u_x, u_y, u_z, Laplace u
void Exact(double x, double y, double z, double* values)
{
  double t = TDatabase::TimeDB->CURRENTTIME;
  double y0 = y + x / 4, z0 = z + x / 8;
  values[0] = values[1] = values[2] = values[3] = values[4] = 0.0;
  if(y0 > 5.0 / 8 && y0 < 6.0 / 8 && z0 > 5.0 / 8 && z0 < 6.0 / 8 && t - x >= 0)
  {
    double d;
    double v = inflow(t - x, &d);
    double e = std::exp(-x);
    values[0] = e * v;
    // d/dx at fixed (y, z): the inlet point moves with x, but u0 does not depend on it inside
    values[1] = -e * v - e * d;
  }
}

// initial conditon
void InitialCondition(double, double, double, double *values)
{
    values[0] = 0;
}

// kind of boundary condition
void BoundCondition(int, double x, double y, double z, BoundCond &cond)
{
  double eps = 1e-6;
  
  if ((std::abs(x-1)<eps)&& (y>=3.0/8.0-eps) && (y<=0.5+eps)
    && (z>=0.5-eps) && (z<=5.0/8.0+eps))
    cond = NEUMANN;
  else
    cond = DIRICHLET;
}


// value of boundary condition
void BoundValue(int, double x, double y, double z, double &value)
{

  double t = TDatabase::TimeDB->CURRENTTIME;
  double eps = 1e-6;

  if ((x==0) && (y>=5.0/8.0-eps) && (y<=0.75+eps) &&
    (z>= 5.0/8.0-eps) && (z<= 0.75 +eps))
  {
    if ((t>=0) && t<=1)
      value =  std::sin(M_PI*t/2.0)*1.0;
    else
    {
      if ((t>1)&&t<=2)
	value = 1.0;
      else
      {
	if ((t>2)&&(t<=3))
	  value = std::sin(M_PI*(t-1)/2.0)*1.0;
	else
	{
	  value = 0;
	}
      }
    }
  }
  else
    value = 0.0;
}

void BilinearCoeffs(int n_points, const double *X, const double *Y,
                    const double *Z, const double *const*, double **coeffs)
{
  double eps = diffusionCoefficient;
  int i;
  double *coeff;                                  // *param;
  double x, y, z, c, a[3], b[3], s[3], h;
  // double t = TDatabase::TimeDB->CURRENTTIME;
  
  // norm of convection vector
  c = 1.0/16 + 1.0/64 + 1;
  c = std::sqrt(c);

  for(i=0;i<n_points;i++)
  {
    coeff = coeffs[i];
    // param = parameters[i];

    x = X[i];
    y = Y[i];
    z = Z[i];

    // diffusion
    coeff[0] = eps;
    // convection in x direction
    coeff[1] = 1;
    // convection in y direction
    coeff[2] = -0.25;
    // convection in z direction
    coeff[3] = -0.125;
    // reaction
    // vector from center of outflow (1,7/16,9/16) to (x,y,z)
    a[0] = x-1;
    a[1] = y - 7.0/16;
    a[2] = z - 9.0/ 16;
    // vector from center of inflow (0,11/16,11/16) to (x,y,z)
    b[0] = x;
    b[1] = y - 11.0/16;
    b[2] = z - 11.0/16;
    // cross product
    s[0] = a[1] * b[2] - a[2] * b[1];
    s[1] = a[2] * b[0] - a[0] * b[2];
    s[2] = a[0] * b[1] - a[1] * b[0];
    // norm of cross product = 2 * length of convection * height 
    // area of parallelogram = 2 * area of triangle = 2 * c * h /2 = c * h
    h = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    // 2 * height
    h /= c;

    if (h<=0.1)
    {
      coeff[4] = 1;
    }
    else
	coeff[4] = 0;
    // rhs
    coeff[5] = 0;
    // rhs from previous time step
    coeff[6] = 0;
  }
}
