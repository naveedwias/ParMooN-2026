#include <Example2D.h>
#include "MainUtilities.h"


ParameterDatabase Example2D::default_example_database()
{
  Output::print<5>("creating a default Example2D parameter database");
  // we use a parmoon default database because this way these parameters are
  // available in the default NSE3D database as well.
  ParameterDatabase db("Example2D parameter database");

  db.add("example", 0,
      "Choose which example to run. \nNote that depending on the type of "
      "problem you want to solve, different values are meaningful here. See "
      "the derived classes of 'Example2D'.", -5, 200);

  /** TDatabase::ParamDB->RE_NR */
  db.add("reynolds_number", 1.,
      "Reynolds number: dimensionless number which describes how viscous the  "
      "flow is (laminar, turbulent). Re = U.L/nu, where nu is the kinematic "
      "viscosity (=mu/rho)."
      "The higher it is, the more turbulent "
      "the flow is. Reynolds number can often be in the order of "
      "magnitude of millions. Then, the classical NSE is not relevant anymore"
      "to describe the flow. One should in these cases use turbulence Models,"
      "like Smagorinsky or k-eps. Maximum value is 1000,"
      "which already corresponds to a turbulent flow. Default value is 1."
      "Note that this is also equal to 1/eps, where eps is the DIMENSIONLESS "
      "viscosity (sometimes misleadingly named as nu) "
      "which sometimes appears in the dimensionless Navier-Stokes equations"
      "instead of 1/Re.",
      0., 1000000.);

  /** TDatabase::ParamDB->PE_NR */
  db.add("diffusion_coefficient", 1.,
      "Diffusion coefficient: a factor in front of the diffusion term.",
      0., 1.);
  
  db.add("translating_sigma", 0.1,
         "width sigma of the Gaussian of the Time_CD2D examples translating_gaussian (17) and "
         "corner_heat_kernel (19), and of the bump of flat_top (18, use 0.15)", 1e-10, 1e10);
  db.add("hump_layer_eps", 0.0,
         "Time_CD2D example 11 (hump changing its height): width parameter of the circular "
         "layer, d = 2 / sqrt(hump_layer_eps); 0: the diffusion coefficient (original "
         "example); set it for a small diffusion coefficient, e.g. 1e-4 with eps = 1e-20",
         0., 1e10);
  db.add("flat_top_power", 2.0, "exponent p of the Time_CD2D example flat_top (18)", 0.1, 100.0);

  db.add("diffusion_coefficient_D11", 1.0,
         "Term D11 in symmetric, positive definite diffusion matrix D", 0.0, 1.0e10);
  db.add("diffusion_coefficient_D12", 0.0,
         "Term D12 in symmetric, positive definite diffusion matrix D", -1.0e10, 1.0e10);
  db.add("diffusion_coefficient_D13", 0.0,
         "Term D13 in symmetric, positive definite diffusion matrix D", -1.0e10, 1.0e10);
  db.add("diffusion_coefficient_D22", 1.0,
         "Term D22 in symmetric, positive definite diffusion matrix D", -1.0e10, 1.0e10);
  db.add("diffusion_coefficient_D23", 0.0,
         "Term D23 in symmetric, positive definite diffusion matrix D", -1.0e10, 1.0e10);
  db.add("diffusion_coefficient_D33", 1.0,
         "Term D33 in symmetric, positive definite diffusion matrix D", -1.0e10, 1.0e10);
  
  db.add("li_huang_k1", 1.0, "Term k1 in example anisotropic_diffusion_li_huang2010.h",
         -1.0e10, 1.0e10);
  db.add("li_huang_k2", 1.0, "Term k2 in example anisotropic_diffusion_li_huang2010.h",
         -1.0e10, 1.0e10);
  db.add("li_huang_angle", 1.0, "Angle theta in example anisotropic_diffusion_li_huang2010.h",
         -1.0e10, 1.0e10);
  db.add("li_huang_variable_angle", false,
         "Angle theta in example anisotropic_diffusion_li_huang2010.h", {true, false});

  db.add("species_in_cavity_alpha", 1.0,
         "Coefficient alpha in CD2D example species_in_cavity", 0.0, 1.0e10);
  
  db.add("species_in_cavity_beta", 1.0,
         "Coefficient beta in CD2D example species_in_cavity", 0.0, 1.0e10);
  
  db.add("species_in_cavity_gamma", 1.0,
         "Coefficient gamma in CD2D example species_in_cavity", 0.0, 1.0e10);
  
  db.add("inverse_permeability", (double) 0.,
      "viscosity/permeability: a factor in front of the resistance term.",
      (double) 0., (double) 1000000.);

  /** TDatabase::ParamDB->PERMEABILITY */
  db.add("permeability", (double) 1.,
      "permeability coefficient: a factor in front of the resistance term.",
      (double) -2., (double) 1000000.);

  /** TDatabase::ParamDB->VISCOSITY */
  db.add("viscosity", (double) 1.,
      "viscosity coefficient: a factor in front of the Laplacian or the resistance term.",
      (double) 0., (double) 1000000.);

  /** TDatabase::ParamDB->EFFECTIVE_VISCOSITY */
  db.add("effective_viscosity", (double) 1.,
      "effective_viscosity coefficient: a factor in front of the Laplacian term.",
      (double) 0., (double) 1000000.);

  ///@todo boundary-related parameters could be moved soon to a dedicated class
  // Neumann BC
  db.add("n_neumann_bd",0u,
	 "Number of boundary components where Neumann BC are imposed"
	 " This variable is used as a preliminary flag. The number of Neumann BC"
	 " must match the length of the parameter neumann_id.",0u,9u);
    
  db.add("neumann_id", {1u,1u,1u,1u,1u,1u,1u,1u,1u,1u},
	 "Component ID of Neumann boundaries. On these edges the terms (hat p,v.n)_E"
	 " will be assembled. The values -hat p- are given via the parameters "
	 " neumann_values. "
	 " Attention: at the moment max. 10 boundaries are allowed. This can be "
	 " easily changed in the file " __FILE__,0u,999u);

  db.add("neumann_value", {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.},
	 " Neumann values to be assigned to the respective boundary."
	 " Warning: the length must be the same as the one given in neumann_boundary_id",-100.,100.);

  // Nitsche BC
  db.add("n_nitsche_bd",0u,
	 " Number of boundary components where Nitsche BC are imposed"
	 " This variable is used as a preliminary flag. The number of Nitsche BC"
	 " must match the length of the parameter nitsche_id", 0u,9u);

  db.add("nitsche_id", {1u,1u,1u,1u,1u,1u,1u,1u,1u,1u},
	 "Component ID of boundaries where the Nitsche method is used to "
	 " impose (weak) essential BC."
	 " Attention: at the moment max. 10 boundaries are allowed. This can be "
	 " easily changed in the file " __FILE__,0u,999u);
  
  db.add("nitsche_penalty", {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.},
	 " Nitsche penalty (gamma) to be imposed on each boundary",-100.,100.);


  db.add("symmetric_nitsche_u",-1,
	 " Coefficient for the term -(u,mu dv/dn) "
	 " Symmetric version (symmetric_nitsche_u = 1): assemble -(mu du/dn,v)-(u,mu dv/dn), "
	 " non-sym (symmetric_nitsche_u = -1): assemble -(mu du/dn,v)+(u,mu dv/dn)");
  
  db.add("symmetric_nitsche_p",-1,
	 " Coefficient for the term (u.n,q) "
	 " Symmetric version (symmetric_nitsche_p = 1): assemble (p,v.n)+(u.n,q), "
	 " non-sym (symmetric_nitsche_u = -1): assemble (p,v.n)-(u.n,q)");

  db.add("corner_stab",0.,
	 " Coefficient for the corner stablization for penalty-free Nitsche (Darcy limit) "
	 );

  // Windkessel (Lumped-0D models) BC
  db.add("n_windkessel_bd", 0u,
         " Number of boundary components where Windkessel (RCR) BC are imposed"
         " This variable is used as a preliminary flag. The number of"
         " Windkessel BC must match the length of the parameter windkessel_id.",
         0u, 9u);

  db.add("windkessel_id", {1u,1u,1u,1u,1u,1u,1u,1u,1u,1u},
         " Component ID of windkessel boundaries. On these edges the terms"
         " (hat p,v.n)_E will be assembled. The values -hat p- are computed"
         " from a windkessel model. Attention: at the moment max. 10 boundaries"
         " are allowed. This can be easily changed in the file " __FILE__,
         0u, 999u);

  db.add("windkessel_Rp", {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.},
         " Proximal resistance to be assigned to the respective Windkessel"
         " boundary. Warning: the length must be the same as the one given in"
         " windkessel_id.", -100., 100.);

  db.add("windkessel_Rd", {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.},
         " Distal resistance to be assigned to the respective Windkessel"
         " boundary. Warning: the length must be the same as the one given in"
         " windkessel_id.", -100., 100.);

  db.add("windkessel_C", {0.,0.,0.,0.,0.,0.,0.,0.,0.,0.},
         " Capacitance to be assigned to the respective Windkessel"
         " boundary. Warning: the length must be the same as the one given in"
         " windkessel_id.", -100., 100.);

  db.add("windkessel_initial_distal_pressure", {0.,0., 0., 0., 0., 0., 0., 0., 0., 0.},
         " Initial distal pressure for Windkessel model");

  db.add("windkessel_distal_pressure", 0.,
         " Pressure reference to compute proximal pressure drop in Windkessel"
         " model: dP = (P - windkessel_distal_pressure) = Q * Rp.");

  db.add("windkessel_damping_limiter", 0.,
         " Limiter in (0,1] to improve convergence with Windkessel BC."
         " |P_new - P_old| < windkessel_damping_limiter * P_old"
         " Zero means no limiter is used.", 0., 1.);

  db.add("darcy_permeability_jump", 1., "Some examples for Darcy equations "
         "allow jumping permeability coefficient. Typically this affects a "
         "certain part of the domain. This parameter is the factor with wich "
         " the permeability is scaled inside that subdomain.", 0., 1.e10);

  db.add("degree_polynomial", 0u, "Parameter defining the maximal degree of the"
      " polynomial used in example Polynomial.h. Specify the degree with this "
      "parameter. In principle also degrees greater 50 would be possible. Since"
      " the computations then are very slow the degree is restricted to 50.",
      0u, 50u);

  db.add("is_RT_polynomial", false, "Parameter used in the NSE Example "
      "Polynomial.h. With this parameter it is specified whether the exact "
      "polynomial is a RT polynomial or a BDM, i.e. P_k polynomial. In case or "
      "a RT polynomial the parameter degree_polynomial corresponds with the "
      "order of RT functions, e.g. degree_polynomial = 0 is a polynomial of "
      "degree 1 and in RT0. ");
      
  db.add("vortex_radius", 0.15, "translating vortex (Example_TimeNSE2D 32): "
         "radius R of the support", 0., 1.);
  db.add("vortex_exponent", 4, "translating vortex: exponent m of "
         "h = A (1 - r^2/R^2)^m (m >= 3)", 3, 20);
  db.add("vortex_max_swirl", 1.0, "translating vortex: maximal swirl speed "
         "(determines A)", 0., 1.e10);
  db.add("vortex_center_x", 0.25, "translating vortex: x of the centre at t = 0",
         -1.e10, 1.e10);
  db.add("vortex_center_y", 0.5, "translating vortex: y of the centre at t = 0",
         -1.e10, 1.e10);
  db.add("vortex_velocity_x", 1.0, "translating vortex: x component of the "
         "translation velocity U0", -1.e10, 1.e10);
  db.add("vortex_velocity_y", 0.0, "translating vortex: y component of U0",
         -1.e10, 1.e10);
  db.add("tgv_length", 6.283185307179586, "Taylor-Green vortex (Example_TimeNSE2D "
         "35): side length L of the square (0, L)^2; must match the mesh",
         0., 1.e10);
  db.add("tgv_wavenumber", 1.0, "Taylor-Green vortex: wavenumber k", 0., 1.e10);
  db.add("tgv_amplitude", 1.0, "Taylor-Green vortex: amplitude A", -1.e10, 1.e10);
  db.add("tgv_periodic", true, "Taylor-Green vortex: periodic boundary "
         "conditions (needs periodic_translations and k L a multiple of 2 pi; "
         "no adaptive meshes), otherwise Dirichlet data from the exact solution");
  db.add("layer_switch_kappa1", 0.5, "boundary layers that move (Example_TimeNSE2D "
         "36, 37; TNSE_layer_switch.h): lambda = kappa1/sqrt(nu) of NSE1 (layers at "
         "x = 1, y = 1)", 1.e-10, 1.e10);
  db.add("layer_switch_kappa2", 0.75, "boundary layers that move: mu = kappa2/sqrt(nu) "
         "of NSE2 (36: layers at x = 0, y = 0; 37: at x = 1, y = 0)", 1.e-10, 1.e10);
  db.add("layer_switch_scale_nse2", true, "boundary layers that move: scale NSE2 by "
         "kappa1/kappa2, so that both parts have about the same peak velocity");
  db.add("layer_switch_c1", 0.3, "boundary layers that move: NSE1 is switched off "
         "on [c1, c] (absolute times)", -1.e10, 1.e10);
  db.add("layer_switch_c", 0.5, "boundary layers that move: end of the switch-off of "
         "NSE1 (time1 = 0 for t >= c)", -1.e10, 1.e10);
  db.add("layer_switch_d", 0.5, "boundary layers that move: NSE2 is switched on on "
         "[d, d2] (time2 = 0 for t <= d; c = d: u = 0 at t = c; c > d: overlap)",
         -1.e10, 1.e10);
  db.add("layer_switch_d2", 0.7, "boundary layers that move: end of the switch-on of "
         "NSE2", -1.e10, 1.e10);
  db.add("two_inlets_velocity", 1.0, "channel with two inlets and an obstacle "
         "(Example_TimeNSE2D 38; TNSE_two_inlets.h): mean inflow velocity U", 0., 1.e10);
  db.add("two_inlets_ramp", 1.0, "two inlets: inlet A is ramped up on [0, ramp]",
         1.e-10, 1.e10);
  db.add("two_inlets_switch_start", 6.0, "two inlets: inlet A is closed and inlet B "
         "opened on [switch_start, switch_end]", -1.e10, 1.e10);
  db.add("two_inlets_switch_end", 8.0, "two inlets: end of the switch from inlet A "
         "to inlet B", -1.e10, 1.e10);
  db.add("cross_channel_velocity", 1.0, "cross channel with a square obstacle "
         "(Example_TimeNSE2D 39; TNSE_cross_channel.h): maximum inflow velocity U", 0., 1.e10);
  db.add("cross_channel_ramp", 0.0, "cross channel: inlet 1 is ramped up on [0, ramp] "
         "(0: no ramp, inflow switched on at t = 0 as in the sketch)", 0., 1.e10);
  db.add("cross_channel_switch_start", 0.5, "cross channel: inlet 1 is closed and "
         "inlet 2 opened on [switch_start, switch_end] (cos^2 / sin^2)", -1.e10, 1.e10);
  db.add("cross_channel_switch_end", 1.5, "cross channel: end of the switch from "
         "inlet 1 to inlet 2", -1.e10, 1.e10);
  db.add("pressure_factor", 1.0, "Parameter used in the NSE Examples Polynomial.h,"
  	  "SinCos.h and polynomial_solution.h to scale the pressure by a certain factor ");
  return db;
}

  Example2D::Example2D(const ParameterDatabase & db) 
: example_database(Example2D::default_example_database()), exact_solution(),
  boundary_conditions(), boundary_data(), problem_coefficients(nullptr)
{
  this->example_database.merge(db, false);
}

Example2D::Example2D(const std::vector<DoubleFunct2D*>& exact,
                     const std::vector<BoundCondFunct2D*>& bc,
                     const std::vector<BoundValueFunct2D*>& bd,
                     const CoeffFct2D& coeffs)
: example_database(Example2D::default_example_database()), exact_solution(exact),
  boundary_conditions(bc), boundary_data(bd), problem_coefficients(coeffs)
{ 
}

bool Example2D::has_exact_solution(unsigned int n) const
{
  if(exact_solution.size() < n)
    return false;
  for(unsigned int i = 0; i < n; ++i)
    if(exact_solution[i] == nullptr || exact_solution[i] == unknown_solution_2d)
      return false;
  return true;
}

