# Static circular droplet Young-Laplace pressure-jump check for the conservative
# sharp-interface VOF path with an S-CLSVOF seeded level set providing the CSF
# curvature (Albadawi et al. 2013).
#
# Surface tension is isolated from gravity and density-ratio effects:
#   rho_l = rho_g = 1, mu_l = mu_g = 1e-2, g = 0
#
# The 2D droplet is an infinite cylinder, so with sigma = 1 and R = 0.25 the
# expected pressure jump is Delta p = sigma / R = 4.
#
# The slaved level set is re-seeded from alpha and redistanced once per outer
# iteration by the executioner (the corrector itself only executes on INITIAL);
# the capillary force stays localized by grad(alpha) while the curvature normal
# comes from grad(phi).

rho_l = 1.0
rho_g = 1.0
mu_l = 1.0e-2
mu_g = 1.0e-2
sigma = 1.0

xc = 0.5
yc = 0.5
R = 0.25
R_inside_sample = 0.20
R_outside_sample = 0.30
pressure_jump_exact = ${fparse sigma / R}

c_alpha = 0.0

N = 32
h = ${fparse 1.0 / N}
interface_width = ${fparse 2.0 * h}

[Mesh]
  [mesh]
    type = CartesianMeshGenerator
    dim = 2
    dx = '1.0'
    dy = '1.0'
    ix = '${N}'
    iy = '${N}'
  []
[]

[Problem]
  linear_sys_names = 'u_system v_system pressure_system alpha_system level_set_system'
  previous_nl_solution_required = true
[]

[Variables]
  [level_set_phi]
    type = MooseLinearVariableFVReal
    solver_sys = level_set_system
  []
[]

[Physics]
  [NavierStokes]
    [ConservativeSharpInterfaceFlowSegregated]
      [flow]
        velocity_variable = 'rhou rhov'
        pressure_variable = 'pressure'

        compressibility = 'incompressible'
        density = 'rho_mixture'
        dynamic_viscosity = 'mu_mixture'
        gravity = '0 0 0'
        volume_fraction_functor = 'alpha'
        surface_tension_coefficient = 'sigma'
        surface_tension_curvature_functor = 'level_set_phi'

        initial_velocity = '0 0 0'
        initial_pressure = '0'

        wall_boundaries = 'left right bottom'
        momentum_wall_types = 'noslip noslip noslip'

        outlet_boundaries = 'top'
        momentum_outlet_types = 'fixed-pressure'
        pressure_functors = '0'

        orthogonality_correction = false
        momentum_two_term_bc_expansion = false
        pressure_two_term_bc_expansion = false
        momentum_advection_interpolation = 'upwind'
      []
    []
    [ConservativeSharpInterfaceVOFSegregated]
      [vof]
        coupled_flow_physics = 'flow'
        passive_scalar_names = 'alpha'
        initial_scalar_variables = 'alpha_init'
        system_names = 'alpha_system'
        volume_fraction_outlet_type = 'inlet-outlet'

        liquid_density_name = 'rho_l'
        gas_density_name = 'rho_g'
        liquid_dynamic_viscosity_name = 'mu_l'
        gas_dynamic_viscosity_name = 'mu_g'

        passive_scalar_advection_interpolation = 'upwind'
        compression_factor = '${c_alpha}'
        interface_normal_functor = 'flow_interface_unit_normal_face'

        n_alpha_corrections = 1
        n_limiter_iterations = 6
      []
    []
  []
[]

[FunctorMaterials]
  [constants]
    type = GenericFunctorMaterial
    prop_names = 'rho_l rho_g mu_l mu_g sigma'
    prop_values = '${rho_l} ${rho_g} ${mu_l} ${mu_g} ${sigma}'
  []
  # Regularized Heaviside of the slaved level set (corrector bookkeeping only;
  # properties and the capillary force localization stay MULES-alpha-based).
  [liquid_indicator]
    type = ParsedFunctorMaterial
    property_name = alpha_from_phi
    functor_names = level_set_phi
    functor_symbols = phi
    expression = 'if(phi <= -${interface_width}, 0, '
                 'if(phi >= ${interface_width}, 1, '
                 '0.5 * (1 + phi / ${interface_width} + '
                 'sin(pi * phi / ${interface_width}) / pi)))'
  []
[]

[Functions]
  [alpha_init]
    type = ParsedFunction
    expression = 'if((x-${xc})^2 + (y-${yc})^2 < ${R}^2, 1, 0)'
  []
  # Exact signed distance to the initial circle (positive inside the liquid); the
  # corrector re-seeds phi from alpha at INITIAL anyway, this just provides sane
  # values for any pre-correction evaluation.
  [initial_level_set]
    type = ParsedFunction
    expression = '${R} - sqrt((x-${xc})^2 + (y-${yc})^2)'
  []
[]

[ICs]
  [level_set]
    type = FunctionIC
    variable = level_set_phi
    function = initial_level_set
  []
[]

[UserObjects]
  # Slaved level set: seeded from alpha at INITIAL; the executioner re-seeds and
  # redistances it after each outer-iteration volume-fraction solve.
  [level_set_correction]
    type = MassConservedLevelSetCorrector
    level_set_variable = level_set_phi
    coupled_volume_fraction = alpha
    seed_level_set_from_volume_fraction = true
    interface_width = ${interface_width}
    redistance_iterations = 10
    material_fraction = alpha_from_phi
    material_density = rho_l
    volumetric_face_flux = vof_transport_phi
    execute_on = 'INITIAL'
  []
[]

[AuxVariables]
  [speed]
    type = MooseVariableFVReal
  []
  [inside_pressure_sample]
    type = MooseVariableFVReal
  []
  [inside_sample]
    type = MooseVariableFVReal
  []
  [outside_pressure_sample]
    type = MooseVariableFVReal
  []
  [outside_sample]
    type = MooseVariableFVReal
  []
[]

[AuxKernels]
  [speed]
    type = ParsedAux
    variable = speed
    coupled_variables = 'rhou rhov'
    expression = 'sqrt(rhou^2 + rhov^2)'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inside_sample]
    type = ParsedAux
    variable = inside_sample
    expression = 'if((x-${xc})^2 + (y-${yc})^2 < ${R_inside_sample}^2, 1, 0)'
    use_xyzt = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inside_pressure_sample]
    type = ParsedAux
    variable = inside_pressure_sample
    coupled_variables = 'pressure'
    expression = 'pressure * if((x-${xc})^2 + (y-${yc})^2 < ${R_inside_sample}^2, 1, 0)'
    use_xyzt = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outside_sample]
    type = ParsedAux
    variable = outside_sample
    expression = 'if((x-${xc})^2 + (y-${yc})^2 > ${R_outside_sample}^2, 1, 0)'
    use_xyzt = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outside_pressure_sample]
    type = ParsedAux
    variable = outside_pressure_sample
    coupled_variables = 'pressure'
    expression = 'pressure * if((x-${xc})^2 + (y-${yc})^2 > ${R_outside_sample}^2, 1, 0)'
    use_xyzt = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Executioner]
  type = ReducedPressurePIMPLE
  rhie_chow_user_object = 'ins_rhie_chow_interpolator'

  momentum_systems = 'u_system v_system'
  pressure_system = 'pressure_system'
  active_scalar_systems = 'alpha_system'

  momentum_equation_relaxation = 0.7
  pressure_variable_relaxation = 1.0
  active_scalar_equation_relaxation = '1.0'

  num_iterations = 3
  num_piso_iterations = 0
  continue_on_max_its = true
  print_fields = false

  momentum_absolute_tolerance = 1e-10
  pressure_absolute_tolerance = 1e-10
  active_scalar_absolute_tolerance = '1e-10'

  momentum_l_abs_tol = 1e-12
  pressure_l_abs_tol = 1e-12
  active_scalar_l_abs_tol = 1e-12

  momentum_l_tol = 0
  pressure_l_tol = 0
  active_scalar_l_tol = 0

  momentum_petsc_options_iname = '-pc_type'
  momentum_petsc_options_value = 'lu'
  pressure_petsc_options_iname = '-pc_type'
  pressure_petsc_options_value = 'lu'
  active_scalar_petsc_options_iname = '-pc_type'
  active_scalar_petsc_options_value = 'lu'

  startup_pressure_initialization = 'projection-only'
  startup_flux_corrections = 2

  volume_fraction_subcycles = 1
  dt = 1.0e-4
  end_time = 1.0e-3
[]

[Postprocessors]
  [alpha_min]
    type = ElementExtremeValue
    variable = 'alpha'
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [alpha_max]
    type = ElementExtremeValue
    variable = 'alpha'
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [liquid_volume]
    type = ElementIntegralVariablePostprocessor
    variable = 'alpha'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  # Conservation of the discrete initial volume (the centroid-sampled binary IC
  # rasterizes the circle to 208 cells = 0.203125, not pi*R^2 = 0.19635; transport
  # must conserve the former to machine precision).
  [liquid_volume_relative_change]
    type = ChangeOverTimePostprocessor
    postprocessor = liquid_volume
    change_with_respect_to_initial = true
    compute_relative_change = true
    take_absolute_value = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [max_speed]
    type = ElementExtremeValue
    variable = 'speed'
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inside_pressure_integral]
    type = ElementIntegralVariablePostprocessor
    variable = 'inside_pressure_sample'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inside_sample_volume]
    type = ElementIntegralVariablePostprocessor
    variable = 'inside_sample'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [inside_pressure_mean]
    type = ParsedPostprocessor
    pp_names = 'inside_pressure_integral inside_sample_volume'
    expression = 'inside_pressure_integral / inside_sample_volume'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outside_pressure_integral]
    type = ElementIntegralVariablePostprocessor
    variable = 'outside_pressure_sample'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outside_sample_volume]
    type = ElementIntegralVariablePostprocessor
    variable = 'outside_sample'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outside_pressure_mean]
    type = ParsedPostprocessor
    pp_names = 'outside_pressure_integral outside_sample_volume'
    expression = 'outside_pressure_integral / outside_sample_volume'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [pressure_jump]
    type = ParsedPostprocessor
    pp_names = 'inside_pressure_mean outside_pressure_mean'
    expression = 'inside_pressure_mean - outside_pressure_mean'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [pressure_jump_relative_error]
    type = ParsedPostprocessor
    pp_names = 'pressure_jump'
    expression = 'abs(pressure_jump - jump_exact) / jump_exact'
    constant_names = 'jump_exact'
    constant_expressions = '${pressure_jump_exact}'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Outputs]
  execute_on = 'INITIAL TIMESTEP_END'
  file_base = static_drop_out
  [csv]
    type = CSV
  []
[]
