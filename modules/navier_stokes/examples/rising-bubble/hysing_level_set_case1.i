# Hysing et al. rising-bubble benchmark, test case 1.
#
# The signed-distance level set is positive in the bubble. The regularized
# Heaviside is therefore the bubble volume fraction.

Nx = 40
Ny = 80
h = ${fparse 1.0 / Nx}
interface_width = ${fparse 2.0 * h}
dt = ${fparse h / 16.0}
end_time = 3.0
amr_levels = 1

bubble_radius = 0.25
bubble_center_x = 0.5
bubble_center_y = 0.5

rho_outer = 1000
rho_bubble = 100
mu_outer = 10
mu_bubble = 1
surface_tension = 24.5

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${Nx}
    ny = ${Ny}
    xmin = 0
    xmax = 1
    ymin = 0
    ymax = 2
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

[Functions]
  [initial_level_set]
    type = ParsedFunction
    expression = '${bubble_radius} - sqrt((x - ${bubble_center_x})^2 + '
                 '(y - ${bubble_center_y})^2)'
  []
  [initial_pressure]
    type = ConstantFunction
    value = 0
  []
[]

[ICs]
  [level_set]
    type = FunctionIC
    variable = level_set_phi
    function = initial_level_set
  []
[]

[FunctorMaterials]
  [constants]
    type = GenericFunctorMaterial
    prop_names = 'bubble_density outer_density bubble_viscosity outer_viscosity sigma'
    prop_values = '${rho_bubble} ${rho_outer} ${mu_bubble} ${mu_outer} ${surface_tension}'
  []
  [bubble_indicator]
    type = ParsedFunctorMaterial
    property_name = alpha_from_phi
    functor_names = level_set_phi
    functor_symbols = phi
    expression = 'if(phi <= -${interface_width}, 0, '
                 'if(phi >= ${interface_width}, 1, '
                 '0.5 * (1 + phi / ${interface_width} + '
                 'sin(pi * phi / ${interface_width}) / pi)))'
  []
  [bubble_x_moment]
    type = ParsedFunctorMaterial
    property_name = bubble_x_moment
    functor_names = alpha_bubble
    functor_symbols = alpha
    expression = 'x * alpha'
  []
  [bubble_y_moment]
    type = ParsedFunctorMaterial
    property_name = bubble_y_moment
    functor_names = alpha_bubble
    functor_symbols = alpha
    expression = 'y * alpha'
  []
  [bubble_vertical_velocity]
    type = ParsedFunctorMaterial
    property_name = bubble_vertical_velocity
    functor_names = 'alpha_bubble vel_y'
    functor_symbols = 'alpha v'
    expression = 'v * alpha'
  []
  [interface_gradient_magnitude]
    type = VectorMagnitudeFunctorMaterial
    vector_functor = flow_alpha_gradient
    vector_magnitude_name = interface_measure
  []
[]

[Physics]
  [NavierStokes]
    [ConservativeSharpInterfaceFlowSegregated]
      [flow]
        velocity_variable = 'vel_x vel_y'
        pressure_variable = pressure
        compressibility = incompressible
        density = mixture_density
        dynamic_viscosity = mixture_viscosity
        include_symmetrized_viscous_stress = true
        gravity = '0 -0.98 0'
        reference_pressure_point = '0 0 0'
        volume_fraction_functor = alpha_from_phi
        surface_tension_coefficient = sigma

        initial_velocity = '0 0 0'
        initial_pressure = initial_pressure

        # Hysing: free slip on vertical walls and no slip on horizontal walls.
        # Linear FV implements free slip with its symmetry boundary condition.
        wall_boundaries = 'left right bottom top'
        momentum_wall_types = 'symmetry symmetry noslip noslip'

        orthogonality_correction = false
        momentum_two_term_bc_expansion = false
        pressure_two_term_bc_expansion = false
        momentum_advection_interpolation = upwind
      []
    []
    [ConservativeSharpInterfaceVOFSegregated]
      [bubble_vof]
        coupled_flow_physics = flow
        passive_scalar_names = alpha_bubble
        system_names = alpha_system
        initial_level_set_function = initial_level_set
        liquid_density_name = bubble_density
        gas_density_name = outer_density
        liquid_dynamic_viscosity_name = bubble_viscosity
        gas_dynamic_viscosity_name = outer_viscosity
        mixture_density_name = mixture_density
        mixture_dynamic_viscosity_name = mixture_viscosity

        interface_advection = geometric_clsvof
        geometric_level_set_system = level_set_system
        geometric_level_set_variable = level_set_phi

        compression_factor = 0
        interface_normal_functor = flow_interface_unit_normal_face
        n_alpha_corrections = 1
        n_limiter_iterations = 3
        fail_on_unbounded_alpha = true
      []
    []
  []
[]

[LinearFVKernels]
  [level_set_time]
    type = LinearFVTimeDerivative
    variable = level_set_phi
  []
  [level_set_advection]
    type = LinearFVMaterialAdvection
    variable = level_set_phi
    volumetric_face_flux = vof_transport_phi
    advected_interp_method = quick
  []
[]

[UserObjects]
  [level_set_correction]
    type = MassConservedLevelSetCorrector
    level_set_variable = level_set_phi
    material_fraction = alpha_from_phi
    material_density = bubble_density
    volumetric_face_flux = vof_transport_phi
    coupled_volume_fraction = alpha_bubble
    interface_width = ${interface_width}
    relative_tolerance = 1e-11
    redistance_iterations = 10
    report = false
    execute_on = NONE
  []
[]

[Adaptivity]
  marker = interface_band
  max_h_level = ${amr_levels}
  cycles_per_step = 1
  [Markers]
    [interface_band]
      type = LevelSetInterfaceMarker
      level_set_variable = level_set_phi
      refine_band_cells = 2
      coarsen_band_cells = 5
      conservative_interface_width = ${interface_width}
      level_set_corrector = level_set_correction
      coupled_volume_fraction_variable = alpha_bubble
    []
  []
[]

[Postprocessors]
  [active_elements]
    type = NumElements
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_area]
    type = ElementIntegralFunctorPostprocessor
    functor = alpha_bubble
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_area_relative_change]
    type = ChangeOverTimePostprocessor
    postprocessor = bubble_area
    change_with_respect_to_initial = true
    compute_relative_change = true
    take_absolute_value = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_x_first_moment]
    type = ElementIntegralFunctorPostprocessor
    functor = bubble_x_moment
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_y_first_moment]
    type = ElementIntegralFunctorPostprocessor
    functor = bubble_y_moment
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_vertical_velocity_integral]
    type = ElementIntegralFunctorPostprocessor
    functor = bubble_vertical_velocity
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_perimeter]
    type = FVFunctorElementIntegralPostprocessor
    functor = interface_measure
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_plic_perimeter]
    type = CLSVOFInterfacePerimeter
    level_set_corrector = level_set_correction
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_centroid_x]
    type = ParsedPostprocessor
    pp_names = 'bubble_x_first_moment bubble_area'
    expression = 'bubble_x_first_moment / bubble_area'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_centroid_y]
    type = ParsedPostprocessor
    pp_names = 'bubble_y_first_moment bubble_area'
    expression = 'bubble_y_first_moment / bubble_area'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_rise_velocity]
    type = ParsedPostprocessor
    pp_names = 'bubble_vertical_velocity_integral bubble_area'
    expression = 'bubble_vertical_velocity_integral / bubble_area'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_circularity]
    type = ParsedPostprocessor
    pp_names = 'bubble_area bubble_perimeter'
    expression = '2 * sqrt(3.141592653589793 * bubble_area) / bubble_perimeter'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bubble_plic_circularity]
    type = ParsedPostprocessor
    pp_names = 'bubble_area bubble_plic_perimeter'
    expression = '2 * sqrt(3.141592653589793 * bubble_area) / bubble_plic_perimeter'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Executioner]
  type = ReducedPressurePIMPLE
  scheme = bdf2
  rhie_chow_user_object = ins_rhie_chow_interpolator

  momentum_systems = 'u_system v_system'
  pressure_system = pressure_system
  active_scalar_systems = 'alpha_system level_set_system'

  num_iterations = 2
  num_piso_iterations = 1
  continue_on_max_its = true
  startup_pressure_initialization = projection-only
  startup_flux_corrections = 2
  active_scalar_equation_relaxation = '1 1'
  volume_fraction_subcycles = 1

  pin_pressure = true
  pressure_pin_value = 0
  pressure_pin_point = '0.5 1.75 0'

  momentum_absolute_tolerance = 1e-10
  pressure_absolute_tolerance = 1e-10
  active_scalar_absolute_tolerance = '1e-10 1e-10'

  momentum_l_tol = 0
  pressure_l_tol = 0
  active_scalar_l_tol = 0
  momentum_l_abs_tol = 1e-12
  pressure_l_abs_tol = 1e-12
  active_scalar_l_abs_tol = 1e-12

  momentum_petsc_options_iname = '-pc_type'
  momentum_petsc_options_value = lu
  pressure_petsc_options_iname = '-pc_type'
  pressure_petsc_options_value = lu
  active_scalar_petsc_options_iname = '-pc_type'
  active_scalar_petsc_options_value = lu

  dt = ${dt}
  end_time = ${end_time}
[]

[Outputs]
  csv = true
  exodus = true
  file_base = hysing_level_set_case1
  execute_on = 'INITIAL TIMESTEP_END'
[]
