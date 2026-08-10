nx = 8
h = ${fparse 1.0 / nx}
interface_width = ${fparse 2.0 * h}
divergence = 0.1

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${nx}
    ny = 4
    xmin = 0
    xmax = 1
    ymin = 0
    ymax = 1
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
    expression = 'x - 0.5'
  []
  [inflow_volume_fraction]
    type = ConstantFunction
    value = 1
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
    prop_names = 'phase_density background_density phase_viscosity background_viscosity divergence_source'
    prop_values = '1 1 0.01 0.01 ${divergence}'
  []
  [phase_indicator]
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

[Physics]
  [NavierStokes]
    [ConservativeSharpInterfaceFlowSegregated]
      [flow]
        velocity_variable = 'vel_x vel_y'
        pressure_variable = pressure
        compressibility = incompressible
        density = mixture_density
        dynamic_viscosity = mixture_viscosity
        volume_fraction_functor = alpha_from_phi
        gravity = '0 0 0'
        initial_velocity = '0 0 0'
        initial_pressure = 0

        wall_boundaries = 'left bottom top'
        momentum_wall_types = 'symmetry symmetry symmetry'
        outlet_boundaries = right
        momentum_outlet_types = fixed-pressure
        pressure_functors = 0

        orthogonality_correction = false
        momentum_two_term_bc_expansion = false
        pressure_two_term_bc_expansion = false
        momentum_advection_interpolation = upwind
      []
    []
    [ConservativeSharpInterfaceVOFSegregated]
      [phase_vof]
        coupled_flow_physics = flow
        passive_scalar_names = alpha
        system_names = alpha_system
        interface_advection = geometric_clsvof
        geometric_level_set_system = level_set_system
        geometric_level_set_variable = level_set_phi
        geometric_inflow_volume_fraction = inflow_volume_fraction
        geometric_inflow_level_set = initial_level_set
        initial_level_set_function = initial_level_set

        liquid_density_name = phase_density
        gas_density_name = background_density
        liquid_dynamic_viscosity_name = phase_viscosity
        gas_dynamic_viscosity_name = background_viscosity
        mixture_density_name = mixture_density
        mixture_dynamic_viscosity_name = mixture_viscosity
        compression_factor = 0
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
  [prescribed_divergence]
    type = LinearFVLowMachDivergence
    variable = pressure
    divergence_source = divergence_source
  []
[]

[UserObjects]
  [level_set_correction]
    type = MassConservedLevelSetCorrector
    level_set_variable = level_set_phi
    material_fraction = alpha_from_phi
    material_density = phase_density
    volumetric_face_flux = vof_transport_phi
    coupled_volume_fraction = alpha
    interface_width = ${interface_width}
    relative_tolerance = 1e-12
    redistance_iterations = 4
    execute_on = NONE
  []
[]

[Postprocessors]
  [phase_area]
    type = ElementIntegralFunctorPostprocessor
    functor = alpha
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [phase_area_change]
    type = ChangeOverTimePostprocessor
    postprocessor = phase_area
    change_with_respect_to_initial = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outlet_alpha_flux]
    type = SideIntegralFunctorPostprocessor
    boundary = right
    functor = alpha_phi_limited
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outlet_volume_flux]
    type = SideIntegralFunctorPostprocessor
    boundary = right
    functor = vof_transport_phi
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

  dt = 0.01
  end_time = 0.01
[]

[Outputs]
  csv = true
  exodus = false
  execute_on = 'INITIAL TIMESTEP_END'
[]
