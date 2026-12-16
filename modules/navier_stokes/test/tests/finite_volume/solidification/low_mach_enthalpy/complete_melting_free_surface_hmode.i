# h-primary (fully conservative) port of complete_melting_free_surface.i: the
# gas-coupled complete-melting toy solved with specific enthalpy as the primary
# energy variable, no end-of-step EOS density synchronization, and integral EOS
# feedback through the pressure path. Initial state is T = 5 everywhere, which
# is solid PCM (h = cp_solid * 5 = 15) on the left and gas (h = cp_gas * 5 = 10)
# on the right.

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    nx = 16
  []
[]

[Problem]
  linear_sys_names = 'u_system pressure_system alpha_system mass_system energy_system'
  previous_nl_solution_required = true
[]

[Variables]
  [rho_adv]
    type = MooseLinearVariableFVReal
    solver_sys = mass_system
  []
  [h]
    type = MooseLinearVariableFVReal
    solver_sys = energy_system
  []
[]

[AuxVariables]
  [T]
    type = MooseVariableFVReal
  []
  [divergence_source_aux]
    type = MooseVariableFVReal
  []
  [alpha_divergence_aux]
    type = MooseVariableFVReal
  []
  [pcm_mass_aux]
    type = MooseVariableFVReal
  []
  [pcm_liquid_volume_aux]
    type = MooseVariableFVReal
  []
[]

[ICs]
  [rho_adv]
    type = FunctionIC
    variable = rho_adv
    function = initial_density
  []
  [enthalpy]
    type = FunctionIC
    variable = h
    function = initial_enthalpy
  []
[]

[Functions]
  [material_indicator_initial]
    type = ParsedFunction
    expression = 'if(x < 0.5, 1, 0)'
  []
  [initial_density]
    type = ParsedFunction
    expression = 'if(x < 0.5, 8, 0.1)'
  []
  [initial_enthalpy]
    type = ParsedFunction
    expression = 'if(x < 0.5, 15, 10)'
  []
  [zero_face_flux]
    type = ConstantFunction
    value = 0
  []
  [pressure_initial]
    type = ConstantFunction
    value = 0
  []
[]

[FunctorMaterials]
  [constants]
    type = GenericFunctorMaterial
    prop_names = 'cp_gas cp_solid cp_liquid rho_gas rho_solid rho_liquid k_gas k_solid k_liquid mu_gas mu_solid mu_liquid latent_heat T_solidus T_liquidus T_reference'
    prop_values = '2 3 5 0.1 8 6 0.1 1 0.5 0.01 1 1 100 10 14 0'
  []
  [thermodynamics]
    type = LowMachEnthalpyThermodynamicsFunctorMaterial
    material_fraction = alpha
    specific_enthalpy = h
    cp_gas = cp_gas
    cp_solid = cp_solid
    cp_liquid = cp_liquid
    rho_gas = rho_gas
    rho_solid = rho_solid
    rho_liquid = rho_liquid
    k_gas = k_gas
    k_solid = k_solid
    k_liquid = k_liquid
    mu_gas = mu_gas
    mu_solid = mu_solid
    mu_liquid = mu_liquid
    L = latent_heat
    T_solidus = T_solidus
    T_liquidus = T_liquidus
    T_reference = T_reference
  []
  [alpha_divergence]
    type = ParsedFunctorMaterial
    # This is the cellwise source in d(alpha)/dt + div(alpha*u) = alpha*div(u).
    property_name = alpha_divergence
    functor_names = 'alpha low_mach_divergence_source'
    expression = 'alpha * low_mach_divergence_source'
  []
  [uniform_pcm_heating]
    type = ParsedFunctorMaterial
    # Uniform material-specific heating drives the initially solid PCM completely through the
    # mushy interval while leaving the gas unforced.
    property_name = uniform_pcm_heating
    functor_names = alpha
    expression = '1160 * alpha'
  []
  [pcm_mass_density]
    type = ParsedFunctorMaterial
    # The expected invariant is integral(alpha * rho_pcm) = 0.5 * rho_solid = 4.
    property_name = pcm_mass_density
    functor_names = 'alpha low_mach_liquid_fraction'
    expression = 'alpha * (8 + (6 - 8) * low_mach_liquid_fraction)'
  []
  [pcm_phase_density]
    type = ParsedFunctorMaterial
    property_name = pcm_phase_density
    functor_names = low_mach_liquid_fraction
    expression = '8 + (6 - 8) * low_mach_liquid_fraction'
  []
  [pcm_liquid_volume_density]
    type = ParsedFunctorMaterial
    property_name = pcm_liquid_volume_density
    functor_names = 'alpha low_mach_liquid_fraction'
    expression = 'alpha * low_mach_liquid_fraction'
  []
[]

[AuxKernels]
  [temperature]
    type = FunctorAux
    variable = T
    functor = low_mach_temperature_from_enthalpy
    execute_on = 'INITIAL NONLINEAR TIMESTEP_END'
  []
  [divergence_source_aux]
    type = FunctorAux
    variable = divergence_source_aux
    functor = low_mach_divergence_source
    execute_on = 'TIMESTEP_END FINAL'
  []
  [alpha_divergence_aux]
    type = FunctorAux
    variable = alpha_divergence_aux
    functor = alpha_divergence
    execute_on = 'TIMESTEP_END FINAL'
  []
  [pcm_mass_aux]
    type = FunctorAux
    variable = pcm_mass_aux
    functor = pcm_mass_density
    execute_on = 'TIMESTEP_END FINAL'
  []
  [pcm_liquid_volume_aux]
    type = FunctorAux
    variable = pcm_liquid_volume_aux
    functor = pcm_liquid_volume_density
    execute_on = 'TIMESTEP_END FINAL'
  []
[]

[Physics]
  [NavierStokes]
    [ConservativeSharpInterfaceFlowSegregated]
      [flow]
        velocity_variable = vel_x
        pressure_variable = pressure
        compressibility = incompressible
        density = rho_adv
        dynamic_viscosity = low_mach_dynamic_viscosity
        volume_fraction_functor = alpha
        gravity = '0 0 0'
        initial_velocity = '0 0 0'
        initial_pressure = pressure_initial
        wall_boundaries = left
        momentum_wall_types = noslip
        outlet_boundaries = right
        momentum_outlet_types = fixed-pressure
        pressure_functors = 0
        orthogonality_correction = false
        momentum_two_term_bc_expansion = false
        pressure_two_term_bc_expansion = false
        momentum_advection_interpolation = upwind
        momentum_mass_flux = low_mach_mass_flux
      []
    []
    [ConservativeSharpInterfaceVOFSegregated]
      [material_indicator]
        coupled_flow_physics = flow
        passive_scalar_names = alpha
        system_names = alpha_system
        initial_scalar_variables = material_indicator_initial
        liquid_density_name = rho_liquid
        gas_density_name = rho_gas
        liquid_dynamic_viscosity_name = mu_liquid
        gas_dynamic_viscosity_name = mu_gas
        mixture_density_name = vof_mixture_density
        mixture_dynamic_viscosity_name = vof_mixture_dynamic_viscosity
        compression_factor = 0
        interface_normal_functor = flow_interface_unit_normal_face
        phase_change_divergence = low_mach_divergence_source
        n_alpha_corrections = 1
        n_limiter_iterations = 3
        fail_on_unbounded_alpha = true
      []
    []
  []
[]

[LinearFVKernels]
  [mass_time]
    type = LinearFVTimeDerivative
    variable = rho_adv
  []
  [mass_advection]
    type = LinearFVLowMachMassAdvection
    variable = rho_adv
    volumetric_face_flux = vof_transport_phi
    material_compression_flux = alpha_compression_flux
    material_density = pcm_phase_density
    background_density = rho_gas
  []
  [enthalpy_time]
    type = LinearFVTimeDerivative
    variable = h
    factor = rho_adv
    use_old_state_factor_for_rhs = true
  []
  [enthalpy_advection]
    type = LinearFVLowMachEnthalpyAdvection
    variable = h
    specific_enthalpy = h
    dh_dT = 1
    mass_flux_functor = low_mach_mass_flux
    inflow_specific_enthalpy = 10
  []
  [heat_source]
    type = LinearFVSource
    variable = h
    source_density = uniform_pcm_heating
  []
  [low_mach_divergence]
    type = LinearFVLowMachDivergence
    variable = pressure
    divergence_source = low_mach_divergence_source
  []
  [solid_drag_x]
    type = LinearFVLowMachSolidDrag
    variable = vel_x
    drag_coefficient = low_mach_solid_drag
  []
[]

[LinearFVBCs]
  [mass_boundary]
    type = LinearFVInletOutletScalarBC
    variable = rho_adv
    boundary = 'left right'
    face_flux = vof_transport_phi
    backflow_value = 0.1
  []
  [enthalpy_boundary]
    type = LinearFVInletOutletScalarBC
    variable = h
    boundary = 'left right'
    face_flux = zero_face_flux
    backflow_value = 10
  []
[]

[UserObjects]
  [mass_flux]
    type = LowMachImplicitMassFlux
    system = mass_system
    mass_advection_kernel = mass_advection
    temporary_density = rho_adv
    eos_density = low_mach_density
    mass_flux_name = low_mach_mass_flux
    minimum_density = 0.09
    maximum_density = 8
  []
  [divergence_source]
    type = LowMachDivergenceSource
    system = energy_system
    enthalpy_advection_kernel = enthalpy_advection
    temporary_density = rho_adv
    eos_density = low_mach_density
    # The enthalpy time derivative is assembled with the advected density (no EOS
    # synchronization), so the exact-secant enthalpy step-back must divide by it.
    step_back_density = rho_adv
    specific_enthalpy = h
    material_fraction = alpha
    rho_solid = rho_solid
    rho_liquid = rho_liquid
    h_solid = low_mach_solid_enthalpy
    h_liquid = low_mach_liquid_enthalpy
    # The integral EOS feedback must stay OFF when a transported volume fraction
    # consumes this divergence source: the feedback's correction flow dilates
    # alpha without any phase change, destroying PCM volume. With the VOF-coupled
    # mass advection the advected density is slaved to the alpha fluxes, so its
    # drift is bounded without feedback.
    eos_feedback_steps = 0
  []
[]

[Executioner]
  type = ReducedPressurePIMPLE
  rhie_chow_user_object = ins_rhie_chow_interpolator

  # Mass and enthalpy share backward Euler: the donor-cell mass update is an
  # M-matrix only under backward Euler, and the exact-secant phase-change
  # divergence source is compatible with the mass update only when both use the
  # same backward-Euler step. Momentum, pressure, and the VOF indicator keep
  # BDF2 as in the temperature-primary input.
  [TimeIntegrators]
    [mass_backward_euler]
      type = ImplicitEuler
      variables = 'rho_adv h'
    []
    [bdf2]
      type = BDF2
      variables = 'vel_x pressure alpha'
    []
  []

  momentum_systems = u_system
  pressure_system = pressure_system
  energy_system = energy_system
  active_scalar_systems = alpha_system
  low_mach_mass_system = mass_system
  low_mach_mass_flux = mass_flux
  low_mach_divergence_source = divergence_source
  low_mach_solve_for_enthalpy = true
  low_mach_synchronize_density_to_eos = false
  low_mach_enthalpy_max_iterations = 20
  low_mach_enthalpy_l_tol = 1e-12

  num_iterations = 2
  num_piso_iterations = 0
  continue_on_max_its = true
  startup_pressure_initialization = none
  active_scalar_equation_relaxation = 1

  momentum_absolute_tolerance = 1e-12
  pressure_absolute_tolerance = 1e-12
  energy_absolute_tolerance = 1e-12
  low_mach_mass_absolute_tolerance = 1e-12
  active_scalar_absolute_tolerance = 1e-12

  momentum_l_tol = 1e-12
  pressure_l_tol = 1e-12
  energy_l_tol = 1e-12
  low_mach_mass_l_tol = 1e-12
  active_scalar_l_tol = 1e-12

  momentum_petsc_options_iname = '-pc_type'
  momentum_petsc_options_value = lu
  pressure_petsc_options_iname = '-pc_type'
  pressure_petsc_options_value = lu
  energy_petsc_options_iname = '-pc_type'
  energy_petsc_options_value = lu
  low_mach_mass_petsc_options_iname = '-pc_type'
  low_mach_mass_petsc_options_value = lu
  active_scalar_petsc_options_iname = '-pc_type'
  active_scalar_petsc_options_value = lu

  dt = 0.01
  num_steps = 100
[]

[Postprocessors]
  [material_fraction]
    type = ElementIntegralVariablePostprocessor
    variable = alpha
  []
  [pcm_mass]
    type = ElementIntegralVariablePostprocessor
    variable = pcm_mass_aux
  []
  [pcm_liquid_volume]
    type = ElementIntegralVariablePostprocessor
    variable = pcm_liquid_volume_aux
  []
  [minimum_material_fraction]
    type = ElementExtremeValue
    variable = alpha
    value_type = min
  []
  [maximum_material_fraction]
    type = ElementExtremeValue
    variable = alpha
    value_type = max
  []
  [left_bulk_material_fraction]
    type = PointValue
    variable = alpha
    point = '0.03125 0 0'
  []
  [right_bulk_material_fraction]
    type = PointValue
    variable = alpha
    point = '0.96875 0 0'
  []
  [temperature]
    type = ElementAverageValue
    variable = T
  []
  [temporary_density]
    type = ElementAverageValue
    variable = rho_adv
  []
  [enthalpy]
    type = ElementIntegralFunctorPostprocessor
    functor = low_mach_enthalpy_from_temperature
  []
  [liquid_fraction]
    type = ElementIntegralFunctorPostprocessor
    functor = low_mach_liquid_fraction
  []
  [eos_density]
    type = ElementIntegralFunctorPostprocessor
    functor = low_mach_density
  []
  [divergence_source_value]
    type = ElementExtremeFunctorValue
    functor = low_mach_divergence_source
  []
  [left_alpha_flux]
    type = SideIntegralFunctorPostprocessor
    boundary = left
    functor = alpha_phi_limited
  []
  [right_alpha_flux]
    type = SideIntegralFunctorPostprocessor
    boundary = right
    functor = alpha_phi_limited
  []
  [integrated_alpha_divergence]
    type = ElementIntegralVariablePostprocessor
    variable = alpha_divergence_aux
  []
  [solid_drag]
    type = ElementExtremeFunctorValue
    functor = low_mach_solid_drag
  []
[]

[Outputs]
  csv = true
[]
