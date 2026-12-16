# Fast one-dimensional validation configuration. The paper-resolution study is
# obtained with Nx=1280, length=1, end_time=10, and the case-specific time step.
Nx = 40
length = 0.02
end_time = 0.1
time_step = 1e-3
# Profile/scalar CSV snapshots every 0.5 s of simulated time (rounded to the
# nearest whole step). Runs shorter than 0.5 s emit only the FINAL snapshot.
output_step_interval = ${fparse floor(0.5 / time_step + 0.5)}
inflow_specific_enthalpy = ${fparse 910 * (928.6 - 933.6) + 0.5 * (910 + 1042.4) * (938.6 - 928.6) + 383840 + 1042.4 * (973.6 - 938.6)}
h_initial = ${inflow_specific_enthalpy}
h_cold_wall = ${fparse 910 * (298.6 - 933.6)}

rho_solid = 2475
rho_liquid = 2475

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 1
    nx = ${Nx}
    xmin = 0
    xmax = ${length}
  []
[]

[Problem]
  linear_sys_names = 'u_system pressure_system mass_system energy_system'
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
  [liquid_fraction]
    type = MooseVariableFVReal
  []
  [T]
    type = MooseVariableFVReal
  []
[]

[FVInterpolationMethods]
  [harmonic]
    type = FVHarmonicAverage
  []
[]

[ICs]
  [rho_adv]
    type = ConstantIC
    variable = rho_adv
    value = ${rho_liquid}
  []
  [enthalpy]
    type = ConstantIC
    variable = h
    value = ${h_initial}
  []
[]

[Functions]
  [pressure_initial]
    type = ConstantFunction
    value = 0
  []
[]

[FunctorMaterials]
  [constants]
    type = GenericFunctorMaterial
    prop_names = 'alpha cp_gas cp_solid cp_liquid rho_gas rho_solid rho_liquid k_gas k_solid k_liquid mu_gas mu_solid mu_liquid latent_heat T_solidus T_liquidus T_reference inflow_specific_enthalpy'
    prop_values = '1 1042.4 910 1042.4 ${rho_liquid} ${rho_solid} ${rho_liquid} 91 211 91 0 0 0 383840 928.6 938.6 933.6 ${inflow_specific_enthalpy}'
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
        vof_rho_phi_functor = ''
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
    rhie_chow_user_object = ins_rhie_chow_interpolator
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
    inflow_specific_enthalpy = inflow_specific_enthalpy
    mass_flux_functor = low_mach_mass_flux
  []
  [thermal_diffusion]
    type = LinearFVEnthalpyConduction
    variable = h
    diffusion_coeff = low_mach_k_dT_dh
    thermal_conductivity = low_mach_thermal_conductivity
    temperature = low_mach_temperature_from_enthalpy
    coeff_interp_method = harmonic
    use_nonorthogonal_correction = false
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
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = rho_adv
    boundary = 'left right'
    functor = ${rho_liquid}
  []
  [cold_wall]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = h
    boundary = left
    functor = ${h_cold_wall}
  []
  [far_field]
    type = LinearFVAdvectionDiffusionOutflowBC
    variable = h
    boundary = right
  []
[]

[AuxKernels]
  [liquid_fraction]
    type = FunctorAux
    variable = liquid_fraction
    functor = low_mach_liquid_fraction
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [temperature]
    type = FunctorAux
    variable = T
    functor = low_mach_temperature_from_enthalpy
    execute_on = 'INITIAL NONLINEAR TIMESTEP_END'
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
    minimum_density = 1
    maximum_density = 3000
  []
  [divergence_source]
    type = LowMachDivergenceSource
    system = energy_system
    enthalpy_advection_kernel = enthalpy_advection
    temporary_density = rho_adv
    eos_density = low_mach_density
    specific_enthalpy = h
    material_fraction = alpha
    rho_solid = rho_solid
    rho_liquid = rho_liquid
    h_solid = low_mach_solid_enthalpy
    h_liquid = low_mach_liquid_enthalpy
    eos_feedback_steps = 10
  []
[]

[Executioner]
  type = ReducedPressurePIMPLE
  rhie_chow_user_object = ins_rhie_chow_interpolator

  # The temporary density is advected with donor-cell upwinding, which is an M-matrix
  # (monotone at any CFL) only under backward Euler. BDF2's -1/3 * rho^(n-1) history
  # term is not bounded and violates the EOS density bounds at the near-singular
  # Stefan startup where the interface CFL approaches 1 (the reference low-Mach
  # enthalpy method advances the mass equation with a separate bounded explicit
  # RK2-CUI scheme for the same reason). The enthalpy shares backward Euler because
  # the exact-secant phase-change divergence source is compatible with the mass
  # update only when both equations use the same backward-Euler step. Momentum and
  # pressure keep BDF2.
  [TimeIntegrators]
    [mass_backward_euler]
      type = ImplicitEuler
      variables = 'rho_adv h'
    []
    [bdf2]
      type = BDF2
      variables = 'vel_x pressure'
    []
  []

  momentum_systems = u_system
  pressure_system = pressure_system
  energy_system = energy_system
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

  momentum_absolute_tolerance = 1e-10
  pressure_absolute_tolerance = 1e-10
  energy_absolute_tolerance = 1e-10
  low_mach_mass_absolute_tolerance = 1e-10

  momentum_l_tol = 1e-10
  pressure_l_tol = 1e-10
  energy_l_tol = 1e-10
  low_mach_mass_l_tol = 1e-10

  momentum_petsc_options_iname = '-pc_type'
  momentum_petsc_options_value = lu
  pressure_petsc_options_iname = '-pc_type'
  pressure_petsc_options_value = lu
  energy_petsc_options_iname = '-pc_type'
  energy_petsc_options_value = lu
  low_mach_mass_petsc_options_iname = '-pc_type'
  low_mach_mass_petsc_options_value = lu

  dt = ${time_step}
  end_time = ${end_time}
[]

# Cell-center profiles sampled by direct element iteration (ElementValueSampler);
# a point-locator-based LineValueSampler at the same points costs ~40 ms/step at
# Nx=1280, tripling the paper-run wall time when executed every step.
[VectorPostprocessors]
  [temperature_profile]
    type = ElementValueSampler
    variable = T
    sort_by = x
    execute_on = 'TIMESTEP_END FINAL'
  []
  [liquid_fraction_profile]
    type = ElementValueSampler
    variable = liquid_fraction
    sort_by = x
    execute_on = 'TIMESTEP_END FINAL'
  []
  [velocity_profile]
    type = ElementValueSampler
    variable = vel_x
    sort_by = x
    execute_on = 'TIMESTEP_END FINAL'
  []
[]

[Postprocessors]
  [maximum_velocity]
    type = ElementExtremeValue
    variable = vel_x
    value_type = max_abs
    execute_on = 'TIMESTEP_END FINAL'
  []
  # Discrete mass closure: the advected-density change must exactly balance the
  # time-integrated published boundary mass flux (round-off only).
  [total_mass]
    type = ElementIntegralFunctorPostprocessor
    functor = rho_adv
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mass_change]
    type = ChangeOverTimePostprocessor
    postprocessor = total_mass
    change_with_respect_to_initial = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [boundary_mass_outflow]
    type = SideIntegralFunctorPostprocessor
    functor = low_mach_mass_flux
    boundary = 'left right'
    execute_on = 'TIMESTEP_END'
  []
  # Backward-Euler-consistent accumulation: sum of end-of-step fluxes times the
  # (constant) time step, matching the implicit mass update exactly.
  [accumulated_boundary_outflow]
    type = CumulativeValuePostprocessor
    postprocessor = boundary_mass_outflow
    execute_on = 'TIMESTEP_END'
  []
  [mass_closure]
    type = ParsedPostprocessor
    expression = 'mass_change + accumulated_boundary_outflow * ${time_step}'
    pp_names = 'mass_change accumulated_boundary_outflow'
    execute_on = 'TIMESTEP_END'
  []
[]

[Outputs]
  exodus = false
  [csv]
    type = CSV
    execute_on = 'TIMESTEP_END FINAL'
    time_step_interval = ${output_step_interval}
  []
[]
