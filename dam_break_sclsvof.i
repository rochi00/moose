# OpenFOAM-parity dam-break, S-CLSVOF variant (Albadawi et al. 2013):
#   - alpha transport, mass conservation, mixture properties and the momentum coupling are
#     the validated MULES path of dam_break_openfoam_geometry.i, unchanged;
#   - a slaved signed-distance level set is re-seeded from alpha each step
#     (psi = (2*alpha - 1) * 2 * interface_width) and redistanced; it carries no mass and
#     never enters the momentum equation;
#   - the level set provides the interface geometry for AMR via LevelSetInterfaceMarker
#     (and, later, curvature for surface tension).
#
# Default configuration (Nx=400, Ny=50, amr_levels=0, adaptivity disabled) must match the
# MULES twin bit-for-bit. AMR configuration example:
#   Nx=200 Ny=25 amr_levels=2

rho_l = 998.19
rho_g = 1.185
mu_l = 1.0e-3
mu_g = 1.48e-5
g = 9.81

a_length = 0.05715
dam_x = ${a_length}
dam_y = ${a_length}
domain_dims_x = ${fparse 10.0 * a_length}
domain_dims_y = ${fparse 1.25 * a_length}

c_alpha = 0.01

Nx = 400
Ny = 50
amr_levels = 0
h_fine = ${fparse domain_dims_y / Ny / 2^amr_levels}
interface_width = ${fparse 2.0 * h_fine}

[Mesh]
  [mesh]
    type = CartesianMeshGenerator
    dim = 2
    dx = '${domain_dims_x}'
    dy = '${domain_dims_y}'
    ix = '${Nx}'
    iy = '${Ny}'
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
        velocity_variable = 'vel_x vel_y'
        pressure_variable = 'pressure'

        compressibility = 'incompressible'
        density = 'rho_mixture'
        dynamic_viscosity = 'mu_mixture'
        gravity = '0 -${g} 0'
        volume_fraction_functor = 'alpha'

        initial_velocity = '0 0 0'
        initial_pressure = 'pressure_init'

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
    prop_names = 'rho_l rho_g mu_l mu_g'
    prop_values = '${rho_l} ${rho_g} ${mu_l} ${mu_g}'
  []
  # Regularized Heaviside of the slaved level set (geometry only; properties stay
  # MULES-alpha-based).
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
    expression = 'if(x < ${dam_x} & y < ${dam_y}, 1, 0)'
  []
  # Exact signed distance to the initial water box (positive inside the liquid); the
  # corrector re-seeds psi from alpha at INITIAL anyway, this just provides sane values
  # for any pre-correction evaluation.
  [initial_level_set]
    type = ParsedFunction
    expression = 'if(x < ${dam_x} & y < ${dam_y}, min(${dam_x} - x, ${dam_y} - y), '
                 'if(x >= ${dam_x} & y >= ${dam_y}, '
                 '-sqrt((x - ${dam_x})^2 + (y - ${dam_y})^2), '
                 '-max(x - ${dam_x}, y - ${dam_y})))'
  []
  [pressure_init]
    type = ParsedFunction
    expression = 'if(x < ${dam_x} & y < ${dam_y}, -(${rho_l}-${rho_g})*${g}*(${domain_dims_y}-${dam_y}), 0)'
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
  # Slaved level set: re-seeded from the MULES alpha and redistanced each step.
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
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Adaptivity]
  marker = interface_band
  max_h_level = ${amr_levels}
  cycles_per_step = 1
  # Disabled entirely when amr_levels = 0 (max_h_level = 0 means unlimited in MOOSE).
  stop_time = ${fparse if(amr_levels > 0, 1e9, 0)}
  [Markers]
    [interface_band]
      type = LevelSetInterfaceMarker
      level_set_variable = level_set_phi
      refine_band_cells = 3
      coarsen_band_cells = 6
      conservative_interface_width = ${interface_width}
      level_set_corrector = level_set_correction
      coupled_volume_fraction_variable = alpha
      # MULES alpha is smeared: parent-PLIC conservative prolongation does not apply
      # (band-edge fractions are legitimately planeless); plain injection is conservative
      # for a cell-averaged smeared field.
      conservative_prolongation = false
    []
  []
[]

[Executioner]
  type = ReducedPressurePIMPLE
  rhie_chow_user_object = 'ins_rhie_chow_interpolator'

  momentum_systems = 'u_system v_system'
  pressure_system = 'pressure_system'
  active_scalar_systems = 'alpha_system'

  momentum_equation_relaxation = 0.7
  pressure_variable_relaxation = 0.3
  active_scalar_equation_relaxation = '1.0'

  num_iterations = 1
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

  volume_fraction_subcycles = 2
  dt = 1.0e-4
  end_time = 0.2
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
  [total_alpha]
    type = ElementIntegralVariablePostprocessor
    variable = 'alpha'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [max_speed_x]
    type = ElementExtremeValue
    variable = vel_x
    value_type = max_abs
    execute_on = 'TIMESTEP_END'
  []
  [max_speed_y]
    type = ElementExtremeValue
    variable = vel_y
    value_type = max_abs
    execute_on = 'TIMESTEP_END'
  []
[]

[Outputs]
  execute_on = 'INITIAL TIMESTEP_END'
  [csv]
    type = CSV
    time_step_interval = 100
  []
  [exodus]
    type = Exodus
    time_step_interval = 100
  []
[]
