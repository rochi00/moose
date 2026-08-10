Nx = 16
velocity_x = 1
velocity_y = 0
end_time = 1
patch_min = 0.75
patch_max = 1.25
dt = ${fparse 0.25 / Nx}

[Mesh]
  [base]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${Nx}
    ny = ${Nx}
    xmin = 0
    xmax = 2
    ymin = 0
    ymax = 2
  []
  [patch]
    type = ParsedSubdomainMeshGenerator
    input = base
    combinatorial_geometry = 'x > ${patch_min} & x < ${patch_max} & '
                             'y > ${patch_min} & y < ${patch_max}'
    block_id = 1
    block_name = refined_patch
  []
[]

[Problem]
  linear_sys_names = transport_system
[]

[Variables]
  [pulse]
    type = MooseLinearVariableFVReal
    solver_sys = transport_system
  []
[]

[AuxVariables]
  [exact_center]
    family = MONOMIAL
    order = CONSTANT
  []
  [absolute_center_error]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[Functions]
  [velocity_x]
    type = ParsedFunction
    expression = ${velocity_x}
  []
  [velocity_y]
    type = ParsedFunction
    expression = ${velocity_y}
  []
  [exact_pulse]
    type = ParsedFunction
    expression = 'exp(-((x - 0.5 - ${velocity_x} * t)^2 + '
                 '(y - 0.5 - ${velocity_y} * t)^2) / (2 * 0.16^2))'
  []
[]

[ICs]
  [pulse]
    type = FunctionIC
    variable = pulse
    function = exact_pulse
  []
[]

[AuxKernels]
  [exact_center]
    type = FunctionAux
    variable = exact_center
    function = exact_pulse
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [absolute_center_error]
    type = ParsedAux
    variable = absolute_center_error
    coupled_variables = 'pulse exact_center'
    expression = 'abs(pulse - exact_center)'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[LinearFVKernels]
  [time]
    type = LinearFVTimeDerivative
    variable = pulse
  []
  [advection]
    type = LinearFVMaterialAdvection
    variable = pulse
    u = velocity_x
    v = velocity_y
    advected_interp_method = venkatakrishnan
  []
[]

[LinearFVBCs]
  [exact]
    type = LinearFVAdvectionDiffusionFunctorDirichletBC
    variable = pulse
    boundary = 'left right bottom top'
    functor = exact_pulse
  []
[]

[Adaptivity]
  initial_marker = refine_patch
  initial_steps = 1
  max_h_level = 1
  [Markers]
    [refine_patch]
      type = BoxMarker
      bottom_left = '${patch_min} ${patch_min} 0'
      top_right = '${patch_max} ${patch_max} 0'
      inside = refine
      outside = do_nothing
    []
    [moving_pulse]
      type = ValueThresholdMarker
      variable = pulse
      refine = 0.02
      coarsen = 0.005
      third_state = do_nothing
    []
  []
[]

[Postprocessors]
  [active_elements]
    type = NumElements
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [pulse_mass]
    type = ElementIntegralVariablePostprocessor
    variable = pulse
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mass_change]
    type = ChangeOverTimePostprocessor
    postprocessor = pulse_mass
    change_with_respect_to_initial = true
    compute_relative_change = false
    take_absolute_value = false
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [left_boundary_value]
    type = FunctionSideIntegral
    function = exact_pulse
    boundary = left
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [right_boundary_value]
    type = FunctionSideIntegral
    function = exact_pulse
    boundary = right
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [bottom_boundary_value]
    type = FunctionSideIntegral
    function = exact_pulse
    boundary = bottom
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [top_boundary_value]
    type = FunctionSideIntegral
    function = exact_pulse
    boundary = top
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [net_outward_boundary_flux]
    type = ParsedPostprocessor
    pp_names = 'left_boundary_value right_boundary_value '
               'bottom_boundary_value top_boundary_value'
    expression = '${velocity_x} * (right_boundary_value - left_boundary_value) + '
                 '${velocity_y} * (top_boundary_value - bottom_boundary_value)'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [integrated_outward_boundary_flux]
    type = TimeIntegratedPostprocessor
    value = net_outward_boundary_flux
    time_integration_scheme = trapezoidal-rule
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mass_balance_error]
    type = ParsedPostprocessor
    pp_names = 'mass_change integrated_outward_boundary_flux'
    expression = 'abs(mass_change + integrated_outward_boundary_flux)'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [geometric_conservation_error]
    type = FVCellGeometricConservationError
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [composite_center_l2_error]
    type = ElementL2Difference
    variable = pulse
    other_variable = exact_center
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [maximum_center_error]
    type = ElementExtremeValue
    variable = absolute_center_error
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [patch_center_l2_error]
    type = ElementL2Difference
    variable = pulse
    other_variable = exact_center
    block = refined_patch
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Executioner]
  type = Transient
  system_names = transport_system
  scheme = bdf2
  dt = ${dt}
  end_time = ${end_time}
  l_tol = 1e-12
[]

[Outputs]
  csv = true
  exodus = false
  file_base = amr_smooth_pulse
  execute_on = 'INITIAL TIMESTEP_END'
[]
