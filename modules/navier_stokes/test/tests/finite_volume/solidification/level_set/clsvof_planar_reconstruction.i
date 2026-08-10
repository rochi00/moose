Nx = 10
h = ${fparse 1.0 / Nx}
interface_x = 0.463
interface_width = ${h}

[Mesh]
  [mesh]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${Nx}
    ny = ${Nx}
    xmin = 0
    xmax = 1
    ymin = 0
    ymax = 1
  []
[]

[Problem]
  linear_sys_names = 'alpha_system level_set_system'
  solve = false
[]

[Variables]
  [alpha]
    type = MooseLinearVariableFVReal
    solver_sys = alpha_system
  []
  [level_set_phi]
    type = MooseLinearVariableFVReal
    solver_sys = level_set_system
  []
[]

[Functions]
  [cell_average_alpha]
    type = ParsedFunction
    expression = 'min(max((${interface_x} - (x - 0.5 * ${h})) / ${h}, 0), 1)'
  []
  [distorted_level_set]
    type = ParsedFunction
    expression = '2 * (${interface_x} - x)'
  []
  [exact_level_set]
    type = ParsedFunction
    expression = '${interface_x} - x'
  []
[]

[ICs]
  [alpha]
    type = FunctionIC
    variable = alpha
    function = cell_average_alpha
  []
  [level_set]
    type = FunctionIC
    variable = level_set_phi
    function = distorted_level_set
  []
[]

[FunctorMaterials]
  [constants]
    type = GenericFunctorMaterial
    prop_names = 'material_density zero_flux'
    prop_values = '1 0'
  []
  [level_set_indicator]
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

[UserObjects]
  [clsvof_correction]
    type = MassConservedLevelSetCorrector
    level_set_variable = level_set_phi
    material_fraction = alpha_from_phi
    material_density = material_density
    volumetric_face_flux = zero_flux
    coupled_volume_fraction = alpha
    interface_width = ${interface_width}
    redistance_iterations = 10
    report = true
    execute_on = TIMESTEP_BEGIN
  []
[]

[Postprocessors]
  [level_set_l2_error]
    type = ElementL2FunctorError
    approximate = level_set_phi
    exact = exact_level_set
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [vof_volume]
    type = ElementIntegralFunctorPostprocessor
    functor = alpha
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [vof_volume_error]
    type = ParsedPostprocessor
    pp_names = vof_volume
    expression = 'abs(vof_volume - ${interface_x})'
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Executioner]
  type = Transient
  system_names = 'alpha_system level_set_system'
  dt = 0.01
  num_steps = 1
[]

[Outputs]
  csv = true
  file_base = clsvof_planar_reconstruction
  execute_on = 'INITIAL TIMESTEP_END'
[]
