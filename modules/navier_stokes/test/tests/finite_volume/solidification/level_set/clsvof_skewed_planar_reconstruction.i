Nx = 10
interface_x = 0.463
interface_width = ${fparse 1.0 / Nx}

[Mesh]
  [base]
    type = GeneratedMeshGenerator
    dim = 2
    nx = ${Nx}
    ny = ${Nx}
    xmin = 0
    xmax = 1
    ymin = 0
    ymax = 1
  []
  [skew]
    type = ParsedNodeTransformGenerator
    input = base
    x_function = 'x + 0.2 * y'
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
  [exact_level_set]
    type = ParsedFunction
    expression = '${interface_x} - x'
  []
  [distorted_level_set]
    type = ParsedFunction
    expression = '2 * (${interface_x} - x)'
  []
[]

[ICs]
  [level_set]
    type = FunctionIC
    variable = level_set_phi
    function = distorted_level_set
  []
[]

[FVICs]
  [alpha]
    type = FVLevelSetPLICVolumeFractionIC
    variable = alpha
    level_set_function = exact_level_set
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
    expression = 'abs(vof_volume - 0.363)'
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
  file_base = clsvof_skewed_planar_reconstruction
  execute_on = 'INITIAL TIMESTEP_END'
[]
