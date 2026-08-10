Nx = 16
h = ${fparse 1.0 / Nx}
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
  [exact_level_set]
    type = ParsedFunction
    expression = '0.25 - sqrt((x - 0.5)^2 + (y - 0.5)^2)'
  []
[]

[ICs]
  [level_set]
    type = FunctionIC
    variable = level_set_phi
    function = exact_level_set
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

[Adaptivity]
  marker = interface_band
  max_h_level = 1
  cycles_per_step = 1
  [Markers]
    [interface_band]
      type = LevelSetInterfaceMarker
      level_set_variable = level_set_phi
      refine_band_cells = 2
      coarsen_band_cells = 5
      conservative_interface_width = ${interface_width}
      level_set_corrector = clsvof_correction
      coupled_volume_fraction_variable = alpha
    []
  []
[]

[Postprocessors]
  [active_elements]
    type = NumElements
    execute_on = 'INITIAL TIMESTEP_END'
  []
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
  [vof_volume_relative_change]
    type = ChangeOverTimePostprocessor
    postprocessor = vof_volume
    change_with_respect_to_initial = true
    compute_relative_change = true
    take_absolute_value = true
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[Executioner]
  type = Transient
  system_names = 'alpha_system level_set_system'
  dt = 0.01
  num_steps = 2
[]

[Outputs]
  csv = true
  exodus = false
  file_base = clsvof_adaptive_circle
  execute_on = 'INITIAL TIMESTEP_END'
[]
