# Frozen composition. The B=0 solution initializes the coupled calculation.
!include heat_parameters.i
B_value = 0
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1000
  xmin = 0
  xmax = ${radius_value}
  coord_type = RZ
  rz_coord_axis = Y
[]
[Variables]
  [T]
  []
[]
[Functions]
  [linear_guess]
    type = ParsedFunction
    expression = '${Ts_value}+90*(1-x/${radius_value})'
  []
[]
[ICs]
  [initial_T]
    type = FunctionIC
    variable = T
    function = linear_guess
  []
[]
[AuxVariables]
  [c]
    initial_condition = 0.23
  []
  [B]
    family = MONOMIAL
    order = CONSTANT
    initial_condition = ${B_value}
  []
[]
!include heat_materials.i
[Kernels]
  [conduction]
    type = ADHeatConduction
    variable = T
    thermal_conductivity = k
  []
  [source]
    type = ADMatHeatSource
    variable = T
    material_property = qdot
  []
[]
[BCs]
  [surface]
    type = DirichletBC
    variable = T
    boundary = right
    value = ${Ts_value}
  []
[]
[Postprocessors]
  [center_T]
    type = PointValue
    variable = T
    point = '0 0 0'
  []
  [outward_power]
    type = ADSideDiffusiveFluxIntegral
    variable = T
    diffusivity = k
    boundary = right
  []
  [linear_power]
    type = ADElementIntegralMaterialProperty
    mat_prop = qdot
  []
[]
[VectorPostprocessors]
  [profile]
    type = NodalValueSampler
    variable = T
    sort_by = x
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-10
  nl_abs_tol = 3e-6
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'
[]
[Outputs]
  file_base = results/heat_checks/fresh
  print_linear_residuals = false
  [csv]
    type = CSV
    precision = 16
  []
[]
