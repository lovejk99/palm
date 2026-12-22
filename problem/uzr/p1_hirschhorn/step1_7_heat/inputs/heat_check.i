# Heat-only tests share EXACTLY the PDE's heat materials.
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
    initial_condition = ${Ts_value}
  []
[]
[AuxVariables]
  [c]
    initial_condition = 0.22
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
  nl_rel_tol = 1e-9
  nl_abs_tol = 1e-6
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'
[]
[Outputs]
  file_base = results/heat_checks/frozen
  print_linear_residuals = false
  [csv]
    type = CSV
    precision = 16
  []
[]
