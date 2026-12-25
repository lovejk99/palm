# Direct inspection of the Step 2.2 heat materials. No equations or time stepping.
!include heat_parameters.i
c_value = 0.23
delta_T = 0
B_value = 0.036
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
  xmax = ${radius_value}
  coord_type = RZ
  rz_coord_axis = Y
[]
[Problem]
  solve = false
[]
[AuxVariables]
  [c]
    initial_condition = ${c_value}
  []
  [T]
    initial_condition = '${fparse Ts_value + delta_T}'
  []
  [B]
    family = MONOMIAL
    order = CONSTANT
    initial_condition = ${B_value}
  []
[]
!include heat_materials.i
[Postprocessors]
  [conductivity_W_m_K]
    type = ADElementAverageMaterialProperty
    mat_prop = k
    execute_on = INITIAL
  []
  [power_W_m]
    type = ADElementIntegralMaterialProperty
    mat_prop = qdot
    execute_on = INITIAL
  []
  [burnup]
    type = ElementAverageValue
    variable = B
    execute_on = INITIAL
  []
[]
[VectorPostprocessors]
  [profile]
    type = NodalValueSampler
    variable = 'c T'
    sort_by = x
    execute_on = INITIAL
  []
[]
[Executioner]
  type = Steady
[]
[Outputs]
  file_base = results/review/materials/probe
  [csv]
    type = CSV
    execute_on = INITIAL
    precision = 16
  []
[]
