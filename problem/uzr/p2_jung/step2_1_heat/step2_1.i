# Step 2.1   DP-81 at 3.6 at.% burnup, Jung et al. (2025), Fig. 5b,c
# The standalone defaults solve the black Baseline. scripts/run.py selects
# the other conductivity tables and meshes with command-line overrides.
radius_value = 0.00217       # m
Ts_value = 900               # K
power_value = 24000          # W/m, before burnup reduction
B_value = 0.036
qdot_value = '${fparse power_value * (1 - B_value) / (pi * radius_value^2)}'
conductivity_file = results/conductivity.csv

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
    family = LAGRANGE
    order = FIRST
    initial_condition = ${Ts_value}    # Newton starting value
  []
[]

[Functions]
  # The two input columns are radius in metres and k in W/(m K).
  [prescribed_k]
    type = PiecewiseLinear
    data_file = ${conductivity_file}
    format = columns
    axis = x
  []
[]

[Materials]
  [conductivity]
    type = ADGenericFunctionMaterial
    prop_names = 'k'
    prop_values = 'prescribed_k'
  []
  [heat_source]
    type = ADGenericConstantMaterial
    prop_names = 'qdot'
    prop_values = '${qdot_value}'
  []
[]

[Kernels]
  [heat_conduction]
    type = ADHeatConduction
    variable = T
    thermal_conductivity = k
  []
  [heat_generation]
    type = ADMatHeatSource
    variable = T
    material_property = qdot
  []
[]

[BCs]
  # Center symmetry is the natural zero-flux condition at x = 0.
  [surface_temperature]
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
  # RZ integrals already contain the circumference factor 2 pi r.
  [linear_power]
    type = ADElementIntegralMaterialProperty
    mat_prop = qdot
  []
  [outward_power]
    type = ADSideDiffusiveFluxIntegral
    variable = T
    diffusivity = k
    boundary = right
  []
[]

[VectorPostprocessors]
  [profile]
    type = NodalValueSampler
    variable = T
    sort_by = x
    execute_on = 'TIMESTEP_END'
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-8
  nl_abs_tol = 1e-6
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type'
  petsc_options_value = 'lu mumps'
  [Quadrature]
    order = SEVENTH
  []
[]

[Outputs]
  file_base = results/heat
  print_linear_residuals = false
  exodus = true
  [csv]
    type = CSV
    precision = 16
  []
[]
