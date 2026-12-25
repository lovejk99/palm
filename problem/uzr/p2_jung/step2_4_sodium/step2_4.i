# Step 2.4   DP-81, phase-dependent porosity and 5% sodium by default.
# The parameter sodium_target is a fraction, e.g. 0.25 for 25%.
# For a constant run, set phase_porosity=0 and fixed_porosity on BOTH inputs.
# scripts/run.py handles these settings, the matching initialization and output paths.
# KKS and kinetics are unchanged from Step 2.2.
!include inputs/parameters.i
Tref_value = 1010
interface_width = 5e-4
interface_energy = 0.5
phase_mobility = 2.5e-10
kappa_value = '${fparse 3 * interface_width * interface_energy}'
barrier_value = '${fparse 6 * interface_energy / interface_width}'
initial_file = results/initial_conditions.csv
end_time_value = 24537600
B_end_value = 0.036
!include inputs/heat_parameters.i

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
  [c]
  []
  [w]
  []
  [phi]
  []
  [c_alpha_beta]
  []
  [c_gamma]
  []
  [T]
  []
[]
[AuxVariables]
  [B]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[Functions]
  [burnup]
    type = ParsedFunction
    expression = '${B_end_value}*t/${end_time_value}'
  []
  [initial_c]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 1
    axis = x
  []
  [initial_phi]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 2
    axis = x
  []
  [initial_c_alpha_beta]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 3
    axis = x
  []
  [initial_c_gamma]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 4
    axis = x
  []
  [initial_w]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 5
    axis = x
  []
  [initial_T]
    type = PiecewiseLinear
    data_file = ${initial_file}
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 6
    axis = x
  []
[]
[ICs]
  [c]
    type = FunctionIC
    variable = c
    function = initial_c
  []
  [phi]
    type = FunctionIC
    variable = phi
    function = initial_phi
  []
  [c_alpha_beta]
    type = FunctionIC
    variable = c_alpha_beta
    function = initial_c_alpha_beta
  []
  [c_gamma]
    type = FunctionIC
    variable = c_gamma
    function = initial_c_gamma
  []
  [w]
    type = FunctionIC
    variable = w
    function = initial_w
  []
  [T]
    type = FunctionIC
    variable = T
    function = initial_T
  []
[]
[AuxKernels]
  [burnup]
    type = FunctionAux
    variable = B
    function = burnup
    execute_on = 'INITIAL TIMESTEP_BEGIN'
  []
[]
[BCs]
  [surface_temperature]
    type = DirichletBC
    variable = T
    boundary = right
    value = ${Ts_value}
  []
[]
# Natural zero solute and phase flux on both ends. Center heat-flux symmetry.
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
  [mass_time]
    type = ADCoupledTimeDerivative
    variable = w
    v = c
  []
  [chemical_flux]
    type = ADSplitCHWRes
    variable = w
    mob_name = M_c
  []
  [thermal_flux]
    type = ADThermalMigration
    variable = w
    T = T
    thermal_mobility = M_T
  []
  [chemical_potential]
    type = KKSSplitCHCRes
    variable = c
    ca = c_alpha_beta
    fa_name = f_alpha_beta
    args_a = T
    w = w
  []
  [phase_partition]
    type = KKSPhaseConcentration
    variable = c_gamma
    ca = c_alpha_beta
    c = c
    eta = phi
  []
  [equal_potentials]
    type = KKSPhaseChemicalPotential
    variable = c_alpha_beta
    cb = c_gamma
    fa_name = f_alpha_beta
    fb_name = f_gamma
    args_a = T
    args_b = T
  []
  [phase_time]
    type = TimeDerivative
    variable = phi
  []
  [phase_bulk_energy]
    type = KKSACBulkF
    variable = phi
    fa_name = f_alpha_beta
    fb_name = f_gamma
    coupled_variables = 'c_alpha_beta c_gamma T'
    w = ${barrier_value}
  []
  [phase_bulk_potential]
    type = KKSACBulkC
    variable = phi
    ca = c_alpha_beta
    cb = c_gamma
    fa_name = f_alpha_beta
    coupled_variables = T
  []
  [phase_interface]
    type = ACInterface
    variable = phi
    kappa_name = kappa_phi
    variable_L = false
  []
[]
[Materials]
  [alpha_beta_energy]
    type = DerivativeParsedMaterial
    property_name = f_alpha_beta
    coupled_variables = 'c_alpha_beta T'
    constant_names = 'R Vm'
    constant_expressions = '${R_value} ${Vm_value}'
    expression = 'G_U:=if(T<955,-8407.734+130.955151*T-26.9182*T*log(T)+1.25156e-3*T^2-4.42605e-6*T^3+38568/T,-22521.8+292.121093*T-48.66*T*log(T)); G_Zr:=-7827.595+125.64905*T-24.1618*T*log(T)-4.37791e-3*T^2+34971/T; ((1-c_alpha_beta)*G_U+c_alpha_beta*(G_Zr+38000)+R*T*((1-c_alpha_beta)*log(1-c_alpha_beta)+c_alpha_beta*log(c_alpha_beta))-7000*c_alpha_beta*(1-c_alpha_beta)+24*T-23500)/Vm'
    derivative_order = 2
    enable_jit = true
  []
  [gamma_energy]
    type = DerivativeParsedMaterial
    property_name = f_gamma
    coupled_variables = 'c_gamma T'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = 'G_U:=if(T<1049,-752.767+131.5381*T-27.5152*T*log(T)-8.35595e-3*T^2+9.67907e-7*T^3+204611/T,-4698.365+202.685635*T-38.2836*T*log(T)); G_Zr:=-525.539+124.9457*T-25.607406*T*log(T)-3.40084e-4*T^2-9.729e-9*T^3+25233/T-7.6143e-11*T^4; ((1-c_gamma)*G_U+c_gamma*G_Zr+R*Tref*((1-c_gamma)*log(1-c_gamma)+c_gamma*log(c_gamma))+c_gamma*(1-c_gamma)*(28369.0639-14.741714*Tref+4992.02639*(1-2*c_gamma)+2609.10711*(1-2*c_gamma)^2))/Vm'
    derivative_order = 2
    enable_jit = true
  []
  [switch]
    type = SwitchingFunctionMaterial
    h_order = HIGH
    eta = phi
  []
  [barrier]
    type = BarrierFunctionMaterial
    g_order = SIMPLE
    eta = phi
  []
  [interface_constants]
    type = GenericConstantMaterial
    prop_names = 'L kappa_phi'
    prop_values = '${phase_mobility} ${kappa_value}'
  []
[]

!include inputs/kinetics.i
!include inputs/heat_materials.i

[Dampers]
  [beta_log_domain]
    type = BoundingValueNodalDamper
    variable = c_alpha_beta
    min_value = 1e-14
    max_value = 0.99999999
  []
  [gamma_log_domain]
    type = BoundingValueNodalDamper
    variable = c_gamma
    min_value = 1e-14
    max_value = 0.99999999
  []
[]
[Postprocessors]
  [center_T]
    type = PointValue
    variable = T
    point = '0 0 0'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [center_c]
    type = PointValue
    variable = c
    point = '0 0 0'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [burnup]
    type = ElementAverageValue
    variable = B
    execute_on = 'INITIAL TIMESTEP_END'
  []
  # Area means of the compiled heat properties at the same quadrature points.
  [mean_porosity]
    type = ADElementAverageMaterialProperty
    mat_prop = porosity
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_P_Na]
    type = ADElementAverageMaterialProperty
    mat_prop = P_Na
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_k_Na]
    type = ADElementAverageMaterialProperty
    mat_prop = k_Na
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_P_c]
    type = ADElementAverageMaterialProperty
    mat_prop = P_c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_k0]
    type = ADElementAverageMaterialProperty
    mat_prop = k0
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_k]
    type = ADElementAverageMaterialProperty
    mat_prop = k
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mean_reduction]
    type = ADElementAverageMaterialProperty
    mat_prop = reduction
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [linear_power]
    type = ADElementIntegralMaterialProperty
    mat_prop = qdot
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [outward_power]
    type = ADSideDiffusiveFluxIntegral
    variable = T
    diffusivity = k
    boundary = right
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [T_min]
    type = NodalExtremeValue
    variable = T
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [T_max]
    type = NodalExtremeValue
    variable = T
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [mass]
    type = ElementIntegralVariablePostprocessor
    variable = c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_min]
    type = NodalExtremeValue
    variable = c
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_max]
    type = NodalExtremeValue
    variable = c
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [phi_min]
    type = NodalExtremeValue
    variable = phi
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [phi_max]
    type = NodalExtremeValue
    variable = phi
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[VectorPostprocessors]
  [profile]
    type = NodalValueSampler
    variable = 'c w phi c_alpha_beta c_gamma T'
    sort_by = x
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[Preconditioning]
  [full]
    type = SMP
    full = true
  []
[]
[Executioner]
  type = Transient
  scheme = bdf2
  solve_type = NEWTON
  # KKS constraints give zero diagonal blocks; use pivoting in MUMPS LU.
  petsc_options_iname = '-pc_type -pc_factor_mat_solver_type -snes_linesearch_maxstep'
  petsc_options_value = 'lu mumps 1e20'
  automatic_scaling = true
  off_diagonals_in_auto_scaling = true
  compute_scaling_once = false
  line_search = bt
  nl_max_its = 40
  nl_rel_tol = 1e-9
  nl_abs_tol = 1e-11
  end_time = ${end_time_value}
  dtmin = 1e-6
  dtmax = 100000
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 10
    growth_factor = 1.3
    cutback_factor = 0.5
    optimal_iterations = 8
  []
[]
[Outputs]
  file_base = results/sodium
  print_linear_residuals = false
  [csv]
    type = CSV
    precision = 16
    execute_on = 'INITIAL TIMESTEP_END FINAL'
    execute_vector_postprocessors_on = 'INITIAL TIMESTEP_END'
    sync_times = '6816000 10224000 24537600'
  []
  [exodus]
    type = Exodus
    execute_on = 'INITIAL FINAL'
  []
[]
