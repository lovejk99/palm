# Step 1.5: Hirschhorn 2019 simplified KKS in a fixed Fig. 3 T(r).
# SI units, radial RZ geometry; no thermal migration or heat-conduction solve.
# T is an AuxVariable initialized from the digitized profile and held fixed.
# All mobility modifiers = 1; the simplified-energy chemical factor is 1/5.
Vm_value = 1.249e-5
R_value = 8.31446261815324
Tref_value = 1010
interface_width = 5e-4
interface_energy = 0.5
phase_mobility = 2.5e-10
kappa_value = '${fparse 3 * interface_width * interface_energy}'
barrier_value = '${fparse 6 * interface_energy / interface_width}'
initial_file = results/initial_conditions.csv

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1000
  xmin = 0
  xmax = 0.002170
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
[]
[AuxVariables]
  [T]
  []
[]
[Functions]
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
# Natural zero-flux conditions at both ends.
[Kernels]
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
  [chemical_potential]
    type = KKSSplitCHCRes
    variable = c
    ca = c_alpha_beta
    fa_name = f_alpha_beta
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
    expression = 'G_U:=-752.767+131.5381*T-27.5152*T*log(T)-8.35595e-3*T^2+9.67907e-7*T^3+204611/T; G_Zr:=-525.539+124.9457*T-25.607406*T*log(T)-3.40084e-4*T^2-9.729e-9*T^3+25233/T-7.6143e-11*T^4; ((1-c_gamma)*G_U+c_gamma*G_Zr+R*Tref*((1-c_gamma)*log(1-c_gamma)+c_gamma*log(c_gamma))+c_gamma*(1-c_gamma)*(28369.0639-14.741714*Tref+4992.02639*(1-2*c_gamma)+2609.10711*(1-2*c_gamma)^2))/Vm'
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
  [chemical_mobility]
    type = ADParsedMaterial
    property_name = M_c
    coupled_variables = 'c_alpha_beta c_gamma phi T'
    material_property_names = M_li_gamma
    constant_names = 'R Vm'
    constant_expressions = '${R_value} ${Vm_value}'
    expression = 'h:=phi^3*(6*phi^2-15*phi+10); hab:=0.5*(1+tanh((T-935.15)/2)); M_alpha:=c_alpha_beta*Vm/(R*T)*2e-7*exp(-170000/(R*T)); M_beta:=c_alpha_beta*Vm/(R*T)*5.7e-5*exp(-180000/(R*T)); ((1-h)*((1-hab)*M_alpha+hab*M_beta)+h*M_li_gamma)/5'
    enable_jit = true
  []
  [Q_U_gamma]
    type = ADParsedMaterial
    property_name = Q_U_gamma
    coupled_variables = 'c_gamma T'
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'q_U_host:=-107943.2-135.2*T; q_Zr_host:=R*T*log(3.6e-5*exp(-242400/(R*T))+5.3e-10*exp(-82300/(R*T))); x:=1-2*c_gamma; (1-c_gamma)*q_U_host+c_gamma*q_Zr_host+c_gamma*(1-c_gamma)*(-23537.87-54.27*T+(312070.48-176.99*T)*x+(-252306.31+187.94*T)*x^2+6979.57*x^3)'
    enable_jit = true
  []
  [Q_Zr_gamma]
    type = ADParsedMaterial
    property_name = Q_Zr_gamma
    coupled_variables = 'c_gamma T'
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'q_U_host:=-68383.1-206.3*T; q_Zr_host:=R*T*log(3.2e-7*exp(-167746/(R*T))+1.14e-10*exp(-73741/(R*T))); x:=1-2*c_gamma; (1-c_gamma)*q_U_host+c_gamma*q_Zr_host+c_gamma*(1-c_gamma)*(-277639.59+166*T+(-81672.40+23.04*T)*x+(-42148.42+36.49*T)*x^2+735973.01*x^3)'
    enable_jit = true
  []
  [beta_U_gamma]
    type = ADParsedMaterial
    property_name = beta_U_gamma
    coupled_variables = T
    material_property_names = Q_U_gamma
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'exp(Q_U_gamma/(R*T))/(R*T)'
    enable_jit = true
  []
  [beta_Zr_gamma]
    type = ADParsedMaterial
    property_name = beta_Zr_gamma
    coupled_variables = T
    material_property_names = Q_Zr_gamma
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'exp(Q_Zr_gamma/(R*T))/(R*T)'
    enable_jit = true
  []
  [M_li_gamma]
    type = ADParsedMaterial
    property_name = M_li_gamma
    coupled_variables = 'c_gamma T'
    material_property_names = 'beta_U_gamma beta_Zr_gamma'
    constant_names = Vm
    constant_expressions = '${Vm_value}'
    expression = 'Vm*c_gamma*(1-c_gamma)*(c_gamma*beta_U_gamma+(1-c_gamma)*beta_Zr_gamma)'
    enable_jit = true
  []
[]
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
    execute_on = FINAL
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
  end_time = 24537600
  dtmin = 1e-6
  dtmax = 100000
  [TimeStepper]
    type = IterationAdaptiveDT
    # A 10-s implicit first step avoids consistent-mass startup overshoot
    # at the endpoint of the local-equilibrium phase profile.
    dt = 10
    growth_factor = 1.3
    cutback_factor = 0.5
    optimal_iterations = 8
  []
[]
[Outputs]
  file_base = results/prescribed_T
  print_linear_residuals = false
  [csv]
    type = CSV
    precision = 16
    execute_on = 'INITIAL TIMESTEP_END FINAL'
    execute_vector_postprocessors_on = FINAL
  []
  [exodus]
    type = Exodus
    execute_on = 'INITIAL FINAL'
  []
[]
