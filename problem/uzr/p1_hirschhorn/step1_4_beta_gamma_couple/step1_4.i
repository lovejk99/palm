# Hirschhorn 2020: beta / gamma, 750 C, 16.5 h. SI units throughout.
# Quaini thermodynamics with L_beta = 21500 J/mol, Vm = 1.309e-5 m^3/mol.
# Published fitted mobilities; use_li_gamma=1 selects the Fig. 7 DICTRA-gamma case.
T_value = 1023.15
Vm_value = 1.309e-5
R_value = 8.31446261815324
Lbeta_value = 21500
use_li_gamma = 0

# Hirschhorn Eq. 14 initial profile (position in m, Zr atom fractions).
interface_center = 339e-6
c_left = 1e-8
c_right = 0.186
interface_width = 1e-5
interface_energy = 1
interface_shape = 2.94
kappa_value = '${fparse 3 * interface_width * interface_energy / interface_shape}'
barrier_value = '${fparse 6 * interface_shape * interface_energy / interface_width}'

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1000
  xmin = -0.000161
  xmax = 0.000839
[]

[Variables]
  [c]
  []
  [w]
  []
  [phi]
  []
  [c_beta]
  []
  [c_gamma]
  []
[]

[AuxVariables]
  [T]
    initial_condition = ${T_value}
  []
[]

[Functions]
  # Analytic profiles for the initial phase and total Zr fraction.
  [initial_phi]
    type = ParsedFunction
    symbol_names = 'x0 width shape'
    symbol_values = '${interface_center} ${interface_width} ${interface_shape}'
    expression = '0.5*(1 + tanh((x-x0)/(width/shape)))'
  []

  [initial_c]
    type = ParsedFunction
    symbol_names = 'phase left_c right_c'
    symbol_values = 'initial_phi ${c_left} ${c_right}'
    expression = 'left_c + (right_c-left_c)*phase'
  []

  # The remaining three profiles come from the local KKS partition.
  [initial_beta]
    type = PiecewiseLinear
    data_file = results/initial_conditions.csv
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 3
    axis = x
  []

  [initial_gamma]
    type = PiecewiseLinear
    data_file = results/initial_conditions.csv
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 4
    axis = x
  []

  [initial_w]
    type = PiecewiseLinear
    data_file = results/initial_conditions.csv
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 5
    axis = x
  []
[]

[ICs]
  [composition]
    type = FunctionIC
    variable = c
    function = initial_c
  []
  [phase]
    type = FunctionIC
    variable = phi
    function = initial_phi
  []
  [beta_composition]
    type = FunctionIC
    variable = c_beta
    function = initial_beta
  []
  [gamma_composition]
    type = FunctionIC
    variable = c_gamma
    function = initial_gamma
  []
  [potential]
    type = FunctionIC
    variable = w
    function = initial_w
  []
[]
# Natural zero-flux conditions at both ends.
[Kernels]
  # Split Cahn-Hilliard, c row: df_beta/dc_beta - w = 0.
  [c_res]
    type = KKSSplitCHCRes
    variable = c
    ca = c_beta
    fa_name = f_beta
    w = w
  []

  # Split Cahn-Hilliard, w row: dc/dt + div(J) = 0, J = -M_c grad(w).
  [w_res]
    type = ADSplitCHWRes
    variable = w
    mob_name = M_c
  []

  [time]
    type = ADCoupledTimeDerivative
    variable = w
    v = c
  []

  # KKS constraints: reconstruct total c and equate the phase potentials.
  [phase_partition]
    type = KKSPhaseConcentration
    variable = c_gamma
    ca = c_beta
    c = c
    eta = phi
    h_name = h
  []

  [equal_potentials]
    type = KKSPhaseChemicalPotential
    variable = c_beta
    cb = c_gamma
    fa_name = f_beta
    fb_name = f_gamma
  []

  # Allen-Cahn, phi row: time derivative + bulk driving forces + interface term.
  [phase_time]
    type = TimeDerivative
    variable = phi
  []

  [phase_bulk_energy]
    type = KKSACBulkF
    variable = phi
    fa_name = f_beta
    fb_name = f_gamma
    coupled_variables = 'c_beta c_gamma'
    w = ${barrier_value}
    h_name = h
    g_name = g
    mob_name = L
  []

  [phase_bulk_potential]
    type = KKSACBulkC
    variable = phi
    ca = c_beta
    cb = c_gamma
    fa_name = f_beta
    h_name = h
    mob_name = L
  []

  [phase_interface]
    type = ACInterface
    variable = phi
    kappa_name = kappa_phi
    variable_L = false
    mob_name = L
  []
[]

[Materials]
  # Phase free energies and their derivatives for the KKS equations.
  [beta_energy]
    # SGTE beta-U high branch, valid at this case's fixed 1023.15 K.
    type = DerivativeParsedMaterial
    property_name = f_beta
    coupled_variables = c_beta
    constant_names = 'T R Vm Lbeta'
    constant_expressions = '${T_value} ${R_value} ${Vm_value} ${Lbeta_value}'
    expression = 'G_U:=-14327.309+244.16802*T-42.9278*T*log(T);
                  G_Zr:=-7827.595+125.64905*T-24.1618*T*log(T)-4.37791e-3*T^2+34971/T;
                  ((1-c_beta)*G_U+c_beta*(G_Zr+3400)+R*T*((1-c_beta)*log(1-c_beta)+c_beta*log(c_beta))+Lbeta*c_beta*(1-c_beta))/Vm'
    derivative_order = 2
    enable_jit = true
  []

  [gamma_energy]
    # SGTE gamma-U LOW branch below 1049 K, unlike Step 1.3 at 1223 K.
    type = DerivativeParsedMaterial
    property_name = f_gamma
    coupled_variables = c_gamma
    constant_names = 'T R Vm'
    constant_expressions = '${T_value} ${R_value} ${Vm_value}'
    expression = 'G_U:=-752.767+131.5381*T-27.5152*T*log(T)-8.35595e-3*T^2+9.67907e-7*T^3+204611/T;
                  G_Zr:=-525.539+124.9457*T-25.607406*T*log(T)-3.40084e-4*T^2-9.729e-9*T^3+25233/T-7.6143e-11*T^4;
                  ((1-c_gamma)*G_U+c_gamma*G_Zr+R*T*((1-c_gamma)*log(1-c_gamma)+c_gamma*log(c_gamma))+c_gamma*(1-c_gamma)*(28369.0639-14.741714*T+4992.02639*(1-2*c_gamma)+2609.10711*(1-2*c_gamma)^2))/Vm'
    derivative_order = 2
    enable_jit = true
  []

  # Phase weights, barrier and interface kinetics.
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
    prop_values = '1e-9 ${kappa_value}'
  []

  # Alternative gamma mobility (Li): species parameters -> atomic mobilities -> M_li_gamma.
  [Q_U_gamma]
    type = ADParsedMaterial
    property_name = Q_U_gamma
    coupled_variables = 'c_gamma T'
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'q_U_host:=-107943.2-135.2*T;
                  q_Zr_host:=R*T*log(3.6e-5*exp(-242400/(R*T))+5.3e-10*exp(-82300/(R*T)));
                  x:=1-2*c_gamma;
                  (1-c_gamma)*q_U_host+c_gamma*q_Zr_host+c_gamma*(1-c_gamma)*(-23537.87-54.27*T+(312070.48-176.99*T)*x+(-252306.31+187.94*T)*x^2+6979.57*x^3)'
    enable_jit = true
  []

  [Q_Zr_gamma]
    type = ADParsedMaterial
    property_name = Q_Zr_gamma
    coupled_variables = 'c_gamma T'
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'q_U_host:=-68383.1-206.3*T;
                  q_Zr_host:=R*T*log(3.2e-7*exp(-167746/(R*T))+1.14e-10*exp(-73741/(R*T)));
                  x:=1-2*c_gamma;
                  (1-c_gamma)*q_U_host+c_gamma*q_Zr_host+c_gamma*(1-c_gamma)*(-277639.59+166*T+(-81672.40+23.04*T)*x+(-42148.42+36.49*T)*x^2+735973.01*x^3)'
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

  # Transport coefficient used by w_res. use_li_gamma selects the gamma contribution.
  [chemical_mobility]
    type = ADParsedMaterial
    property_name = M_c
    coupled_variables = 'c_beta c_gamma phi'
    material_property_names = M_li_gamma
    constant_names = use_li
    constant_expressions = '${use_li_gamma}'
    expression = 'h:=phi^3*(6*phi^2-15*phi+10);
                  M_beta:=c_beta*(1-c_beta)*(8e-19*c_beta^2+1e-23);
                  M_gamma:=c_gamma*(1-c_gamma)*(0.11*(0.186-c_gamma)^24+1e-22);
                  (1-h)*M_beta+h*((1-use_li)*M_gamma+use_li*M_li_gamma)'
    enable_jit = true
  []
[]

[Dampers]
  [beta_log_domain]
    type = BoundingValueNodalDamper
    variable = c_beta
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
    variable = 'c w phi c_beta c_gamma'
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
  end_time = 59400
  dtmin = 1e-6
  dtmax = 6000
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 1
    growth_factor = 1.3
    cutback_factor = 0.5
    optimal_iterations = 8
  []
[]

[Outputs]
  file_base = results/beta_gamma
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
