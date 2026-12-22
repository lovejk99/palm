# Li 2010 Fig. 5b: Zr / U-13 at.% Zr, 1223 K, 120 h.
# SI units: x in m, t in s, f and w in J/m^3, M_c_gamma in m^5/(J s).
# Original Quaini gamma free energy (Step 1.1), Li mobilities (Step 1.2).
# No thermal flux, gradient energy, multiphase factor 1/5 or fitted modifiers.
T_value = 1223
R_value = 8.31446261815324
Vm_value = 1.249e-5

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1000
  xmin = -0.001
  xmax = 0.001
[]
[Variables]
  [c_gamma]
    order = FIRST
    family = LAGRANGE
  []
  [w]
    order = FIRST
    family = LAGRANGE
  []
[]
[AuxVariables]
  [T]
    initial_condition = ${T_value}
  []
[]
[ICs]
  [composition]
    type = FunctionIC
    variable = c_gamma
    function = '0.13+(0.999-0.13)*(1-tanh(x/2e-6))/2'
  []
[]
# Natural no-flux boundaries; no Dirichlet constraints on composition.
[Kernels]
  [mass_time]
    type = ADCoupledTimeDerivative
    variable = w
    v = c_gamma
  []
  [chemical_flux]
    type = ADSplitCHWRes
    variable = w
    mob_name = M_c_gamma
  []
  [chemical_potential]
    type = ADSplitCHParsed
    variable = c_gamma
    w = w
    f_name = f_original_gamma
    kappa_name = kappa_c
    coupled_variables = T
  []
[]
[Materials]
  [original_gamma]
    # Same local-T energy as Step 1.1; AD derivatives for ADSplitCHParsed.
    type = ADDerivativeParsedMaterial
    property_name = f_original_gamma
    coupled_variables = 'c_gamma T'
    constant_names = 'R Vm'
    constant_expressions = '${R_value} ${Vm_value}'
    expression = 'G_U:=-4698.365+202.685635*T-38.2836*T*log(T); G_Zr:=-525.539+124.9457*T-25.607406*T*log(T)-3.40084e-4*T^2-9.729e-9*T^3+25233/T-7.6143e-11*T^4; ((1-c_gamma)*G_U+c_gamma*G_Zr+R*T*((1-c_gamma)*log(1-c_gamma)+c_gamma*log(c_gamma))+c_gamma*(1-c_gamma)*(28369.0639-14.741714*T+4992.02639*(1-2*c_gamma)+2609.10711*(1-2*c_gamma)^2))/Vm'
    derivative_order = 2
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
  [M_c_gamma]
    type = ADParsedMaterial
    property_name = M_c_gamma
    coupled_variables = 'c_gamma T'
    material_property_names = 'beta_U_gamma beta_Zr_gamma'
    constant_names = Vm
    constant_expressions = '${Vm_value}'
    expression = 'Vm*c_gamma*(1-c_gamma)*(c_gamma*beta_U_gamma+(1-c_gamma)*beta_Zr_gamma)'
    enable_jit = true
  []
  [constants]
    type = ADGenericConstantMaterial
    prop_names = kappa_c
    prop_values = 0
  []
[]
[Dampers]
  [physical_composition]
    # Limit Newton updates to the logarithm's domain; do not clip the solution.
    type = BoundingValueNodalDamper
    variable = c_gamma
    min_value = 1e-8
    max_value = 0.99999999
  []
[]
[Postprocessors]
  [mass]
    type = ElementIntegralVariablePostprocessor
    variable = c_gamma
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_min]
    type = NodalExtremeValue
    variable = c_gamma
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_max]
    type = NodalExtremeValue
    variable = c_gamma
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]
[VectorPostprocessors]
  [profile]
    type = NodalValueSampler
    variable = 'c_gamma w'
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
  # SI chemical potentials are ~1e9 J/m^3. PETSc's default maximum Newton
  # step of 1e8 would truncate the initial update of the entire w vector.
  petsc_options_iname = '-pc_type -snes_linesearch_maxstep'
  petsc_options_value = 'lu 1e20'
  automatic_scaling = true
  off_diagonals_in_auto_scaling = true
  compute_scaling_once = false
  line_search = bt
  nl_max_its = 30
  nl_rel_tol = 1e-9
  nl_abs_tol = 1e-11
  end_time = 432000
  dtmax = 1800
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.1
    growth_factor = 1.3
    cutback_factor = 0.5
    optimal_iterations = 8
  []
[]
[Outputs]
  file_base = results/gamma_couple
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
