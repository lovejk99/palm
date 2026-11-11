# Step 1.2: gamma diffusion coefficients and their PALM mobility conversion.
# One element, solve=false: evaluate material values, no diffusion simulation.
# Li 2010 Eqs. 1-3 and Table 2; Hirschhorn 2019 Eq. 15;
# Mohanty 2011 Eq. 3 bracket/sign, converted to Plan.md molar units.
# c_gamma = Zr atom fraction, T = K. All published optimization modifiers are 1.
# The factor 1/5 belongs to the later simplified multiphase model, not this input.
# Primary outputs: D_U_star_gamma, D_Zr_star_gamma, and M_c_gamma.
# M_T_gamma is retained only as a Step 1.6 preview; no chemical property uses it.
# ReadMe.md contains the original Table 2, source relationships, and D* vs D_tilde.
c_gamma_value = 0.22
T_value = 1100
R_value = 8.31446261815324
Vm_value = 1.249e-5
Q_U_heat_value = 15060
Q_Zr_heat_value = -105400

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]
[Problem]
  solve = false
[]
[AuxVariables]
  [c_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [T]
    family = MONOMIAL
    order = CONSTANT
  []
  [beta_U_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [beta_Zr_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_c_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_T_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [D_U_star_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [D_Zr_star_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[ICs]
  [composition]
    type = ConstantIC
    variable = c_gamma
    value = ${c_gamma_value}
  []
  [temperature]
    type = ConstantIC
    variable = T
    value = ${T_value}
  []
[]
[Materials]
  # Li Q parameters (J/mol) include activation and prefactor terms.
  # In the U-Zr binary, x_U - x_Zr = 1 - 2*c_gamma.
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
  # Atomic mobilities: m^2 mol/(J s).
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
  # Chemical mobility: m^5/(J s), for free-energy density in J/m^3.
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
  # Separate Step 1.6 preview, not required for isothermal diffusion.
  # Thermal mobility: m^2/s. Positive M_T_gamma drives Zr toward the hot side.
  # This is the plan's Mohanty subtraction form, with rounded molar heats.
  [M_T_gamma]
    type = ADParsedMaterial
    property_name = M_T_gamma
    coupled_variables = 'c_gamma T'
    material_property_names = 'beta_U_gamma beta_Zr_gamma'
    constant_names = 'Q_U_heat Q_Zr_heat'
    constant_expressions = '${Q_U_heat_value} ${Q_Zr_heat_value}'
    expression = 'c_gamma*(1-c_gamma)*(beta_U_gamma*Q_U_heat-beta_Zr_gamma*Q_Zr_heat)'
    enable_jit = true
  []
  # Tracer diffusivities: m^2/s. These are not the alloy interdiffusivity.
  [D_U_star_gamma]
    type = ADParsedMaterial
    property_name = D_U_star_gamma
    coupled_variables = T
    material_property_names = beta_U_gamma
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'R*T*beta_U_gamma'
    enable_jit = true
  []
  [D_Zr_star_gamma]
    type = ADParsedMaterial
    property_name = D_Zr_star_gamma
    coupled_variables = T
    material_property_names = beta_Zr_gamma
    constant_names = R
    constant_expressions = '${R_value}'
    expression = 'R*T*beta_Zr_gamma'
    enable_jit = true
  []
[]
# Output conversion only; later kernels must use AD properties directly.
[AuxKernels]
  [beta_U_gamma]
    type = ADMaterialRealAux
    variable = beta_U_gamma
    property = beta_U_gamma
    execute_on = INITIAL
  []
  [beta_Zr_gamma]
    type = ADMaterialRealAux
    variable = beta_Zr_gamma
    property = beta_Zr_gamma
    execute_on = INITIAL
  []
  [M_c_gamma]
    type = ADMaterialRealAux
    variable = M_c_gamma
    property = M_c_gamma
    execute_on = INITIAL
  []
  [M_T_gamma]
    type = ADMaterialRealAux
    variable = M_T_gamma
    property = M_T_gamma
    execute_on = INITIAL
  []
  [D_U_star_gamma]
    type = ADMaterialRealAux
    variable = D_U_star_gamma
    property = D_U_star_gamma
    execute_on = INITIAL
  []
  [D_Zr_star_gamma]
    type = ADMaterialRealAux
    variable = D_Zr_star_gamma
    property = D_Zr_star_gamma
    execute_on = INITIAL
  []
[]
[VectorPostprocessors]
  [values]
    type = ElementValueSampler
    variable = 'c_gamma T beta_U_gamma beta_Zr_gamma M_c_gamma M_T_gamma D_U_star_gamma D_Zr_star_gamma'
    sort_by = id
    execute_on = INITIAL
  []
[]
[Executioner]
  type = Steady
[]
[Outputs]
  file_base = results/point_1
  execute_on = INITIAL
  [csv]
    type = CSV
    precision = 16
  []
[]
