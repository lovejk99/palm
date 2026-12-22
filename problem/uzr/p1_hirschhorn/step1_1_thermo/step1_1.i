# Step 1.1: five reusable free energies; one-element material evaluation, no PDE.
# Sources: doc/Plan.md sections 3.1, 3.3, 3.4 and Appendix A.
# c: Zr atom fraction; T: kelvin; unary G: J/mol; phase f: J/m^3.
# Change Vm_value in later steps when their molar-volume convention differs.
c_value = 0.02
T_value = 900
Vm_value = 1.249e-5
R_value = 8.31446261815324
Tref_value = 1010

[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]
[Problem]
  solve = false
[]
[AuxVariables]
  [c]
    family = MONOMIAL
    order = CONSTANT
  []
  [T]
    family = MONOMIAL
    order = CONSTANT
  []
  [unary_U_alpha]
    family = MONOMIAL
    order = CONSTANT
  []
  [unary_U_beta]
    family = MONOMIAL
    order = CONSTANT
  []
  [unary_U_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [unary_Zr_alpha]
    family = MONOMIAL
    order = CONSTANT
  []
  [unary_Zr_beta]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_alpha_beta_f]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_alpha_beta_dc]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_alpha_beta_dcc]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_gamma_f]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_gamma_dc]
    family = MONOMIAL
    order = CONSTANT
  []
  [simplified_gamma_dcc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_alpha_f]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_alpha_dc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_alpha_dcc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_beta_f]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_beta_dc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_beta_dcc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_gamma_f]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_gamma_dc]
    family = MONOMIAL
    order = CONSTANT
  []
  [original_gamma_dcc]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[ICs]
  [composition]
    type = ConstantIC
    variable = c
    value = ${c_value}
  []
  [temperature]
    type = ConstantIC
    variable = T
    value = ${T_value}
  []
[]


[Materials]
  # Unary functions stay at actual T in both thermodynamic descriptions.
  [G_U_alpha]
    type = DerivativeParsedMaterial
    property_name = G_U_alpha
    coupled_variables = T
    expression = 'if(T<955,-8407.734+130.955151*T-26.9182*T*log(T)+1.25156e-3*T^2-4.42605e-6*T^3+38568/T,-22521.8+292.121093*T-48.66*T*log(T))'
    derivative_order = 2
    enable_jit = false
  []
  [G_U_beta]
    type = DerivativeParsedMaterial
    property_name = G_U_beta
    coupled_variables = T
    expression = 'if(T<941.5,-5156.136+106.976316*T-22.841*T*log(T)-1.084475e-2*T^2+2.7889e-8*T^3+81944/T,-14327.309+244.16802*T-42.9278*T*log(T))'
    derivative_order = 2
    enable_jit = false
  []
  [G_U_gamma]
    type = DerivativeParsedMaterial
    property_name = G_U_gamma
    coupled_variables = T
    expression = 'if(T<1049,-752.767+131.5381*T-27.5152*T*log(T)-8.35595e-3*T^2+9.67907e-7*T^3+204611/T,-4698.365+202.685635*T-38.2836*T*log(T))'
    derivative_order = 2
    enable_jit = false
  []
  [G_Zr_alpha]
    type = DerivativeParsedMaterial
    property_name = G_Zr_alpha
    coupled_variables = T
    expression = '-7827.595+125.64905*T-24.1618*T*log(T)-4.37791e-3*T^2+34971/T'
    derivative_order = 2
    enable_jit = false
  []
  [G_Zr_beta]
    type = DerivativeParsedMaterial
    property_name = G_Zr_beta
    coupled_variables = T
    expression = '-525.539+124.9457*T-25.607406*T*log(T)-3.40084e-4*T^2-9.729e-9*T^3+25233/T-7.6143e-11*T^4'
    derivative_order = 2
    enable_jit = false
  []
  # simplified_alpha_beta: energy density and composition derivatives for later kernels.
  [simplified_alpha_beta]
    type = DerivativeParsedMaterial
    property_name = f_simplified_alpha_beta
    coupled_variables = 'c T'
    material_property_names = 'G_U_alpha(T) G_Zr_alpha(T)'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = '((1-c)*G_U_alpha+c*(G_Zr_alpha+38000)+R*T*((1-c)*log(1-c)+c*log(c))-7000*c*(1-c)+24*T-23500)/Vm'
    derivative_order = 2
    enable_jit = false
  []
  # simplified_gamma: energy density and composition derivatives for later kernels.
  [simplified_gamma]
    type = DerivativeParsedMaterial
    property_name = f_simplified_gamma
    coupled_variables = 'c T'
    material_property_names = 'G_U_gamma(T) G_Zr_beta(T)'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = '((1-c)*G_U_gamma+c*G_Zr_beta+R*Tref*((1-c)*log(1-c)+c*log(c))+c*(1-c)*(28369.0639-14.741714*Tref+4992.02639*(1-2*c)+2609.10711*(1-2*c)^2))/Vm'
    derivative_order = 2
    enable_jit = false
  []
  # original_alpha: energy density and composition derivatives for later kernels.
  [original_alpha]
    type = DerivativeParsedMaterial
    property_name = f_original_alpha
    coupled_variables = 'c T'
    material_property_names = 'G_U_alpha(T) G_Zr_alpha(T)'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = '((1-c)*G_U_alpha+c*(G_Zr_alpha+38000)+R*T*((1-c)*log(1-c)+c*log(c))-7000*c*(1-c))/Vm'
    derivative_order = 2
    enable_jit = false
  []
  # original_beta: energy density and composition derivatives for later kernels.
  [original_beta]
    type = DerivativeParsedMaterial
    property_name = f_original_beta
    coupled_variables = 'c T'
    material_property_names = 'G_U_beta(T) G_Zr_alpha(T)'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = '((1-c)*G_U_beta+c*(G_Zr_alpha+3400)+R*T*((1-c)*log(1-c)+c*log(c))+27000*c*(1-c))/Vm'
    derivative_order = 2
    enable_jit = false
  []
  # original_gamma: energy density and composition derivatives for later kernels.
  [original_gamma]
    type = DerivativeParsedMaterial
    property_name = f_original_gamma
    coupled_variables = 'c T'
    material_property_names = 'G_U_gamma(T) G_Zr_beta(T)'
    constant_names = 'R Vm Tref'
    constant_expressions = '${R_value} ${Vm_value} ${Tref_value}'
    expression = '((1-c)*G_U_gamma+c*G_Zr_beta+R*T*((1-c)*log(1-c)+c*log(c))+c*(1-c)*(28369.0639-14.741714*T+4992.02639*(1-2*c)+2609.10711*(1-2*c)^2))/Vm'
    derivative_order = 2
    enable_jit = false
  []
[]
# The following blocks expose values for material checks, including source verification.
[AuxKernels]
  [unary_U_alpha]
    type = MaterialRealAux
    variable = unary_U_alpha
    property = G_U_alpha
    execute_on = INITIAL
  []
  [unary_U_beta]
    type = MaterialRealAux
    variable = unary_U_beta
    property = G_U_beta
    execute_on = INITIAL
  []
  [unary_U_gamma]
    type = MaterialRealAux
    variable = unary_U_gamma
    property = G_U_gamma
    execute_on = INITIAL
  []
  [unary_Zr_alpha]
    type = MaterialRealAux
    variable = unary_Zr_alpha
    property = G_Zr_alpha
    execute_on = INITIAL
  []
  [unary_Zr_beta]
    type = MaterialRealAux
    variable = unary_Zr_beta
    property = G_Zr_beta
    execute_on = INITIAL
  []
  [simplified_alpha_beta_f]
    type = MaterialRealAux
    variable = simplified_alpha_beta_f
    property = 'f_simplified_alpha_beta'
    execute_on = INITIAL
  []
  [simplified_alpha_beta_dc]
    type = MaterialRealAux
    variable = simplified_alpha_beta_dc
    property = 'df_simplified_alpha_beta/dc'
    execute_on = INITIAL
  []
  [simplified_alpha_beta_dcc]
    type = MaterialRealAux
    variable = simplified_alpha_beta_dcc
    property = 'd^2f_simplified_alpha_beta/dc^2'
    execute_on = INITIAL
  []
  [simplified_gamma_f]
    type = MaterialRealAux
    variable = simplified_gamma_f
    property = 'f_simplified_gamma'
    execute_on = INITIAL
  []
  [simplified_gamma_dc]
    type = MaterialRealAux
    variable = simplified_gamma_dc
    property = 'df_simplified_gamma/dc'
    execute_on = INITIAL
  []
  [simplified_gamma_dcc]
    type = MaterialRealAux
    variable = simplified_gamma_dcc
    property = 'd^2f_simplified_gamma/dc^2'
    execute_on = INITIAL
  []
  [original_alpha_f]
    type = MaterialRealAux
    variable = original_alpha_f
    property = 'f_original_alpha'
    execute_on = INITIAL
  []
  [original_alpha_dc]
    type = MaterialRealAux
    variable = original_alpha_dc
    property = 'df_original_alpha/dc'
    execute_on = INITIAL
  []
  [original_alpha_dcc]
    type = MaterialRealAux
    variable = original_alpha_dcc
    property = 'd^2f_original_alpha/dc^2'
    execute_on = INITIAL
  []
  [original_beta_f]
    type = MaterialRealAux
    variable = original_beta_f
    property = 'f_original_beta'
    execute_on = INITIAL
  []
  [original_beta_dc]
    type = MaterialRealAux
    variable = original_beta_dc
    property = 'df_original_beta/dc'
    execute_on = INITIAL
  []
  [original_beta_dcc]
    type = MaterialRealAux
    variable = original_beta_dcc
    property = 'd^2f_original_beta/dc^2'
    execute_on = INITIAL
  []
  [original_gamma_f]
    type = MaterialRealAux
    variable = original_gamma_f
    property = 'f_original_gamma'
    execute_on = INITIAL
  []
  [original_gamma_dc]
    type = MaterialRealAux
    variable = original_gamma_dc
    property = 'df_original_gamma/dc'
    execute_on = INITIAL
  []
  [original_gamma_dcc]
    type = MaterialRealAux
    variable = original_gamma_dcc
    property = 'd^2f_original_gamma/dc^2'
    execute_on = INITIAL
  []
[]

[VectorPostprocessors]
  [values]
    type = ElementValueSampler
    variable = 'c T unary_U_alpha unary_U_beta unary_U_gamma unary_Zr_alpha unary_Zr_beta simplified_alpha_beta_f simplified_alpha_beta_dc simplified_alpha_beta_dcc simplified_gamma_f simplified_gamma_dc simplified_gamma_dcc original_alpha_f original_alpha_dc original_alpha_dcc original_beta_f original_beta_dc original_beta_dcc original_gamma_f original_gamma_dc original_gamma_dcc'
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
