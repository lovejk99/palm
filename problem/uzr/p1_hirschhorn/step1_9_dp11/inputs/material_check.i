# Uniform one-element inspection of the SAME kinetic materials as step1_8.i.
!include parameters.i
ca_value = 0.02
cg_value = 0.22
phi_value = 1
T_value = 975
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]
[Problem]
  solve = false
[]
[AuxVariables]
  [c_alpha_beta]
    family = MONOMIAL
    order = CONSTANT
  []
  [c_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [phi]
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
  [M_li_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_c]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_T_alpha]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_T_beta]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_T_gamma]
    family = MONOMIAL
    order = CONSTANT
  []
  [M_T]
    family = MONOMIAL
    order = CONSTANT
  []
[]
[ICs]
  [c_alpha_beta]
    type = ConstantIC
    variable = c_alpha_beta
    value = ${ca_value}
  []
  [c_gamma]
    type = ConstantIC
    variable = c_gamma
    value = ${cg_value}
  []
  [phi]
    type = ConstantIC
    variable = phi
    value = ${phi_value}
  []
  [T]
    type = ConstantIC
    variable = T
    value = ${T_value}
  []
[]
!include kinetics.i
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
  [M_li_gamma]
    type = ADMaterialRealAux
    variable = M_li_gamma
    property = M_li_gamma
    execute_on = INITIAL
  []
  [M_c]
    type = ADMaterialRealAux
    variable = M_c
    property = M_c
    execute_on = INITIAL
  []
  [M_T_alpha]
    type = ADMaterialRealAux
    variable = M_T_alpha
    property = M_T_alpha
    execute_on = INITIAL
  []
  [M_T_beta]
    type = ADMaterialRealAux
    variable = M_T_beta
    property = M_T_beta
    execute_on = INITIAL
  []
  [M_T_gamma]
    type = ADMaterialRealAux
    variable = M_T_gamma
    property = M_T_gamma
    execute_on = INITIAL
  []
  [M_T]
    type = ADMaterialRealAux
    variable = M_T
    property = M_T
    execute_on = INITIAL
  []
[]
[VectorPostprocessors]
  [values]
    type = ElementValueSampler
    variable = 'c_alpha_beta c_gamma phi T beta_U_gamma beta_Zr_gamma M_li_gamma M_c M_T_alpha M_T_beta M_T_gamma M_T'
    sort_by = id
    execute_on = INITIAL
  []
[]
[Postprocessors]
  [nodes]
    type = NumNodes
    execute_on = INITIAL
  []
[]
[Executioner]
  type = Steady
[]
[Outputs]
  file_base = results/material_checks/point
  execute_on = INITIAL
  [csv]
    type = CSV
    precision = 16
  []
[]
