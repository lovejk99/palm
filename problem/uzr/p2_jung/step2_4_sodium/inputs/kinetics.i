[Materials]
  [chemical_mobility]
    type = ADParsedMaterial
    property_name = M_c
    coupled_variables = 'c_alpha_beta c_gamma phi T'
    material_property_names = M_li_gamma
    constant_names = 'R Vm sD'
    constant_expressions = '${R_value} ${Vm_value} ${s_D_beta_value}'
    expression = 'h:=phi^3*(6*phi^2-15*phi+10); hab:=0.5*(1+tanh((T-935.15)/2)); M_alpha:=c_alpha_beta*Vm/(R*T)*2e-7*exp(-170000/(R*T)); M_beta:=sD*c_alpha_beta*Vm/(R*T)*5.7e-5*exp(-180000/(R*T)); ((1-h)*((1-hab)*M_alpha+hab*M_beta)+h*M_li_gamma)/5'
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
    constant_names = 'R multiplier'
    constant_expressions = '${R_value} ${s_gamma_value}'
    expression = 'multiplier*exp(Q_U_gamma/(R*T))/(R*T)'
    enable_jit = true
  []
  [beta_Zr_gamma]
    type = ADParsedMaterial
    property_name = beta_Zr_gamma
    coupled_variables = T
    material_property_names = Q_Zr_gamma
    constant_names = 'R multiplier'
    constant_expressions = '${R_value} ${s_gamma_value}'
    expression = 'multiplier*exp(Q_Zr_gamma/(R*T))/(R*T)'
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
  # PALM J_T = +M_T grad(T)/T. Positive heats in alpha/beta drive Zr outward.
  [thermal_alpha]
    type = ADParsedMaterial
    property_name = M_T_alpha
    coupled_variables = 'c_alpha_beta T'
    constant_names = 'R Q'
    constant_expressions = '${R_value} ${Q_alpha_heat_value}'
    expression = '-Q*c_alpha_beta/(R*T)*2e-7*exp(-170000/(R*T))'
    enable_jit = true
  []
  [thermal_beta]
    type = ADParsedMaterial
    property_name = M_T_beta
    coupled_variables = 'c_alpha_beta T'
    constant_names = 'R Q sD sQ'
    constant_expressions = '${R_value} ${Q_beta_heat_value} ${s_D_beta_value} ${s_Q_beta_value}'
    expression = '-sD*sQ*Q*c_alpha_beta/(R*T)*5.7e-5*exp(-180000/(R*T))'
    enable_jit = true
  []
  # Mohanty Eq. 3 subtraction, using molar heats and Li atomic mobilities.
  # This is Plan.md's stated interpretation, not Hirschhorn's printed plus sign.
  [thermal_gamma]
    type = ADParsedMaterial
    property_name = M_T_gamma
    coupled_variables = c_gamma
    material_property_names = 'beta_U_gamma beta_Zr_gamma'
    constant_names = 'QU QZr sQ transport_multiplier mobility_multiplier'
    constant_expressions = '${Q_U_heat_value} ${Q_Zr_heat_value} ${s_Q_gamma_value} ${gamma_thermal_multiplier_value} ${s_gamma_value}'
    expression = 'sQ*transport_multiplier/mobility_multiplier*c_gamma*(1-c_gamma)*(beta_U_gamma*QU-beta_Zr_gamma*QZr)'
    enable_jit = true
  []
  [thermal_mixture]
    type = ADParsedMaterial
    property_name = M_T
    coupled_variables = 'phi T'
    material_property_names = 'M_T_alpha M_T_beta M_T_gamma'
    constant_names = scale
    constant_expressions = '${thermal_scale}'
    expression = 'h:=phi^3*(6*phi^2-15*phi+10); hab:=0.5*(1+tanh((T-935.15)/2)); scale*((1-h)*((1-hab)*M_T_alpha+hab*M_T_beta)+h*M_T_gamma)'
    enable_jit = true
  []
[]
