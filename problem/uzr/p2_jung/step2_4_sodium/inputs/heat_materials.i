# Jung Eqs. (27)-(30) for dense U-Zr and no Pu. c is the total atom fraction.
[Materials]
  [dense_conductivity]
    type = ADParsedMaterial
    property_name = k0
    coupled_variables = 'c T'
    constant_names = 'MU MZr'
    constant_expressions = '${M_U_value} ${M_Zr_value}'
    expression = 'x:=c*MZr/(c*MZr+(1-c)*MU); d:=1+1.61*x; a1:=17.5*(1-2.23*x)/d; a2:=0.0154*(1+0.061*x)/d; a1+a2*T+9.38e-6*T^2'
    enable_jit = true
  []
  # Jung Eq. (33). The saturation level uses phi, not the KKS switch h(phi).
  # The constant series overrides both the phase dependence and the burnup ramp.
  [porosity]
    type = ADParsedMaterial
    property_name = porosity
    coupled_variables = 'phi B'
    constant_names = 'use_phase fixed'
    constant_expressions = '${phase_porosity} ${fixed_porosity}'
    expression = 'if(use_phase,min(B/0.010,1)*(0.13+0.27*phi),fixed)'
    enable_jit = true
  []
  # After porosity saturation, ramp to the selected infiltration level.
  [sodium_infiltration]
    type = ADParsedMaterial
    property_name = P_Na
    coupled_variables = B
    constant_names = target
    constant_expressions = '${sodium_target}'
    expression = 'target*min(1,max(0,(B-0.010)/0.005))'
  []
  # Only Eq. (32) requires the numerical temperature in degrees Celsius.
  [sodium_conductivity]
    type = ADParsedMaterial
    property_name = k_Na
    coupled_variables = T
    expression = 'theta:=T-273.15; 93-0.0581*theta+1.173e-5*theta^2'
    enable_jit = true
  []
  # Eq. (31). P_Na enters directly, with no extra porosity multiplier.
  [sodium_correction]
    type = ADParsedMaterial
    property_name = P_c
    material_property_names = 'P_Na porosity k_Na k0'
    expression = 'ratio:=k_Na/k0; 1-3*P_Na/(1-porosity)*(1-ratio)/(1.163+1.837*ratio)'
    enable_jit = true
  []
  # Eq. (26) supplies the effective conductivity to ADHeatConduction.
  [conductivity]
    type = ADParsedMaterial
    property_name = k
    material_property_names = 'k0 porosity P_c'
    expression = 'P_c*k0*(1-porosity)^1.5'
    enable_jit = true
  []
  # Compute the ratio locally, before any radial averaging.
  [same_state_ratio]
    type = ADParsedMaterial
    property_name = reduction
    material_property_names = 'k k0'
    expression = 'k/k0'
  []
  # Eq. (36) uses the fixed disk area and a single power reduction.
  [heat_source]
    type = ADParsedMaterial
    property_name = qdot
    coupled_variables = B
    constant_names = 'power radius'
    constant_expressions = '${power_value} ${radius_value}'
    expression = 'power*(1-B)/(3.141592653589793*radius^2)'
    enable_jit = true
  []
[]
