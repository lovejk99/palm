# Jung Eqs. (27)-(30) for P=p=0 and no Pu. c is the total atom fraction.
[Materials]
  [conductivity]
    type = ADParsedMaterial
    property_name = k
    coupled_variables = 'c T'
    constant_names = 'MU MZr'
    constant_expressions = '${M_U_value} ${M_Zr_value}'
    expression = 'x:=c*MZr/(c*MZr+(1-c)*MU); d:=1+1.61*x; a1:=17.5*(1-2.23*x)/d; a2:=0.0154*(1+0.061*x)/d; a1+a2*T+9.38e-6*T^2'
    enable_jit = true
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
