[Materials]
  [conductivity]
    type = ADParsedMaterial
    property_name = k
    coupled_variables = 'c T B'
    constant_names = 'MU MZr fixed k0'
    constant_expressions = '${M_U_value} ${M_Zr_value} ${constant_heat} ${constant_k_value}'
    expression = 'x:=c*MZr/(c*MZr+(1-c)*MU); kU:=21.73+1.591e-2*T+5.907e-6*T^2; kZr:=8.853+7.082e-3*T+2.533e-6*T^2+2992/T; kcZr:=-102+200.1*x-109.2*x^2+9.435e-3*T+3.459e-5*T^2-0.02093*x*T; correction:=if(B<0.0075,1-0.5*B/0.0075,if(B<0.015,0.5+0.2*(B-0.0075)/0.0075,0.7)); if(fixed,k0,correction*((1-sqrt(1-x))*kZr+sqrt(1-x)*((1-x)*kU+x*kcZr)))'
    enable_jit = true
  []
  [heat_source]
    type = ADParsedMaterial
    property_name = qdot
    coupled_variables = 'c B'
    constant_names = 'power radius fixed q0'
    constant_expressions = '${power_value} ${radius_value} ${constant_heat} ${constant_q_value}'
    expression = 'if(fixed,q0,power*(1-B)/(3.141592653589793*radius^2)*(1.248345-1.128840*c))'
    enable_jit = true
  []
[]
