# Annotated Step 1.4 input — isothermal U-Zr diffusion couple
#
# How to read the brackets
#   [Functions] opens the section for named functions.
#     [initial_c] opens a child in that section. The author chose this name.
#       type = ParsedFunction selects the MOOSE implementation for this child.
#     [] closes the child, leaving Functions open for the next function.
#   [] closes Functions. Indentation shows the nesting.
# A name can be used later. Look for "function = initial_c" under ICs/composition.
#
# To follow one quantity through the file, start with Functions/initial_c, then
# read ICs/composition, Kernels/time and Kernels/w_res. They show
# where total Zr starts and how the solver advances it. Postprocessors/mass
# measures its integral as the interface moves.
#
# The settings below are named constants. A later use of ${T_value}, for
# example, substitutes 1023.15 K. Vm is the molar volume and R the gas constant.
# interface_width (m), interface_energy (J/m^2) and the dimensionless shape
# constant set both kappa_value (gradient-energy coefficient, J/m) and
# barrier_value (double-well coefficient, J/m^3). fparse evaluates those two
# formulas when MOOSE reads the input.
#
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
  # Build the 1D Cartesian specimen along x. The interval from -161 to 839 micrometres
  # is 1 mm long. Its 1000 equal linear elements have 1001 nodes spaced 1 micrometre
  # apart. The initial interface at x = 339 micrometres lies at the middle node.
  type = GeneratedMesh
  dim = 1
  nx = 1000
  xmin = -0.000161
  xmax = 0.000839
[]

[Variables]
  # Declare the five fields whose values the nonlinear solver finds together. Empty
  # child blocks select the standard first-order Lagrange field on this mesh.
  # Two fields evolve in time (c and phi). Three algebraic equations determine
  # w, c_beta and c_gamma as the composition and interface change.
  [c]
    # Total local zirconium atom fraction, counting both phases. For example, c = 0.186
    # means 18.6 at.% Zr. Its spatial integral is conserved in this closed couple.
  []
  [w]
    # Diffusion potential shared by the phases. Here the phase free energies are per
    # volume, so w = df_beta/dc_beta has units J/m^3. Multiply by Vm for J/mol.
    # A spatial slope in w drives zirconium transport through the w_res kernel.
  []
  [phi]
    # Phase order parameter. Values 0 and 1 identify bulk beta and gamma, respectively.
    # Intermediate values describe the diffuse interface. The switching function h(phi)
    # converts this variable into the weight used to mix the two phases.
  []
  [c_beta]
    # Zirconium atom fraction within beta at this position. It is an input to the beta
    # free energy and beta mobility. In the interface it can differ from both c and c_gamma.
  []
  [c_gamma]
    # Zirconium atom fraction within gamma. The KKS constraints solve for this and
    # c_beta even at a node where one phase has zero weight in the total composition.
  []
[]

[AuxVariables]
  # Declare an additional field that other objects can read. Its value is prescribed
  # here, so the nonlinear solver needs equations only for the five fields above.
  [T]
    # Set every node to T_value (1023.15 K). Nothing updates T during annealing.
    # The Li mobility expressions read this field. The two free-energy expressions
    # use the same temperature directly as a constant.
    initial_condition = ${T_value}
  []
[]

[Functions]
  # Define five functions of position for startup. Their names are used later in ICs.
  # scripts/thermodynamics.py, prepare(), generates the initial profiles from
  # Hirschhorn et al., "Reexamination of a U-Zr diffusion couple experiment using
  # quantitative phase-field modeling and sensitivity analysis" (2020), p. 4.
  # Eq. (14) gives the profile for a field with left and right values y_L and y_R:
  #   y(x) = y_L + (y_R - y_L)*S(x)
  #   S(x) = (1 + tanh((x - x0)/sqrt(2*kappa/W)))/2,  x0 = 339e-6 m.
  # W denotes the paper's barrier height w (barrier_value in this input).
  # The solved field named w in Variables is the diffusion potential.
  #
  # Why does the script divide by WIDTH/SHAPE? Eqs. (11) and (12) give
  #   kappa = 3*l*sigma/alpha       W = 6*alpha*sigma/l
  # where l is interface_width, sigma is interface_energy and alpha is interface_shape.
  # Thus 2*kappa/W = l^2/alpha^2, so sqrt(2*kappa/W) = l/alpha.
  # With l = 10 micrometres and alpha = 2.94, the tanh length is 3.40136 micrometres.
  #
  # Apply Eq. (14) twice at t = 0:
  #   Phase (phi in this input): y_L = 0, y_R = 1, so phi(x) = S(x).
  #   Total Zr atom fraction: the paper uses c_L = 0 and c_R = 0.186,
  #     giving c_paper(x) = 0.186*S(x).
  #   This implementation uses c_L = 1e-8 so the free-energy logarithms
  #     have positive arguments in pure U. Thus c(x) = 1e-8 + (0.186 - 1e-8)*phi(x).
  # At x0, S = 0.5: the paper gives c = 0.093 and the CSV gives 0.093000005.
  # The relation between c and phi above applies only to initialization.
  #
  # Given c and phi, partition() solves two local Kim-Kim-Suzuki (KKS) equations
  #   c = (1-h)*c_beta + h*c_gamma                  (composition balance)
  #   df_beta/dc_beta = df_gamma/dc_gamma = w       (common diffusion potential).
  # The script records all five values at each node. Only columns 3 to 5 initialize fields here.
  # This lets both mobility cases use the same initialization, including the three
  # fields that require a thermodynamic calculation. The paper's Fig. 7 curves are
  # stored separately in reference/ for comparison after the simulation.
  #
  # The CSV header and zero-based column numbers are
  #   0 x [m]   1 c   2 phi   3 c_beta   4 c_gamma   5 w [J/m^3].
  # To generate it alone, run this from the step directory:
  #   conda run -n moose python -B scripts/thermodynamics.py
  # scripts/run.py also calls prepare() before running the two cases. The preparation
  # script reads the mesh and profile constants from step1_4.i. Regenerate the table
  # after changing the mesh, thermodynamics or initial profile in that input.
  # Analytic profiles for the initial phase and total Zr fraction.
  [initial_phi]
    # Eq. 14 with endpoints 0 and 1. At x0 this function returns 0.5.
    type = ParsedFunction
    symbol_names = 'x0 width shape'
    symbol_values = '${interface_center} ${interface_width} ${interface_shape}'
    expression = '0.5*(1 + tanh((x-x0)/(width/shape)))'
  []

  [initial_c]
    # Evaluate the phase profile at this x, then map it to the two Zr end values.
    # ICs/composition assigns the result to c at startup.
    type = ParsedFunction
    symbol_names = 'phase left_c right_c'
    symbol_values = 'initial_phi ${c_left} ${c_right}'
    expression = 'left_c + (right_c-left_c)*phase'
  []

  # The remaining three profiles come from the local KKS partition.
  [initial_beta]
    # Read column 3, the calculated beta composition. At the interface midpoint it
    # is about 0.039133. ICs/beta_composition uses it to initialize c_beta.
    type = PiecewiseLinear
    data_file = results/initial_conditions.csv
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 3
    axis = x
  []

  [initial_gamma]
    # Read column 4, the calculated gamma composition. At the same midpoint it is
    # about 0.146867. There h(0.5) = 0.5, so averaging the two phase compositions
    # recovers c = 0.093000005 to rounding. ICs/gamma_composition initializes c_gamma.
    type = PiecewiseLinear
    data_file = results/initial_conditions.csv
    format = columns
    xy_in_file_only = false
    x_index_in_file = 0
    y_index_in_file = 4
    axis = x
  []

  [initial_w]
    # Read column 5, the common free-energy slope from partition(). At the midpoint
    # it is about 7.4463e8 J/m^3. ICs/potential uses this profile to initialize w.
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
  # Apply the five functions to the five variables at time zero. Each FunctionIC
  # pairs a destination (variable) with the named function to evaluate (function).
  # These assignments supply the starting state for the first time step.
  [composition]
    # At each node, evaluate initial_c(x) and assign the result to c. The function uses Eq. 14 directly.
    type = FunctionIC
    variable = c
    function = initial_c
  []
  [phase]
    # Set phi(x,0) from initial_phi so the two phases meet across a finite width.
    type = FunctionIC
    variable = phi
    function = initial_phi
  []
  [beta_composition]
    # Set c_beta(x,0) from initial_beta, the beta side of the local KKS partition.
    type = FunctionIC
    variable = c_beta
    function = initial_beta
  []
  [gamma_composition]
    # Set c_gamma(x,0) from initial_gamma, the gamma side of the same partition.
    type = FunctionIC
    variable = c_gamma
    function = initial_gamma
  []
  [potential]
    # Set w(x,0) from initial_w so its nodal starting values use the same
    # thermodynamics as c_beta and c_gamma.
    type = FunctionIC
    variable = w
    function = initial_w
  []
[]
# Natural zero-flux conditions at both ends.

[Kernels]
  # Each kernel contributes a term to one equation. variable names the equation row
  # that receives the term. Other fields can appear in that row. MOOSE solves the
  # assembled equations together. The headings below identify the five equation rows.
  # With no applied boundary terms the natural conditions are zero normal solute
  # flux and zero normal phase gradient at both specimen ends.
  # Split Cahn-Hilliard, c row: df_beta/dc_beta - w = 0.
  [c_res]
    # In the c row, enforce w = df_beta/dc_beta using f_beta evaluated at ca = c_beta.
    # Together with equal_potentials this defines w from either phase's energy slope.
    type = KKSSplitCHCRes
    variable = c
    ca = c_beta
    fa_name = f_beta
    w = w
  []

  # Split Cahn-Hilliard, w row: dc/dt + div(J) = 0, J = -M_c grad(w).
  [w_res]
    # Use the potential gradient and the mixed mobility M_c to form the Zr flux
    # J = -M_c * dw/dx. Together with time this gives dc/dt = -dJ/dx.
    # AD means automatic differentiation supplies derivatives for the nonlinear solve.
    type = ADSplitCHWRes
    variable = w
    mob_name = M_c
  []

  [time]
    # Add dc/dt to the conservation equation. The split formulation assembles this
    # equation in the w row (variable = w). The field being differentiated is c (v = c).
    type = ADCoupledTimeDerivative
    variable = w
    v = c
  []

  # KKS constraints: reconstruct total c and equate the phase potentials.
  [phase_partition]
    # Use the c_gamma row for c = (1-h)*c_beta + h*c_gamma, with h supplied by
    # Materials/switch at eta = phi. This ties the two phase compositions to total c.
    type = KKSPhaseConcentration
    variable = c_gamma
    ca = c_beta
    c = c
    eta = phi
    h_name = h
  []

  [equal_potentials]
    # Use the c_beta row to equate df_beta/dc_beta and df_gamma/dc_gamma. Together
    # with phase_partition this sets how the local zirconium is shared by the phases.
    type = KKSPhaseChemicalPotential
    variable = c_beta
    cb = c_gamma
    fa_name = f_beta
    fb_name = f_gamma
  []

  # Allen-Cahn, phi row: time derivative + bulk driving forces + interface term.
  [phase_time]
    # Add dphi/dt to the phase equation. The three following terms supply the forces
    # that move or smooth the interface in this Allen-Cahn evolution equation.
    type = TimeDerivative
    variable = phi
  []

  [phase_bulk_energy]
    # Add L times [h'(phi)*(f_gamma - f_beta) + W*g'(phi)] to the phase equation.
    # The energy difference favors the lower-energy phase and the double well favors
    # bulk values of phi. The parameter named w here takes the constant barrier W
    # from barrier_value. The solved diffusion-potential field w is used separately.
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
    # Add L*h'(phi)*(df_beta/dc_beta)*(c_beta - c_gamma) to the phase equation.
    # When the interface moves, the phases carry different amounts of Zr. This term
    # accounts for that exchange at their common diffusion potential.
    type = KKSACBulkC
    variable = phi
    ca = c_beta
    cb = c_gamma
    fa_name = f_beta
    h_name = h
    mob_name = L
  []

  [phase_interface]
    # Penalize sharp spatial changes in phi. For the constant L and kappa_phi here
    # the strong-form residual term is -L*kappa_phi*d²phi/dx². Together with the
    # double well it produces a smooth interface. variable_L = false declares L constant.
    type = ACInterface
    variable = phi
    kappa_name = kappa_phi
    variable_L = false
    mob_name = L
  []
[]

[Materials]
  # Evaluate properties used by the equations at element integration points. A block
  # name identifies the object. property_name (or prop_names for several properties)
  # names the value that consumers request. MOOSE uses these dependencies to evaluate
  # the properties in the needed order. enable_jit compiles parsed expressions for speed.
  # Phase free energies and their derivatives for the KKS equations.
  [beta_energy]
    # Build beta free-energy density f_beta(c_beta) in J/m^3. Quaini's molar model
    # combines pure-element reference energies, ideal mixing and an interaction term.
    # Hirschhorn uses Lbeta = 21500 J/mol here. Dividing the sum by Vm converts to
    # energy density. derivative_order = 2 provides the energy slope for KKS and the
    # curvature used when Newton linearizes those equations.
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
    # Build gamma free-energy density f_gamma(c_gamma) using the temperature-dependent
    # pure-element energies and the composition-dependent interaction polynomial.
    # Division by Vm puts both phases on the same basis. The KKS kernels use its
    # slope for partitioning and its energy for the phase driving force.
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
    # Produce h(phi) = phi^3*(6*phi^2 - 15*phi + 10) for phi between 0 and 1.
    # The gamma weight rises from zero to one. The partition kernel uses h, and
    # the phase-driving kernels use its derivatives.
    type = SwitchingFunctionMaterial
    h_order = HIGH
    eta = phi
  []

  [barrier]
    # Produce g(phi) = phi^2*(1-phi)^2 and its derivatives. Its minima are at phi = 0
    # and 1. The phase_bulk_energy kernel scales its derivative by barrier_value.
    type = BarrierFunctionMaterial
    g_order = SIMPLE
    eta = phi
  []

  [interface_constants]
    # Supply L = 1e-9 m^3/(J s), the kinetic coefficient controlling the response of
    # phi to a driving force, and kappa_phi in J/m, the gradient-energy coefficient
    # computed above. ACInterface uses both. The bulk phase kernels also use L.
    type = GenericConstantMaterial
    prop_names = 'L kappa_phi'
    prop_values = '1e-9 ${kappa_value}'
  []

  # Alternative gamma mobility (Li): species parameters -> atomic mobilities -> M_li_gamma.
  [Q_U_gamma]
    # Compute Li's mobility parameter for a moving U atom in gamma, in J/mol. Blend
    # the U-host and Zr-host end members using c_gamma and add the binary interaction
    # terms from Li's Table 2. beta_U_gamma uses the result in its exponential.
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
    # Apply Li's Zr-specific end members and interaction coefficients to a moving Zr
    # atom in the same gamma alloy. This gives the J/mol input to beta_Zr_gamma.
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
    # Convert Q_U_gamma to the U atomic mobility exp(Q_U_gamma/(R*T))/(R*T), in
    # m^2 mol/(J s). Here "beta" denotes an atomic mobility within the gamma phase.
    # Multiplying by R*T would give the U tracer diffusivity in m^2/s.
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
    # Perform the same conversion with Q_Zr_gamma to obtain the Zr atomic mobility.
    # M_li_gamma needs both species' mobilities to describe binary interdiffusion.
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
    # Combine the two gamma atomic mobilities with the local gamma composition and
    # molar volume Vm to give the alternative chemical mobility in m^5/(J s). With
    # use_li_gamma = 1, chemical_mobility picks this value for the gamma contribution.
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
    # Create the transport coefficient M_c [m^5/(J s)] consumed by w_res.
    # Blend the two phase mobilities with weights 1-h and h. The beta expression is
    # Hirschhorn's fitted Eq. 15. For gamma, use_li_gamma = 0 selects the fit in
    # Eq. 16 and 1 selects M_li_gamma calculated above for the Fig. 7 comparison.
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
  # Shorten a trial Newton update when a phase composition would leave its allowed
  # range. The energy expressions contain log(c_i) and log(1-c_i), so both
  # arguments must remain positive while the nonlinear solver iterates.
  [beta_log_domain]
    # Limit trial changes of the nodal c_beta values to keep the beta logarithms
    # defined, using the lower and upper bounds below.
    type = BoundingValueNodalDamper
    variable = c_beta
    min_value = 1e-14
    max_value = 0.99999999
  []
  [gamma_log_domain]
    # Apply the same nodal safeguard to c_gamma for the gamma free energy.
    type = BoundingValueNodalDamper
    variable = c_gamma
    min_value = 1e-14
    max_value = 0.99999999
  []
[]

[Postprocessors]
  # Reduce the fields to single numbers at startup and after each completed time
  # step. The CSV history records how these quantities change during the anneal.
  [mass]
    # Integrate c over the mesh. In this 1D model, integral(c dx) is a measure of
    # the total Zr inventory, with units of length. Its time history checks solute
    # conservation in the closed couple.
    type = ElementIntegralVariablePostprocessor
    variable = c
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_min]
    # Record the smallest nodal total Zr atom fraction at each output time.
    type = NodalExtremeValue
    variable = c
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [c_max]
    # Record the largest nodal total Zr atom fraction at each output time.
    type = NodalExtremeValue
    variable = c
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [phi_min]
    # Track the lowest nodal order parameter so excursions below the beta value
    # phi = 0 are visible.
    type = NodalExtremeValue
    variable = phi
    value_type = min
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [phi_max]
    # Track the highest nodal order parameter so excursions above the gamma value
    # phi = 1 are visible.
    type = NodalExtremeValue
    variable = phi
    value_type = max
    execute_on = 'INITIAL TIMESTEP_END'
  []
[]

[VectorPostprocessors]
  # Collect a table of values at many locations. This section supplies the final
  # spatial profile needed in addition to the scalar histories above.
  [profile]
    # At the final time, sample all five solved fields at the mesh nodes and sort
    # the rows by x. scripts/analyze.py reads this table to locate the interface
    # and calculate the flux and effective diffusivities from the composition profile.
    type = NodalValueSampler
    variable = 'c w phi c_beta c_gamma'
    sort_by = x
    execute_on = FINAL
  []
[]

[Preconditioning]
  # Configure how MOOSE builds the coupled matrix used for each Newton linear solve.
  [full]
    # Use the single-matrix preconditioner (SMP) with the full coupling pattern.
    # Include off-diagonal derivatives, such as the dependence of the w row on c.
    # These couplings matter because several KKS constraint rows have zero diagonal terms.
    type = SMP
    full = true
  []
[]

[Executioner]
  # Advance the coupled system to 59400 s (16.5 h) using implicit BDF2 time
  # integration and a Newton solve, with backtracking, at each step. PETSc uses
  # MUMPS LU to factor the coupled matrix. The maxstep option limits the length
  # of a Newton line-search update and is separate from the physical time step.
  # Scaling is recomputed with off-diagonal contributions. nl_rel_tol, nl_abs_tol
  # and nl_max_its control nonlinear convergence. dtmin and dtmax bound the time
  # step in seconds.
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
    # Start with dt = 1 s, then use the solver iteration counts to choose the next
    # step size. With a target of eight nonlinear iterations, an easy step can grow
    # by a factor of 1.3 and a difficult step can shrink by a factor of 0.5.
    type = IterationAdaptiveDT
    dt = 1
    growth_factor = 1.3
    cutback_factor = 0.5
    optimal_iterations = 8
  []
[]

[Outputs]
  # Set the shared output prefix. With the default, results/beta_gamma.csv contains
  # scalar histories. scripts/run.py supplies results/dictra_gamma for the Li case.
  # print_linear_residuals controls how much solver detail appears in the console.
  file_base = results/beta_gamma
  print_linear_residuals = false
  [csv]
    # Write the scalar history at the requested events with 16-digit precision.
    # Write the nodal sampler separately at FINAL as <file_base>_profile_<step>.csv.
    type = CSV
    precision = 16
    execute_on = 'INITIAL TIMESTEP_END FINAL'
    execute_vector_postprocessors_on = FINAL
  []
  [exodus]
    # Write the mesh and spatial fields to <file_base>.e at the initial and final
    # states. Open this Exodus file in a field viewer such as ParaView to inspect
    # where the interface moved.
    type = Exodus
    execute_on = 'INITIAL FINAL'
  []
[]
