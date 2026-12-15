##################################################################################################################################################
# DESCRIPTION
##################################################################################################################################################
#
# This file is based on the generic_param.jl implementation developed by Archana Kumaraswamy (2024–2027).
#
# The file contains parameters and definitions that are used by the
# mathematical process model of the CO2 pipeline-injection network.
# The parameters describe:
#   1. Physical properties of CO2
#   2. How CO2 properties vary with pressure
#   3. Cavitation-related parameters
#   4. Numerical discretisation parameters
#   5. The variables used in the process model



##################################################################################################################################################
# MODEL PARAMETERS
##################################################################################################################################################


# CO2 PHYSICAL PROPERTIES
RHO = 927 # RHO - kg/m3, Density
EPS = 20*(10^-6) # EPS - m, Epsilon (Roughness of pipe wall)
G = 9.81 # G - m/s2, Acceleration due to gravity
MW = 0.044 # MW - kg/mol,  Molecular Weight
R = 8.314*(10^-5) # R - m3.bar/(K.mol), Gas Constant
Tref = 273.15 + 10 # Tref - K, Reference Temperature
Tc   = 304.1282 # Tc - K, Critical Temperature
Pc   = 73.773 # Pc - bar, Critical Pressure



# CO2 PHYSICAL PROPERTIES VARIATION WITH PRESSURE - REGRESSION
# In the process model, several CO2 properties change with pressure.
# The properties considered here are:
#   - Dynamic viscosity
#   - Compressibility factor, Z
#   - Density
#   - Isothermal compressibility
#
# These properties are first calculated using CoolProp.
# Polynomials are then fitted to the calculated values such that the process model can use the resulting correlations.
#
# COOLPROP: CoolProp is a thermophysical-property library used to calculate properties of fluids such as CO2.
# PROPSI(): Function from CoolProp. It is used to ask CoolProp for a specific physical property at a specified thermodynamic state.
#
# NOTE: Pressure is not represented with the same unit everywhere in the model.
# In several process-model equations, pressure is represented in bar.
# However, the pressure supplied to PropsSI() below is in Pa.
# 
# Units in the following sections: 
# Pressure: Pa
# Viscosity: kg/(m.s)
# Compressibility Factor, Z: Dimensionless
# Density: kg/m3
# Compressibility Values: 1/Pa

P_vals = collect(50e5:1e5:300e5) # create a vector of pressures from 50 bar to 300 bar in increments of 1 bar, converted to Pa, at Tref = 283.15 K (10°C)
mu_vals = [PropsSI("viscosity", "T", Tref, "P", P, "CO2") for P in P_vals] # vector of viscosities in kg/(m.s) at Tref = 283.15 K (10°C)
Z_vals = [PropsSI("Z", "T", Tref, "P", P, "CO2") for P in P_vals] # vector of compressibility factors, Z, dimensionless, at Tref = 283.15 K (10°C)
rho_vals = [PropsSI("D", "T", Tref, "P", P, "CO2") for P in P_vals]  # vector of densities in kg/m3, at Tref = 283.15 K (10°C)
compressibility_vals = [PropsSI("ISOTHERMAL_COMPRESSIBILITY", "T", Tref, "P", P, "CO2") for P in P_vals] # vector of compressibilities in 1/ Pa, at Tref = 283.15 K (10°C)

poly2(x, p) =  p[1] .+ p[2].*x .+ p[3].*x.^2 # Define a polynomial function of degree 2 for curve fitting. 
# The function takes an input x and a parameter vector p, and returns the value of the polynomial evaluated at x.

# Fit the model using LsqFit.jl. It finds polynomial coefficients that give the best fit
# between the calculated values from CoolProp (y_data) and values predicted by poly2 (x_data)

# Fit a second-order polynomial to CO2 viscosiy
fit_result_mu = curve_fit(poly2, P_vals, mu_vals, [1.0, 0.0, 0.0]) # x_data = P_vals, y_data = mu_vals, initial parameter guess = [1.0, 0.0, 0.0]

# Fit a second-order polynomial to CO2 density
fit_result_rho = curve_fit(poly2, P_vals, rho_vals, [1.0, 0.0, 0.0]) # x_data = P_vals, y_data = rho_vals, initial parameter guess = [1.0, 0.0, 0.0]

# Fit a second-order polynomial to CO2 compressibility
fit_result_compressibility = curve_fit(poly2, P_vals, compressibility_vals, [1.0, 0.0, 0.0]) # x_data = P_vals, y_data = compressibility_vals, initial parameter guess = [1.0, 0.0, 0.0]

# Fit a second-order polynomial to CO2 compressibility factor, Z
fit_result_Z = curve_fit(poly2, P_vals, Z_vals, [1.0, 0.0, 0.0]) # x_data = P_vals, y_data = Z_vals, initial parameter guess = [1.0, 0.0, 0.0]




# CAVITATION INDEX PARAMETERS
co2_vapor_pressure = 50 # bar



################################################################################################################################################################################
# ORTHOGONAL COLLOCATION PARAMETERS
################################################################################################################################################################################
# The mass balance equations in the dynamic process model are discretised using orthogonal collocation on finite elements,
# based on 3-point Gauss-Radau collocation and Lagrange polynomials. Each finite element represents one time step of length DT
# and contains D points along the collocation dimension d:
#   d = 1     Start of the finite element, representing the initial condition.
#   d = 2:D   Three Gauss-Radau collocation points, including the end point (d = D), representing the solution at the end
#             of the time step.
#
# The Lagrange polynomials approximate the state trajectories within each finite element. Adot is the corresponding
# collocation derivative matrix, where Adot'*x[1:D] gives the scaled time derivatives at the collocation points d = 2:D.
# These derivatives are used in the discretised mass balance equations implemented in model_sim.jl.


D = 4
Adot =

  [-4.139387691339813   1.739387691339811  -3.000000000000002
   3.224744871391587  -3.567840084690404   5.531972647421805
   1.167840084690405   0.775255128608409  -7.531972647421807
  -0.253197264742181   1.053197264742181   5.000000000000000]




################################################################################################################################################################################
# MODEL VARIABLES LIST
################################################################################################################################################################################
# model_vars contains the names of the variables used in the CO2 pipeline-injection process model.
# The names below are used to identify the different physical variables.

model_vars = ["p_in",
        "p_out",
        "w_in",
        "w_out",
        "dpdz_in",
        "dpdz_out",
        "Z",
        "Z_in",
        "Z_out",
        "rho",
        "rho_in",
        "rho_out",
        "reynold_in",
        "reynold_out",
        "fdarcy_in",
        "fdarcy_out",
        "choke_vlv_op",
        "deltap_wellhead_choke",
        "p_node",
        "p_average",
        "rho_pump_inlet",
        "rho_pump_outlet",
        "pump_work",
        "cavitation_idx",
        "head_meters",
        "q_pump",
        "speed_pump",
        "injectivity",
        "p_reservoir"
]
