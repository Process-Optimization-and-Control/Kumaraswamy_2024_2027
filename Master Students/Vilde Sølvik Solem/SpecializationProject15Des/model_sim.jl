##################################################################################################################################################
# SIMULATION MODEL
#
# This file defines the plant model, representing the first-principles CO2 pipeline-injection network discretised using
# an orthogonal collocation scheme. The model is solved over a single finite element (T_sim = 1), with the inputs held
# constant during the simulation step. It is formulated as a nonlinear feasibility problem, where the objective is to find
# a consistent trajectory over the finite element rather than to optimise an objective function.
#
# The implementation is based on the model_sim.jl file developed by Archana Kumaraswamy as part of the NMPC
# pipeline-injection project (2024–2027). It has been adapted and integrated into the present project for the five-well
# asymmetric network and the corresponding regulatory simulation setup.
##################################################################################################################################################

function sim_model_build()

    ##############################################################################################################################################
    # SIMULATION MODEL
    ##############################################################################################################################################
    # Create a JuMP optimisation model and tell JuMP to use Ipopt as the solver.
    # Model(...): Creates an empty JuMP model.
    # Ipopt.Optimizer: Tells JuMP that Ipopt will be used to solve the model.
    # Even though this is called an "optimisation model", we use it
    # here mainly to solve a set of nonlinear equations and constraints

    model = Model(Ipopt.Optimizer)

    ###############################################################################################################################################
    # DEFINE VARIABLES
    ###############################################################################################################################################
    # Create variables for every arc, collocation point, and simulation element.
    #
    # JuMP notation: @variable(model, variable_name[indices] >= lower_bound)
    # @variable --> JuMP macro used to create optimisation variables
    # model --> the JuMP model the variables belong to
    # p_in --> inlet pressure of each arc
    # k=1:K --> create one variable for every arc in the network
    # k in pipe_idx --> create one variable for every pipe arc in the network
    # j in node_idx --> create one variable for every node in the network
    # k in all_vlv_idx --> create one variable for every valve in the network
    # k in pump_idx --> create one variable for every pump in the network
    # k in well_idx --> create one variable for every well in the network
    # d=2:D --> create variables at collocation points 2 through D;
    #           d=1 represents the initial condition of the simulation element
    # t=1:T_sim --> create variables for every simulation element/time step
   
    # DEFINE GENERIC ARC VARIABLES
    @variable(model, p_in[k=1:K, d=2:D, t=1:T_sim]>=0) # Create a variable for the inlet pressure of every arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, p_out[k=1:K, d=2:D, t=1:T_sim]>=0) # Create a variable for the outlet pressure of every arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, w_in[k=1:K, d=2:D, t=1:T_sim]>=0) # Create a variable for the inlet mass flow of every arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, w_out[k=1:K, d=2:D, t=1:T_sim]>=0) # Create a variable for the outlet mass flow of every arc, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE PIPE SEGMENT VARIABLES AT INLET AND OUTLET
    @variable(model, reynold_in[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the Reynolds number at the inlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, reynold_out[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the Reynolds number at the outlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, fdarcy_in[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the Darcy friction factor at the inlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, fdarcy_out[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the Darcy friction factor at the outlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, dpdz_in[k in pipe_idx, d=2:D, t=1:T_sim]) # Create a variable for the pressure drop per unit length at the inlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, dpdz_out[k in pipe_idx, d=2:D, t=1:T_sim]) # Create a variable for the pressure drop per unit length at the outlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE LUMPED PIPE SEGMENT VARIABLES
    @variable(model, Z[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the compressibility factor at every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, Z_in[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the compressibility factor at the inlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, Z_out[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the compressibility factor at the outlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, rho[k in pipe_idx, d=1:D, t=1:T_sim]>=500) # Create a variable for the density at every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, rho_in[k in pipe_idx, d=2:D, t=1:T_sim]>=500) # Create a variable for the density at the inlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, rho_out[k in pipe_idx, d=2:D, t=1:T_sim]>=500) # Create a variable for the density at the outlet of every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, p_average[k in pipe_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the average pressure at every pipe arc, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE CHOKE VALVE VARIABLES
    @variable(model, deltap_wellhead_choke[k in all_vlv_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the pressure drop across every choke valve, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, cavitation_idx[k in choke_vlv_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the cavitation index at every choke valve, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE NODE VARIABLES
    @variable(model, p_node[j in node_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the pressure at every node, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE PUMP VARIABLES
    @variable(model, pump_work[k in pump_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the work done by every pump, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, rho_pump_inlet[k in pump_idx, d=2:D, t=1:T_sim]>=200) # Create a variable for the density at the inlet of every pump, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, rho_pump_outlet[k in pump_idx, d=2:D, t=1:T_sim]>=200) # Create a variable for the density at the outlet of every pump, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, head_meters[k in pump_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the head of every pump, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, q_pump[k in pump_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the flow rate of every pump, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE RESERVOIR PARAMETERS
    # Well Injectivity & Reservoir Pressure.
    # These two are declared as variables only such that they can be fixed to a new value at each
    # sample without rebuilding the model; they are never free for the optimiser.
    @variable(model, injectivity[k in well_idx, d=2:D, t=1:T_sim]>=0) # Create a variable for the injectivity of every well, at every collocation point, and for every simulation element (except at initial condition d=1)
    @variable(model, p_reservoir[d=2:D, t=1:T_sim]>=0) # Create a variable for the reservoir pressure, at every collocation point, and for every simulation element (except at initial condition d=1)

    # DEFINE CONTROL INPUTS - no collocation variables
    # Inputs are held constant over each finite element, so they have no collocation dimension.
    @variable(model, choke_vlv_op[k in all_vlv_idx, t=1:T_sim]>=0)
    @variable(model, speed_pump[k in pump_idx, t=1:T_sim]>=0)

    ###############################################################################################################################################
    # EQUATIONS
    ###############################################################################################################################################
    # JuMP notation: @constraint(model, [indices], equation)
    # @constraint --> JuMP macro used to define a physical relationship
    # k in pipe_idx --> apply the equation to every pipe arc
    # j in node_idx --> apply the equation to every node
    # k in all_vlv_idx --> apply the equation to every valve
    # k=1:K --> apply the equation to every arc in the network
    # k in pump_idx --> apply the equation to every pump
    # k in well_idx --> apply the equation to every well
    # t=1:T_sim --> apply the equation for every simulation element
    # d=2:D --> apply the equation to every collocation point except the initial condition d=1

    # JuMP notation: @expression(model, expression_name[indices], mathematical_expression)
    # @expression --> JuMP macro used to define a calculated expression
    # model --> the JuMP model the expression belongs to
    # expression_name --> name of the calculated expression
    # [indices] --> specify for which combinations of indices the expression is created
    # mathematical_expression --> equation used to calculate the expression
    #
    # A constraint is an equation that must be satisfied by the model, while an expression is a calculated value that can be used in other equations or constraints. 
    # More details on the modelling equations can be found in the project thesis.
    
    
    # COLLOCATION EQUATION FOR MASS BALANCE
    # Adot' * rho[k,1:D,t] --> represents the time derivative of density at the collocation points
    # DT / V[k] --> scales the mass balance according to the length of the simulation element and the pipe volume
    # w_in - w_out --> net mass flow into the pipe arc
    # .== --> element-by-element equality because the equation is applied simultaneously to the collocation points d=2:D
    @constraint(model, [k in pipe_idx, t=1:T_sim],
    Adot'*rho[k, 1:D, t]  .== (DT / V[k]) * (w_in[k, 2:D, t] - w_out[k, 2:D, t]))

    # PUMP EQUATIONS
    # r is the speed ratio against the 3000 rpm reference speed at which the pump curve was fitted.
    # The head/flow relation is applied in affinity-scaled form, head/r^2 as a quadratic in q/r, so
    # that one curve covers the whole speed range.
    @expression(model, r[k in pump_idx, t=1:T_sim], speed_pump[k, t]/3000)
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], head_meters[k, d, t]/(r[k, t]^2) == -6*(10^-5)*(q_pump[k, d, t]/r[k, t])^2 - 1.0917*(q_pump[k, d, t]/r[k, t]) + 2859.6) # Define the pump head equation
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], p_out[k, d, t] - p_in[k, d, t] == head_meters[k, d, t]*0.5*(rho_pump_inlet[k, d, t] + rho_pump_outlet[k, d, t])*G*(10^-5)) # Define the pressure difference across each pump
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], rho_pump_inlet[k, d, t] == p_in[k, d, t]*MW/R/poly2(p_in[k, d, t]*(10^5), fit_result_Z.param)/Tref) # Define the inlet density of pump using the ideal gas law and the compressibility factor (found by polynonomial fitting of CoolProp data)
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], rho_pump_outlet[k, d, t] == p_out[k, d, t]*MW/R/poly2(p_out[k, d, t]*(10^5), fit_result_Z.param)/Tref) # Define the outlet density of pump using the ideal gas law and the compressibility factor (found by polynonomial fitting of CoolProp data)
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], pump_work[k, d, t] == ( (p_out[k, d, t] - p_in[k, d, t])*(10^5)*w_in[k, d, t]/pump_efficiency[k]/(0.5*(rho_pump_inlet[k, d, t] + rho_pump_outlet[k, d, t])) )*DT/(3.6e9) ) # Pump work in MWh
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], w_in[k, d, t] == w_out[k, d, t]) # no accummulation across pump volumes
    @constraint(model, [k in pump_idx, d=2:D, t=1:T_sim], q_pump[k, d, t] == (w_in[k, d, t]/rho_pump_inlet[k, d, t])*3600) # Define the flow rate of each pump in m3/h, based on the inlet mass flow and inlet density

    # MOMENTUM BALANCE EQUATIONS
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], dpdz_in[k, d, t] == -(fdarcy_in[k, d, t]*(w_in[k, d, t]^2)/(2*DINNER[k]*ACROSS[k]*ACROSS[k]*rho_in[k, d, t]))/1e5 - (rho_in[k, d, t]*G*sin(Theta[k]*pi/180))/1e5) # Define pressure gradient at inlet of each pipe arc
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], dpdz_out[k, d, t] == -(fdarcy_out[k, d, t]*(w_out[k, d, t]^2)/(2*DINNER[k]*ACROSS[k]*ACROSS[k]*rho_out[k, d, t]))/1e5 - (rho_out[k, d, t]*G*sin(Theta[k]*pi/180))/1e5) # Define pressure gradient at outlet of each pipe arc
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], p_out[k, d, t] == p_in[k, d, t] + (LENGTH[k]/2)*(dpdz_in[k, d, t] + dpdz_out[k, d, t])) # Define the pressure drop across each pipe arc, based on the average of the inlet and outlet pressure gradients

    # COMPRESSIBILITY FACTOR
    # Z is taken from the quadratic CoolProp fit at the local pressure, and density follows from the
    # real gas law. Evaluated separately at the arc average, inlet and outlet.
    # NOTE: model_ss.jl additionally bounds Z <= 1; that bound is deliberately not imposed here.
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], Z[k, d, t] == poly2(p_average[k, d, t]*(10^5), fit_result_Z.param)) # Define the compressibility factor for each pipe arc based on the average pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], Z_in[k, d, t] == poly2(p_in[k, d, t]*(10^5), fit_result_Z.param)) # Define the compressibility factor for each pipe arc based on the inlet pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], Z_out[k, d, t] == poly2(p_out[k, d, t]*(10^5), fit_result_Z.param)) # Define the compressibility factor for each pipe arc based on the outlet pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], rho[k, d, t] == p_average[k, d, t]*MW/R/Z[k, d, t]/Tref) # Define the density for each pipe arc based on the average pressure, molecular weight, gas constant, compressibility factor, and reference temperature
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], rho_in[k, d, t] == p_in[k, d, t]*MW/R/Z_in[k, d, t]/Tref) # Define the density for each pipe arc based on the inlet pressure, molecular weight, gas constant, compressibility factor, and reference temperature
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], rho_out[k, d, t] == p_out[k, d, t]*MW/R/Z_out[k, d, t]/Tref) # Define the density for each pipe arc based on the outlet pressure, molecular weight, gas constant, compressibility factor, and reference temperature

    # DEFINE FRICTION FACTOR & REYNOLDS NUMBER
    # REYNOLDS NUMBER AND DARCY FRICTION FACTOR CALCULATION
    # Viscosity comes from the quadratic CoolProp fit.
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], reynold_in[k, d, t] ==  w_in[k, d, t]*DINNER[k]/(poly2(p_in[k, d, t]*(10^5), fit_result_mu.param)*ACROSS[k])) # Define the Reynolds number at the inlet of each pipe arc based on the inlet mass flow, inner diameter, viscosity (from a polynomial fit of CoolProp data), and cross-sectional area
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], reynold_out[k, d, t] ==  w_out[k, d, t]*DINNER[k]/(poly2(p_out[k, d, t]*(10^5), fit_result_mu.param)*ACROSS[k])) # Define the Reynolds number at the outlet of each pipe arc based on the outlet mass flow, inner diameter, viscosity (from a polynomial fit of CoolProp data), and cross-sectional area
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], fdarcy_in[k, d, t] == 1 / ( -1.8*log10(6.9/reynold_in[k, d, t] + (EPS/(DINNER[k]*3.7))^1.11) )^2) # Define the Darcy friction factor at the inlet of each pipe arc based on the inlet Reynolds number and roughness
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], fdarcy_out[k, d, t] == 1 / ( -1.8*log10(6.9/reynold_out[k, d, t] + (EPS/(DINNER[k]*3.7))^1.11) )^2) # Define the Darcy friction factor at the outlet of each pipe arc based on the outlet Reynolds number and roughness

    # AVERAGE PRESSURE CALCULATION
    @constraint(model, [k in pipe_idx, d=2:D, t=1:T_sim], p_average[k, d, t] == (0.5*p_in[k, d, t] + (1/12)*dpdz_in[k, d, t]*LENGTH[k] + 0.5*p_out[k, d, t] - (1/12)*dpdz_out[k, d, t]*LENGTH[k])/1) # Define the average pressure for each pipe arc based on the inlet and outlet pressures, pressure gradients, and pipe length

    # VALVE EQUATIONS
    # Valves are treated as zero-volume elements: the flow passes straight through and the only
    # effect is a pressure drop. The drop is forced to be non-negative so that flow cannot reverse
    # through a choke.
    # Orifice equation w = VLV_2_CV*opening*sqrt(rho*dP).
    # The density is taken from the outlet of the pipe arc immediately upstream of the valve.
    @constraint(model, [k in all_vlv_idx, d=2:D, t=1:T_sim], (w_in[k, d, t]/(VLV_2_CV[k]*(choke_vlv_op[k, t])))^2/(rho_out[nearest_pipe_idx[k], d, t]) == deltap_wellhead_choke[k, d, t]*(10^5)) # Define the valve equation for each choke valve based on the inlet mass flow, valve coefficient, opening, and density
    @constraint(model, [k in all_vlv_idx, d=2:D, t=1:T_sim], p_in[k, d, t] == p_out[k, d, t] + deltap_wellhead_choke[k, d, t]) # Define the pressure drop across each choke valve based on the inlet and outlet pressures and the pressure drop across the valve
    @constraint(model, [k in all_vlv_idx, d=2:D, t=1:T_sim], w_in[k, d, t] == w_out[k, d, t]) # Define the mass balance for each choke valve, ensuring that the outlet mass flow equals the inlet mass flow
    @constraint(model, [k in all_vlv_idx, d=2:D, t=1:T_sim], p_in[k, d, t] >= p_out[k, d, t]) # Define the pressure drop across each choke valve to be non-negative, ensuring that flow cannot reverse through the valve

    # CAVITATION INDEX CALCULATION FOR CHOKE VALVES
    # Cavitation index = (p_in - p_vapour)/(p_in - p_out)
    @constraint(model, [k in choke_vlv_idx, d=2:D, t=1:T_sim], cavitation_idx[k, d, t] == (p_in[k, d, t] - co2_vapor_pressure)/(p_in[k, d, t] - p_out[k, d, t])) # Define the cavitation index for each choke valve based on the inlet pressure, vapor pressure, and outlet pressure

    # PIPELINE NETWORK - DEFINE JUNCTIONS / CONNECTIONS
    # MASS BALANCE
    # Interior nodes have no volume, so inflow equals outflow.
    @constraint(model, [j in setdiff(node_idx, inlet_node, outlet_node), d=2:D, t=1:T_sim], sum(w_out[x, d, t] for x in incoming[j]) == sum(w_in[y, d, t] for y in outgoing[j])) # Define the mass balance for each interior node, ensuring that the sum of the outlet mass flows from incoming arcs equals the sum of the inlet mass flows to outgoing arcs

    # PIPELINE NETWORK
    # PRESSURE EQUALITY AT NODES
    # A node has a single pressure, shared by every arc meeting it. At a branch point this is what
    # couples the two downstream arcs together.
    @constraint(model, [j in setdiff(node_idx, outlet_node), k in outgoing[j], d=2:D, t=1:T_sim], p_node[j, d, t] == p_in[k, d, t]) # Define the pressure equality at each node, ensuring that the node pressure equals the inlet pressure of every outgoing arc
    @constraint(model, [j in setdiff(node_idx, inlet_node), k in incoming[j], d=2:D, t=1:T_sim], p_node[j, d, t] == p_out[k, d, t]) # Define the pressure equality at each node, ensuring that the node pressure equals the outlet pressure of every incoming arc


    # BOUNDARY CONDITIONS FOR SYSTEM
    # Downstream: linear reservoir inflow, driven by the bottom-hole to reservoir pressure difference.
    @constraint(model, [k in well_idx, d=2:D, t=1:T_sim], w_out[k, d, t] == (p_out[k, d, t] - p_reservoir[d, t])*injectivity[k, d, t]) # Define the mass flow out of each well based on the outlet pressure, reservoir pressure, and injectivity
    # Upstream: fixed supply pressure at the pump inlet.
    
    @constraint( model, inlet_pressure_constraint[d=2:D, t=1:T_sim], p_in[1, d, t] == P_IN) # Define the inlet pressure at the pump inlet to be equal to the fixed supply pressure P_IN for all collocation points and simulation elements

    # FIX WELL INJECTIVITY AND RESERVOIR PRESSURE AT THEIR NOMINAL VALUES
    for d in 2:D, k in well_idx, t in 1:T_sim; fix(injectivity[k, d, t], well_injectivity[k]; force=true); end # Fix the injectivity (nominal reservoir inflow coefficient) of each well to its nominal value for all collocation points and simulation elements
    for d in 2:D, t in 1:T_sim; fix(p_reservoir[d, t], P_RES; force=true); end # Fix the reservoir pressure to its nominal value for all collocation points and simulation elements

    return model
end
