##################################################################################################################################################
# STEADY-STATE MODEL
#
# This file defines the steady-state version of the first-principles CO2 pipeline-injection network. It is based on the
# same network model as model_sim.jl, but with the accumulation terms removed. Consequently, the model has no time
# dimension or collocation dimension, with a single value used for each (T_ss = 1 and d = 1). The model is solved once
# at the beginning of a simulation and serves two purposes:
#   1. Its states and inputs provide the initial conditions for the closed-loop simulation.
#   2. Its solution is used as the initial guess for the first simulation solve.
#
# The model is formulated as a nonlinear feasibility problem rather than an optimisation problem. The inputs are fixed,
# and the objective function is constant, so the solver only needs to find a consistent steady-state operating point.
#
# The implementation is based on the model_ss.jl file developed by Archana Kumaraswamy as part of the NMPC
# pipeline-injection project (2024–2027). It has been adapted and integrated into the present project for the five-well
# asymmetric network and the corresponding regulatory simulation setup.
##################################################################################################################################################

function steady_state()

    
    ##############################################################################################################################################
    # STEADY STATE MODEL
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
    # Create variables that describe the physical state of the CO2 network.

    # JuMP notation: @variable(model, variable_name[indices] >= lower_bound, start=initial_value)
    # @variable --> JuMP macro used to create optimisation variables
    # model --> the JuMP model the variable belongs to
    # variable_name --> name of the variable
    # k=1:K --> create one value for every arc k
    # k in pipe_idx --> create one value for every pipe segment k
    # j in node_idx --> create one value for every node j
    # k in all_vlv_idx --> create one value for every valve k
    # k in pump_idx --> create one value for every pump k
    # k in well_idx --> create one value for every well k
    # d=1 --> only one collocation point in the steady-state model
    # t=1:T_ss --> one steady-state time index
    # >= 0 --> pressure cannot be negative
    # start=... --> give Ipopt an initial guess

    # DEFINE GENERIC ARC VARIABLES
    @variable(model, p_in[k=1:K, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["p_in"]) # Create a variable for the inlet pressure of each arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, p_out[k=1:K, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["p_out"]) # Create a variable for the outlet pressure of each arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, w_in[k=1:K, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["w_in"]) # Create a variable for the inlet mass flow of each arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, w_out[k=1:K, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["w_out"]) # Create a variable for the outlet mass flow of each arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess

    # DEFINE PIPE SEGMENT VARIABLES AT INLET AND OUTLET
    @variable(model, reynold_in[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["reynold_in"]) # Create a variable for the inlet Reynolds number of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, reynold_out[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["reynold_out"]) # Create a variable for the outlet Reynolds number of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, fdarcy_in[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["fdarcy_in"]) # Create a variable for the inlet Darcy friction factor of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, fdarcy_out[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["fdarcy_out"]) # Create a variable for the outlet Darcy friction factor of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, dpdz_in[k in pipe_idx, d=1, t=1:T_ss], start=steady_state_initial_guess["dpdz_in"]) # Create a variable for the inlet pressure gradient of each pipe arc, with an initial guess from steady_state_initial_guess
    @variable(model, dpdz_out[k in pipe_idx, d=1, t=1:T_ss], start=steady_state_initial_guess["dpdz_out"]) # Create a variable for the outlet pressure gradient of each pipe arc, with an initial guess from steady_state_initial_guess

    # DEFINE LUMPED PIPE SEGMENT VARIABLES
    @variable(model, Z[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["Z"]) # Create a variable for the compressibility factor of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, Z_in[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["Z_in"]) # Create a variable for the inlet compressibility factor of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, Z_out[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["Z_out"]) # Create a variable for the outlet compressibility factor of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, rho[k in pipe_idx, d=1, t=1:T_ss]>=500, start=steady_state_initial_guess["rho"]) # Create a variable for the density of each pipe arc, with a lower bound of 500 and an initial guess from steady_state_initial_guess
    @variable(model, rho_in[k in pipe_idx, d=1, t=1:T_ss]>=500, start=steady_state_initial_guess["rho_in"]) # Create a variable for the inlet density of each pipe arc, with a lower bound of 500 and an initial guess from steady_state_initial_guess
    @variable(model, rho_out[k in pipe_idx, d=1, t=1:T_ss]>=500, start=steady_state_initial_guess["rho_out"]) # Create a variable for the outlet density of each pipe arc, with a lower bound of 500 and an initial guess from steady_state_initial_guess
    @variable(model, p_average[k in pipe_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["p_average"]) # Create a variable for the average pressure of each pipe arc, with a lower bound of 0 and an initial guess from steady_state_initial_guess

    # DEFINE CHOKE VALVE VARIABLES
    @variable(model, deltap_wellhead_choke[k in all_vlv_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["deltap_wellhead_choke"]) # Create a variable for the pressure drop across each choke valve, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, cavitation_idx[k in choke_vlv_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["cavitation_idx"]) # Create a variable for the cavitation index of each choke valve, with a lower bound of 0 and an initial guess from steady_state_initial_guess

    # DEFINE NODE VARIABLES
    @variable(model, p_node[j in node_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["p_node"]) # Create a variable for the pressure at each node, with a lower bound of 0 and an initial guess from steady_state_initial_guess

    # DEFINE PUMP VARIABLES
    @variable(model, pump_work[k in pump_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["pump_work"]) # Create a variable for the pump work of each pump, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, rho_pump_inlet[k in pump_idx, d=1, t=1:T_ss]>=200, start=steady_state_initial_guess["rho_pump_inlet"]) # Create a variable for the inlet density of each pump, with a lower bound of 200 and an initial guess from steady_state_initial_guess
    @variable(model, rho_pump_outlet[k in pump_idx, d=1, t=1:T_ss]>=200, start=steady_state_initial_guess["rho_pump_outlet"]) # Create a variable for the outlet density of each pump, with a lower bound of 200 and an initial guess from steady_state_initial_guess
    # speed_pump in particular must be started away from zero: the pump curve below is written in
    # affinity-scaled form with r = speed/3000 in the denominator, so a start of 0 makes head/r^2
    # blow up (~1e9) and Ipopt goes straight into restoration and converges to a locally
    # infeasible point. head_meters is started near its expected value for the same reason - to
    # keep the first residual evaluation well scaled.
    @variable(model, head_meters[k in pump_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["head_meters"]) # Create a variable for the head in meters of each pump, with a lower bound of 0 and an initial guess from steady_state_initial_guess
    @variable(model, q_pump[k in pump_idx, d=1, t=1:T_ss]>=0, start=steady_state_initial_guess["q_pump"]) # Create a variable for the flow rate of each pump, with a lower bound of 0 and an initial guess from steady_state_initial_guess

    # DEFINE RESERVOIR PARAMETERS
    # Well Injectivity & Reservoir Pressure
    @variable(model, injectivity[k in well_idx, d=1, t=1:T_ss]>=0) # Create a variable for the injectivity of each well, with a lower bound of 0
    @variable(model, p_reservoir[d=1, t=1:T_ss]>=0) # Create a variable for the reservoir pressure, with a lower bound of 0

    # DEFINE CONTROL INPUTS
    # Inputs are held constant over each finite element, so they have no collocation dimension.
    @variable(model, choke_vlv_op[k in all_vlv_idx, t=1:T_ss]>=0, start=steady_state_initial_guess["choke_vlv_op"])
    @variable(model, speed_pump[k in pump_idx, t=1:T_ss]>=0, start=steady_state_initial_guess["speed_pump"])



    ###############################################################################################################################################
    # EQUATIONS
    ###############################################################################################################################################
    # JuMP notation: @expression(model, expression_name[indices], mathematical_expression)
    # @expression --> JuMP macro used to define a calculated expression
    # model --> the JuMP model the expression belongs to
    # expression_name --> name of the calculated expression
    # [indices] --> specify for which combinations of indices the expression is created
    # mathematical_expression --> equation used to calculate the expression
    #
    # @constraint(model, [indices], equation)
    # @constraint --> JuMP macro used to define a physical or mathematical constraint
    # model --> the JuMP model the constraint belongs to
    # [indices] --> specify for which combinations of indices the constraint applies
    # equation --> mathematical relationship that must be satisfied by the model
    #
    # A constraint is an equation that must be satisfied by the model, while an expression is a calculated value that can be used in other equations or constraints. 
    # More details on the modelling equations can be found in the project thesis.

    # PUMP EQUATIONS
    # r is the speed ratio against the 3000 rpm reference speed at which the pump curve was fitted.
    # The head/flow relation is applied in affinity-scaled form, head/r^2 as a quadratic in q/r, so
    # that one curve covers the whole speed range.
    @expression(model, r[k in pump_idx, t=1:T_ss], speed_pump[k, t]/3000) # Calculate the speed ratio for each pump, with respect to the reference speed of 3000 rpm
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], head_meters[k, d, t]/(r[k, t]^2) == -6*(10^-5)*(q_pump[k, d, t]/r[k, t])^2 - 1.0917*(q_pump[k, d, t]/r[k, t]) + 2859.6) # Define the pump head equation 
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], p_out[k, d, t] - p_in[k, d, t] == head_meters[k, d, t]*0.5*(rho_pump_inlet[k, d, t] + rho_pump_outlet[k, d, t])*G*(10^-5)) # Define the pressure difference across pump
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], rho_pump_inlet[k, d, t] == p_in[k, d, t]*MW/R/poly2(p_in[k, d, t]*(10^5), fit_result_Z.param)/Tref) # Define the inlet density of pump using the ideal gas law and the compressibility factor (found by polynonomial fitting of CoolProp data)
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], rho_pump_outlet[k, d, t] == p_out[k, d, t]*MW/R/poly2(p_out[k, d, t]*(10^5), fit_result_Z.param)/Tref) # Define the outlet density of pump using the ideal gas law and the compressibility factor (found by polynonomial fitting of CoolProp data)
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], pump_work[k, d, t] == ( (p_out[k, d, t] - p_in[k, d, t])*(10^5)*w_in[k, d, t]/pump_efficiency[k]/(0.5*(rho_pump_inlet[k, d, t] + rho_pump_outlet[k, d, t])) )*DT/(3.6e9) ) # Pump work in MWh
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], w_in[k, d, t] == w_out[k, d, t]) # no accummulation across pump volumes
    @constraint(model, [k in pump_idx, d=1, t=1:T_ss], q_pump[k, d, t] == (w_in[k, d, t]/rho_pump_inlet[k, d, t])*3600) # Define the flow rate of each pump in m3/h, based on the inlet mass flow and inlet density

    # MOMENTUM BALANCE EQUATIONS
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], dpdz_in[k, d, t] == -(fdarcy_in[k, d, t]*(w_in[k, d, t]^2)/(2*DINNER[k]*ACROSS[k]*ACROSS[k]*rho_in[k, d, t]))/1e5 - (rho_in[k, d, t]*G*sin(Theta[k]*pi/180))/1e5) # Define the pressure gradient at the inlet of each pipe arc
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], dpdz_out[k, d, t] == -(fdarcy_out[k, d, t]*(w_out[k, d, t]^2)/(2*DINNER[k]*ACROSS[k]*ACROSS[k]*rho_out[k, d, t]))/1e5 - (rho_out[k, d, t]*G*sin(Theta[k]*pi/180))/1e5) # Define the pressure gradient at the outlet of each pipe arc
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], p_out[k, d, t] == p_in[k, d, t] + (LENGTH[k]/2)*(dpdz_in[k, d, t] + dpdz_out[k, d, t])) # Define the outlet pressure of each pipe arc based on the inlet pressure and the average pressure gradient across the pipe

    # COMPRESSIBILITY FACTOR
    # As in model_sim.jl, but with the extra Z <= 1 bounds below to keep the feasibility solve from
    # wandering into a physically meaningless branch of the quadratic fit.
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z[k, d, t] == poly2(p_average[k, d, t]*(10^5), fit_result_Z.param)) # Define the compressibility factor for each pipe arc based on the average pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z_in[k, d, t] == poly2(p_in[k, d, t]*(10^5), fit_result_Z.param)) # Define the inlet compressibility factor for each pipe arc based on the inlet pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z_out[k, d, t] == poly2(p_out[k, d, t]*(10^5), fit_result_Z.param)) # Define the outlet compressibility factor for each pipe arc based on the outlet pressure and a polynomial fit of CoolProp data
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], rho[k, d, t] == p_average[k, d, t]*MW/R/Z[k, d, t]/Tref) # Define the density for each pipe arc based on the average pressure, molecular weight, gas constant, compressibility factor, and reference temperature
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], rho_in[k, d, t] == p_in[k, d, t]*MW/R/Z_in[k, d, t]/Tref) #  Define the density for each pipe arc based on the inlet pressure, molecular weight, gas constant, compressibility factor, and reference temperature
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], rho_out[k, d, t] == p_out[k, d, t]*MW/R/Z_out[k, d, t]/Tref) # Define the density for each pipe arc based on the outlet pressure, molecular weight, gas constant, compressibility factor, and reference temperature
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z[k, d, t]     <= 1)  # Keep the compressibility factor within physically meaningful bounds
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z_in[k, d, t]  <= 1) # Keep the inlet compressibility factor within physically meaningful bounds
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], Z_out[k, d, t] <= 1) # Keep the outlet compressibility factor within physically meaningful bounds

    # DEFINE FRICTION FACTOR & REYNOLDS NUMBER
    # REYNOLDS NUMBER AND DARCY FRICTION FACTOR CALCULATION
    # Viscosity comes from the quadratic CoolProp fit.
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], reynold_in[k, d, t] ==  w_in[k, d, t]*DINNER[k]/(poly2(p_in[k, d, t]*(10^5), fit_result_mu.param)*ACROSS[k])) # Define the inlet Reynolds number for each pipe arc based on the inlet mass flow, inner diameter, viscosity (from a polynomial fit of CoolProp data), and cross-sectional area
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], reynold_out[k, d, t] ==  w_out[k, d, t]*DINNER[k]/(poly2(p_out[k, d, t]*(10^5), fit_result_mu.param)*ACROSS[k])) # Define the outlet Reynolds number for each pipe arc based on the outlet mass flow, inner diameter, viscosity (from a polynomial fit of CoolProp data), and cross-sectional area
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], fdarcy_in[k, d, t] == 1 / ( -1.8*log10(6.9/reynold_in[k, d, t] + (EPS/(DINNER[k]*3.7))^1.11) )^2) # Define the inlet Darcy friction factor for each pipe arc based on the inlet Reynolds number, inner diameter, and roughness (EPS)
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], fdarcy_out[k, d, t] == 1 / ( -1.8*log10(6.9/reynold_out[k, d, t] + (EPS/(DINNER[k]*3.7))^1.11) )^2) # Define the outlet Darcy friction factor for each pipe arc based on the outlet Reynolds number, inner diameter, and roughness (EPS)

    # AVERAGE PRESSURE CALCULATION
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], p_average[k, d, t] == (0.5*p_in[k, d, t] + (1/12)*dpdz_in[k, d, t]*LENGTH[k] + 0.5*p_out[k, d, t] - (1/12)*dpdz_out[k, d, t]*LENGTH[k])/1)  # Define the average pressure for each pipe arc based on the inlet and outlet pressures and the pressure gradients

    # VALVE EQUATIONS
    @constraint(model, [k in all_vlv_idx, d=1, t=1:T_ss], (w_in[k, d, t]/(VLV_2_CV[k]*(choke_vlv_op[k, t])))^2/(rho_out[nearest_pipe_idx[k], d, t]) == deltap_wellhead_choke[k, d, t]*(10^5)) # Define the pressure drop across each choke valve based on the inlet mass flow, valve coefficient, valve opening, and outlet density
    @constraint(model, [k in all_vlv_idx, d=1, t=1:T_ss], p_in[k, d, t] == p_out[k, d, t] + deltap_wellhead_choke[k, d, t]) # Define the inlet pressure of each valve based on the outlet pressure and the pressure drop across the valve
    @constraint(model, [k in all_vlv_idx, d=1, t=1:T_ss], w_in[k, d, t] == w_out[k, d, t]) # no accummulation across valve volumes
    @constraint(model, [k in all_vlv_idx, d=1, t=1:T_ss], p_in[k, d, t] >= p_out[k, d, t]) # Ensure the inlet pressure is not less than the outlet pressure

    # CAVITATION INDEX CALCULATION FOR CHOKE VALVES
    # Reported for information only; there is no cavitation_min constraint here in this steady state model.
    @constraint(model, [k in choke_vlv_idx, d=1, t=1:T_ss], cavitation_idx[k, d, t] == (p_in[k, d, t] - co2_vapor_pressure)/(p_in[k, d, t] - p_out[k, d, t])) # Define the cavitation index for each choke valve based on the inlet pressure, outlet pressure, and CO2 vapor pressure

    # PIPELINE NETWORK - DEFINE JUNCTIONS / CONNECTIONS
    # MASS BALANCE
    # Interior nodes have no volume, so inflow equals outflow.
    @constraint(model, [j in setdiff(node_idx, inlet_node, outlet_node), d=1, t=1:T_ss], sum(w_out[x, d, t] for x in incoming[j]) == sum(w_in[y, d, t] for y in outgoing[j])) # Define the mass balance at each interior node, ensuring that the sum of inflows equals the sum of outflows

    # PIPELINE NETWORK
    # PRESSURE EQUALITY AT NODES
    # A node has a single pressure, shared by every arc meeting it. At a branch point this is what couples the downstream arcs together.
    @constraint(model, [j in setdiff(node_idx, outlet_node), k in outgoing[j], d=1, t=1:T_ss], p_node[j, d, t] == p_in[k, d, t]) # Define the pressure equality at each node, ensuring that the node pressure equals the inlet pressure of each outgoing arc
    @constraint(model, [j in setdiff(node_idx, inlet_node), k in incoming[j], d=1, t=1:T_ss], p_node[j, d, t] == p_out[k, d, t])  # Define the pressure equality at each node, ensuring that the node pressure equals the outlet pressure of each incoming arc

    # BOUNDARY CONDITIONS FOR SYSTEM
    # Downstream: linear reservoir inflow, as in model_sim.jl.
    @constraint(model, [k in well_idx, d=1, t=1:T_ss], w_out[k, d, t] == (p_out[k, d, t] - p_reservoir[d, t])*injectivity[k, d, t]) # Define the outflow from each well based on the outlet pressure, reservoir pressure, and well injectivity
    # Upstream: BOTH the supply pressure and the total throughput are imposed here. Fixing the flow
    # is what pins down the operating point and hence the pump speed; p_in is fixed and it lets the flow follow from the pump curve.
    for t in 1:T_ss; fix(p_in[1, 1, t], P_IN; force=true); end # Fix the inlet pressure at the first arc to the nominal inlet pressure P_IN for all time steps
    for t in 1:T_ss; fix(w_in[1, 1, t], W_IN; force=true); end # Fix the inlet flow at the first arc to the nominal inlet flow W_IN for all time steps

    # CHOKE VALVE OPENINGS AND PUMP SPEED LIMITS 
    # The chokes are inputs here, not decisions: they are fixed at their nominal opening, leaving the
    # pump speed as the only degree of freedom the flow boundary condition can determine.
    for k in all_vlv_idx, t in 1:T_ss; fix(choke_vlv_op[k, t], CHOKE_VALVE_OP_SS[k]; force=true); end # Fix the choke valve openings to their nominal values for all time steps
    @constraint(model, [k in pump_idx, t=1:T_ss], speed_pump[k, t] <= speed_pump_max) # Define the upper limit for the speed of each pump
    @constraint(model, [k in pump_idx, t=1:T_ss], speed_pump[k, t] >= speed_pump_min) # Define the lower limit for the speed of each pump

    # STEADY STATE EQUATIONS FOR PIPE ARCS
    # No accumulation, so what enters a pipe arc also leaves it.
    @constraint(model, [k in pipe_idx, d=1, t=1:T_ss], w_out[k, d, t] == w_in[k, d, t]) # Define the mass balance for each pipe arc, ensuring that the outlet mass flow equals the inlet mass flow

    # FIX WELL INJECTIVITY AND RESERVOIR PRESSURE AT THEIR NOMINAL VALUES
    for k in well_idx, t in 1:T_ss; fix(injectivity[k, 1, t], well_injectivity[k]; force=true); end # Fix the injectivity (nominal reservoir inflow coefficient) of each well to its nominal value for all time steps
    for t in 1:T_ss; fix(p_reservoir[1, t], P_RES; force=true); end # Fix the reservoir pressure to its nominal value for all time steps

    # Constant objective: this is a square feasibility problem, solved only for a consistent
    # operating point, so there is nothing to optimise.
    @objective(model, Min, 1)



    ###############################################################################################################################################
    # SOLVE MODEL
    ###############################################################################################################################################
    # Set options for the Ipopt solver
    # set_optimizer_attribute --> function used to specify settings for the optimisation solver
    # model --> the JuMP model that will be solved
    # "print_level" --> controls how much information Ipopt prints while solving
    
    set_optimizer_attribute(model, "print_level", 5)


    # Set the maximum number of iterations Ipopt is allowed to use
    # "max_iter" --> maximum number of optimisation iterations
    set_optimizer_attribute(model, "max_iter", 5000)

    # Optional: specify the linear solver used by Ipopt
    # set_attribute --> function used to set an attribute for the model/solver
    # "linear_solver" --> specifies which linear algebra solver Ipopt should use
    # "ma27" --> MA27 linear solver
    # set_attribute(model, "linear_solver", "ma27") # Uncomment this line to use the MA27 linear solver instead of the default solver

    # Solve the optimisation/model
    # optimize! --> tells JuMP to send the model to Ipopt and solve it
    # ! --> indicates that the function modifies the model by adding the solution
    optimize!(model)
    
    # Retrieve the termination status of the solver
    # JuMP.termination_status(model) --> returns information about how the solver finished
    # status --> stores the returned termination status
    status = JuMP.termination_status(model)
    
    println(status) # print status



    ###############################################################################################################################################
    # PRINT ALL VARIABLE VALUES (comment out the loop below to silence)
    ###############################################################################################################################################
    # Print the value of every optimization variable after solving the model
    # all_variables(model) --> returns a list of all variables defined in the JuMP model
    for var in all_variables(model)
        println("Variable $(name(var)) = ", value(var))
    end

    return model
end
