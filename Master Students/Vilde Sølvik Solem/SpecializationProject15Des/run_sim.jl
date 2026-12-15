########################################################################################################################################################################################################################
# SIMULATION MODEL DRIVER
#
# This function advances the dynamic process simulation in time by one simulation step, corresponding to one collocation
# finite element. By repeatedly calling this function, the time-dependent response of the process can be simulated over
# the desired simulation period.
#
# The manipulated variables supplied through `var_input` are fixed at their specified values and held constant throughout
# the simulation element. The current process state is used as the initial condition, and the dynamic
# process model is solved to determine the process state at the end of the element.
#
# The resulting end-of-element state is returned as `new_initial_con` and used as the initial condition for the following
# simulation step. In this way, the process state is propagated forward in time throughout the simulation.
#
# INPUTS:
# initial_con --> Current process state at the beginning of the simulation step. This is normally the state obtained
#                 from the previous simulation step.
# var_input --> Manipulated-variable values applied during the current simulation step, e.g. choke valve openings and
#               pump speed.
# sim_t --> Current simulation time/sample, used when logging the solver status.
# model --> Dynamic first-principles process model used to simulate the network.
#
# OUTPUTS:
# new_initial_con --> Process state at the end of the current simulation step, extracted at the final collocation point.
#                     This becomes the initial condition for the next simulation step.
# sim_status --> Termination status returned by the solver.
#
#
#
# The implementation is based on the run_sim.jl file developed by Archana Kumaraswamy as part of the NMPC
# pipeline-injection project (2024–2027), and has been adapted for the regulatory control simulation setup.
########################################################################################################################################################################################################################


function run_simulator(initial_con, var_input, sim_t, model)

    # println(var_input) # Print applied manipulated-variable values for debugging.
    
    # FIX MANIPULATED INPUTS
    # Each input is fixed at its specified value for the current simulation
    # element and is therefore held constant throughout the element.
    for varname in u_vars # Loop through each manipulated variable (MV)
    var = model[Symbol(varname)] # Get the corresponding JuMP variable from the model
        for k in axes(var)[1] # Loop through all elements/indices of the MV
            fix(var[k, 1], var_input[varname][Name(k), 1]; force=true) # Fix each MV element to its applied input value for this simulation step
        end
    end

    # ASSIGN INITIAL CONDITIONS TO STATES AND ALGEBRAIC VARIABLES
    # Use the process state from the previous simulation step as the starting point
    # for the current step. Variables with a d = 1 point (only rho here) are
    # fixed to their previous values. For the other variables, the previous values
    # are used as initial guesses to help the solver converge.

    for varname in keys(initial_con)
        var = model[Symbol(varname)]
        tuple_of_idx = axes(var)

        for idx in Iterators.product(tuple_of_idx...)
            if idx[end-1] == 1
                fix.(var[idx...], initial_con[varname][Name.((idx))...]; force=true)
            else
                idx_modified = Base.setindex(idx, 1, length(idx)-1)
                set_start_value(var[idx...], initial_con[varname][Name.((idx_modified))...])
            end
        end
    end

    
    # SOLVE MODEL
    # The simulation model is solved as a feasibility problem.
    #
    # The objective is set to zero because the purpose of this model is to
    # simulate the process for the specified inputs, rather than to optimize
    # an objective function.
    #
    # The manipulated variables and the initial process state are fixed.
    # The solver then determines the remaining states and variables such
    # that the process model equations and constraints are satisfied.

    # Suppress detailed solver output.
    set_optimizer_attribute(model, "print_level", 0)

    # Optional linear solver:
    # set_attribute(model, "linear_solver", "ma27")

    # Solve the simulation model.
    optimize!(model)

    # Retrieve the solver termination status.
    sim_status = JuMP.termination_status(model)

    # Check whether the simulation model was successfully solved.
    if sim_status != MOI.LOCALLY_SOLVED && sim_status != MOI.OPTIMAL
        println("Simulation Model did not converge to global or local optima")
        println(sim_status)
    else
        println("Simulation Model converged")
    end

    # LOG SIMULATION STATUS TO TEXT FILE
    # Append the termination status for every simulation run to a single log file in case_dir.
    status_log_path = joinpath(case_dir, "sim_status.txt")
    open(status_log_path, sim_t == DT ? "w" : "a") do io
        println(io, "t=$(sim_t)  status=$(sim_status)")
    end

    
    # EXTRACT NEW SIMULATION RESULTS
    # Extract the process state at the end of the current simulation element.
    # The model contains variables at several collocation points within
    # the finite element. Only the state at d = D is needed after the simulation. This state is
    # returned as `new_initial_con` and becomes the initial condition for
    # the next simulation step.
    # The manipulated variables are excluded here because they are supplied
    # separately through `var_input`.
    # `sim_arr` is converted to a standard Julia Array. Therefore, the
    # collocation point is identified by its position in the array rather
    # than by its NamedArray label.
    # The collocation dimension is the second-to-last dimension: ... × d × time



    new_initial_con = Dict()

    for varname in setdiff(model_vars, u_vars)

        # Extract the numerical values of the model variable after solving.
        # `value.` obtains the solved value of each JuMP variable and
        # `Array` converts the result to an ordinary Julia Array.
        sim_arr = Array(value.(model[Symbol(varname)]))

        # Get the dimension/index information from the model variable.
        var_axes = axes(model[Symbol(varname)])

        # Determine the number of dimensions in the simulation array.
        n = ndims(sim_arr)

        # Find the position of the final collocation point.
        # The collocation dimension is the second-to-last dimension.
        d_end = size(sim_arr, n-1)

        # Extract only the final collocation point, d = D.
        ic_data = sim_arr[ntuple(i -> i == n-1 ? (d_end:d_end) : (i == n ? (1:1) : Colon()), n )...]

        # Construct dimension labels for the extracted state snapshot.
        # Replace the collocation and final dimensions with single labels (1:1),
        # giving `new_initial_con` the same single-snapshot structure as `initial_con`.
        new_axes = (var_axes[1:end-2]..., 1:1, 1:1)

        # Store the extracted end-of-element state as a NamedArray.
        # The NamedArray preserves the labels of the physical dimensions
        # while storing only the state needed for the next simulation step.
        new_initial_con[varname] = NamedArray(ic_data, new_axes)
    end

    return new_initial_con, sim_status
end