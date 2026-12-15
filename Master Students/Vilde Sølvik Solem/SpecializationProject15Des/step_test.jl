#####################################################################
# STEP TEST FUNCTION
#####################################################################

# Simulates the process response to a step change in one manipulated
# variable (pump speed or choke valve opening).
#
# The simulation starts from the specified steady-state operating
# point. At the selected step time, the chosen input is changed to
# the specified step value, while all other inputs remain unchanged.
#
# The process variables and manipulated variables are stored at
# every time step in a NamedArray, allowing the resulting responses
# to be used for FOPDT model identification and controller tuning.

function run_step_test(
    initial_con,
    initial_pump,
    initial_choke,
    sim_model,
    step_variable,
    step_index,
    step_time,
    step_value
)

    # ---------------------------------------------------------------
    # INITIAL INPUT VALUES
    # ---------------------------------------------------------------

    # Copy the initial steady-state values of the manipulated variables.
    # These values are used as the baseline throughout the simulation.
    steady_choke = copy(initial_choke)
    steady_pump = copy(initial_pump)


    # ---------------------------------------------------------------
    # INITIAL RESULTS
    # ---------------------------------------------------------------

    # Initialize the results dictionary with the steady-state process
    # variables and the corresponding initial manipulated variables.
    results = copy(initial_con)
    results["choke_vlv_op"] = steady_choke
    results["speed_pump"] = steady_pump


    # ---------------------------------------------------------------
    # SIMULATION LOOP
    # ---------------------------------------------------------------

    # Initialize the result counter and current process conditions.
    # The first column contains the initial steady-state values.
    ctr = 2
    current_initial_con = copy(initial_con)

    for time in DT:DT:NT

        # Reset the applied inputs to their initial steady-state values.
        # This ensures that only the selected input is changed.
        applied_choke = copy(steady_choke)
        applied_pump = copy(steady_pump)


        # -----------------------------------------------------------
        # APPLY STEP
        # -----------------------------------------------------------

        # Apply the step change once the specified step time is reached.
        # The selected manipulated variable is changed, while the
        # remaining inputs are kept at their initial values.
        if time >= step_time

            if step_variable == :speed_pump

                # Apply the step change to the selected pump.
                applied_pump[Name(step_index), 1] = step_value

            elseif step_variable == :choke_vlv_op

                # Apply the step change to the selected choke valve.
                applied_choke[Name(step_index), 1] = step_value

            end
        end


        # -----------------------------------------------------------
        # INPUT DICTIONARY
        # -----------------------------------------------------------

        # Collect the applied manipulated variables in a dictionary
        # to provide the inputs required by the process simulator.
        applied_input = Dict(
            "choke_vlv_op" => applied_choke,
            "speed_pump" => applied_pump
        )


        # -----------------------------------------------------------
        # SIMULATE
        # -----------------------------------------------------------

        # Simulate the process over the current time interval using
        # the updated inputs and the previous process conditions.
        new_initial_con, sim_status = run_simulator(
            current_initial_con,
            applied_input,
            time,
            sim_model
        )


        # -----------------------------------------------------------
        # STORE PROCESS RESULTS
        # -----------------------------------------------------------

        # Append the newly calculated process variables to the results.
        # The NamedArray dimensions and indices are preserved, while
        # the time dimension is extended by one column.
        for varname in keys(new_initial_con)

            inds = names(new_initial_con[varname])
            n_dims = length(inds)

            inds[end] = 1:ctr

            data = cat(
                parent(results[varname]),
                parent(new_initial_con[varname]);
                dims = n_dims
            )

            results[varname] = NamedArray(data, Tuple(inds))

        end


        # -----------------------------------------------------------
        # STORE MANIPULATED VARIABLES
        # -----------------------------------------------------------

        # Append the applied choke valve openings to the results.
        data_choke = cat(
            parent(results["choke_vlv_op"]),
            parent(applied_choke);
            dims = 2
        )

        results["choke_vlv_op"] = NamedArray(
            data_choke,
            (all_vlv_idx, 1:ctr)
        )

        # Append the applied pump speed to the results.
        data_pump = cat(
            parent(results["speed_pump"]),
            parent(applied_pump);
            dims = 2
        )

        results["speed_pump"] = NamedArray(
            data_pump,
            (pump_idx, 1:ctr)
        )


        # -----------------------------------------------------------
        # UPDATE FOR NEXT TIME STEP
        # -----------------------------------------------------------

        # Increment the result counter and use the latest process
        # conditions as the initial conditions for the next simulation.
        ctr += 1
        current_initial_con = new_initial_con

    end

    # Return the complete process and input responses from the step test.
    return results
end