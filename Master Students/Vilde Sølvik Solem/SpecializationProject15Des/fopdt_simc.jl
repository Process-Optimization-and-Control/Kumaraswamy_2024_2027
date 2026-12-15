#####################################################################
# FOPDT MODEL IDENTIFICATION AND SIMC PI TUNING
#
# This file defines functions for modelling and identifying FOPDT
# process dynamics from step-response data, and calculating PI
# controller parameters using the SIMC tuning rules.
#
# The identified process parameters (k, tau and theta) are used to
# determine the controller gain (Kc) and integral time (tauI).
#
# DEPENDENCIES:
#   LsqFit.jl              : Nonlinear curve fitting.
#   asymmetric_network.jl  : Provides DT, the simulation time step.
#####################################################################
#####################################################################


#####################################################################
# FOPDT MODEL
#####################################################################
# Calculates the process output following a step change in the input
# using a first-order plus dead-time (FOPDT) model. The output remains
# at its initial value until the dead time has passed, after which it
# approaches the new steady-state value exponentially.
#
# INPUTS:
#   t        : Time vector.
#   p        : Model parameters [tau, theta].
#   step_time: Time at which the input step occurs.
#   y0       : Initial process output.
#   Delta_y  : Total change in process output.
#
# OUTPUT:
#   y        : Modelled process response.

function fopdt_model(t, p, step_time, y0, Delta_y)
    
    # Extract parameters
    tau = p[1]
    theta = p[2]

    # Create an output vector `y` of the same size as `t`
    y = similar(t, eltype(p)) 

    # Loop through each time point
    for i in eachindex(t)
        if t[i] <= step_time + theta # check if step has not yet occurred or is within the dead time/delay
            y[i] = y0 # output remains at initial value before the step change
        else
            y[i] = y0 + Delta_y * (1 -exp(-(t[i] - step_time - theta)/tau)) # if dead time has passed, calculate the output based on the FOPDT equation
        end
    end
    return y
end


#####################################################################
# FOPDT IDENTIFICATION
#####################################################################
# Identifies the FOPDT parameters from measured input and output
# step-response data. The process gain is calculated from the total
# input and output changes, while tau and theta are estimated through
# nonlinear curve fitting of the FOPDT model to the measured response.
#
# INPUTS:
#   t         : Time vector.
#   y         : Measured process output.
#   u_initial : Input value before the step.
#   u_final   : Input value after the step.
#   step_time : Time at which the input step occurs.
#
# OUTPUT:
#   Named tuple containing the initial and final output values,
#   process gain, time constant, dead time, input and output changes,
#   and the curve-fitting result.

function identify_fopdt(t, y, u_initial, u_final, step_time)
    # Step size for input
    Delta_u = u_final - u_initial

    # Initial output (find t before the step, and find corresponding y-value)
    pre_idx = findlast(t .< step_time)
    y0 = y[pre_idx]

    # Calculate steady-state output 
    y_ss = y[end] # use the last data point

    # Output change
    Delta_y = y_ss - y0

    # Process gain
    k = Delta_y/Delta_u

    # 63.2% value
    y63 = y0 + 0.632 * Delta_y

    # Search for indices after the step
    post_idx = findall(t .>= step_time)

    if Delta_y > 0
        idx63_local = findfirst(y[post_idx] .>= y63)
    else
        idx63_local = findfirst(y[post_idx] .<= y63)
    end

    idx63 = post_idx[idx63_local]
    t63 = t[idx63]

    # Initial guesses
    tau_ig = max(t63 - step_time, 1e-3) # actual tau is tau = t63 - step_time - theta, but since we dont know theta we make an initial guess
    theta_ig = max(0.1 * tau_ig, 0.0) # initial guess for theta
    p0 = [tau_ig, theta_ig] # initial guesses for parameters


    # Define FOPDT model function for curve fitting to find theta and tau
    model(t, p) = fopdt_model(t, p, step_time, y0, Delta_y)

    lower_bound = [1e-3, 0.0] # lower bounds of parameters
    upper_bound = [maximum(t), maximum(t)-step_time] # upper bounds of parameters

    # Curvefit y-values from the model to the actual y-values to find the best fit parameters.
    fit = curve_fit(model, t, y, p0; lower = lower_bound, upper = upper_bound)

    # Extract fitted parameters
    p = coef(fit)
    tau_fit = p[1]
    theta_fit = p[2]

    # Return the identified parameters and the fitted model as a named tuple for easy access.
    return (
        y0 = y0,
        yss = y0 + Delta_y,
        k = k,
        tau = tau_fit,
        theta = theta_fit,
        Delta_u = Delta_u,
        Delta_y = Delta_y,
        fit = fit # return the fit object for further analysis if needed
    )
end




#####################################################################
# SIMC PI TUNING
#####################################################################
# Calculates PI controller parameters using the SIMC tuning rules
# and the identified FOPDT process model. The desired closed-loop
# time constant determines the controller tuning, while DT sets the
# minimum allowed value to avoid selecting a time constant shorter
# than the simulation time step.
#
# INPUTS:
#   k      : Process gain.
#   tau    : Process time constant.
#   theta  : Process dead time.
#   tau_c  : Desired closed-loop time constant (defaults to theta).
#
# OUTPUT:
#   Named tuple containing the controller gain (Kc), integral time
#   (tauI) and effective closed-loop time constant (tau_c).

function simc_pi(k, tau, theta; tau_c = theta) # tau_c is the desired closed-loop time constant, defaulting to theta if not provided.

    tau_c_eff = max(tau_c, DT) # ensure tau_c_eff is at least the simulation time step DT (then zero-division is avoided,too)
    
    # SIMC PI parameters
    Kc = tau/(k*(tau_c_eff + theta))
    tauI = min(tau, 4 * (tau_c_eff + theta))

    # Return the calculated PI controller parameters as a named tuple for easy access.
    return (
        Kc = Kc,
        tauI = tauI,
        tau_c = tau_c_eff)
end
