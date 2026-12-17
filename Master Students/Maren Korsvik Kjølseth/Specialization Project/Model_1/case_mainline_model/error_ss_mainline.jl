using Statistics, DataFrames, CSV

#--------------------------------------------------------------------------
# Error between model and LedaFlow
#--------------------------------------------------------------------------
function calc_errors(model, lf_values, x, name, unit)
    res = model .- lf_values              # error (model - LedaFlow)
    rel = abs.(res) ./ abs.(lf_values) .* 100   # relative error in %
    kmax = argmax(rel)                    # worst point

    MAE  = mean(abs.(res))
    RMSE = sqrt(mean(res .^ 2))
    MAPE = mean(rel)
    MaxD = maximum(rel)
   

    println("---------- Profile error: ", name, " ----------")
    println("MAE  = ", round(MAE,  sigdigits=4), " ", unit)     # mean absolute error
    println("RMSE = ", round(RMSE, sigdigits=4), " ", unit)     # root mean square error
    println("MAPE = ", round(MAPE, digits=2), " %")             # mean relative error
    println("MaxD = ", round(MaxD, digits=2), " %")             # largest relative error
    println("MaxD at x = ", round(x[kmax], digits=1), " m")     # where the largest error is
    println()

    return MAE, RMSE, MAPE, MaxD, x[kmax]
end

#--------------------------------------------------------------------------
# Profile errors: model vs LedaFlow
#--------------------------------------------------------------------------
function profile_errors(lf, sol, xa, xn, N, case_name)

    #----------------------------------------------------------------------
    # LedaFlow rows at the model points
    #----------------------------------------------------------------------
    # N = number of arcs in the model (1000m step from 0-L --> 39 arcs)
    # N_lf = number of ~100 m steps in LedaFlow (0 to L=39000 m)
    N_lf = length(lf.M_mainline_ss1) - 1

    if N_lf % N != 0
        @warn "N = $N does not divide N_lf = $N_lf, skipping $case_name"
        return nothing
    end

    k = N_lf ÷ N                             # LedaFlow steps per model arc

    # Rows after LedaFlow is flipped to model direction. Only rows = model points are used for comparison.
    rows_M  = 1:k:N_lf+1                     # ends of each arc
    rows_pT = (k+1)÷2:k:N_lf                 # middle of each arc. (÷ = integer division, rounds down) 
    
    # Example: N = 39, N_lf = 390, k = 10
    # rows_M  = 1:10:391 = [1, 11, 21, ..., 381, 391]  -> x = 0, 1000, ..., 39000 m
    # rows_pT = 5:10:390 = [5, 15, 25, ..., 375, 385]
    # Row 5: Mesh boundary = 400 m, p and T are for the section 400-500 m (Mesh centre = 450 m).
    # Arc midpoint in the model = 500 m -> LedaFlow value is ~50 m before the model point.


    #----------------------------------------------------------------------
    # Extraction and errors
    #----------------------------------------------------------------------
    # creating dataframe to store the errors for each profile and steady state. 
    # Table with one row per profile (temperature, pressure, mass flow per steady state)
    errors = DataFrame(name = String[], MAE = Float64[], RMSE = Float64[],
                       MAPE = Float64[], MaxD = Float64[], x_MaxD = Float64[])


    # Steady states to compare: (name, time, T, p, M from LedaFlow)                 
    steady_states = [
        ("ss1", lf.tss1, lf.T_mainline_ss1, lf.p_mainline_ss1, lf.M_mainline_ss1),
        ("ss2", lf.tss2, lf.T_mainline_ss2, lf.p_mainline_ss2, lf.M_mainline_ss2)
        ]

    for (ss, t, T_lf, p_lf, M_lf) in steady_states

        # Model state at the same ss. time as the LedaFlow profile
        u = sol(t)

        # Model 
        T_model = u[N+1:2N]
        p_model = u[1:N] ./ 1e5  # [Bara]
        M_model = u[2N+1:3N+1]

        # LedaFlow flipped to model direction (LedaFlow runs outlet -> inlet)
        # skip last row (--) for p and T
        T_flipped = reverse(T_lf[1:end-1])
        p_flipped = reverse(p_lf[1:end-1])
        M_flipped = reverse(M_lf)

        # LedaFlow data for the given model points. 
        T_ref = T_flipped[rows_pT] .+ 273.15 #[K] (For relative error calculation to avoid division by value near zero)
        p_ref = p_flipped[rows_pT]
        M_ref = M_flipped[rows_M]

        # Profiles to compare: (name, model, LedaFlow model, positions, unit)
        profiles = [
            ("temperature_$ss", T_model, T_ref, xa, "K"),
            ("pressure_$ss",    p_model, p_ref, xa, "bara"),
            ("massflow_$ss",    M_model, M_ref, xn, "kg/s")
            ]

        for (name, model, lf_values, x, unit) in profiles
            MAE, RMSE, MAPE, MaxD, x_MaxD = calc_errors(model, lf_values, x, name, unit)
            push!(errors, (name, MAE, RMSE, MAPE, MaxD, x_MaxD))
        end
    end

    #----------------------------------------------------------------------
    # Saving
    #----------------------------------------------------------------------
    results_dir = joinpath(@__DIR__, "..", "results")  # result_dir is defined in plot_mainline.jl
    case_dir_error = joinpath(results_dir,case_name)  
    mkpath(case_dir_error)
    case_id = split(case_name, "_")[end]  #also defined in plot_mainline.jl

    CSV.write(joinpath(case_dir_error, "profile_errors_case$(case_id).csv"), errors)

    return errors
end