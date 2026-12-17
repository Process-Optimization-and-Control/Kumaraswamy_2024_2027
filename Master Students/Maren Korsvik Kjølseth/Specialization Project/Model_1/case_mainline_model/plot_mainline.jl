# plots file (top, outside all functions)
# plots file is in Model_1/<case folder>/  ->  ".." = Model_1
results_dir = joinpath(@__DIR__, "..", "results")       # Model_1/results



# Default plot style for plots. Time axis in seconds, labelled in hours.

function default_trend_plot_settings(t_plot_start,tend)
    first_tick     = ceil(t_plot_start / 7200) * 7200                # first 2-hour mark inside the plot
    tick_positions = first_tick:7200:tend                            # ticks every 2 hours
    tick_labels    = string.(round.(Int, tick_positions ./ 3600))    # axis in seconds, labelled in hours
                            
    

    default(
        legendfont=(12, "Computer Modern"),
        tickfont=(12, "Computer Modern", :bold),
        guidefont=(14, "Computer Modern", :bold),
        titlefont=(14, "Computer Modern"),
        lw=3,
        yformatter=:plain,
        xformatter=:plain,
        legend=:outerright,
        size=(700, 500),
        grid=false,
        xticks=(tick_positions, tick_labels),
        xlims=(t_plot_start, tend),
        xlabel="Time (hr)",
        dpi=750
    )
end



#--------------------------------------------------------------------------------------------------------
# Function for plotting trends: model vs. LedaFlow
# Compares temperature, pressure and mass flow over time at the inlet, middle and outlet.
# Only valid for cases with LedaFlow trend loggers at:
#   p, T: x = 500, 19500, 38500 m
#   M:    x = 0,   19500, 39000 m
#--------------------------------------------------------------------------------------------------------

function plot_trends_subplot(lf_data, solModel, N, case_name, t_plot_start)

    lf = lf_data 
    sol = solModel 
    #--------------------------------------------------------------------------------------------------------
    # TREND PLOTS: LedaFlow (solid) and Julia model (dashed)
    #--------------------------------------------------------------------------------------------------------

    #-------------------------------------------
    #Ledaflow 
    #------------------------------------------
    

    # Define ledaflow time points (all points from t_plot_start) 
    k_lf    = lf.time_mainline_trends .>= t_plot_start  #--> k_lf  = [false,false,false,true,....]
    time_lf = lf.time_mainline_trends[k_lf]        

    #define P,T,M ledaflow points for the defined trend logg positions 
    #P,T is logged at inlet, middel and outlet arch. (500,19500,38500).
    #M is logged at inlet and outlet nodes (0,3900). M_mainline_middel is logged at same position as middel arch. 
    pressure_lf    = hcat(lf.p_mainline_inlet, lf.p_mainline_middel, lf.p_mainline_outlet)[k_lf, :]
    temperature_lf = hcat(lf.T_mainline_inlet, lf.T_mainline_middel, lf.T_mainline_outlet)[k_lf, :]
    massflow_lf    = hcat(lf.M_mainline_inlet_node, lf.M_mainline_middel, lf.M_mainline_outlet_node)[k_lf, :]


    #-------------------------------------------
    #JULIA Model
    #------------------------------------------


    #split into p, T and M, same as in f!  
    # transpose --> timestep as rows, state as columns. 
    pressure_model = (sol[1:N, :]'       ./ 1e5)          # pressure at arcs 1..N      [bar]
    temperature_model = (sol[N+1:2N, :]'    .- 273.15)       # temperature at arcs 1..N   [C]
    massflow_model = (sol[2N+1:3N+1, :]')                 # mass flow at nodes 1..N+1  [kg/s]

    # positions: p and T at inlet arc (x=500), middel arc (= 19500), and outlet arc (=38500)
    i_mid  = (N+1) ÷ 2                         # arc 20 -> x = 19500
    i_arcs = [1, i_mid, N]

    #extrect P,T values for the given arcs. 
    pressure_model    = pressure_model[:, i_arcs]
    temperature_model = temperature_model[:, i_arcs]

    # mass flow at inlet node x = 0, middel arch position (x=19500), and outlet node (x = 39000)
    # To get the massflow at middel arch, the avg. of massflow at the neigboruing nodes are used. 
    massflow_model_mid = (massflow_model[:,i_mid] + massflow_model[:,i_mid+1])/2 
    massflow_model = hcat(massflow_model[:,1],massflow_model_mid,massflow_model[:,N+1])



    #--------------------------------------------------------------------------------------------------------
    # model: only times from t_plot_start.
    #--------------------------------------------------------------------------------------------------------
    k_model = sol.t .>= t_plot_start  #--> [false,false,false,true,true,....]

    time_model        = sol.t[k_model]
    pressure_model    = pressure_model[k_model, :]
    temperature_model = temperature_model[k_model, :]
    massflow_model    = massflow_model[k_model, :]


    #---------------------------------------------------------------------------------------------------------
    #PLOTTING
    #----------------------------------------------------------------------------------------------------------
    
    #---------------------------------------------------------------------------------------------------------
    # PLOTTING: one figure per variable, 3 subplots side by side (inlet, middle, outlet)
    # LedaFlow (solid) and Julia model (dashed)
    #---------------------------------------------------------------------------------------------------------
    #--------------------------------------------------------------------------------------------------------
    # Y-axis limits: own axis per subplot, but same range for all three positions
    #--------------------------------------------------------------------------------------------------------

    # y-limits centred on the data, w above and below the centre
    # y-limits: same range in all 3 subplots, each centred on its own data (LedaFlow + model)
    lims(a, b) = (lo = min.(minimum(a, dims=1), minimum(b, dims=1)); hi = max.(maximum(a, dims=1), maximum(b, dims=1)); w = maximum(hi - lo) * 0.55; [(c - w, c + w) for c in (lo + hi) / 2])
    yT = lims(temperature_lf, temperature_model)
    yp = lims(pressure_lf,    pressure_model)
    yM = lims(massflow_lf,    massflow_model)
    
    #--------------------------------------------------------------------------------------------------------
    # Temperature
    #--------------------------------------------------------------------------------------------------------

    # T inlet graph: LedaFlow (dashed) and model (solid) at x = 500 m
    T_in  = plot(time_lf, temperature_lf[:,1], label = "LedaFlow", linestyle = :dash, title = "Inlet (x = 500 m)", ylims = yT[1])
    plot!(T_in,  time_model, temperature_model[:,1], label = "Model",ylabel = "Temperature (°C)")


    T_mid = plot(time_lf, temperature_lf[:,2], label = "LedaFlow", linestyle = :dash, title = "Middle (x = 19500 m)", ylims = yT[2])
    plot!(T_mid, time_model, temperature_model[:,2], label = "Model")


    T_out = plot(time_lf, temperature_lf[:,3], label = "LedaFlow",linestyle = :dash, title = "Outlet (x = 38500 m)", ylims = yT[3])
    plot!(T_out, time_model, temperature_model[:,3], label = "Model")


    # combine the three side by side (1 row, 3 columns) into one figure
    # ylabel and legend here apply to all three subplots
    plt1 = plot(T_in, T_mid, T_out,
    layout = (1,3), 
    size = (1500, 450),
    left_margin = 10Plots.mm,
    bottom_margin = 10Plots.mm)

    #--------------------------------------------------------------------------------------------------------
    # Pressure
    #--------------------------------------------------------------------------------------------------------

    p_in  = plot(time_lf, pressure_lf[:,1], label = "LedaFlow", linestyle = :dash, title = "Inlet (x = 500 m)", ylims = yp[1])
    plot!(p_in,  time_model, pressure_model[:,1], label = "Model", ylabel = "Pressure (bara)")


    p_mid = plot(time_lf, pressure_lf[:,2], label = "LedaFlow", linestyle = :dash, title = "Middle (x = 19500 m)", ylims = yp[2])
    plot!(p_mid, time_model, pressure_model[:,2], label = "Model")


    p_out = plot(time_lf, pressure_lf[:,3], label = "LedaFlow",linestyle = :dash, title = "Outlet (x = 38500 m)", ylims = yp[3])
    plot!(p_out, time_model, pressure_model[:,3], label = "Model")


    plt2 = plot(p_in, p_mid, p_out, 
    layout = (1,3), 
    size = (1500, 450),
    left_margin = 10Plots.mm,
    bottom_margin = 10Plots.mm)

    #--------------------------------------------------------------------------------------------------------
    # Mass flow 
    #--------------------------------------------------------------------------------------------------------

    M_in  = plot(time_lf, massflow_lf[:,1], label = "LedaFlow", linestyle = :dash,title = "Inlet (x = 0 m)", ylims = yM[1])
    plot!(M_in,  time_model, massflow_model[:,1], label = "Model",  ylabel = "Mass flow (kg/s)")


    M_mid = plot(time_lf, massflow_lf[:,2], label = "LedaFlow",linestyle = :dash, title = "Middle (x = 19500 m)", ylims = yM[2])
    plot!(M_mid, time_model, massflow_model[:,2], label = "Model")


    M_out = plot(time_lf, massflow_lf[:,3], label = "LedaFlow", linestyle = :dash,title = "Outlet (x = 39000 m)", ylims = yM[3])
    plot!(M_out, time_model, massflow_model[:,3], label = "Model")


    plt3 = plot(M_in, M_mid, M_out, 
    layout = (1,3), 
    size = (1500, 450), 
    left_margin = 10Plots.mm,
    bottom_margin = 10Plots.mm)

    

    #--------------------------------------------------------------------------------------------------------
    # SHOW AND SAVE PLOTS  (Model_1/results/case_mainline_1a/)
    #--------------------------------------------------------------------------------------------------------
    
    case_dir = joinpath(results_dir, case_name)          # Model_1/results/case_mainline_1a
    mkpath(case_dir)

    case_id = split(case_name, "_")[end]                 # "case_mainline_1a" -> "1a"

    trend_plots = [("temperature", plt1),
                   ("pressure",    plt2),
                   ("massflow",    plt3)]

    for (name, plt) in trend_plots
        display(plt)
        savefig(plt, joinpath(case_dir, "trend_$(name)_case$(case_id).png"))
    end

end







#Set default plot style for profile plots. Position axis in metres.

function default_profile_plot_settings(L)
    tick_positions = 0:5000:L                                        # ticks every 5 km
    tick_labels    = string.(round.(Int, tick_positions ./ 1000))    # axis in m, labelled in km

    default(
        legendfont=(12, "Computer Modern"),
        tickfont=(12, "Computer Modern", :bold),
        guidefont=(14, "Computer Modern", :bold),
        titlefont=(14, "Computer Modern"),
        lw=3,
        yformatter=:plain,
        xformatter=:plain,
        legend=:outerright,
        size=(700, 500),
        grid=false,
        xticks=(tick_positions, tick_labels),
        xlims=(0, L),
        xlabel="Position (km)",
        dpi=750
    )
end


#--------------------------------------------------------------------------
# Profile plots: model vs LedaFlow
#--------------------------------------------------------------------------
function plot_profile(lf, sol, xa, xn, N, L, case_name)

    #----------------------------------------------------------------------
    # Extraction
    #----------------------------------------------------------------------
    # LedaFlow, x is mirrored (LedaFlow runs outlet -> inlet)
    x_lf_pT = L .- lf.x_ss1[1:end-1]     # skip last row (--) for p and T
    x_lf_M  = L .- lf.x_ss1              # mass flow has all N+1 points

    # Model state at the same times as the LedaFlow profiles
    u_ss1 = sol(lf.tss1)
    u_ss2 = sol(lf.tss2)

    title_ss1 = "SS1 (t = $(lf.tss1) s)"
    title_ss2 = "SS2 (t = $(lf.tss2) s)"
    #----------------------------------------------------------------------
    # Temperature
    #----------------------------------------------------------------------
    T_ss1 = plot(x_lf_pT, lf.T_mainline_ss1[1:end-1],
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss1,
        ylabel = "Temperature (°C)"
        )
    plot!(T_ss1, xa, u_ss1[N+1:2N] .- 273.15,
        label = "Model",
        color = 2
        )

    T_ss2 = plot(x_lf_pT, lf.T_mainline_ss2[1:end-1],
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss2,
        ylabel = "Temperature (°C)"
        )
    plot!(T_ss2, xa, u_ss2[N+1:2N] .- 273.15,
        label = "Model",
        color = 2
        )

    #----------------------------------------------------------------------
    # Pressure
    #----------------------------------------------------------------------
    p_ss1 = plot(x_lf_pT, lf.p_mainline_ss1[1:end-1],
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss1,
        ylabel = "Pressure (bara)"
        )
    plot!(p_ss1, xa, u_ss1[1:N] ./ 1e5,
        label = "Model",
        color = 2
        )

    p_ss2 = plot(x_lf_pT, lf.p_mainline_ss2[1:end-1],
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss2,
        ylabel = "Pressure (bara)"
        )
    plot!(p_ss2, xa, u_ss2[1:N] ./ 1e5,
        label = "Model",
        color = 2
        )

    #----------------------------------------------------------------------
    # Mass flow
    #----------------------------------------------------------------------
    M_ss1 = plot(x_lf_M, lf.M_mainline_ss1,
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss1,
        ylabel = "Mass flow (kg/s)"
        )
    plot!(M_ss1, xn, u_ss1[2N+1:3N+1],
        label = "Model",
        color = 2
        )

    M_ss2 = plot(x_lf_M, lf.M_mainline_ss2,
        label = "LedaFlow",
        color = 1,
        linestyle = :dash,
        title = title_ss2,
        ylabel = "Mass flow (kg/s)"
        )
    plot!(M_ss2, xn, u_ss2[2N+1:3N+1],
        label = "Model",
        color = 2
        )

    #----------------------------------------------------------------------
    # Saving
    #----------------------------------------------------------------------
    case_dir = joinpath(results_dir, case_name)
    mkpath(case_dir)
    case_id = split(case_name, "_")[end]

    profile_plots = [
        ("temperature_ss1", T_ss1),
        ("temperature_ss2", T_ss2),
        ("pressure_ss1",    p_ss1),
        ("pressure_ss2",    p_ss2),
        ("massflow_ss1",    M_ss1),
        ("massflow_ss2",    M_ss2)
        ]

    for (name, plt) in profile_plots
        #display(plt)
        savefig(plt, joinpath(case_dir, "profile_$(name)_case$(case_id).png"))
    end
end



