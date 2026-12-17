using CoolProp, Plots


# Results folder next to this .jl file
outdir_JT = joinpath(@__DIR__, "result_JT")
mkpath(outdir_JT)


#------------------------------------------------------------------------
#Joule-Thomson coefficient plot for CO2 using CoolProp
#------------------------------------------------------------------------

function plot_joule_thomson(fluid, T_C, p_bar)

    # Joule-Thomson coefficient [K/bar]
    # CoolProp gives the partial derivative (dT/dp) at constant mass enthalpy
    # Inputs: T in [°C], p in [bar].
    # Joule-Thomson coefficient [°C/bar]
    # If CoolProp fails at a point, return NaN so it is just skipped in the plot
    muJT(T, p) = try
        PropsSI("d(T)/d(P)|Hmass", "T", T, "P", p, fluid) * 1e5
    catch
        NaN
    end

    # Empty plot with axis labels and title
    plt_jt = plot(xlabel = "T [°C]", ylabel = "μ_JT [K/bar]",
               title = "Joule-Thomson coefficient, $fluid (CoolProp)",
               legend = :topright, grid = true)

    # One line per pressure
    for pb in p_bar
        # Compute μ_JT at every temperature for this pressure
        # (°C -> K and bar -> Pa before calling CoolProp)
        mu = [muJT(t + 273.15, pb * 1e5) for t in T_C]
        plot!(plt_jt, T_C, mu, lw = 2, label = "$pb bar")
    end

    # Critical temperature of the fluid, drawn as a grey dotted vertical line
    # (CoolProp returns it in [K], converted to [°C])
    Tcrit_C = PropsSI("Tcrit", fluid) - 273.15
    vline!(plt_jt, [Tcrit_C], ls = :dot, lw = 2, color = :grey, label = "T_crit")


    # Save the plot (creates the folder if it does not exist)
    savefig(plt_jt, joinpath(outdir_JT, "joule_thomson_coeff_plot.png"))

    return plt_jt
end


#T and P range
T_C   = range(-30, 100, length = 200)    # 200 temperatures from -30 to 100 °C
p_bar = [10, 25, 50, 75, 100, 150, 200]  # pressures [bar]

plot_joule_thomson("CO2", T_C, p_bar)




#------------------------------------------------------------------------
# Joule thomson effect due to chocke valve  
#------------------------------------------------------------------------


# Outlet temperature after after valve [°C]
# h(T_in, p_in) = h(T_out, p_out) 
# Tin_C [°C], Pin_bar and Pout_bar [bar]
function T_out_choke(fluid, Tin_C, Pin_bar, Pout_bar)
    h_in  = PropsSI("Hmass", "T", Tin_C + 273.15, "P", Pin_bar * 1e5, fluid)  # inlet enthalpy [J/kg]
    T_out = PropsSI("T", "P", Pout_bar * 1e5, "Hmass", h_in, fluid)          # same enthalpy at outlet [K]
    return T_out - 273.15
end

# One figure with one subplot per inlet pressure in Pin_list (same axes within the figure)
function plot_valve_outlet(fluid, Pin_list, Tin_list, Pout_min)
    subplots = []

    # 200 evenly spaced outlet pressures from Pout_min up to Pin [bar].
    for Pin in Pin_list
        Pout_bar = range(Pout_min, Pin, length = 200)    # pressure after valve [bar]

        # Create subplot. 
        # Legend only in the first subplot
        p = plot(xlabel = "Pressure drop over valve [bar]", ylabel = "T_out [°C]",
                 title = "p_in = $Pin bar", titlefontsize = 10,
                 legend = (Pin == Pin_list[1] ? :bottomleft : false), legendfontsize = 7,
                 grid = true)

        # Loop over the inlet temperatures. Each one becomes a line in this subplot.
        for Tin in Tin_list
            # Calculate T_out for every outlet pressure po in Pout_bar.
            # Gives a list of 200 outlet temperatures for this Tin and Pin.
            Tout = [T_out_choke(fluid, Tin, Pin, po) for po in Pout_bar]
            
            # Add the line to subplot p.
            # x = Pin .- Pout_bar is the pressure drop
            # y = Tout
            plot!(p, Pin .- Pout_bar, Tout, lw = 2, label = "T_in = $Tin °C")
        end

        #Add the finished subplot to the list
        push!(subplots, p)
    end

    # Combine all subplots into one figure and return it.
    # gives subplots side by side using the same axes
    return plot(subplots..., layout = (1, length(Pin_list)), size = (900, 380), link = :all,
                plot_title = "Valve outlet temperature, $fluid", plot_titlefontsize = 12,
                margin = 4Plots.mm)
end

#------------------------------------------------------------------------
fluid      = "CO2"
Pin_groups = [[40, 50], [60, 80], [150, 200]]   # inlet pressures [bar], one figure per group
Tin_list   = [-10, 0, 10, 20, 30, 40]           # temperature before valve [°C], one line each
Pout_min   = 10                                 # chosen min p_out [bar], gives T_out ≈ -40 °C (VLE)

# One figure per group, saved as PNG in the results_JT folder
# i = group number (1, 2, 3), Pin_list = inlet pressures in that group Save each figure as PNG in the results_JT folder.
for (i, Pin_list) in enumerate(Pin_groups)
    plt_jt_T = plot_valve_outlet(fluid, Pin_list, Tin_list, Pout_min)
    savefig(plt_jt_T, joinpath(outdir_JT, "valve_outlet_temperature_$i.png"))
end

