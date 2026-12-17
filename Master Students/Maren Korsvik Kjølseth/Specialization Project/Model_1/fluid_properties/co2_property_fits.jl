
using CoolProp
using Statistics, DataFrames, GLM, StatsModels, Plots
using PrettyTables
using CSV


#-------------------------------------------------------------------------------------------------------
# Defining T and P intervals and limit line (line over saturation line)
#-------------------------------------------------------------------------------------------------------
# Pressure (Pa) and temperature (K) ranges
P_range = collect(30e5:0.5e5:250e5)    # Pa
T_range = collect(243.15:1:293.15)     # K  (-30 °C to 20 °C)

# Straight line above the saturation line, through two points (T in K, P in Pa)
T1, P1 = 243.15, 27e5    # -30 °C, 27 bar  
T2, P2 = 293.15, 70e5    #  20 °C, 70 bar  
P_line(T) = P1 + (P2 - P1) / (T2 - T1) * (T - T1)
#-------------------------------------------------------------------------------------------------------
# P and T points above the line
#-------------------------------------------------------------------------------------------------------
# Only points above the line (T outer loop (slow change), P inner loop (fast change))
# Lists, not matrix: point k is P_data[k], T_data[k] 
P_data      = [P for T in T_range for P in P_range if P >= P_line(T)]  # p1 p2 p3 ... p1 p2 p3 . P_data[2] = p2
T_data      = [T for T in T_range for P in P_range if P >= P_line(T)]  # T1 T1 T1 ... T2 T2 T2 .. T_data[2] = T1
                                                                        

#-------------------------------------------------------------------------------------------------------
# Extract property values from CoolProp
#-------------------------------------------------------------------------------------------------------
# Same loops and condition as above, so the lists have the same order
# Lists (one value per point): prop_data[k] is at P_data[k], T_data[k] (prop(2) = prop(p2,T1))

# thermodynamic properties
rho_data    = [PropsSI("D", "T", T, "P", P, "CO2") for T in T_range for P in P_range if P >= P_line(T)]                              # kg/m^3
kappaT_data = [PropsSI("ISOTHERMAL_COMPRESSIBILITY", "T", T, "P", P, "CO2") for T in T_range for P in P_range if P >= P_line(T)]     # 1/Pa
beta_data   = [PropsSI("ISOBARIC_EXPANSION_COEFFICIENT", "T", T, "P", P, "CO2") for T in T_range for P in P_range if P >= P_line(T)] # 1/K

# transport properties
mu_data     = [PropsSI("V", "T", T, "P", P, "CO2") for T in T_range for P in P_range if P >= P_line(T)]  #kg/(m*s)
#-----------------------------------------------------------------------------------------------------------------------
#create dataframe with T,P and properties
#-----------------------------------------------------------------------------------------------------------------


df = DataFrame(
    P      = P_data,
    T      = T_data,
    rho    = rho_data,
    kappaT = kappaT_data,
    beta   = beta_data,
    mu     = mu_data,
)

#display(df)
#display 5 first points and 5 last points.

pretty_table(vcat(first(df, 5), last(df, 5)); fit_table_in_display_vertically = false)


#-------------------------------------------------------------------------------------------------------
# Normal 3D plots: shown in VS Code and saved as PNG in this folder (fluid_properties)
#-------------------------------------------------------------------------------------------------------
gr(fontfamily="sans-serif")  # normal plots

png_dir = joinpath(@__DIR__, "plots_png")    # folder for PNG pictures
mkpath(png_dir)                              # create folder if it does not exist

P_bar = P_data ./ 1e5    # pressure in bar for nicer axis

p1 = plot(T_data, P_bar, rho_data,    seriestype=:scatter, marker_z=rho_data,    color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="ρ (kg/m^3)",   title="Density")
p2 = plot(T_data, P_bar, kappaT_data, seriestype=:scatter, marker_z=kappaT_data, color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="κT (1/Pa)",    title="Isothermal compressibility")
p3 = plot(T_data, P_bar, beta_data,   seriestype=:scatter, marker_z=beta_data,   color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="β (1/K)",      title="Isobaric expansion")
p4 = plot(T_data, P_bar, mu_data,     seriestype=:scatter, marker_z=mu_data,     color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="μ (kg/(m·s))", title="Dynamic viscosity")


savefig(p1, joinpath(png_dir, "rho_3d.png"))
savefig(p2, joinpath(png_dir, "kappaT_3d.png"))
savefig(p3, joinpath(png_dir, "beta_3d.png"))
savefig(p4, joinpath(png_dir, "mu_3d.png"))


#-------------------------------------------------------------------------------------------------------
# 3D plots: saved as HTML files next to this script. Open them in the browser (double-click the file)
#-------------------------------------------------------------------------------------------------------
plotly() # interactive plots, built into Plots 


html_dir = joinpath(@__DIR__, "plots_html")  # folder for HTML files
mkpath(html_dir)                             # create folder if it does not exist

P_bar = P_data ./ 1e5           # pressure in bar for nicer axis
k = 1:4:length(P_data)          # every 4th point (lighter plots)

p1_int = scatter3d(T_data[k], P_bar[k], rho_data[k],    marker_z=rho_data[k],    color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="ρ (kg/m³)",    title="Density")
p2_int = scatter3d(T_data[k], P_bar[k], kappaT_data[k], marker_z=kappaT_data[k], color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="κT (1/Pa)",    title="Isothermal compressibility")
p3_int = scatter3d(T_data[k], P_bar[k], beta_data[k],   marker_z=beta_data[k],   color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="β (1/K)",      title="Isobaric expansion")
p4_int = scatter3d(T_data[k], P_bar[k], mu_data[k],     marker_z=mu_data[k],     color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="μ (kg/(m·s))", title="Dynamic viscosity")

savefig(p1_int, joinpath(html_dir, "rho_3d.html"))
savefig(p2_int, joinpath(html_dir, "kappaT_3d.html"))
savefig(p3_int, joinpath(html_dir, "beta_3d.html"))
savefig(p4_int, joinpath(html_dir, "mu_3d.html"))

gr(fontfamily="sans-serif")  #change back to normal plots display in VS code
println("Done! HTML files saved in: ", @__DIR__)

nothing     # don't print anything at the end (stops VS Code from hanging)



#-------------------------------------------------------------------------------------------------------
# Fit model: 
# T and P are scaled to 0-1 range for better polynominals
#-------------------------------------------------------------------------------------------------------

#scaling and T and P in the range of 0 to 1. 
Tmin, Tmax = extrema(df.T)
Pmin, Pmax = extrema(df.P)

#add scaled T and P to the dataframe.
df.Ts = (df.T .- Tmin) ./ (Tmax - Tmin)    # 0 at lowest T, 1 at highest T
df.Ps = (df.P .- Pmin) ./ (Pmax - Pmin)    # 0 at lowest P, 1 at highest P

# Full 3rd order polynomial in Ps and Ts
#lm = linear model fitting. Find coeff. takes in @formula(y ~ 1 +x1 + .., df) 
#@formula creatse matrix of depended (right side) and inpedeped variables. 


model_rho    = lm(@formula(rho         ~ 1 + Ps + Ts + Ps^2 + Ps&Ts + Ts^2 + Ps^3 + (Ps^2)&Ts + Ps&(Ts^2) + Ts^3), df)
model_kappaT = lm(@formula(log(kappaT) ~ 1 + Ps + Ts + Ps^2 + Ps&Ts + Ts^2 + Ps^3 + (Ps^2)&Ts + Ps&(Ts^2) + Ts^3), df)
model_beta   = lm(@formula(log(beta)   ~ 1 + Ps + Ts + Ps^2 + Ps&Ts + Ts^2 + Ps^3 + (Ps^2)&Ts + Ps&(Ts^2) + Ts^3), df)
model_mu     = lm(@formula(mu          ~ 1 + Ps + Ts + Ps^2 + Ps&Ts + Ts^2 + Ps^3 + (Ps^2)&Ts + Ps&(Ts^2) + Ts^3), df)

#predicted values from fitted models 
#remember to change if using log 
rho_pred    = predict(model_rho, df)
kappaT_pred = exp.(predict(model_kappaT, df))    # back from log
beta_pred   = exp.(predict(model_beta, df))      # back from log
mu_pred     = predict(model_mu, df)


#-------------------------------------------------------------------------------------------------------
# Normal 3D plots using fit model: saved as PNG in this folder (fluid_properties)
#-------------------------------------------------------------------------------------------------------
gr(fontfamily="sans-serif")
rho_pred_plot    = plot(T_data, P_bar, rho_pred,    seriestype=:scatter, marker_z=rho_pred,    color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="ρ (kg/m^3)",   title="Density (fit)")
kappaT_pred_plot = plot(T_data, P_bar, kappaT_pred, seriestype=:scatter, marker_z=kappaT_pred, color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="κT (1/Pa)",    title="Isothermal compressibility (fit)")
beta_pred_plot   = plot(T_data, P_bar, beta_pred,   seriestype=:scatter, marker_z=beta_pred,   color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="β (1/K)",      title="Isobaric expansion (fit)")
mu_pred_plot     = plot(T_data, P_bar, mu_pred,     seriestype=:scatter, marker_z=mu_pred,     color=:viridis, ms=1, msw=0, legend=false, xlabel="T (K)", ylabel="P (bar)", zlabel="μ (kg/(m·s))", title="Dynamic viscosity (fit)")

savefig(rho_pred_plot,    joinpath(png_dir, "rho_3d_fit.png"))
savefig(kappaT_pred_plot, joinpath(png_dir, "kappaT_3d_fit.png"))
savefig(beta_pred_plot,   joinpath(png_dir, "beta_3d_fit.png"))
savefig(mu_pred_plot,     joinpath(png_dir, "mu_3d_fit.png"))



#-------------------------------------------------------------------------------------------------------
# point check: fit (written out) vs CoolProp at a given T (K) and P (Pa)
#-------------------------------------------------------------------------------------------------------
# check the order for each model (must match the formulas in point_check)
println("rho:    ", coefnames(model_rho))
println("mu:     ", coefnames(model_mu))
println("kappaT: ", coefnames(model_kappaT))
println("beta:   ", coefnames(model_beta))

function point_check(T, P)

    # scaling
    Ts = (T - Tmin) / (Tmax - Tmin)
    Ps = (P - Pmin) / (Pmax - Pmin)
    

    # coefficients
    c_rho    = coef(model_rho)
    c_mu     = coef(model_mu)
    c_kappaT = coef(model_kappaT)
    c_beta   = coef(model_beta)

    # by hand, one polynomial per property
    # rho order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
    rho_hand    = c_rho[1] + c_rho[2]*Ps + c_rho[3]*Ts + c_rho[4]*Ps^2 + c_rho[5]*Ts^2 + c_rho[6]*Ps^3 + c_rho[7]*Ts^3 +
                  c_rho[8]*Ps*Ts + c_rho[9]*Ps^2*Ts + c_rho[10]*Ps*Ts^2

    # mu order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
    mu_hand     = c_mu[1] + c_mu[2]*Ps + c_mu[3]*Ts + c_mu[4]*Ps^2 + c_mu[5]*Ts^2 + c_mu[6]*Ps^3 + c_mu[7]*Ts^3 +
                  c_mu[8]*Ps*Ts + c_mu[9]*Ps^2*Ts + c_mu[10]*Ps*Ts^2

    # kappaT order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
    kappaT_hand = exp(c_kappaT[1] + c_kappaT[2]*Ps + c_kappaT[3]*Ts + c_kappaT[4]*Ps^2 + c_kappaT[5]*Ts^2 + c_kappaT[6]*Ps^3 + c_kappaT[7]*Ts^3 +
                  c_kappaT[8]*Ps*Ts + c_kappaT[9]*Ps^2*Ts + c_kappaT[10]*Ps*Ts^2)

    # beta order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
    beta_hand   = exp(c_beta[1] + c_beta[2]*Ps + c_beta[3]*Ts + c_beta[4]*Ps^2 + c_beta[5]*Ts^2 + c_beta[6]*Ps^3 + c_beta[7]*Ts^3 +
                  c_beta[8]*Ps*Ts + c_beta[9]*Ps^2*Ts + c_beta[10]*Ps*Ts^2)

    # predict
    pt = DataFrame(Ps = [Ps], Ts = [Ts])  #datafram with one row: Ps, Ts

    #gives predicted value for each property at the given point (T,P)
    rho_pt    = predict(model_rho,    pt)[1]
    mu_pt     = predict(model_mu,     pt)[1]
    kappaT_pt = exp.(predict(model_kappaT, pt)[1])
    beta_pt   = exp.(predict(model_beta,   pt)[1])

    # CoolProp value for given T and P 
    rho_cp    = PropsSI("D", "T", T, "P", P, "CO2")
    mu_cp     = PropsSI("V", "T", T, "P", P, "CO2")
    kappaT_cp = PropsSI("ISOTHERMAL_COMPRESSIBILITY",     "T", T, "P", P, "CO2")
    beta_cp   = PropsSI("ISOBARIC_EXPANSION_COEFFICIENT", "T", T, "P", P, "CO2")

    # print
    println("---------- Point check ----------")
    println("T = ", T, " K, P = ", P/1e5, " bar")
    println("rho:    hand = ", round(rho_hand,    sigdigits=4), "  pred = ", round(rho_pt,    sigdigits=4), "  CoolProp = ", round(rho_cp,    sigdigits=4), "  error = ", round((rho_hand - rho_cp) / rho_cp * 100,          digits=2), " %")
    println("mu:     hand = ", round(mu_hand,     sigdigits=4), "  pred = ", round(mu_pt,     sigdigits=4), "  CoolProp = ", round(mu_cp,     sigdigits=4), "  error = ", round((mu_hand - mu_cp) / mu_cp * 100,              digits=2), " %")
    println("kappaT: hand = ", round(kappaT_hand, sigdigits=4), "  pred = ", round(kappaT_pt, sigdigits=4), "  CoolProp = ", round(kappaT_cp, sigdigits=4), "  error = ", round((kappaT_hand - kappaT_cp) / kappaT_cp * 100, digits=2), " %")
    println("beta:   hand = ", round(beta_hand,   sigdigits=4), "  pred = ", round(beta_pt,   sigdigits=4), "  CoolProp = ", round(beta_cp,   sigdigits=4), "  error = ", round((beta_hand - beta_cp) / beta_cp * 100,        digits=2), " %")
    println()
end

# test different points
point_check(280.0, 100e5)
point_check(250.0, 60e5)
point_check(290.0, 200e5)
#-------------------------------------------------------------------------------------------------------
# Fit Quality check
#-------------------------------------------------------------------------------------------------------

function print_errors(name, f, fpred, unit)
    res = fpred .- f                  # error (fit - CoolProp)
    rel = abs.(res) ./ f .* 100      # relative error in %
    kmax = argmax(rel)                # worst point

    println("---------- Fit quality: ", name, " ----------")
    println("MAE  = ", round(mean(abs.(res)),      sigdigits=4), " ", unit)   # mean absolute error
    println("RMSE = ", round(sqrt(mean(res .^ 2)), sigdigits=4), " ", unit)   # root mean square error
    println("MAPE = ", round(mean(rel),    digits=2), " %")                   # mean relative error (AAD)
    println("MaxD = ", round(maximum(rel), digits=2), " %")                   # largest relative error
    println("MaxD at T = ", round(df.T[kmax] - 273.15, digits=2), " °C, P = ", df.P[kmax] / 1e5, " bar")
    println()
end

print_errors("rho",    df.rho,    rho_pred,    "kg/m^3")
print_errors("kappaT", df.kappaT, kappaT_pred, "1/Pa")
print_errors("beta",   df.beta,   beta_pred,   "1/K")
print_errors("mu",     df.mu,     mu_pred,     "kg/(m*s)")



#-------------------------------------------------------------------------------------------------------
# Create CSV files for properties with Tmin, Tmax, Pmin, Pmax, polynominal coeffs.


# DataFrames with the fit coefficients, one per property (one column "coeff")
df_rho_polyfit_coeff    = DataFrame(coeff = coef(model_rho))
df_kappaT_polyfit_coeff = DataFrame(coeff = coef(model_kappaT))
df_beta_polyfit_coeff   = DataFrame(coeff = coef(model_beta))
df_mu_polyfit_coeff     = DataFrame(coeff = coef(model_mu))

# DataFrame with the scaling (one row)
df_polyfit_scale = DataFrame(Tmin = Tmin, Tmax = Tmax, Pmin = Pmin, Pmax = Pmax)

coeff_dir = joinpath(@__DIR__, "polyfit_coeff")   # folder for the CSV files
mkpath(coeff_dir)                                 # create folder if it does not exist

CSV.write(joinpath(coeff_dir, "coeff_rho.csv"),     df_rho_polyfit_coeff)
CSV.write(joinpath(coeff_dir, "coeff_kappaT.csv"),  df_kappaT_polyfit_coeff)
CSV.write(joinpath(coeff_dir, "coeff_beta.csv"),    df_beta_polyfit_coeff)
CSV.write(joinpath(coeff_dir, "coeff_mu.csv"),      df_mu_polyfit_coeff)
CSV.write(joinpath(coeff_dir, "polyfit_scale.csv"), df_polyfit_scale)

