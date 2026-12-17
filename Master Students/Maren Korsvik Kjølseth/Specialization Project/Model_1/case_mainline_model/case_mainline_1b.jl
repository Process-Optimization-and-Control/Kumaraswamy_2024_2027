
###########################################################################
# CASE 1b - LedaFlow mainline, step in inlet pressure
###########################################################################



# Non-isothermal model using MoL and ODE solver (RadauIIA5).
# MoL: discretization in space by finite difference approximation. (done in model_mainline.jl)

#-------------------------------------------------------------------------------------------
# IMPORTING PACKAGES
#-------------------------------------------------------------------------------------------

using OrdinaryDiffEqFIRK
using CoolProp
using Plots
using Polynomials, Statistics


case_name = "case_mainline_1b"

#-------------------------------------------------------------------------------------------
# EXTRACTING DATA FROM LEDAFLOW CSV FILES
#-------------------------------------------------------------------------------------------
lf_dir = joinpath(@__DIR__, "..", "lf_data")                 
include(joinpath(lf_dir, "lf_extrect_data.jl"))


tss1 = 6*3600; tss2 = 13*3600
lf = extrect_lf_data(case_name,tss1,tss2,lf_dir)

#-------------------------------------------------------------------------------------------
# GENEREL PARAMETERS 
#-------------------------------------------------------------------------------------------
g = 9.81                    # gravitational acceleration [m/s2]
U = 45                      # overall heat transfer coefficient [W/m2/K]

# geometry
D = 0.4572                  # pipe internal diameter [m]
A = pi*D^2/4                # pipe cross-sectional area [m2]
pipe_rouhgness = 0.02e-3    # pipe rouhgness[m]

#-------------------------------------------------------------------------------------------
# CASE PARAMETERS
#-------------------------------------------------------------------------------------------

L = 39000                   # pipe segment length [m]
theta = -0.44               # pipe inclination from horizontal [deg]
Tamb = 279.15               # ambient temperature [K] (6 °C)

# boundary conditions
p0_initial = 180e5          # inlet pressure [Pa]
T0_initial = 258.15         # inlet temperature [K] (-15 °C)
pL = 170e5                  # outlet pressure [Pa]


# step changes at the inlet
t_step_T0 = 0;  step_change_T0 = 0  
t_step_p0 = 25200;      step_change_p0 = 5e5  #goes from 180 to 185 bara
T0_step(t) = t < t_step_T0 ? T0_initial : T0_initial + step_change_T0
p0_step(t) = t < t_step_p0 ? p0_initial : p0_initial + step_change_p0



#-------------------------------------------------------------------------------------------
# thermodynamic and transport PROPERTIES (co2)
#-------------------------------------------------------------------------------------------
Tref = (T0_initial + Tamb)/2     # avg. of Tin and Tamb
pref = (p0_initial + pL)/2       # avg. of pin and pout
Cv = PropsSI("O", "P", pref, "T", Tref, "CO2")

include(joinpath(@__DIR__, "..", "fluid_properties", "properties_polyfit_func.jl"))   # rho_fit, kappaT_fit, beta_fit, mu_fit
rho_func(T, p)    = rho_fit(T, p)
kappaT_func(T, p) = kappaT_fit(T, p)
beta_func(T, p)   = beta_fit(T, p) 
mu_func(T, p)   = mu_fit(T, p)

#-------------------------------------------------------------------------------------------
# Space grid
#-------------------------------------------------------------------------------------------
delta_x = 1000              # length of segment/arch [m]


#calculations: 

# grid: N arcs carry p and T, N+1 nodes carry M. (Boundary conditions: T at inlet, P at inlet and outlet. )
N  = Int(L/delta_x)
xa= delta_x/2:delta_x:L - delta_x/2    # 39 arch midpoints. (StepRangeLen: start:step:end. xa[3]=2500, length(xa) =39. 
xn= 0:delta_x:L                        # 40 nodes

# 39 arcs, 40 nodes  
# M_j - 40 variables 
# p_i - 39 variables
# T_i - 39 variables    
# Boundary conditions: T at inlet, P at inlet and outlet. 

include("model_mainline.jl")  # model_mainline contains function f! which gives the set of ODEs (space discretized PDEs) for the mainline model.

#-------------------------------------------------------------------------------------------
# Solver setting and parameters
#-------------------------------------------------------------------------------------------

#solver settings
tstart = 0.0                    # start time [s]
tend = 14*3600              # simulation time [s]
dt = 60                     # fixed solver step [s]




# initial conditions - LedaFlow steady state ss1 ([1:end-1] drops last row with --) 
# Ledaflow output is from outlet to inlet which is opposite of juliamodel, hence L - x. 
p_fit = fit(L .- lf.x_ss1[1:end-1], Float64.(lf.p_mainline_ss1[1:end-1]), 1)   # 1st order polyfit [bara]
T_fit = fit(L .- lf.x_ss1[1:end-1], Float64.(lf.T_mainline_ss1[1:end-1]), 2)   # 2nd order polyfit [C]

p_polyfunc_ss(x) = p_fit(x) * 1e5      # [Pa]
T_polyfunc_ss(x) = T_fit(x) + 273      # [K]
M_ss = mean(lf.M_mainline_ss1)         # avg. of all datapoints incl. last [kg/s]
                                                    

# preperation of initial state vector

# initial state (boundaries not included for p and T)
p_initial = p_polyfunc_ss.(xa)   # [does the same as p_polyfunc_ss(x) for x in xa]
T_initial = T_polyfunc_ss.(xa)   # regular array, a Vector{Float64}
M_initial = fill(M_ss,N+1)       # creats array where every element has the same value.

u0 = vcat(p_initial, T_initial, M_initial)



#-------------------------------------------------------------------------------------------
# SOLVE MODEL 
#-------------------------------------------------------------------------------------------

prob = ODEProblem(f!, u0, (tstart, tend))
sol  = solve(prob, RadauIIA5(), dt = dt, adaptive = false)


s = sol.stats
println("Case:               ", case_name)
println("Converged:          ", SciMLBase.successful_retcode(sol))
println("Return code:        ", sol.retcode)
println("End time reached:   ", sol.t[end], " of ", prob.tspan[2])
println("Accepted steps:     ", s.naccept)
println("Rejected steps:     ", s.nreject)
println("f evaluations:      ", s.nf)
println("Jacobians:          ", s.njacs)
println("LU factorizations:  ", s.nw)
println("Linear solves:      ", s.nsolve)
println("Newton iterations:  ", s.nnonliniter)
println("Newton failures:    ", s.nnonlinconvfail)
println("dt min / max:       ", minimum(diff(sol.t)), " / ", maximum(diff(sol.t)))

solver_time = @elapsed sol = solve(prob, RadauIIA5(), dt = dt, adaptive = false)


println("Solver time: $(round(solver_time, digits=2)) s")
println("All finite: ", all(isfinite, Array(sol)))


#-------------------------------------------------------------------------------------------
# PLOT
#-------------------------------------------------------------------------------------------
##
t_start_plot = 3600*5
#include plot file with plotting functions 
include(joinpath(@__DIR__, "plot_mainline.jl"))  

default_trend_plot_settings(t_start_plot,tend)
plot_trends_subplot(lf,sol,N,case_name, t_start_plot)
default_profile_plot_settings(L)
plot_profile(lf,sol,xa,xn,N,L,case_name)

println("Plotting done")

include(joinpath(@__DIR__, "error_ss_mainline.jl"))
errors = profile_errors(lf, sol, xa, xn, N, case_name)