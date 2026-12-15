##################################################################################################################################################
# BODE PLOT AND STABILITY ANALYSIS
#
# This script performs SIMC PI controller tuning and stability analysis based on an
# identified FOPDT process model. The process parameters (k, tau and theta) and the
# desired closed-loop time constant (tau_c) are used to calculate the PI parameters
# Kc and tauI. The open-loop transfer function L(s) = C(s)G(s) is then constructed
# to generate a Bode plot and calculate the gain and phase margins.
#
# INCLUDED PROJECT FILES:
#   asymmetric_network.jl : Provides network parameters, including the simulation
#                           time step DT used in the SIMC tuning.
#   fopdt_simc.jl         : Provides the SIMC PI tuning function simc_pi().
#
# PACKAGES:
#   ControlSystems : Transfer functions, Bode plots and stability margins.
#   Plots          : Plot generation.
##################################################################################################################################################



include("fopdt_simc.jl")
include("asymmetric_network.jl")

using ControlSystems
using Plots

# ==================================================
# PROCESS MODEL PARAMETERS
# ==================================================

# Example: Mainline flow controller
k = 0.12197
tau = 69.569
theta = 8.115

# Desired closed-loop time constant
tau_c = 10.0

# ==================================================
# SIMC PI CONTROLLER TUNING
# ==================================================

tuning = simc_pi(k, tau, theta; tau_c=tau_c)

Kc = tuning.Kc
tauI = tuning.tauI

println("Controller tuning parameters:")
println("Kc   = ", Kc)
println("tauI = ", tauI)

# ==================================================
# OPEN-LOOP TRANSFER FUNCTION
# ==================================================

s = tf("s")

G = (k / (tau * s + 1)) * delay(theta)
C = Kc * (1 + 1 / (tauI * s))

L = C * G

# ==================================================
# BODE PLOT
# ==================================================

w = 10.0 .^ range(-5, 1, length=3000)

p = bodeplot(
    L;
    ω=w,
    label="L(s) = C(s)G(s)",
    size=(900, 650)
)

ylims!(p.subplots[2], (-200, 0))

display(p)

# ==================================================
# STABILITY MARGINS
# ==================================================

wgm, gm, wpm, pm = margin(L)

gm_dB = 20 * log10(gm[1])
pm_deg = pm[1]

println("\nStability margins:")
println("Gain margin       = ", gm_dB, " dB")
println("Phase margin      = ", pm_deg, " degrees")
println("Gain crossover    = ", wgm[1], " rad/s")
println("Phase crossover   = ", wpm[1], " rad/s")
