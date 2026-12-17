#POLYFIT FUNCTIONS FOR CO2 PROPERTIES

# run co2_property_fits.jl first to generate the CSV files with the coefficients
# polynominal fit functions need to be the same as in co2_property_fits.jl, 
# and the order of the coefficients in the CSV files needs to be the same as in co2_property_fits.jl


#packages

using CSV, DataFrames

#-------------------------------------------------------------------------------------------------------
# Load polynomial fit coefficients (made in co2_property_fits.jl)
#-------------------------------------------------------------------------------------------------------
# Folder with the CSV files, next to this script
coeff_dir = joinpath(@__DIR__, "polyfit_coeff")

# Coefficients for each property, one CSV per property (column "coeff") --> column vector
# Order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
c_rho    = CSV.read(joinpath(coeff_dir, "coeff_rho.csv"),    DataFrame).coeff    # rho fit on f
c_kappaT = CSV.read(joinpath(coeff_dir, "coeff_kappaT.csv"), DataFrame).coeff    # kappaT fit on ln f
c_beta   = CSV.read(joinpath(coeff_dir, "coeff_beta.csv"),   DataFrame).coeff    # beta fit on ln f
c_mu     = CSV.read(joinpath(coeff_dir, "coeff_mu.csv"),     DataFrame).coeff    # mu fit on f

# Scaling used in the fits (same for all properties): Ts = (T - Tmin)/(Tmax - Tmin), Ps = (P - Pmin)/(Pmax - Pmin)
# T in K, P in Pa. [1, :] takes the only row and splits it into the four values
scale = CSV.read(joinpath(coeff_dir, "polyfit_scale.csv"), DataFrame)[1, :]
Tmin, Tmax, Pmin, Pmax = scale.Tmin, scale.Tmax, scale.Pmin, scale.Pmax


# T in K, P in Pa
scaleT(T) = (T - Tmin) / (Tmax - Tmin)
scaleP(P) = (P - Pmin) / (Pmax - Pmin)

#-------------------------------------------------------------------------------------------------------
# Polynominal functions for the properties, using the coefficients above. 
# The order of the coefficients is given in the comments.
# This needs to be synced with the chosen polynomnial in co2_property_fits.jl, 
# and the order of the coefficients in the CSV files.
#--------------------------------------------------------------------------------------------------


# rho order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
function rho_fit(T, P)
    Ts, Ps = scaleT(T), scaleP(P)
    return c_rho[1] + c_rho[2]*Ps + c_rho[3]*Ts + c_rho[4]*Ps^2 + c_rho[5]*Ts^2 + c_rho[6]*Ps^3 + c_rho[7]*Ts^3 +
           c_rho[8]*Ps*Ts + c_rho[9]*Ps^2*Ts + c_rho[10]*Ps*Ts^2
end

# mu order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2
function mu_fit(T, P)
    Ts, Ps = scaleT(T), scaleP(P)
    return c_mu[1] + c_mu[2]*Ps + c_mu[3]*Ts + c_mu[4]*Ps^2 + c_mu[5]*Ts^2 + c_mu[6]*Ps^3 + c_mu[7]*Ts^3 +
           c_mu[8]*Ps*Ts + c_mu[9]*Ps^2*Ts + c_mu[10]*Ps*Ts^2
end

# kappaT order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2   (fitted on ln)
function kappaT_fit(T, P)
    Ts, Ps = scaleT(T), scaleP(P)
    return exp(c_kappaT[1] + c_kappaT[2]*Ps + c_kappaT[3]*Ts + c_kappaT[4]*Ps^2 + c_kappaT[5]*Ts^2 + c_kappaT[6]*Ps^3 + c_kappaT[7]*Ts^3 +
               c_kappaT[8]*Ps*Ts + c_kappaT[9]*Ps^2*Ts + c_kappaT[10]*Ps*Ts^2)
end

# beta order: (Intercept), Ps, Ts, Ps^2, Ts^2, Ps^3, Ts^3, Ps&Ts, Ps^2&Ts, Ps&Ts^2   (fitted on ln)
function beta_fit(T, P)
    Ts, Ps = scaleT(T), scaleP(P)
    return exp(c_beta[1] + c_beta[2]*Ps + c_beta[3]*Ts + c_beta[4]*Ps^2 + c_beta[5]*Ts^2 + c_beta[6]*Ps^3 + c_beta[7]*Ts^3 +
               c_beta[8]*Ps*Ts + c_beta[9]*Ps^2*Ts + c_beta[10]*Ps*Ts^2)
end