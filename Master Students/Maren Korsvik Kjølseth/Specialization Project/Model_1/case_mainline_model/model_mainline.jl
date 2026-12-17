# Model for space discretization of a non-isothermal mainline pipe segment 
# using the method of lines (MoL). 

# Second order accurate, with centrel difference is done for mass flow and pressure derivatives. 
# First order accurate, with bacwards aprox. (upwind) is done for temperature derivatives.
# Boundry nodes: p derivative is aproximated with first order accurate forward or backward aprox.
# Boundry archs: 
    # M by 2nd order accurate centrel difference.
    # p by 1order accurate approximation. (asymmetric difference due to uneaven spacing) 
    # T by first order accurate bacward or forward approx.  
# 


#-----------------------------------------------------------------------------------------------------------------
# Global variables/functions used in f! (not passed in as arguments):
#   Grid:        N (number of arcs/cells), delta_x (cell length)
#   Pipe:        A (cross-section area), D (diameter), pipe_rouhgness, theta (inclination, degrees)
#   Constants:   Cv (heat capacity), U (heat transfer coeff.), Tamb (ambient T), g (gravity)
#   Boundary:    pL (outlet pressure), T0_step(t), p0_step(t) (inlet T and p as functions of time)
#   Properties:  rho_func, kappaT_func, beta_func, mu_func (all functions of (T, p))
#
# Note: the `par` argument is not used. Everything above is taken from global scope.
function f!(du,u,par,t)

    T0 = T0_step(t)  #inlet T as a function of time.
    p0 = p0_step(t)  # inlet p as a function of time.
  
    # @view = window into u/du (no copy). Writing dT[i] writes to du[N+i].
    p = @view u[1:N]    #N elements  (1-39)
    T = @view u[N+1:2N]   #N elements (40-78)
    M = @view u[2N+1:3N+1] #N+1 elements (79 - 118)

    dp = @view du[1:N]
    dT = @view du[N+1:2N]
    dM = @view du[2N+1:3N+1]

    #----------------------------------------------------------------------
    #archs: energi and conservation eqs. (Looking at cell center points) 
    #----------------------------------------------------------------------
    for i in 1:N
        ML = M[i]   # node j (left end of arc i)
        MR = M[i+1] # node j+1 (right end of arc i)

        #poperties 
        rho = rho_func(T[i],p[i])  # density as a function of T and p at arc i. (Polyfit)
        w = ((MR + ML)/2)/(A*rho) # average velocity at arc i. (m/s) (MR+ML)/2 = average mass flow at arc i.
        kappaT = kappaT_func(T[i],p[i]) # isothermal compressibility as a function of T and p at arc i. (Polyfit)
        beta = beta_func(T[i],p[i]) # thermal expansion coefficient as a function of T and p at arc i. (Polyfit)
        mu = mu_func(T[i],p[i]) # dynamic viscosity as a function of T and p at arc i. (Polyfit)
        #reynolds number and friction factor at arc i.

        Reynoldi = abs((MR + ML)/2)*D/(mu*A)
        fDi = (-1.8*log10(6.9/Reynoldi + (pipe_rouhgness/(3.7*D))^(1.11)))^(-2)
        


        #-----------------------------------------------------------------------------------------------------------
        dMdx = (MR -ML)/delta_x   #2order accurate. centered.

       
        dpdx =  (i == 1 ? (p[2] - p0)    / (1.5*delta_x) : #1order accurate. asymmetric difference. (uneaven spcing)
                    i == N ? (pL - p[N-1]) / (1.5*delta_x) : #1nd order accurate. asymmetric difference. (uneaven spcing)
                      (p[i+1] - p[i-1]) / (2*delta_x))       #2nd order accurate. asymmetric difference. (uneaven spcing)

    

        dTdx = i ==1 ? (T[1] - T0)/(delta_x/2) :        # first order accurate, backwords, upwind.
                    (T[i] - T[i-1]) / (delta_x)         # first order accurate, bacwards. upwind: flow --> +x   

        dT[i] = -w*dTdx - 
                T[i]/(Cv*rho)*beta/kappaT*(1/(A*rho)*dMdx - w*kappaT*dpdx + w*beta*dTdx) + 
                fDi * abs(w)^3 / (2 * Cv * D) + 4*U/(rho*Cv*D)*(Tamb-T[i])

        dp[i] = (beta * dT[i] - 1/(rho*A)*dMdx)/kappaT 


    end 
    #----------------------------------------------------------------------
    #nodes: momentum eqs. 
    #----------------------------------------------------------------------
     # node j lies between arc j-1 (left) and arc j (right)

    for j= 1:N+1

        
        rhoj = j==1 ? rho_func(T0,p0) : # inlet: known state at x = 0 (T0,p0)
                j==N+1 ? rho_func(T[N],pL) : #outlet: Know p = pL, approximate T = T at left arch.  
                (rho_func(T[j],p[j]) + rho_func(T[j-1],p[j-1]))/2 #avg. rho based on T and p from left and right arch of node.
        
         muj = j==1 ? mu_func(T0,p0) : # inlet: known state at x = 0 (T0,p0)
                j==N+1 ? mu_func(T[N],pL) : #outlet: Know p = pL, approximate T = T at left arch.  
                (mu_func(T[j],p[j]) + mu_func(T[j-1],p[j-1]))/2 #avg. mu based on T and p from left and right arch of node.
        
        Reynold = abs(M[j])*D/(muj*A)
        fD = (-1.8*log10(6.9/Reynold + (pipe_rouhgness/(3.7*D))^(1.11)))^(-2)

        dpdx= j == 1   ? (p[1] - p0) / (delta_x/2) :  #first order accurate, backwards 
                j == N+1 ? (pL - p[N]) / (delta_x/2) : #first order accurate, forward 
                    (p[j] - p[j-1]) / delta_x   # second order accurate, centrel. p at right (i) an left arch (i-1) of node j. 

        dM[j] = -A*dpdx - fD*M[j]*abs(M[j])/(2*D*A*rhoj) - A*rhoj*g*sind(theta)

    end 
end 


##
