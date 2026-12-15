##################################################################################################################################################
# DESCRIPTION
##################################################################################################################################################
# This file contains the parameters for the network topology and operating limits for the CO2 pipeline 
# injection network used in this project.
# 
# The network contains:
#   - 1 pump
#   - 1 mainlines
#   - 2 branches (line 1 and line 2)
#   - 5 injection wells (two in line 1 and three in line 2)
#   - one choke valve at each injection well
#
# Manipulated variables (MVs) are therefore:
#   - pump speed
#   - choke valve openings
#
# The implementation is based on case1a.jl developed by Archana Kumaraswamy as part of the NMPC pipeline-injection project.
# The original four-well network configuration has been adapted to a five-well asymmetric network.


##################################################################################################################################################
# CASE IDENTIFIERS AND PATHS
##################################################################################################################################################
# original_dir: working directory the notebook was launched from
# CASE_NAME   : case title, also the name of the results sub-folder
# case_dir    : results folder for this case


original_dir = pwd()
CASE_NAME = "asymmetric_network"
case_dir = original_dir*"/"*CASE_NAME


##################################################################################################################################################
# NETWORK PROPERTIES
##################################################################################################################################################
# The network is an arc-node graph.
#
#   arc  1      pump
#   arcs 2:40   mainline, 39 km
#   node 41     mainline splits into Line 1 (arc 41) and Line 2 (arc 54)
#   arcs 41:49  Line 1, 9 km
#   arcs 54:62  Line 2, 9 km
#   node 50     Line 1 splits to choke 1 (arc 50) and 2 (arc 52)
#   node 63     Line 2 splits to choke 3 (arc 63), 4 (arc 65) and 5 (arc 67)
#   arcs 51, 53, 64, 66, 68 wellbores 1-5, 1.2 km each, ending at the outlet nodes 52, 54, 65, 67, 69
#
#
# PIPE SEGMENT INDEXES, GROUPED AS [mainline, Line 1, Line 2, wellbore 1, 2, 3, 4, 5]
# "," separates elements in a 1D vector
# " " separates columns in a matrix
# ";" separates rows
# ":" creates an inclusive range. Each range defines a pipe group
pipe_seg = [2:40, 41:49, 54:62, 51, 53, 64, 66, 68] # pipe segments grouped by mainline, line 1, line 2 and wellbores (8-element 1D vector)
pipe_seg_inlet = [2, 41, 54, 51, 53, 64, 66, 68]   # first arc of each group (8-element 1D vector)
pipe_seg_outlet = [40, 49, 62, 51, 53, 64, 66, 68] # last arc of each group (8-element 1D vector)
pipe_seg_names = ["Mainline" "Line 1" "Line 2" "Well 1" "Well 2" "Well 3" "Well 4" "Well 5"] # names of the pipe segments (1x8 matrix)

# NODE AND SEGMENT TYPES & LOCATIONS
# K               : Total number of arc segments
# J               : Total number of nodes
# choke_vlv_idx   : Arc indexes of choke valves
# vlv_idx         : Arc indexes of other control valves (none in this network)
# all_vlv_idx     : All valve arcs, i.e. choke_vlv_idx together with vlv_idx
# pipe_idx        : Arc indexes of pipelines (mainline, both lines and all wellbores)
# pump_idx        : Arc index(es) of pump(s) (only one in this project)
# well_idx        : Arc indexes of the wellbores, i.e. the pipes connected to the reservoir
# node_idx        : All node indexes.
# inlet_node      : Node upstream of the pump, where the supply pressure P_IN is imposed
# outlet_node     : Bottom-hole nodes, where the reservoir inflow relation closes the network
# nearest_pipe_idx: Index of the pipe segment immediately upstream of each choke valve, whose
#                   outlet density is used in the choke valve pressure drop equation

K = 68 # total number of arc segments
J = 69 # total number of nodes including nodes at the outlet of the last pipe segments
choke_vlv_idx = [50, 52, 63, 65, 67] # choke valve arc indexes (5-element 1D vector)
vlv_idx = [] # (only used if other valves are present - none in this project)
all_vlv_idx = vcat(choke_vlv_idx, vlv_idx) #  concatenation of all valve indexes (5-element 1D vector)
pipe_idx = vcat(pipe_seg...) # "..." expands the pipe_seg array into a list, and vcat() concatenates them  --> (62-element 1D vector)
well_idx = [51, 53, 64, 66, 68] # wellbore arc indexes (5-element 1D vector)
pump_idx = [1] # pump arc index (1-element 1D vector)
node_idx = vcat(1:J) # all node indexes (69-element 1D vector)
inlet_node = [1] # inlet node(s) (1-element 1D vector)
outlet_node = [52, 54, 65, 67, 69] # outlet nodes (5-element 1D vector)
nearest_pipe_idx = Dict( # Dictionary mapping each choke valve arc to the pipe segment arc upstream 
    50 => 49,
    52 => 49,
    63 => 62,
    65 => 62,
    67 => 62)



##################################################################################################################################################
# SEGMENT PROPERTIES
##################################################################################################################################################
# Theta : deg, Angle at which the pipe segment is tilted; negative means the segment runs downhill
# LENGTH: m, Length
# DINNER: m, Inner Diameter
# ACROSS: m2, Cross Sectional Area
# V     : m3, Volume
# Entries are left at zero for arcs that are not pipes (the pump and the choke valves), which
# have no momentum or accumulation equations written for them.

# ".=" means the value is assigned element by element
Theta = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the pipe segment angles
Theta[pipe_seg[1]] .= -0.44 # Slight downward slope in the mainline
Theta[well_idx] .= -90 # The wellbores are vertical
LENGTH = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the pipe segment lengths
LENGTH[setdiff(pipe_idx, well_idx)] .= 1000 # Length of all pipelien arcs except the wellbores (meaning arcs of the mainline and the two branches)
LENGTH[well_idx] .= 1200 # Length of wellbore segments
DINNER = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the pipe segment inner diameters
DINNER[pipe_seg[1]] .= 0.4572 # Mainline inner diameter
DINNER[pipe_seg[2]] .= 0.2984 # Line 1 inner diameter
DINNER[pipe_seg[3]] .= 0.2984 # Line 2 inner diameter
DINNER[well_idx] .= 0.1571 # Wellbore inner diameter
ACROSS = 3.142*(DINNER./2).^2 # m2, Cross-sectional area of each pipe segment
V = ACROSS.*LENGTH # m3, Volume of each pipe segment



##################################################################################################################################################
# NETWORK STRUCTURE
##################################################################################################################################################
# Dictionaries mapping the flows incoming to and outgoing from a node.
# Keys are nodes; values are the arcs feeding the node (incoming) or fed by it (outgoing).
# The default is a chain: arc i-1 enters node i and arc i leaves it. The three overrides below
# are the branch points, where one arc feeds two or three arcs.

incoming = Dict{Int, Vector{Int}}()
for i in setdiff(node_idx, inlet_node)
    incoming[i] = [i-1]
end

outgoing = Dict{Int, Vector{Int}}()
for i in setdiff(node_idx, outlet_node)
    outgoing[i] =  [i]
end

outgoing[41] = [41, 54] # mainline splits into Line 1 and Line 2
outgoing[50] = [50, 52] # Line 1 splits into chokes 1 and 2
outgoing[63] = [63, 65, 67] # Line 2 splits into choke 3, 4 and 5



##################################################################################################################################################
# SIMULATION PROPERTIES
##################################################################################################################################################
# NT    - Total closed-loop simulation time in seconds
# DT    - s, sample time. Also the length of one collocation finite element, i.e. the interval the
#         simulation model is advanced by on each closed-loop step
# T_sim - Number of finite elements solved by the simulation model per closed-loop step
# T_ss  - Number of time steps for the steady-state model (a single step, by definition)

NT = 3.5*60*60
DT = 0.5
T_sim = 1
T_ss = 1

##################################################################################################################################################
# OPERATIONAL PROPERTIES
##################################################################################################################################################
# CHOKE_VALVE_OP_SS: Valve opening held fixed while the steady-state model is solved
# VLV_2_CV         : Valve flow coefficient
# P_IN             : bar, supply pressure at the pump inlet
# W_IN             : kg/s, inlet flow to the pipeline. Only imposed in the steady-state model; in the NMPC
#                    the flow follows from the pump curve and the network
# P_RES            : bar, reservoir pressure
# pump_efficiency  : Pump efficiency
# well_injectivity : kg/s/bar, nominal reservoir inflow coefficient, w = injectivity*(BHP - P_RES).

CHOKE_VALVE_OP_SS = vcat(zeros(K, 1)) # steady state valve opening for all valves (K-element 1D vector)
CHOKE_VALVE_OP_SS[all_vlv_idx] .= 0.7 # set all valve openings
VLV_2_CV = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the valve flow coefficients
VLV_2_CV[all_vlv_idx] = [0.0034, 0.0034, 0.0034, 0.0034,  0.0034] # valve CV for all valves
P_IN = 100 # supply pressure at the pump inlet
W_IN = 500 # inlet flow to the pipeline
P_RES = 120 # reservoir pressure
pump_efficiency = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the pump efficiency
pump_efficiency[pump_idx] .= 0.85 # pump efficiency for the pump (the array is indexed by arc, although only the pump arc is used)
well_injectivity = vcat(zeros(K, 1)) # (K-element 1D vector) used to fill the well injectivity
well_injectivity[well_idx] .= 1.0 # well injectivity for all wells


##################################################################################################################################################
# MANIPULATED VARIABLE DEFINITIONS
##################################################################################################################################################
# u_vars - Input variables; they are the only variables written to the simulation model. They carry no collocation dimension: one
#          value per finite element, held constant across the element
# A manipulated variable (MV) is a variable that the controller can change directly through an actuator.
u_vars = ["choke_vlv_op", "speed_pump"] # List of manipulated variables



##################################################################################################################################################
# ACTUATOR LIMITS / VARIABLE BOUNDS
##################################################################################################################################################
# The *_roc values are per second and are multiplied by DT to give the maximum
# movement allowed per finite element. They arerate-of-change constraints.
choke_vlv_op_min = 0.2 # minimum choke valve opening
choke_vlv_op_max = 1.0 # maximum choke valve opening
choke_vlv_op_roc = 1.0*(10.0^(-4)) # maximum rate of change of the choke valve opening, per second
speed_pump_min = 2800 # minimum pump speed, rpm
speed_pump_max = 3900 # maximum pump speed, rpm
speed_pump_roc = 0.03 # maximum rate of change of the pump speed, rpm/s



#################################################################################################################################################################
# CONSTRAINED VARIABLES
#################################################################################################################################################################
# These are physical operating limits that the regulatory control structure should respect.
# pressure_con_idx                   : Nodes carrying a pressure constraint. Node 2 is the pump outlet; nodes
#                                      52, 54, 65 and 67 are the bottom-hole nodes of wells 1-4 
# pipe_pressure_min/pipe_pressure_max: bar, min and max allowable CO2 pressure, entered per node
# cavitation_min                     : minimum allowable cavitation index across each choke valve
# pipe_pressure_roc                  : maximum allowable rate of change of the pipeline pressure, per second. When multiplied
#                                      by DT it gives the maximum change allowed per finite element. Applied only at pressure_con_idx nodes

pressure_con_idx = [2, 52, 54, 65, 67, 69] # index of nodes carrying a pressure constraint (6-element 1D vector)
pipe_pressure_max = vcat(zeros(J, 1)) # (J-element 1D vector) used to fill the maximum allowable CO2 pressure at each node
pipe_pressure_max[pressure_con_idx] .= [253, 253, 253, 253, 253, 253]  # bar, maximum allowable CO2 pressure at the nodes carrying a pressure constraint
pipe_pressure_min = vcat(zeros(J, 1)) # (J-element 1D vector) used to fill the minimum allowable CO2 pressure at each node
pipe_pressure_min[pressure_con_idx] .= [180, 180, 180, 180, 180, 180] # bar, minimum allowable CO2 pressure at the nodes carrying a pressure constraint
cavitation_min = 1.7 # minimum allowable cavitation index across each choke valve
pipe_pressure_roc = 0.005 # maximum allowable rate of change of the pipeline pressure



##################################################################################################################################################
# Initial Guess for Steady State Model
#################################################################################################################################################################
# Creates a dictionary of initial guesses for the steady-state model. 
# The keys are variable names and the values are scalars. 
# The steady-state model uses these values as starting points for the solver. 
# If a key does not match any variable in the steady-state model, it is ignored.

steady_state_initial_guess =
    Dict(
    "p_in" => 120,
    "p_out" => 100,
    "w_in" => 500,
    "w_out" => 500,
    "dpdz_in" => -0.01,
    "dpdz_out" => -0.01,
    "Z" => 0.15,
    "Z_in" => 0.15,
    "Z_out" => 0.15,
    "rho" => 900,
    "rho_in" => 900,
    "rho_out" => 900,
    "reynold_in" =>1e7,
    "reynold_out" => 1e7,
    "fdarcy_in" => 0.01,
    "fdarcy_out" => 0.01,
    "choke_vlv_op" => 1.0,
    "deltap_wellhead_choke" => 14,
    "p_node" => 100,
    "p_average" => 100,
    "rho_pump_inlet" => 922,
    "rho_pump_outlet" => 979,
    "pump_work" => 0.8,
    "q_pump" => 1950,
    "cavitation_idx" => 0,
    "speed_pump" => 3440,
    "head_meters" => 2000
    )