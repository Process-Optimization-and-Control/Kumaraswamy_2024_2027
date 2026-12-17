


using CSV, DataFrames



function read_lf_profile(path, t_wanted)

    #Read the whole file into a list, one element per line
    lines = collect(eachline(path))    
    
    # find line with "Time [s]: , t-wanted"
    n = findfirst(==("Time [s]: ,$(float(t_wanted))"), lines)     
    
    #if twanted is not a time sample return error
    if n === nothing
        error("t = $t_wanted s is not a sampled time")
    end

    # find empty line that ends the block (block i = profile for time i)
    # findnext starts at line n and goes down until it finds an empty line

    m = findnext(isempty, lines, n)     
    
    
    return CSV.read(path, DataFrame;
        header=n+1,           # column names on the line after "Time"
        skipto=n+3,           # skip the units row
        limit=m-(n+3),        # number of data rows in the block
        delim = ',',
        missingstring="--",    # last boundary row has "--" -> missing
        silencewarnings = true
        )
end

function extrect_lf_data(case_name, tss1,tss2,lf_dir)

    #----------------------------------------------------------
    # TRENDS
    #-----------------------------------------------------------
    

    trend_csv_path   = joinpath(lf_dir, "$(case_name)_trends.csv")
    isfile(trend_csv_path)   || error("File not found: $trend_csv_path")

    df_lf_trend = CSV.read(trend_csv_path, DataFrame;
        header=10,            # column names start  from row 10  
        skipto=12,            # skip the units row (line 11)  
        delim = ',',
        normalizenames =false, # keep names like "Pressure@Line 1 P 500m" 
        silencewarnings = true
        )


    #extrect trends from LedaFlow csv file. All rows, column "name"

    time_mainline_trends = df_lf_trend[!, "Time"]  

    # Pressure along the mainline [bara]
    p_mainline_inlet   = df_lf_trend[!, "Pressure@Mainline PT 500m"]   # equivalent to logg at position x=L-500 in ledaflow. 
    p_mainline_middel = df_lf_trend[!, "Pressure@Mainline PT 19500m"]
    p_mainline_outlet = df_lf_trend[!, "Pressure@Mainline PT 38500m"]

    # Temperature along the mainline [C]
    T_mainline_inlet   = df_lf_trend[!, "Temperature - average@Mainline PT 500m"]
    T_mainline_middel = df_lf_trend[!, "Temperature - average@Mainline PT 19500m"]
    T_mainline_outlet= df_lf_trend[!, "Temperature - average@Mainline PT 38500m"]

    # Mass flow along the mainline [kg/s], sign flipped to match the flow direction
    M_mainline_inlet  = df_lf_trend[!, "MFR - total liquid@Mainline PT 500m"].*(-1)
    M_mainline_middel = df_lf_trend[!, "MFR - total liquid@Mainline PT 19500m"].*(-1)
    M_mainline_outlet = df_lf_trend[!, "MFR - total liquid@Mainline PT 38500m"].*(-1)

    # Nodes j=1 and j=40
    M_mainline_inlet_node = df_lf_trend[!, "MFR - total liquid@j=1"].*(-1)  # node j=1, inlet
    M_mainline_outlet_node  =  df_lf_trend[!, "MFR - total liquid@j=40"].*(-1) # node j=40, outlet
    


    #----------------------------------------------------------
    # PROFILE 
    #-----------------------------------------------------------

    profile_csv_path = joinpath(lf_dir, "$(case_name)_profile.csv")
    isfile(profile_csv_path) || error("File not found: $profile_csv_path")

    
    #----------------------------------------------------------------------
    # profile at tss1 (ss before step change) 
    # profile at tss2 (ss after step change) 
    #-------------------------------------------------------------------------
    df_ss1 = read_lf_profile(profile_csv_path, tss1)
    df_ss2 = read_lf_profile(profile_csv_path, tss2)

    
    #extrect profile from LedaFlow csv file. All rows, column "name"

    x_ss1             = df_ss1[!, "Mesh boundaries"]
    T_mainline_ss1    = df_ss1[!, "Temperature - average"]
    M_mainline_ss1    = df_ss1[!, "MFR - total liquid"].*(-1)
    p_mainline_ss1    = df_ss1[!, "Pressure"]
    Tamb_mainline_ss1 = df_ss1[!, "Temperature - surroundings"]
    hf_mainline_ss1   = df_ss1[!, "Heat transfer - average-wall"]

    x_ss2             = df_ss2[!, "Mesh boundaries"]
    T_mainline_ss2    = df_ss2[!, "Temperature - average"]
    M_mainline_ss2    = df_ss2[!, "MFR - total liquid"].*(-1)
    p_mainline_ss2    = df_ss2[!, "Pressure"]
    Tamb_mainline_ss2 = df_ss2[!, "Temperature - surroundings"]
    hf_mainline_ss2   = df_ss2[!, "Heat transfer - average-wall"]


    #make a tuple of all the variables to return. (uses the variable names as field names). 
    return (; time_mainline_trends,
        p_mainline_inlet, p_mainline_middel, p_mainline_outlet,
        T_mainline_inlet, T_mainline_middel, T_mainline_outlet,
        M_mainline_inlet, M_mainline_middel, M_mainline_outlet,
        M_mainline_inlet_node, M_mainline_outlet_node,
        tss1, tss2, x_ss1, T_mainline_ss1, M_mainline_ss1, p_mainline_ss1, Tamb_mainline_ss1, hf_mainline_ss1,
        x_ss2, T_mainline_ss2, M_mainline_ss2, p_mainline_ss2, Tamb_mainline_ss2, hf_mainline_ss2)
end 


