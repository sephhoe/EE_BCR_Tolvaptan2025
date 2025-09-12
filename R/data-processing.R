# ---- CPI adjustment function ---- 

f_costAdj = function(data, 
                     index,
                     adj_year){
  
  

#: Index CPI value  
  cpi_adj = index$cpi_year[index$ref_year == adj_year]
  
  if (length(cpi_adj) != 1) {
    stop("CPI for adjustment year not found")
  }  
  
#: Joining CPI value 
  out = data %>% 
    left_join(index, by =  c("cost_year" = "ref_year")) %>% 
    
    mutate(value = ifelse(
      category == "cost" & !is.na(cost_year), round(value_unadj * (cpi_adj/cpi_year)), value
      )
    )
  

  return(out)  
}

# ---- Hazard ratio probability adjustment function ----
f_probAdj <- function(p, HR = NULL, RR = NULL, t = 1) {
# NOTE: Only works for exponential models (Markov) where the rate and hazards are constants
  
  
#: Input validation
  if (any(p > 1 | p < 0, na.rm = TRUE)) {
    warning("Some values in 'p' are outside the range [0, 1]. Please check your input.")
  } 
  

# HR: Hazard Ratio    
  if(!is.null(HR)) {
    #: Convert probabilities to hazards
    h <- -log(1 - p) / t
    
    # Applyhazard ratio
    h_prime <- h * HR
    
    # Convert back to probabilities
    p_prime <- 1 - exp(-h_prime * t)
  }
    
# RR: Rate Ratio    
  if(!is.null(RR)) {
  
    #: Convert probabilities to hazards
    r <- -log(1 - p) / t
    
    # Applyhazard ratio
    r_prime <- r * RR
    
    # Convert back to probabilities
    p_prime <- 1 - exp(-r_prime * t)
  }   
  
# Output validation
  if (any(p_prime > 1, na.rm = TRUE)) {
    warning("Some adjusted probabilities exceed 1 — this may indicate an invalid combination of p and HR.")
  }
  
  return(p_prime)
}
 
# ---- Cycle adjustment
f_cycleAdj = function(parameter, cycle_prop = 1, mortality_data){

# Arguments  
  # parameter_sheet: reads in the parameter sheet that will be adjusted   
  # cycle_prop: proportion out of 1 year (e.g., cycle_prop = 1 is 1 year, 0.25 = 3 months)    
 
# adjusted_parameter_sheet: cycle correction
  adjusted_parameter <- parameter %>%
    
    mutate(
      value = case_when(
        
        # non-probability conversion
        time == "year" & !is.na(time) & category != "probability" ~ value *cycle_prop,
        
        # probability conversion
        time == "year" & !is.na(time) & category == "probability" ~ 1 - (1 - value)^cycle_prop,
        TRUE ~ value
      )
    )
  
# adjusted_mortality_data: cycle correction
  adjusted_mortality_data = mortality_data %>% 
    mutate(prob_death = 1 - (1 - prob_death)^cycle_prop) %>% 
    uncount(weights = 1/cycle)
    
  
  cycle_adjusted_data = list(
    param = adjusted_parameter,
    mort =  adjusted_mortality_data
  )
    
  
  return(cycle_adjusted_data)
  
  
  
}

# ---- Base Parameters ----

f_gen_base = function(parameter) {
  
# Conversion to list form   
  parameter_list = setNames(as.list(parameter$value), parameter$param_name)  
  
  col_names <- names(parameter_list)
  
  df_base <- data.frame(matrix(NA, nrow = 1, ncol = length(col_names),
                               dimnames = list(NULL, col_names)),
                        stringsAsFactors = FALSE)
  
  # Loop through each variable in the parameter_list and extract the S3 value (mean)
  for (variable_name in names(parameter_list)) {
    
    S3 <- parameter_list[[variable_name]]
    df_base[[variable_name]] <- S3
  }
  
  return(df_base)
  
}

# ---- Deterministic Sensitivity Analysis Parameters ----

f_gen_dsa <- function(parameter, fxn_gen, dsa_names) {
  
  # Generating base parameter  
  df = fxn_gen(parameter)
  
  # Modification  
  r = c(0.8, 1.2)
  
  
  
  # Initialize an empty list to store the new rows
  dsa_rows <- list()
  
  # Iterate over each column (parameter) to modify its value by ±20%
  
  for (param in names(df)) {
    
    # Low end 
    df_low <- df # getting the base
    df_low[[param]] <- df[[param]] * r[1]
    
    df_low <- df_low %>%
      mutate(parameter = param,
             level = "low") # labeling row with parameter and level
    
    
    # High end   
    df_high <- df
    df_high[[param]] <- df[[param]] * r[2]
    
    df_high <- df_high %>%
      mutate(parameter = param,
             level = "high") # labeling row with parameter and level
    
    # Append the modified rows to the list
    dsa_rows <- append(dsa_rows, list(df_low, df_high))
  }
  
  # Combine the original dataframe with the new rows
  paramDsa <- do.call(rbind, dsa_rows) %>%
    filter(parameter %in% dsa_names)
  
  return(paramDsa)  
  
}

