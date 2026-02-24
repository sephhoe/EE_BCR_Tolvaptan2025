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
      category == "cost" & !is.na(cost_year) & cost_adjust == 1, round(value * (cpi_adj/cpi_year)), value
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
 
# ---- Cycle adjustment ----
f_cycleAdj = function(parameter, vars, cycle = 1, mortality_data){

# Arguments  
  # parameter_sheet: reads in the parameter sheet that will be adjusted   
  # cycle: proportion out of 1 year (e.g., cycle = 1 is 1 year, 0.25 = 3 months)    
 
# adjusted_parameter_sheet: cycle correction of specific variables
  adjusted_parameter <- parameter %>%
    mutate(
      across(all_of(vars), ~ case_when(
        time == "year" & !is.na(time) & category != "probability" ~ .x * cycle,
        time == "year" & !is.na(time) & category == "probability" ~ 1 - (1 - .x)^cycle,
        TRUE ~ .x
      ))
    )
  
  
# adjusted_mortality_data: cycle correction
  adjusted_mortality_data = mortality_data %>% 
    mutate(prob_death = 1 - (1 - prob_death)^cycle) %>% 
    uncount(weights = 1/cycle)
    
  
  cycle_adjusted_data = list(
    param = adjusted_parameter,
    mort =  adjusted_mortality_data
  )
    
  
  return(cycle_adjusted_data)
  
  
  
}

