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
 
# ---- Cycle adjustment ----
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


# 


eGFR_c2 = param_raw$value[param_raw$param_name == "eGFR_c2"]

r.ckd_tolv = param_raw$value[param_raw$param_name == "r.ckd_tolv"]
r.ckd = param_raw$value[param_raw$param_name == "r.ckd"]



t = param_raw %>% 
  mutate(value_unadj = case_when(

  # trt    
    param_name == "p.c2_c3a.trt"  ~  1 - exp(r.ckd_tolv/(eGFR_c2 - 60)),
    param_name == "p.c3a_c3b.trt"  ~  1 - exp(r.ckd_tolv/(60 - 45)),
    param_name == "p.c3b_c4.trt"  ~  1 - exp(r.ckd_tolv/(45 - 30)),
    param_name == "p.c4_c5.trt"  ~  1 - exp(r.ckd_tolv/(30 - 15 )),
    
    TRUE ~ value_unadj
    
    
    
    
  ))
