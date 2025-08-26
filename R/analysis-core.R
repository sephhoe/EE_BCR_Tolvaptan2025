

# ---- Base case analysis ---- 
f_analysisBase = function(model_output){

  

# results     
  results = bind_rows(model_output) %>% 
    pivot_wider(names_from = group, values_from = c(Costs, QALYs)) %>% 
    mutate(delta_Costs = Costs_trt - Costs_soc,
           delta_QALYs = QALYs_trt - QALYs_soc,
           icer = delta_Costs/delta_QALYs)
 
  return(results)
   
}



# ---- Base case analysis ---- 
f_analysisMicroSim = function(model_output){
  

trt =  model_output[["trt"]]   
soc = model_output[["soc"]]  

# results_long
  resultsTable <- function(sim_result) {
    
  arm_name <- deparse(substitute(sim_result))  # get object name as string
  
  # table  
  table = tibble(
      arm = arm_name,
      Costs = sim_result$tc_hat,
      QALYs = sim_result$te_hat,
      EsrdAgeMed = median(sim_result[["TC5"]]$age),
      DeathAgeMed = median(sim_result[["TD"]]$age)
    )
  
  return(table)
  }
  
  results <- bind_rows(
    resultsTable(trt),
    resultsTable(soc)
  
  )

# icer    
  icer <- results %>%
    select(arm, Costs, QALYs) %>% 
    pivot_wider(names_from = arm, values_from = -arm) %>%
    mutate(
      delta_Costs = Costs_trt - Costs_soc,
      delta_QALYs = QALYs_trt - QALYs_soc,
      icer = delta_Costs / delta_QALYs
    )
  
    
# outcome  
  outcome <- results %>%
    select(arm, Costs, EsrdAgeMed, DeathAgeMed) %>% 
    pivot_wider(names_from = arm, values_from = -arm) %>%
    mutate(
      delta_Costs = Costs_trt - Costs_soc,
      delta_Esrd = EsrdAgeMed_trt - EsrdAgeMed_soc,
      delta_Death = DeathAgeMed_trt - DeathAgeMed_soc,
      
      icer_Esrd = delta_Costs / delta_Esrd,
      icer_Death = delta_Costs / delta_Death
    )

# output:exporting  
  results_list = list(
    icer = icer,
    outcome = outcome
  )

  return(results_list)
  
}
