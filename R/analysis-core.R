

# ---- Base case analysis ---- 
f_analysisBase = function(input,
                          wrapper,
                          model){
  
  
# trt: Treatment
  trt = wrapper(parameter_sheet = input, model = model, trt = T) %>% 
    mutate(group = "trt")
  
# soc: Standard of care  
  soc = wrapper(parameter_sheet = input, model = model, trt = F) %>% 
    mutate(group = "soc")
  

# results:     
  results = rbind(trt, soc) %>% 
    pivot_wider(names_from = group, values_from = c(Costs, QALYs)) %>% 
    mutate(delta_Costs = Costs_trt - Costs_soc,
           delta_QALYs = QALYs_trt - QALYs_soc,
           icer = delta_Costs/delta_QALYs)
 
  return(results)
   
}



# ---- Base case analysis ---- 
f_analysisMicroSim = function(input,
                              sim,
                              model,
                              n.i){
  

# trt = treatment    
  trt = sim(model = model, n.i = n.i, input = input, Trt = T)
  
# soc = standard of care + 
  soc = sim(model = model, n.i = n.i, input = input, Trt = F)
  
  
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
