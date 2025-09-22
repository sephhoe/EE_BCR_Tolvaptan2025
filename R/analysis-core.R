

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





# ---- Deterministic sensitivity analysis (DSA) ----
f_analysisDSA = function(model_output, dsa_names){
  
  
  # 1: Adding DSA variables and levels results (DSA parameters formated so that low is always first)  
  dsa_outcomes = lapply(model_output, function(df){
    
    df %>% mutate(parameter = rep(dsa_names, each = 2),
                  level = rep(c("low","high"), length.out = n()))
    
  }) 
  
  # 2: resultsDSA
  resultsDSA <- bind_rows(dsa_outcomes) %>% 
    select(parameter, level, group, Costs, QALYs) %>%
    pivot_wider(names_from = group, values_from = c(Costs, QALYs)) %>%
    mutate(
      dCost = Costs_trt - Costs_soc,
      dQALY = QALYs_trt - QALYs_soc,
      icer = dCost/dQALY
    )
  
  
  return(resultsDSA)
}

# ---- Probablistic sensitivity analysis (psa) ---- 

f_analysisPSA = function(model_output){
  
# sim: All simulation results   
  sim = bind_rows(model_output) %>% 
    pivot_wider(names_from = group, values_from = c(Costs,QALYs)) %>% 
    mutate(dCost = Costs_trt - Costs_soc,
           dQALY = QALYs_trt - QALYs_soc,
           icer = dCost/dQALY)
  
# mean: Average cost and qalys  
  mean = sim %>% 
    summarise(across(c(dCost, dQALY), ~ mean(.x, na.rm = T))) %>% 
    mutate(icer = dCost/dQALY)
  
  
  
  resultsPSA = list(sim = sim,
                 mean = mean)
  
  return(resultsPSA)
  
}

# ---- Scenario Analysis ----
f_analysisScenario = function(model_output, scenarios){
  
  
  model_output = outcomes[["scenario"]]
  scenarios = scenario_vars

  
  # 1: Adding Scenario variables   
  scenario_outcomes = lapply(model_output, function(df){
    
    df %>% mutate(parameter = c("base", names(scenarios)))
    
  })
  

  
  # 2: resultsScenario
  resultsScenario <- bind_rows(scenario_outcomes) %>% 
    select(parameter, group, Costs, QALYs) %>%
    pivot_wider(names_from = group, values_from = c(Costs, QALYs)) %>%
    mutate(
      dCost = Costs_trt - Costs_soc,
      dQALY = QALYs_trt - QALYs_soc,
      icer = dCost/dQALY
    )
  
  
  return(resultsScenario)
}

# ---- Microsimulation ---- 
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



