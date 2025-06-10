

# ---- Base case analysis ---- 
f_analysisBase = function(input,
                          model){
  
  
# trt: Treatment
  trt = model(parameter_sheet = input, trt = T) %>% 
    mutate(group = "trt")
  
# soc: Standard of care  
  soc = model(parameter_sheet = input, trt = F) %>% 
    mutate(group = "soc")
  

# results:     
  results = rbind(trt, soc) %>% 
    pivot_wider(names_from = group, values_from = c(Costs, QALYs)) %>% 
    mutate(delta_Costs = Costs_trt - Costs_soc,
           delta_QALYs = QALYs_trt - QALYs_soc,
           icer = delta_Costs/delta_QALYs)
 
  return(results)
   
}
