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


# ---- Base Parameters ----

f_gen_base = function(parameter_list) {
  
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
