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

