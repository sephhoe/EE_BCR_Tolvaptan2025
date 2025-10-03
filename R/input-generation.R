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



# ---- Probabilistic Sensitivity Analysis ---- 

f_gen_psa <- function(parameter, param_names_col, mean_col, se_col, upper_limit_col, distribution_col, n_sim, seed = 1996){
  
# Arguments
## parameter: parameter sheet in dataframe form
## param_names_col: column for parameter names in dataframe
## mean_col: column for parameter mean in dataframe
## se_col: column for parameter error in dataframe
## upper_limit_col: column for upperlimit of 95% CI in dataframe
## distribution_col: column for distribution of parameter  
## n_sim: numbers of iterations
  
  require(truncnorm)
  require(gtools)

# psa_dat: generating uncertainty variables       
  psa_dat = parameter %>%
    
    # renaming dataframe parameters
    rename(param_names = !!sym(param_names_col),
           mean = !!sym(mean_col),
           se = !!sym(se_col),
           distribution = !!sym(distribution_col),
           upper_limit = !!sym(upper_limit_col),
           ) %>% 
    
    mutate(error = case_when(
      
      # If standard error is available then take standard error
      !is.na(se) ~ se,
      
      # If standard error is missing and upper limit (95% CI) then calculate standard error
      is.na(se) & !is.na(upper_limit) ~ (upper_limit -  mean)/1.96,
      
      # Else error =10% of mean     
      TRUE ~ mean * 0.1
      
      
    ),
    var = error^2) 

# calculate_psa_shapes: function to calculate alpha and beta for psa
  calculate_psa_shapes <- function(Distribution, mu, var, N = NULL) {
    mu <- as.numeric(mu)  
    var <- as.numeric(var)  
    N <- as.numeric(N)
    
    if(is.na(Distribution)){
      
      alpha <- NA
      beta <- NA
      
    }
    
    else if (Distribution == "beta") {
      alpha <- ((1 - mu) / var - 1 / mu) * mu ^ 2
      beta <- alpha * (1 / mu - 1)
    } 
    
    else if (Distribution == "gamma") {
      beta <- var / mu
      alpha <- mu / beta
    }
    
    else if (Distribution == "log-normal") {
      
      # calcualting the upr limit first
      se = sqrt(var)
      upr = log(mu + se*1.96)
      
      alpha <- log(mu)
      beta <- (upr - alpha)/1.96
      
    }
    
    else if (Distribution == "dirichlet") {
      
      alpha <- N
      beta <- NA
      
    }
    
    else {
      alpha <- NA
      beta <- NA
    }
    
    return(params = list(alpha = alpha, beta = beta))
  }
  
  
  psa_dat <- psa_dat %>%
    rowwise() %>%
    mutate(psa_params = list(
      calculate_psa_shapes(
        Distribution = distribution,
        mu = mean,
        var = var
      )
    )) %>% 
    mutate(alpha = psa_params$alpha,
           beta = psa_params$beta)
  
# psa_list: converting psa values to a list
  psa_list = psa_dat %>% 
    select(mean, alpha, beta, distribution) %>% 
    pmap(list) %>% 
    set_names(psa_dat$param_names)
  
  
# df_base: Initialize an empty dataframe
  col_names <- names(psa_list)
  
  df_base <- data.frame(matrix(NA, nrow = n_sim, ncol = length(col_names),
                               dimnames = list(NULL, col_names)),
                        stringsAsFactors = FALSE)
  
   

# df_base: Loop through each variable in the psa_list and generate random values based on the error
  for (variable_name in names(psa_list)) {
    
    S1 <- psa_list[[variable_name]][["alpha"]]
    S2 <- psa_list[[variable_name]][["beta"]]
    S3 <- psa_list[[variable_name]][["mean"]]
    distribution <- psa_list[[variable_name]][["distribution"]]
  
    
    set.seed(seed)
    
    if (is.na(distribution)){
      
      param <- S3
    }
    
    else if (distribution == "beta") {
      
      param <- rbeta(n = n_sim, shape1 = S1, shape2 = S2)
      
    } 
    
    else if (distribution == "gamma") {
      
      param <- rgamma(n = n_sim, shape = S1, scale = S2)
      
    }
    
    else if (distribution == "log-normal") {
      
      param <- rlnorm(n = n_sim, meanlog = S1, sdlog = S2)   
      
    }
    
    else if (distribution == "dirichlet") {
      
      mP <- rdirichlet(n = n_sim, alpha = DV)
      dP <- as.data.frame(mP)
      colnames(dP) <- DN
      
      param <- dP[[variable_name]]
      
    } else {
      
      param <- S3
    }
    
    df_base[[variable_name]] <- param
    
  }
  
  return(df_base)
  
}




# ---- Scenario Analysis ----

f_gen_scenario = function(parameter, fxn_gen = f_gen_base, scenarios){
  
# Arguments  
  # parameter: parameter sheet dataframe
  # fxn_gen: function to generate base parameters
  # scenarios: list of scenarios in the format "list(scenario_name = list(parameter_a = x)); x being the value parameter_a is changed to
  
  

# parameter_list: Convert base parameters
  parameter_list <- as.list(fxn_gen(parameter))
  
# l_paramScenario: Include baseline
  
  l_paramScenario <- list(
    base = parameter_list
  )
  
## Loop over scenarios and apply changes to parameter sheet
  for (nm in names(scenarios)) {
    changes <- scenarios[[nm]]
    l_paramScenario[[nm]] <- modifyList(parameter_list, changes)
  }
  
  
# l_paramScenario: Changing list into named dataframe
  l_paramScenario <- lapply(l_paramScenario, function(list){
    
    # converting named list to a dataframe
    df = as_tibble(list)
  }) 
  
# paramScenario: Parameter sheet  
  paramScenario <- do.call(rbind, l_paramScenario) %>% 
    mutate(parameter = rownames(.))
  
  return(paramScenario)
}
