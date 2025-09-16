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

f_gen_psa <- function(list, n_sim = 10){
  
  require(truncnorm)
  require(gtools)
  
  # TODO: make names for distribution, mu, and var flexible
  # TODO: put all in one one f_gen PSA function
  
  t = param_raw %>% 
    mutate(se = case_when(
      
      # Error not missing; uncertainity available from literature
      is.na(se) & uncertainty_available == 1 ~ (u_limit - value)/1.96,
      
      TRUE ~ se
      
      
    )) %>% 
    mutate(var = se^2)  
  
 psa_calc.fxn <- function(Distribution, mu, var, N = NULL) {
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
  
  
  res <- as_tibble(t) %>%
    rowwise() %>%
    mutate(params = list(
      psa_calc.fxn(
        Distribution = distribution,
        mu = value,
        var = var
      )
    )) %>% 
    mutate(alpha = params$alpha,
           beta = params$beta)
  
  
  
  test = res %>% 
    select(value, alpha, beta, distribution) %>% 
    pmap(list) %>% 
    set_names(res$param_name)
  
  list = test
  n_sim = 10
  
  # Initialize an empty dataframe
  col_names <- names(list)
  
  df_base <- data.frame(matrix(NA, nrow = n_sim, ncol = length(col_names),
                               dimnames = list(NULL, col_names)),
                        stringsAsFactors = FALSE)
  
  # Loop through each variable in the list
  
  for (variable_name in names(list)) {
    
    S1 <- list[[variable_name]][["alpha"]]
    S2 <- list[[variable_name]][["beta"]]
    S3 <- list[[variable_name]][["value"]]
    distribution <- list[[variable_name]][["distribution"]]
  
    
    set.seed(1996)
    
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



