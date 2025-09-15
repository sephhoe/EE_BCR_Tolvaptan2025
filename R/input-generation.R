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

# Input parameter sheet 
psa_param_raw <- read_excel("2024_PRDTP_InputParameters.xlsx", sheet = "Parameters") %>% 
  select(-Parameter_Name, -Source, -Description, -Notes) %>% 
  mutate(across(c(Base_Case, SE, L95, U95), ~ ifelse(Unit == "%", ./100, .)), # changing columns to proportion
         var = SE^2,
         mu = Base_Case) 

Dir <- psa_param_raw %>%
  group_by(Dirichlet_ID) %>%
  summarize(Dir_vector = I(list(N)),
            Dir_names = I(list(Parameter)))

psa_param_raw <- psa_param_raw %>%
  left_join(Dir, by = "Dirichlet_ID") 

rm(Dir)

# Function to calculate PSA parameters    
psa_calc.fxn <- function(Distribution, mu, var, N) {
  mu <- as.numeric(mu)  
  var <- as.numeric(var)  
  N <- as.numeric(N)
  
  if (Distribution == "Beta") {
    alpha <- ((1 - mu) / var - 1 / mu) * mu ^ 2
    beta <- alpha * (1 / mu - 1)
  } 
  
  else if (Distribution == "Gamma") {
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
  
  else if (Distribution == "Dirichlet") {
    
    alpha <- N
    beta <- NA
    
  }
  
  else {
    alpha <- NA
    beta <- NA
  }
  
  return(params = list(alpha = alpha, beta = beta))
}

# Function to put parameter sheets into list  
psa_list.fxn <- function(df){
  
  # creating 2 separate dataframes based on treatment
  trt <- df %>%
    filter(!Trt %in% "General") %>% 
    split(.$Trt)
  
  gen <- df %>% filter(Trt %in% "General") # dataset with general inputs
  
  param_list_1 <- lapply(trt, function(df) {rbind(df, gen)})
  
  # param sheet with alpha and beta      
  psa_calc_list.fxn <- function(dat){
    
    res <- dat %>% rowwise() %>%
      mutate(params = list(psa_calc.fxn(Distribution, mu, var, N))) %>%
      mutate(alpha = params$alpha, beta = params$beta) %>%
      select(-params)
    
  }
  
  param_list_2 <- lapply(param_list_1, psa_calc_list.fxn)
  
  # converting PSA table to a list
  list_convert.fxn <- function(dat){
    
    psa_tib <- as_tibble(t(dat %>% select(Parameter, alpha, beta, mu, Distribution, Dir_vector, Dir_names))) %>% 
      mutate_all(as.character) # transposing table
    
    names(psa_tib) <- psa_tib[1,] # setting first row as the colnames
    psa_tib<- psa_tib[-1,] # removing first row
    
    rownames(psa_tib)<- c("S1", "S2", "S3", "Distribution", "DV", "DN") # adding row names
    
    psa_param_list <- apply(psa_tib,2,as.list) # creating a list
    
    # changing parameter values to numeric
    psa_param_list <- lapply(psa_param_list, function(Parameter) {
      Parameter$S1 <- as.numeric(Parameter$S1)
      Parameter$S2 <- as.numeric(Parameter$S2)
      Parameter$S3 <- as.numeric(Parameter$S3)
      Parameter$DV <- eval(parse(text = Parameter$DV))
      Parameter$DN <- eval(parse(text = Parameter$DN))
      
      return(Parameter)
    })
    
    
  }
  
  param_list_3 <- lapply(param_list_2, list_convert.fxn)  
  
}
  
psa_param_list <-  psa_list.fxn(psa_param_raw)
