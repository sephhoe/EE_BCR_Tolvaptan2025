# ---- Markov Model ----

m_markov = function(parameter_list, mortality_data, cycle,
                    trt = F, res = F){
  
# model testing
  parameter_list = param$base
  mortality_data = mort
  cycle = cycle_prop
  trt = T
    
# Reading in parameters   
  parameter_list = as.list(parameter_list)
  
# ---- Arguments ---- 
  
# v.M_1:   initial allocation of cohort across states  
  v.M_1 <- c(1, # c2
             0, # c3a
             0, # c3b
             0, # c4
             0, # c5
             0, # hd
             0, # kt
             0) # d

# n.t: Total number of cycles to run the model  
  n.t   <- parameter_list[["th"]] * 1/(cycle)  # Number of cycles (years), counting the initial year in the time horizon

# v.n: vector of health state names    
  v.n   <- c("c2", "c3a", "c3b", "c4", "c5", "hd", "kt", "d")  
  n.s   <- length(v.n)  
  
# discounting 
  d.c = d.e = parameter_list[["disc"]]
  
# v.dwc: discounted costs  
  v.dwc <- 1 / (1 + d.c) ^ (0:n.t)   # calculate the cost discount weight based on the discount rate d.c 

# v.dwc: discounted qalys
  v.dwe <- 1 / (1 + d.e) ^ (0:n.t)   # calculate the QALY discount weight based on the discount rate d.e

# p.d: mortality 
  mortality_data = mortality_data %>% 
    filter(age >= parameter_list[["base_age"]])
  
  
  p.d = list(
    
    c2 = mortality_data$prob_death,
    
    c3a = f_probAdj(p = mortality_data$prob_death, HR = parameter_list[["hr.c3am"]]),
    c3b = f_probAdj(p = mortality_data$prob_death, HR = parameter_list[["hr.c3bm"]]),
    c4 = f_probAdj(p = mortality_data$prob_death, HR = parameter_list[["hr.c4m"]]),
    c5 = f_probAdj(p = mortality_data$prob_death, HR = parameter_list[["hr.c5m"]])
    
  )
  

# m.TR: Transition matrix  
  m.TR <- matrix(0, nrow = n.t + 1, ncol = n.s, 
                 dimnames = list(paste("cycle", 0:n.t, sep = ""), v.n))
  

# kt.TR
  kt.TR <- rep(0, n.t + 1)

# m.State: death vector 
  m.State = rep(list(m.TR), n.s)
  names(m.State) = v.n
  
      
# ---- Model ----
  m.TR[1, ]  <- v.M_1  # Initial state

  
# trt: Treatment Modifier
  
  if(trt) {
  
  # Cost of treatment
    c.trt =  parameter_list[["c.tolv"]]
    
  # CKD decline rate
    r.ckd = parameter_list[["r.ckd"]] * (1 - parameter_list[["e.tolv_prob"]])
    
    p.c2_c3a =  1 - exp(-r.ckd/(parameter_list[["eGFR_c2"]] - 60))
    
    p.c3a_c3b = 1 - exp(-r.ckd/(60 - 45))
    
    p.c3b_c4 = 1 - exp(-r.ckd/(45 - 30))
    
    p.c4_c5 = 1 - exp(-r.ckd/(30 - 15))
    
    
    
   
    
    
  } else{
    
  # Setting treatment costs to 0  
    c.trt = 0
  
  # CKD decline rate    
    r.ckd = parameter_list[["r.ckd"]]
    
    p.c2_c3a =  1 - exp(-r.ckd/(parameter_list[["eGFR_c2"]] - 60))
    
    p.c3a_c3b = 1 - exp(-r.ckd/(60 - 45))
    
    p.c3b_c4 = 1 - exp(-r.ckd/(45 - 30))
    
    p.c4_c5 = 1 - exp(-r.ckd/(30 - 15))
    
  }
  
  
#: Model
  for (i in 2:(n.t + 1)) {

  #: Transition states
    
  ## : c2
    states.c2 = c(p.c2_c3a, # 3a
                  0, # 3b 
                  0, # 4
                  0, # 5
                  0, # hd
                  0, # kt
                  p.d[["c2"]][i - 1] # d
                  )
    
    rem.c2 = 1 - sum(states.c2) # p of remaining in c2
    tr.c2 = append(states.c2, rem.c2, after = 0)
  
  ## : c3a
    states.c3a = c(0, # 2
                   p.c3a_c3b, # 3b
                   0, # 4
                   0, # 5
                   0, # hd
                   0, # kt
                   p.d[["c3a"]][i - 1]
                   ) # d
    
    rem.c3a = 1 - sum(states.c3a) # p of remaining in c3a   
    tr.c3a = append(states.c3a, rem.c3a, after = 1) 
  
  ## : c3b
    states.c3b = c(0, # 2
                   0, # 3a
                   p.c3b_c4, # 4
                   0, # 5
                   0, # hd
                   0, # kt
                   p.d[["c3b"]][i - 1] # d
                   )
    
    rem.c3b = 1 - sum(states.c3b) # p of remaining in c3b   
    tr.c3b = append(states.c3b, rem.c3b, after = 2)     
  
  ## : c4
    states.c4 = c(0, # 2
                  0, # 3a
                  0, # 3b
                  p.c4_c5, # 5
                  0, # hd
                  0, # kt
                  p.d[["c4"]][i - 1] # d
                  )
    
    rem.c4 = 1 - sum(states.c4) # p of remaining in c4   
    tr.c4 = append(states.c4, rem.c4, after = 3)         
    
  # ## : c5
  #   h_hd <- -log(1 - parameter_list[["p.c5_hd"]])
  #   h_kt <- -log(1 - parameter_list[["p.c5_kt"]])
  #   h_death <- -log(1 - p.d[["c5"]][i - 1])
  #   
  #   h_total = h_hd + h_kt + h_death
  #   p_total <- 1 - exp(-h_total)
  #   
  #   p.c5_hd = h_hd/h_total * p_total
  #   p.c5_kt = h_kt/h_total * p_total
  #   p.c5_death = h_death/h_total * p_total
  #   
  #   
  #   states.c5 = c(0, # 2
  #                 0, # 3a
  #                 0, # 3b
  #                 0, # 4
  #                 p.c5_hd, # hd
  #                 p.c5_kt, # kt
  #                 p.c5_death # d
  #                 )
    
      states.c5 = c(0, # 2
                    0, # 3a
                    0, # 3b
                    0, # 4
                    parameter_list[["p.c5_hd"]], # hd
                    parameter_list[["p.c5_kt"]], # kt
                    p.d[["c5"]][i - 1] # d
                    )
    
    rem.c5 = 1 - sum(states.c5) # p of remaining in c5  
    tr.c5 = append(states.c5, rem.c5, after = 4)
    
  ## : hd

    
    states.hd = c(0, # 2
                  0, # 3a
                  0, # 3b
                  0, # 4
                  0, # 5
                  parameter_list[["p.hd_kt"]], # kt
                  p.d[["c5"]][i - 1] 
    )
    
    rem.hd = 1 - sum(states.hd) # p of remaining in hd  
    tr.hd = append(states.hd, rem.hd, after = 5)
    
  ## : kt
    states.kt = c(0, # 2
                  0, # 3a
                  0, # 3b
                  0, # 4
                  0, # 5
                  parameter_list[["p.kt_hd"]], # hd 
                  p.d[["c5"]][i - 1] 
    )
    
    rem.kt = 1 - sum(states.kt) # p of remaining in kt
    tr.kt = append(states.kt, rem.kt, after = 6)  
    
  
  ## : d
    tr.d = c(0,0,0,0,0,0,0,1) # p of d
    
  #: Transition matrix (for this cycle)
    m.P <- matrix(c(
      
      tr.c2, # c2
      
      tr.c3a, # c3a
      
      tr.c3b, # c3b
      
      tr.c4, # c4
      
      tr.c5, # c5
      
      tr.hd, # hd
      
      tr.kt, # kt
      
      tr.d # d (absorbing state)
      
      ),
      
      nrow = n.s, ncol = n.s, byrow = TRUE, dimnames = list(v.n, v.n))
    
    # Individual value check
    if (any(m.P < -1e-12 | m.P > 1 + 1e-12)) {
      stop("Transition matrix contains probabilities outside [0,1]")
    }
    
    # RowSum check
    if (any(abs(rowSums(m.P) - 1) > 1e-8)) {
      stop("Transition matrix rows do not sum to 1")
    }
    
    
  # Update state transitions
    m.TR[i, ] <- t(m.TR[i - 1, ]) %*% m.P
    
    kt.TR[i] <- m.TR[i - 1, "c5"] * m.P["c5", "kt"]
  
  # Transition vector
    m.State[["c2"]][i, ] = tr.c2
    m.State[["c3a"]][i, ] = tr.c3a
    m.State[["c3b"]][i, ] = tr.c3b
    m.State[["c4"]][i, ] = tr.c4
    m.State[["c5"]][i, ] = tr.c5
    m.State[["hd"]][i, ] = tr.hd
    m.State[["kt"]][i, ] = tr.kt
    m.State[["d"]][i, ] = tr.d

  
    
  }

  
    
# ---- Outcomes ----
  
  # TODO: change q and c 
  
#: Cost  
  # NOTE: if treatment = False, then c.trt = 0. No trt cost in stage 5.  
  
  v.c = c(
      parameter_list[["c.c2"]] + c.trt, 
      parameter_list[["c.c3a"]] + c.trt, 
      parameter_list[["c.c3b"]] + c.trt, 
      parameter_list[["c.c4"]] + c.trt, 
      parameter_list[["c.c5"]], 
      parameter_list[["c.hd"]], 
      parameter_list[["c.rrt_y1"]], 
      0
    ) 
  
  names(v.c) =  v.n
  
  # initialize transition cost matrix
  m.R.cost <- matrix(0, 
                     nrow = length(v.n), 
                     ncol = length(v.n),
                     dimnames = list(v.n, v.n))
  
  # add one-time cost for transition c5 -> rrt
  m.R.cost["c5", "kt"] <- parameter_list[["c.rrt_init"]]
  m.P.cost <- m.P * m.R.cost
  
  
  m.R.cost  

#: QoL
  v.u = c(
    parameter_list[["q.c2"]], 
    parameter_list[["q.c3a"]], 
    parameter_list[["q.c3b"]], 
    parameter_list[["q.c4"]], 
    parameter_list[["q.c5"]], 
    0
  )
  
  names(v.u) = v.n
  
# 1: Compute total cost of states
  tc <-( m.TR %*% v.c)  # calculate the costs
  te <-( m.TR %*% v.u ) # calculate the QALYs
  
  
  tc_hat <- t(tc) %*% v.dwc  # total (discounted) cost 
  te_hat <- t(te) %*% v.dwe  # total (discounted) QALY 
    
  
# ---- Results ----

    
  
# res: Complete results or summary
  if(res){
  
    results <- list(m.TR = m.TR, m.P = m.P,
                    tc_hat = tc_hat, te_hat = te_hat,
                    tc=tc, te=te,
                    v.c=v.c,
                    v.u = v.u,
                    m.State = m.State)
    
    
  # args: exporting markov arguments  
    results[["args"]] = list(
      n.t = n.t,
      v.n = v.n,
      n.s = n.s,
      d.c = d.c,
      d.e = d.e,
      v.dwc = v.dwc, 
      v.dwe = v.dwe,
      v.M_1 = v.M_1
      
    )
    
  } else{
      
    results <- c(
      "Cost" = tc_hat, 
      "QALY" = te_hat
        )
    
  }

return(results)  
  
} # end of model



# ---- Wrapper function ----
f_wrapper <- function(parameter_sheet, n_sim = 1, trt, model, mortality_data, cycle){
  
  
# df_psa: Parameters
  df_psa <- parameter_sheet
  
  
  
# m_out: Initialize matrix of results outcomes
  m_out <- matrix(NaN, 
                  nrow = n_sim, 
                  ncol = 2,
                  dimnames = list(1:n_sim,
                                  c("Costs", "QALYs")
                                  )
                  )
  
  
  # run model for each row of PSA inputs
  for(t in 1:n_sim){
    # mortality <- mort.list[[t]]
    
    # store results in row of results matrix
    m_out[t,] <- model(parameter_list = df_psa[t,], mortality_data = mortality_data, cycle = cycle, trt = trt)
    
  } # close model loop
  
  
#-- Return results --#
  
  # convert matrix to dataframe (for plots)
  df_out <- as.data.frame(m_out) %>% 
    mutate(id = 1:n_sim,
           parameter = if("parameter" %in% names(df_psa)) df_psa$parameter else NA,
           level = if("level" %in% names(df_psa)) df_psa$level else NA)
  
  
## -- Output -- ##    
  
  # output the dataframe from the function  
  return(df_out) 
  
} # end of function




# ---- Micro simulation ----
m_MicroSim <- function(model, input, T.out = T, Trt = F, seed = 1996, n.i, cycle) {
  
# Arguments:  
# TODO: spell out the model arguments
  
  # T.out:   should the output include a microsimulation trace (TR.out) and matrix of transitions between states (TS.out)
  # Trt:     are the n.i individuals receiving treatment? 
  # seed:    starting seed number for random number generator (default is 1996)
  
# Functions:
  # Probs:   function for the estimation of transition probabilities
  # Costs:   function for the estimation of cost state values
  # Effs:    function for the estimation of state specific health outcomes (QALYs)
  

# Reading in parameters  
## input: input parameters
  input
    
  
## model_parameters: Model parameters  
  
  if(Trt){
    # Treatment group
    model_parameters = model(parameter_list = input, mortality_data = mort, trt = T, res = T, cycle = cycle) 
    }
  
  else{
    # Standard of care
    model_parameters = model(parameter_list = input, mortality_data = mort, trt = F, res = T, cycle = cycle)  
    
  }
   
  m.State = model_parameters[["m.State"]]
  c.params = model_parameters[["v.c"]]
  u.params = model_parameters[["v.u"]]
  args = model_parameters[["args"]]
  
# v.init: character vector of intial starting states proportion of individuals (v.M_1) * total individuals (n.i) applied to vector of health state names (v.n)  
  n.i_breakdown = n.i * args[["v.M_1"]]
  
  v.init = rep(args[["v.n"]], n.i_breakdown)
  
  
# Probs: function that updates the transition probabilities of every cycle is shown below.
  Probs <- function(M_it) { 
    
    # M_it:    health state occupied by individual i at cycle t (character variable) -- for example ("H0")
    
    m.p.it <- matrix(NA, args[["n.s"]], n.i)     # create vector of state transition probabilities
    rownames(m.p.it) <- args[["v.n"]]            # assign names to the vector
    
    
    # update m.p.it with the appropriate probabilities 
    m.p.it[,M_it == "c2"]  <- m.State[["c2"]][t, ]
    m.p.it[,M_it == "c3a"]  <- m.State[["c3a"]][t , ]
    m.p.it[,M_it == "c3b"]  <- m.State[["c3b"]][t , ]
    m.p.it[,M_it == "c4"]  <- m.State[["c4"]][t , ]
    m.p.it[,M_it == "c5"]  <- m.State[["c5"]][t , ]
    m.p.it[,M_it == "d"]  <- m.State[["d"]][t , ]
    
    
    ifelse(round(colSums(m.p.it), digits=10)==1, return(t(m.p.it)), print("Probabilities do not sum to 1")) # return the transition probabilities or produce an error
    
    
  }       
  
# Costs: function estimates the costs at every cycle.
  Costs <- function (M_it) {
    
    # M_it: health state occupied by individual i at cycle t (character variable) for example ("H0")
    
    c.it <- 0  # by default the cost for everyone is zero 
    c.it[M_it == "c2"]  <- c.params["c2"]
    c.it[M_it == "c3a"]  <- c.params["c3a"]
    c.it[M_it == "c3b"]  <- c.params["c3b"]
    c.it[M_it == "c4"]  <- c.params["c4"]
    c.it[M_it == "c5"]  <- c.params["c5"]
    c.it[M_it == "d"]  <- c.params["d"]
    
    return(c.it)        		                   # return the costs
  }
  
  
# Effs: function to update the utilities at every cycle.
  Effs <- function (M_it, cl = 1) {
    # M_it: health state occupied by individual i at cycle t (character variable)
    # Trt:  is the individual treated? (default is FALSE) 
    # cl:   cycle length (default is 1)
    
    u.it <- 0  # by default the utility for everyone is zero 
    u.it[M_it == "c2"]  <- u.params["c2"]
    u.it[M_it == "c3a"]  <- u.params["c3a"]
    u.it[M_it == "c3b"]  <- u.params["c3b"]
    u.it[M_it == "c4"]  <- u.params["c4"]
    u.it[M_it == "c5"]  <- u.params["c5"]
    u.it[M_it == "d"]  <- u.params["d"]
    
    return(u.it)        		                   # return the costs
    
    QALYs <-  u.it * cl            # calculate the QALYs during cycle t
    return(QALYs)                  # return the QALYs
  }
  
  
# Matrix  

## Sampling function    
  samplev <- function (probs, m) {
    # efficient implementation of the rMultinom() function of the Hmisc package ####
    
    d <- dim(probs)
    n <- d[1]
    k <- d[2]
    lev <- dimnames(probs)[[2]]
    if (!length(lev)) 
      lev <- 1:k
    ran <- matrix(lev[1], ncol = m, nrow = n)
    U <- t(probs)
    for(i in 2:k) {
      U[i, ] <- U[i, ] + U[i - 1, ]
    }
    if (any((U[k, ] - 1) > 1e-05))
      stop("error in multinom: probabilities do not sum to 1")
    
    for (j in 1:m) {
      un <- rep(runif(n), rep(k, n))
      ran[, j] <- lev[1 + colSums(un > U)]
    }
    ran
  }
  
    
## create the matrix capturing the state name/costs/health outcomes for all individuals at each time point 
  m.M <- m.C <- m.E <-  matrix(nrow = n.i, ncol = args[["n.t"]] + 1, 
                               dimnames = list(paste("ind", 1:n.i, sep = " "), 
                                               paste("cycle", 0:args[["n.t"]], sep = "")))  
  
  m.M[, 1] <- v.init                  # indicate the initial health state 
  

  
  
  set.seed(seed)                  # set the seed for every individual for the random number generator
  m.C[, 1] <- Costs(m.M[, 1])  # estimate costs per individual for the initial health state
  m.E[, 1] <- Effs (m.M[, 1])  # estimate QALYs per individual for the initial health state
  
  for (t in 2:(args[["n.t"]] + 1)) { 
    # Have to run the extra cycle to calculate the last transition 
    
    m.p <- Probs(m.M[, t - 1])           # calculate the transition probabilities at cycle t based on previous state
    m.M[, t] <- samplev(prob = m.p, m = 1)  # sample the next health state and store that state in matrix m.M 
    m.C[, t] <- Costs(m.M[, t ])   # estimate costs per individual during cycle t + 1 conditional on treatment
    m.E[, t] <- Effs( m.M[, t])   # estimate QALYs per individual during cycle t + 1 conditional on treatment
    
    cat('\r', paste(round(t/(args[["n.t"]]+1) * 100), "% done", sep = " "))  # display the progress of the simulation
    
  } # close the loop for the time points 
 
  
  
  
# Results
    
## Removal of cycle 0 (NOTE: Keeping cycle 0 because of cost of therapy in cycle 0)
  
  # m.M <- m.M[,-1]
  # m.C <- m.C[,-1]
  # m.E <- m.E[,-1]
 
## Totals  
  tc <- m.C %*% args[["v.dwc"]]       # total (discounted) cost per individual
  te <- m.E %*% args[["v.dwe"]]      # total (discounted) QALYs per individual 
  
## Means  
  tc_hat <- mean(tc)        # average (discounted) cost 
  te_hat <- mean(te)        # average (discounted) QALYs
  
  if (T.out == TRUE) {  
    

## Transition Matrices        
  # TS: create a matrix of transitions across states
    TS <- paste(m.M, cbind(m.M[, -1], NA), sep = "->") # transitions from one state to the other
    TS <- matrix(TS, nrow = n.i)
    rownames(TS) <- paste("Ind",   1:n.i, sep = "")   # name the rows 
    colnames(TS) <- paste("cycle", 0:args[["n.t"]], sep = "")   # name the columns 
    
    
    
  # TR: create a trace from the individual trajectories   
    TR <- t(apply(m.M, 2, function(x) table(factor(x, levels = args[["v.n"]], ordered = TRUE))))
    TR <- TR / n.i                                       # create a distribution trace
    rownames(TR) <- paste("cycle", 0:args[["n.t"]], sep = "")     # name the rows 
    colnames(TR) <- args[["v.n"]]                                  # name the columns 
    
  # TC5: trace of time to ESRD (C5)  
    TC5 = as_tibble(TS) %>% 
      rownames_to_column("id") %>% 
      pivot_longer(cols = starts_with("cycle"),
                   names_to = "cycle_name",
                   values_to = "state") %>% 
      filter(state =="c4->c5") %>% 
      mutate(cycle_no = as.numeric(str_extract(cycle_name, "\\d+")),
             age = cycle_no*cycle + input[["base_age"]])
    
  # TD: trace of time to death    
    TD = as_tibble(TS) %>% 
      rownames_to_column("id") %>% 
      pivot_longer(cols = starts_with("cycle"),
                   names_to = "cycle_name",
                   values_to = "state") %>% 
      filter(stringr::str_detect(state, "->d")) %>% 
      mutate(cycle_no = as.numeric(str_extract(cycle_name, "\\d+")),
             age = cycle_no*cycle + input[["base_age"]]) %>% 
      
      # Taking when death appears first
      group_by(id) %>% 
      slice_min(age, n = 1) %>% 
      ungroup()
     
    
  } else {
    TS <- NULL
    TR <- NULL
  }
  
  
# Export  
  results <- list(m.M = m.M, m.C = m.C, m.E = m.E,
                  tc = tc, te = te, tc_hat = tc_hat, te_hat = te_hat,
                  TS = TS, TR = TR, TC5 = TC5, TD = TD) # store the results from the simulation in a list  
  
  return(results)  # return the results

  
}  # end of the MicroSim function  


















