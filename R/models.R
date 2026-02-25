# ---- Markov Model ----

m_markov = function(parameter_list, mortality_data, cycle,
                    trt = F, res = F){
  
# Reading in parameters   
  parameter_list = as.list(parameter_list)
  
# ---- Arguments ---- 



# n.t: Total number of cycles to run the model  
  n.t   <- parameter_list[["th"]] * 1/(cycle)  # Number of cycles (years), counting the initial year in the time horizon
  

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

# Health States
  
  # Tunnel states
  n.kt_tunnel = 1/cycle
  kt_tunnel_states = paste0("kt_", 1:n.kt_tunnel)
  
  # v.n: vector of health state names    
  v.n   <- c("c2", "c3a", "c3b", "c4", "c5", "hd", kt_tunnel_states, "kt", "d")  
  n.s   <- length(v.n)  
  
  # v.M_1:   initial allocation of cohort across states (all patients start in first stage)
  v.M_1 <- numeric(n.s)
  v.M_1[1] <- 1
  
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
    tr.c2 = setNames(rep(0, n.s), v.n)
    
    tr.c2[["c3a"]] = p.c2_c3a
    tr.c2[["d"]] = p.d[["c2"]][i - 1]
    tr.c2[["c2"]] = 1 - sum(tr.c2)
    
  ## : c3a
    tr.c3a = setNames(rep(0, n.s), v.n)
    
    tr.c3a[["c3b"]] = p.c3a_c3b
    tr.c3a[["d"]] = p.d[["c3a"]][i - 1]
    tr.c3a[["c3a"]] = 1 - sum(tr.c3a)
    
    
  ## : c3b
    tr.c3b = setNames(rep(0, n.s), v.n)
    
    tr.c3b[["c4"]] = p.c3b_c4
    tr.c3b[["d"]] = p.d[["c3b"]][i - 1]
    tr.c3b[["c3b"]] = 1 - sum(tr.c3b)
    
    
  
  ## : c4
    tr.c4 = setNames(rep(0, n.s), v.n)
    
    tr.c4[["c5"]] = p.c4_c5
    tr.c4[["d"]] = p.d[["c4"]][i - 1]
    tr.c4[["c4"]] = 1 - sum(tr.c4)
    
    
    ## : c5  
    tr.c5 = setNames(rep(0, n.s), v.n)
    
    tr.c5[["hd"]] = parameter_list[["p.c5_hd"]]
    tr.c5[["kt_1"]] = parameter_list[["p.c5_kt"]]
    tr.c5[["d"]] = p.d[["c5"]][i - 1]
    tr.c5[["c5"]] = 1 - sum(tr.c5)
    
  ## : hd
    tr.hd = setNames(rep(0, n.s), v.n)
    
    tr.hd[["kt_1"]] = parameter_list[["p.hd_kt"]]
    tr.hd[["d"]] = p.d[["c5"]][i - 1]
    tr.hd[["hd"]] = 1 - sum(tr.hd)
    
  ## : kt
    kt_tunnel_list <- list()
    
    for (k in seq_along(kt_tunnel_states)) {
      
      current_state <- kt_tunnel_states[k]
      
      states.kt <- setNames(rep(0, n.s), v.n)
      
      # Graft failure
      states.kt["hd"] <- parameter_list[["p.kt_hd"]]
      
      # Death
      states.kt["d"] <- p.d[["c5"]][i - 1]
      
      # Progression
      if (k < n.kt_tunnel) {
        next_state <- kt_tunnel_states[k + 1]
        states.kt[next_state] <- 1 - sum(states.kt)
      } else {
        # Last tunnel state goes to maintenance KT
        states.kt["kt"] <- 1 - sum(states.kt)
      }
      
      kt_tunnel_list[[current_state]] <- states.kt
    }
  
    tr.kt = setNames(rep(0, n.s), v.n)
    
    tr.kt[["hd"]] = parameter_list[["p.kt_hd"]]
    tr.kt[["d"]] = p.d[["c5"]][i - 1]
    tr.kt[["kt"]] = 1 - sum(tr.kt)
    
    
  ## : d
    tr.d = setNames(rep(0, n.s), v.n)
    tr.d[["d"]] = 1
    
  #: Transition matrix (for this cycle)
    m.P <- rbind(
      c2  = tr.c2,
      c3a = tr.c3a,
      c3b = tr.c3b,
      c4  = tr.c4,
      c5  = tr.c5,
      hd  = tr.hd,
      do.call(rbind, kt_tunnel_list),
      kt  = tr.kt,
      d   = tr.d
    )
    
    m.P <- m.P[v.n, v.n]
    
    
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
    
  ## Patients initiating KT  
    kt.TR[i] <- m.TR[i - 1, "c5"] * m.P["c5", "kt_1"] + m.TR[i - 1, "hd"] * m.P["hd", "kt_1"]
  
  # Transition vector
    for (s in names(m.State)) {
      m.State[[s]][i, ] <- m.P[s, ]
    }
    
    
  }

  
    
# ---- Outcomes ----
#: Cost  
# NOTE: if treatment = False, then c.trt = 0. No trt cost in stage 5.  

  # v.c: cost vectors  
  v.c = setNames(rep(0, n.s), v.n)

     v.c[["c2"]] = parameter_list[["c.c2"]] + c.trt
     v.c[["c3a"]] = parameter_list[["c.c3a"]] + c.trt
     v.c[["c3b"]] = parameter_list[["c.c3b"]] + c.trt
     v.c[["c4"]] = parameter_list[["c.c4"]] + c.trt
     v.c[["c5"]] = parameter_list[["c.c5"]]
     
     v.c[["hd"]] = parameter_list[["c.hd"]]
     v.c[grep("^kt_", names(v.c))] <- parameter_list[["c.kt_y1"]]
     v.c[["kt"]] = parameter_list[["c.kt_m"]]
     

  state_costs = m.TR %*% v.c
  transition_costs = kt.TR * parameter_list[["c.kt_init"]]
  tc = state_costs + transition_costs # QALYs

#: QoL
  v.u = setNames(rep(0, n.s), v.n)
  
    v.u[["c2"]] = parameter_list[["q.c2"]] 
    v.u[["c3a"]] = parameter_list[["q.c3a"]] 
    v.u[["c3b"]] = parameter_list[["q.c3b"]] 
    v.u[["c4"]] = parameter_list[["q.c4"]] 
    v.u[["c5"]] = parameter_list[["q.c5"]]
    
    v.u[["hd"]] = parameter_list[["q.hd"]]
    
    v.u[grep("^kt_", names(v.u))] <- parameter_list[["q.kt"]]
    v.u[["kt"]] = parameter_list[["q.kt"]]
    te <-( m.TR %*% v.u ) # calculate the QALYs
     
# 1: Compute total cost of states
  
  
  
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
m_MicroSim <- function(model, input, Trt = F, seed = 1996, n.i, cycle) {
  
# Arguments:  
  # T.out:   should the output include a microsimulation trace (TR.out) and matrix of transitions between states (TS.out)
  # Trt:     are the n.i individuals receiving treatment? 
  # seed:    starting seed number for random number generator (default is 1996)
  
# Functions:
  # Probs:   function for the estimation of transition probabilities
  # Costs:   function for the estimation of cost state values
  # Effs:    function for the estimation of state specific health outcomes (QALYs)

  
# Testing
  # model = m_markov
  # input = param$base
  # Trt = F
  # n.i = 1000
  # cycle = cycle_prop
  # seed = 1996

  
# Reading in parameters  
## model_parameters: Model parameters  
  
  if(Trt){
    # Treatment group
    model_parameters = model(parameter_list = input, mortality_data = mort, trt = T, res = T, cycle = cycle) 
    } else{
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
    
    for (s in args[["v.n"]]) {
      m.p.it[, M_it == s] <- m.State[[s]][t, ]
    }
    
    
    ifelse(round(colSums(m.p.it), digits=10)==1, return(t(m.p.it)), print("Probabilities do not sum to 1")) # return the transition probabilities or produce an error
    
    
  }       
  
# Costs: function estimates the costs at every cycle.
  Costs <- function (M_it) {
    
    # M_it: health state occupied by individual i at cycle t (character variable) for example ("H0")
    c.it = c.params[M_it]
    
    return(c.it)        		                   # return the costs
  }
  
  
# Effs: function to update the utilities at every cycle.
  Effs <- function (M_it, cl = 1) {
    # M_it: health state occupied by individual i at cycle t (character variable)
    # Trt:  is the individual treated? (default is FALSE) 
    # cl:   cycle length (default is 1)
    
  u.it = u.params[M_it]
    
    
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
             age = as.integer(cycle_no*cycle + input[["base_age"]]))
    
  # TD: trace of time to death    
    TD = as_tibble(TS) %>% 
      rownames_to_column("id") %>% 
      pivot_longer(cols = starts_with("cycle"),
                   names_to = "cycle_name",
                   values_to = "state") %>% 
      filter(stringr::str_detect(state, "->d")) %>% 
      mutate(cycle_no = as.numeric(str_extract(cycle_name, "\\d+")),
             age = as.integer(cycle_no*cycle + input[["base_age"]])) %>% 
      
      # Taking when death appears first
      group_by(id) %>% 
      slice_min(age, n = 1) %>% 
      ungroup()
     
 
    
## Totals  
  kt_init_indicator <- TS %in% c("c5->kt_1", "hd->kt_1")  
  transition_costs = kt_init_indicator * input[["c.kt_init"]]  
  
  total_costs = m.C + transition_costs
    
  tc <- m.C %*% args[["v.dwc"]]       # total (discounted) cost per individual
  te <- m.E %*% args[["v.dwe"]]      # total (discounted) QALYs per individual 
  
  ## Means  
  tc_hat <- mean(tc)        # average (discounted) cost 
  te_hat <- mean(te)        # average (discounted) QALYs
  
    
    

  
# Export  
  results <- list(m.M = m.M, m.C = m.C, m.E = m.E,
                  tc = tc, te = te, tc_hat = tc_hat, te_hat = te_hat,
                  TS = TS, TR = TR, TC5 = TC5, TD = TD) # store the results from the simulation in a list  
  
  return(results)  # return the results

  
}  # end of the MicroSim function  


















