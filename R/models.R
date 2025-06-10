# ---- Markov Model ----

f_markov = function(parameter_list, mortality_data, trt = F, res = F){
  
# Reading in parameters   
  # list2env(parameter_list, envir = environment())
  parameter_list = as.list(parameter_list)
  
# ---- Arguments ---- 
  
# v.M_1:   initial allocation of cohort across states  
  v.M_1 <- c(1, # c2
             0, # c3a
             0, # c3b
             0, # c4
             0, # c5
             0) # d

# n.t: Total number of cycles to run the model  
  n.t   <- parameter_list[["th"]]  - 1 # Number of cycles (years), counting the initial year in the time horizon

# v.n: vector of health state names    
  v.n   <- c("c2", "c3a", "c3b", "c4", "c5", "d")  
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
  
  

# m.State: death vector 
  m.State = rep(list(m.TR), n.s)
  names(m.State) = v.n
    
# ---- Model ----
  m.TR[1, ]  <- v.M_1  # Initial state

# trt: Treatment Modifier
  
  if(trt) {
  
  # Treatment effect modification   
    parameter_list[["p.c2_c3a"]] = f_probAdj(p = parameter_list[["p.c2_c3a"]], RR = parameter_list[["rr.tolv"]])
    
    parameter_list[["p.c3a_c3b"]] = f_probAdj(p = parameter_list[["p.c3a_c3b"]], RR = parameter_list[["rr.tolv"]])
    
    parameter_list[["p.c3b_c4"]] = f_probAdj(p = parameter_list[["p.c3b_c4"]], RR = parameter_list[["rr.tolv"]])
    
    parameter_list[["p.c4_c5"]] = f_probAdj(p = parameter_list[["p.c4_c5"]], RR = parameter_list[["rr.tolv"]])
    
    
  # TODO: build in adherence here  
    
    
  } else{
    
  # Setting treatment costs to 0  
    parameter_list[["c.tolv"]] = 0
    
  }
  
  
#: Model
  
  for (i in 2:(n.t + 1)) {

  #: Transition states
    
  ## : c2
    states.c2 = c(parameter_list[["p.c2_c3a"]], 0, 0, 0, p.d[["c2"]][i - 1])
    rem.c2 = 1 - sum(states.c2) # p of remaining in c2
    
    tr.c2 = append(states.c2, rem.c2, after = 0) 
  
  ## : c3a
    states.c3a = c(0, parameter_list[["p.c3a_c3b"]], 0, 0, p.d[["c3a"]][i - 1])
    rem.c3a = 1 - sum(states.c3a) # p of remaining in c3a   
    
    tr.c3a = append(states.c3a, rem.c3a, after = 1) 
  
  ## : c3b
    states.c3b = c(0, 0, parameter_list[["p.c3b_c4"]], 0, p.d[["c3b"]][i - 1])
    rem.c3b = 1 - sum(states.c3b) # p of remaining in c3b   
    
    tr.c3b = append(states.c3b, rem.c3b, after = 2)     
  
  ## : c4
    states.c4 = c(0, 0, 0, parameter_list[["p.c4_c5"]], p.d[["c4"]][i - 1])
    rem.c4 = 1 - sum(states.c4) # p of remaining in c4   
    
    tr.c4 = append(states.c4, rem.c4, after = 3)         
    
  ## : c5
    states.c5 = c(0, 0, 0, 0, p.d[["c5"]][i - 1])
    rem.c5 = 1 - sum(states.c5) # p of remaining in c5  
    
    tr.c5 = append(states.c5, rem.c5, after = 4)          
  
  ## : d
    tr.d = c(0,0,0,0,0,1) # p of d
    
  #: Transition matrix (for this cycle)
    m.P <- matrix(c(
      
      tr.c2, # c2
      
      tr.c3a, # c3a
      
      tr.c3b, # c3b
      
      tr.c4, # c4
      
      tr.c5, # c5
      
      tr.d # d (absorbing state)
      
      ),
      
      nrow = n.s, ncol = n.s, byrow = TRUE, dimnames = list(v.n, v.n))
    
  # Update state transitions
    m.TR[i, ] <- t(m.TR[i - 1, ]) %*% m.P
  
  # Transition vector
    m.State[["c2"]][i, ] = tr.c2
    m.State[["c3a"]][i, ] = tr.c3a
    m.State[["c3b"]][i, ] = tr.c3b
    m.State[["c4"]][i, ] = tr.c4
    m.State[["c5"]][i, ] = tr.c5
    m.State[["d"]][i, ] = tr.d

  
  }

  
    # m.TR # check for matrix
    # m.State
    
# ---- Outcomes ----
  
#: Cost  
  v.c = c(
      parameter_list[["c.c2"]], 
      parameter_list[["c.c3a"]], 
      parameter_list[["c.c3b"]], 
      parameter_list[["c.c4"]], 
      parameter_list[["c.c5"]], 
      0
    )
  
  v.c[-n.s] = v.c[-n.s]  + parameter_list[["c.tolv"]] # treatment option
    
#: QoL
  v.u = c(
    parameter_list[["q.c2"]], 
    parameter_list[["q.c3a"]], 
    parameter_list[["q.c3b"]], 
    parameter_list[["q.c4"]], 
    parameter_list[["q.c5"]], 
    0
  )
  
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
                    v.c=v.c)
    
  # tr: exporting transition probabilities
    results[["tr"]] = list(
      c2 = tr.c2,
      c3a = tr.c3a,
      c3b = tr.c3b,
      c4 = tr.c4,
      c5 = tr.c5,
      d = tr.d
    )
    
  # args: exporting markov arguments  
    results[["args"]] = list(
      n.t = n.t,
      v.n = v.n,
      n.s = n.s,
      d.c = d.c,
      d.e = d.e,
      v.dwc = v.dwc, 
      v.dwe = v.dwe
      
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
f_wrapper <- function(parameter_sheet,
                      n_sim = 1,
                      trt
                      ){
  
  
  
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
    m_out[t,] <- f_markov(parameter_list = df_psa[t,],
                          mortality_data = mort,
                          trt = trt)
    
  } # close model loop
  
  
  #-- Return results --#
  
  # convert matrix to dataframe (for plots)
  df_out <- as.data.frame(m_out) 
  
  # output the dataframe from the function  
  return(df_out) 
  
} # end of function




# ---- Micro simulation ----

# efficient implementation of the rMultinom() function of the Hmisc package #### 

























samplev <- function (probs, m) {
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

