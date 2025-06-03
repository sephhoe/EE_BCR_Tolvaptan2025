f_kcc_markov = function(parameter_list, trt = F, res = T){
  
# Reading in parameters   
  list2env(parameter_list, envir = environment())
  
# ---- Arguments ---- 
  
  

  
# v.M_1:   initial allocation of cohort across states  
  v.M_1 <- c(1, # c2
             0, # c3a
             0, # c3b
             0, # c4
             0, # c5
             0) # d

# n.t: Total number of cycles to run the model  
  n.t   <- th  - 1 # Number of cycles (years), counting the initial year in the time horizon

# v.n: vector of health state names    
  v.n   <- c("c2", "c3a", "c3b", "c4", "c5", "d")  
  n.s   <- length(v.n)  
  
# discounting 
  d.c = d.e = disc
  
# v.dwc: discounted costs  
  v.dwc <- 1 / (1 + d.c) ^ (0:n.t)   # calculate the cost discount weight based on the discount rate d.c 

# v.dwc: discounted qalys
  v.dwe <- 1 / (1 + d.e) ^ (0:n.t)   # calculate the QALY discount weight based on the discount rate d.e
  
  
# m.TR: Transition matrix  
  m.TR <- matrix(0, nrow = n.t + 1, ncol = n.s, 
                 dimnames = list(paste("cycle", 0:n.t, sep = ""), v.n))
  
  m.TR[1, ]  <- v.M_1  # Initial state
    
    
    
# ---- Model ----
  # TODO: add death by age  
  
#: Model
  
  for (i in 2:(n.t + 1)) {

  #: Transition states
    
  ## : c2
    states.c2 = c(p.c2_c3a, 0, 0, 0, p.d)
    rem.c2 = 1 - sum(states.c2) # p of remaining in c2
    
    tr.c2 = append(states.c2, rem.c2, after = 0) 
  
  ## : c3a
    states.c3a = c(0, p.c3a_c3b, 0, 0, p.d)
    rem.c3a = 1 - sum(states.c3a) # p of remaining in c3a   
    
    tr.c3a = append(states.c3a, rem.c3a, after = 1) 
  
  ## : c3b
    states.c3b = c(0, 0, p.c3b_c4, 0, p.d)
    rem.c3b = 1 - sum(states.c3b) # p of remaining in c3b   
    
    tr.c3b = append(states.c3b, rem.c3b, after = 2)     
  
  ## : c4
    states.c4 = c(0, 0, 0, p.c4_c5, p.d)
    rem.c4 = 1 - sum(states.c4) # p of remaining in c4   
    
    tr.c4 = append(states.c4, rem.c4, after = 3)         
    
  ## : c5
    states.c5 = c(0, 0, 0, 0, p.d)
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
    
  
  }

    
    
# ---- Outcomes ----
  
#: Cost  
  v.c = c(
      c.c2, 
      c.c3a, 
      c.c3b, 
      c.c4, 
      c.c5, 
      0
    )
  
  v.c[-n.s] = v.c[-n.s]  + c.tolv # treatment option
    
#: QoL
  v.u = c(
    q.c2, 
    q.c3a, 
    q.c3b, 
    q.c4, 
    q.c5, 
    0
  )
  
# 1: Compute total cost of states
  tc <-( m.TR %*% v.c)  # calculate the costs
  te <-( m.TR %*% v.u ) # calculate the QALYs
  
  
  tc_hat <- t(tc) %*% v.dwc  # total (discounted) cost 
  te_hat <- t(te) %*% v.dwe  # total (discounted) QALY 
    
    # 2: Print results
    if (res == T) {
      
      return(tc)  # Return yearly cost vector
      
    } else {
      
      return(sum(tc))  # Return total costs
      
    }
    
    
  
} # end of KCC model
