RW_autism <- function(payoff, ntrials, a, beta, noptions, shown_options) {
  
  x <- array(NA, c(ntrials))
  r <- array(NA, c(ntrials))
  Q <- array(NA, c(ntrials, noptions))
  Qupdate <- array(NA, c(ntrials, noptions))
  exp_p <- array(NA, c(ntrials, noptions))
  p <- array(NA, c(ntrials, noptions))
  reset_trials <- c(51, 101, 151, 201) #hard-coded
  
  # set values for trial 1
  for (k in 1:noptions) { 
    
    Q[1,k] <- 0.5 # expecting 0.5 output
    p[1,k] <- ifelse(k %in% shown_options[1, ], 0.5, 0) # hard-coded to two shown options
    
  }
  
  x[1] <- rcat(1, p[1,])
  r[1] <- payoff[1, x[1]]
  
  for (t in 2:ntrials) {
    
    for (k in 1:noptions) { 
      
      Qupdate[t,k] <- Q[t-1,k] + (a*(r[t-1]-Q[t-1,k]))
      Q[t,k] <- ifelse(k==x[t-1], Qupdate[t,k], Q[t-1,k])
      
      if (t %in% reset_trials) {
        Q[t,k] <- 0.5
        #reset expected reward at reset trials
      }
      
      exp_p[t,k] <- ifelse(k %in% shown_options[t, ], exp(beta * Q[t,k]), 0)
      
    }
    
    for (k in 1:noptions) { 
      
      p[t,k] <- exp_p[t,k]/sum(exp_p[t,])
      
    }
    
    x[t] <- rcat(1, p[t, ])
    
    r[t] <- payoff[t, x[t]]
    
  }
  
  result <- list(x=x,
                 r=r,
                 Q=Q,
                 p=p)
  
  return(result)
  
}