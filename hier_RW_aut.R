RW_autism <- function(payoff, ntrials, mu_a, lambda_a, mu_beta, lambda_beta, noptions, shown_options) {
  
  x <- array(NA, c(nsubs, ntrials))#andreas indexes ntrials w 1?? for all three
  r <- array(NA, c(nsubs, ntrials))
  Q <- array(NA, c(nsubs, ntrials, noptions))
  
  reset_trials <- c(51, 101, 151, 201) #hard-coded
  
  for (s in 1:nsubs){
    
    a <- rtruncnorm(1,0,1, mu_a, lambda_a)
    beta <- rtruncnorm(1, 0,, mu_beta, lambda_beta)
    
    #arrays for population
    Qupdate <- array(NA, c(ntrials[s], noptions))
    exp_p <- array(NA, c(ntrials[s], noptions))
    p <- array(NA, c(nsubs, ntrials[s], noptions))
    
    # set values for trial 1
    for (k in 1:noptions) { 
      
      Q[s,1,k] <- 0.5 # expecting 0.5 output
      #have indexed these two by s, should we?
      p[s,1,k] <- ifelse(k %in% shown_options[s,1, ], 0.5, 0) # hard-coded to two shown options
      
    }
    
    x[s,1] <- rcat(1, p[s,1,])
    r[s,1] <- payoff[1, x[s,1]]
    
    for (t in 2:ntrials[s]) {
      
      for (k in 1:noptions) { 
        
        Qupdate[t,k] <- Q[s,t-1,k] + (a*(r[t-1]-Q[s,t-1,k]))
        Q[s,t,k] <- ifelse(k==x[s,t-1], Qupdate[t,k], Q[s,t-1,k])
        
        if (t %in% reset_trials) {
          Q[s,t,k] <- 0.5
          #reset expected reward at reset trials
        }
        
        exp_p[t,k] <- ifelse(k %in% shown_options[s,t, ], exp(beta * Q[s,t,k]), 0)
        
      }
      
      for (k in 1:noptions) { 
        
        p[s,t,k] <- exp_p[t,k]/sum(exp_p[t,])
        
      }
      
      x[s,t] <- rcat(1, p[s,t, ])
      
      r[s,t] <- payoff[t, x[s,t]]
      
  }
}  
  result <- list(x=x,
                 r=r,
                 Q=Q,
                 p=p)
  
  return(result)
  
}