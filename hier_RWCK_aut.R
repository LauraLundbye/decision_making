RWCK_autism <- function(probs, nsubs, ntrials, noptions, shown_options,
                      mu_a, sigma_a, mu_beta, sigma_beta, mu_ac, sigma_ac, mu_betac, sigma_betac) {
  
  x <- array(NA, c(nsubs, ntrials))#holds subject s's choice on trial t
  r <- array(NA, c(nsubs, ntrials))#holds their reward 
  a <- array(NA, c(nsubs))#hold the true learning rate and temp
  beta <- array(NA, c(nsubs))
  
  ac <- array(NA, c(nsubs))#hold the true learning rate and temp
  betac <- array(NA, c(nsubs))
  
  reset_trials <- c(51, 101, 151)
  
  for (s in 1:nsubs) {
    
    #drawing subject-level parameters from constrained group distributions
    #note that a and b aren't parameters but function arguments (upper/lower bound)
    a[s]    <- rtruncnorm(1, a = 0, b = 1,   mean = mu_a,    sd = sigma_a)
    beta[s] <- rtruncnorm(1, a = 0, b = Inf, mean = mu_beta, sd = sigma_beta)
    
    #Ck subject-level parameters
    ac[s]   <- rtruncnorm(1, a = 0, b = 1, mean = mu_ac, sd = sigma_ac)
    betac[s]   <- rtruncnorm(1, a = 0, b = 1, mean = mu_betac, sd = sigma_betac)
    

    #using prob matrix to create fresh outcomes for each subject
    payoff <- matrix(rbinom(ntrials * noptions, 1, probs[s, , ]), ntrials, noptions)
    
    #subject-specific arrays that get overwritten 
    Q       <- array(NA, c(ntrials, noptions))
    exp_p   <- array(NA, c(ntrials, noptions))
    p       <- array(NA, c(ntrials, noptions))
    
    CK      <- array(NA, c(ntrials, noptions))
    
    #trial 1
    for (k in 1:noptions) {
      #trials have expected value 0.5 on trial 1
      Q[1,k]     <- 0.5
      # and CK of 0
      CK[1,k]    <- 0
      #updating with first half of softmax for shown shapes
      #otherwise setting probability to 0
      exp_p[1,k] <- ifelse(k %in% shown_options[s,1, ], exp(beta[s] * Q[1,k] + betac[s] * CK[1,k]), 0)
    }
    #dividing by sum to turn the weights into probabilities adding to 1:
    for (k in 1:noptions) p[1,k] <- exp_p[1,k] / sum(exp_p[1, ])
    
    x[s,1] <- rcat(1, p[1, ])#draws one choice using probs from above
    r[s,1] <- payoff[1, x[s,1]]#reward is loaded from payoff matrix for chosen shape
    
    #here we introduced learning
    for (t in 2:ntrials) {
      for (k in 1:noptions) {
        Q[t,k] <- ifelse(k == x[s,t-1],
                         #updating by a fraction 'a' of prediction error:
                         Q[t-1,k] + a[s] * (r[s,t-1] - Q[t-1,k]),
                         #otherwise stays the same:
                         Q[t-1,k])
        if (t %in% reset_trials) Q[t,k] <- 0.5#reset at reset trials
        
        CK[t,k] <- ifelse(k == x[s,t-1],
                          
                         # 1 in update term if option was picked
                         CK[t-1,k] + ac[s] * (1 - CK[t-1,k]),
                         # 0 otherwise
                         CK[t-1,k] + ac[s] * (0 - CK[t-1,k]))
        
        #set to 0 again at reset
        if (t %in% reset_trials) CK[t,k] <- 0
        
        #softmax again just like trial 1:
        exp_p[t,k] <- ifelse(k %in% shown_options[s,t, ], exp(beta[s] * Q[t,k] + betac[s] * CK[t,k]), 0)
      }
      #second part of softmax again:
      for (k in 1:noptions) p[t,k] <- exp_p[t,k] / sum(exp_p[t, ])
      
      x[s,t] <- rcat(1, p[t, ])
      r[s,t] <- payoff[t, x[s,t]]
    }
  }
  
  list(x = x, r = r, a = a, beta = beta)
}