install.packages("pacman")
pacman::p_load(hesim, extraDistr, R2jags, parallel, readr, dplyr)
set.seed(1995)

# defining a function for calculating the maximum of the posterior density (not exactly the same as the mode)
MPD <- function(x) {
  density(x)$x[which(density(x)$y==max(density(x)$y))]
}

#subsetting to subject one 
RL_raw <- read_csv("data/raw/RL_raw.csv")

df_subset <- RL_raw %>%
  filter(subject == 1)

#choosing trials and extracting probabilities for each choice as vectors
ntrials <- 200
prob1 <- df_subset$prob1
prob2 <- df_subset$prob2
prob3 <- df_subset$prob3
prob4 <- df_subset$prob4
#creating a payoff matrix with the vectors
payoff <- cbind(rbinom(length(prob1),1,prob1), rbinom(length(prob1),1,prob2), rbinom(length(prob1),1,prob3), rbinom(length(prob1),1,prob4))
colSums(payoff)

a <- .2
beta <- 5
noptions <- 4
#extracting columns for shown options as matrices
shown_options <- cbind(df_subset$left_card, df_subset$right_card)

#simulating!
source("RW_autism.R")
RW_autism_sim <- RW_autism(payoff,ntrials,a,beta,noptions,shown_options)

#plotting simulations
Q_ylim <- c(min(RW_autism_sim$Q) - sd(RW_autism_sim$Q),
            max(RW_autism_sim$Q) + sd(RW_autism_sim$Q))

p_ylim <- c(min(RW_autism_sim$p) - sd(RW_autism_sim$p),
            max(RW_autism_sim$p) + sd(RW_autism_sim$p))

x_ylim <- c(0.9, 4.1)

par(mfrow = c(3,1))

plot(RW_autism_sim$Q[,1], main = "Expected utility for the four bandits",
     ylim = Q_ylim)
points(RW_autism_sim$Q[,2], col = 2)
points(RW_autism_sim$Q[,3], col = 3)
points(RW_autism_sim$Q[,4], col = 4)

plot(RW_autism_sim$x, main = "Actual choice", ylim = x_ylim)

plot(RW_autism_sim$p[,1], main = "Choice probability for the four bandits",
     ylim = p_ylim)
points(RW_autism_sim$p[,2], col = 2)
points(RW_autism_sim$p[,3], col = 3)
points(RW_autism_sim$p[,4], col = 4)

#simulating for real and fitting jags!

# 100 iterations take approx. 10 mins (with 100 trials) and 1h 45m (with 500 trials)
niterations <- 100 # this may take a while...
true_a <- array(0,c(niterations))
true_beta <- array(0,c(niterations))

infer_a <- array(0,c(niterations))
infer_beta <- array(0,c(niterations))

# checking the runtime on our parameter recovery
start_time = Sys.time()

for (i in 1:niterations) {
  
  a <- runif(1, 0, 1)
  beta <- runif(1, 0, 10)
  
  RW_sims <- RW_autism(
    payoff = payoff,
    ntrials = ntrials,
    a = a,
    beta = beta,
    noptions = 4,
    shown_options = shown_options
  )
  x <- RW_sims$x
  r <- RW_sims$r
  
  #code for checking the first trial:
  #print(RW_sims$p[1, ])
  #print(sum(RW_sims$p[1, ]))
  #print(x[1])
  #print(shown_options[1, ])
  
  # set up jags and run jags model
  data <- list("x","r","ntrials", "shown_options", "noptions") 
  params<-c("a","beta")
  
  # introducing "parallel" computing for JAGS (only helps for the number of chains that you run)
  samples <- jags.parallel(data, 
                           inits=NULL, 
                           params,
                           model.file ="/work/LauraEmilieLundbye#6815/decision making/autism_project/autism_jags.txt",
                           n.chains=3, 
                           n.iter=5000, 
                           n.burnin=1000, 
                           n.thin=1,
                           n.cluster=3)
  
  true_a[i] <- a
  true_beta[i] <- beta
  
  # find maximum a posteriori
  X <- samples$BUGSoutput$sims.list
  infer_a[i] <- MPD(X$a)
  infer_beta[i] <- MPD(X$beta)
  
  print("Done running iteration number:")
  print(i)
  
}

end_time = Sys.time()
print("Runtime for RW model: ")
end_time - start_time

#plotting 
#par(mfrow=c(3,1))
#plot(true_a,infer_a, main="learning rate (a)")
#plot(true_beta,infer_beta, main="inverse heat (beta)")
#plot(true_beta,infer_beta, main="inverse heat (beta) | log-log", log='xy')

#plotting just learning rate and inverse temp with correlation line
par(mfrow = c(1, 2))

plot(true_a, infer_a,
     xlab = "True a", ylab = "Inferred a",
     main = "Recovery of learning rate")
abline(0, 1, lty = 2)

plot(true_beta, infer_beta,
     xlab = "True beta", ylab = "Inferred beta",
     main = "Recovery of inverse temperature")
abline(0, 1, lty = 2)