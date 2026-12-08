install.packages("pacman")
pacman::p_load(hesim, extraDistr, parallel, readr, dplyr, truncnorm, remotes)
set.seed(1995)

#had issues with R2jags, came up with this fix:
remotes::install_version("rjags", version = "4-16")
remotes::install_version("R2jags", version = "0.8-5", upgrade = "never")
library(R2jags)

#------setting up initial steps------
#reading in the data
RL_raw <- read_csv("data/raw/RL_raw.csv")

# defining a function for calculating the maximum of the posterior density (not exactly the same as the mode)
MPD <- function(x) {
  density(x)$x[which(density(x)$y==max(density(x)$y))]
}

#choosing trials, setting 4 options and choosing amount of subs to simulate
ntrials <- 200
noptions <- 4
nsubs_asd <- 15
nsubs_nt <- 15

#------creating array of probability walks and shown options for simulation use------
#vector of subject ids:
real_subs <- sort(unique(RL_raw$subject))

get_structure <- function(ids) {
  n <- length(ids)
  #array to hold probability of shape k on trial t:
  probs <- array(NA, c(n, ntrials, noptions))
  #array to hold shown shapes on trial t:
  shown <- array(NA, c(n, ntrials, 2))
  for (i in seq_along(ids)) {
    #choosing all rows for one participant '1' and making sure theyre in order:
    d <- RL_raw %>% filter(subject == ids[i]) %>% arrange(trial)
    #converts prob columns into a 200 x 4 matrix for participant rows
    probs[i, , ] <- as.matrix(d[, c("prob1","prob2","prob3","prob4")])
    #stores shown shapes in array
    shown[i, , 1] <- d$left_card
    shown[i, , 2] <- d$right_card
  }
  list(probs = probs, shown = shown)
}

#------testing simulation function without using jags------
#here plotting a learning curve to check accuracies
#full transparency, this check comes fully from claus kål
source("hier_RW_aut.R")
learn_curve <- function(mu_a, mu_beta, reps = 20) {
  better <- matrix(0, nsubs, ntrials)
  for (i in 1:reps) {
    sim <- RW_autism(struct$probs, nsubs, ntrials, noptions, struct$shown,
                     mu_a = mu_a, sigma_a = 0.01, mu_beta = mu_beta, sigma_beta = 0.01)
    idx <- cbind(rep(1:nsubs, ntrials), rep(1:ntrials, each = nsubs), as.vector(sim$x))
    pc  <- matrix(struct$probs[idx], nsubs, ntrials)
    better <- better + (pc >= pmax(p_left, p_right)) / reps
  }
  pos <- cut(((1:ntrials) - 1) %% 50 + 1, breaks = seq(0, 50, 10))
  tapply(colMeans(better), pos, mean)
}

#learn_curve(0.3, 8)#checking learning for one guy with a 0.3 learning rate and 8 inverse temp

#------fitting jags for recovery------
#here we randomly choose 'nsubs' real ids to borrow probs and shown options from
#reuses data only if we simulate more subs than there are real ones
struct_nt  <- get_structure(sample(real_subs, nsubs_nt,  replace = (nsubs_nt  > length(real_subs))))
struct_asd <- get_structure(sample(real_subs, nsubs_asd, replace = (nsubs_asd > length(real_subs))))

# true group-level parameters (alpha = ASD - NT)
mu_a       <- 0.3
alpha_a    <- 0        # no true difference in learning rate
mu_beta    <- 8
alpha_beta <- 2        # true ASD - NT difference in beta

# true spreads (SDs, not precisions)
sigma_a_nt     <- 0.15
sigma_a_asd    <- 0.15
sigma_beta_nt  <- 2
sigma_beta_asd <- 2

#simulating for two groups 
sim_nt  <- RW_autism(struct_nt$probs,  nsubs_nt,  ntrials, noptions, struct_nt$shown,
                     mu_a = mu_a - alpha_a/2,       sigma_a = sigma_a_nt,
                     mu_beta = mu_beta - alpha_beta/2, sigma_beta = sigma_beta_nt)

sim_asd <- RW_autism(struct_asd$probs, nsubs_asd, ntrials, noptions, struct_asd$shown,
                     mu_a = mu_a + alpha_a/2,       sigma_a = sigma_a_asd,
                     mu_beta = mu_beta + alpha_beta/2, sigma_beta = sigma_beta_asd)

#function for extracting simulated task structure for jags
#so model sees the same shown options
fit_both <- function(sim_nt, sim_asd, struct_nt, struct_asd, nsubs_nt, nsubs_asd, ntrials, noptions) {
  
  data <- list(x_nt = sim_nt$x,   r_nt = sim_nt$r,   shown_nt = struct_nt$shown,
               x_asd = sim_asd$x, r_asd = sim_asd$r, shown_asd = struct_asd$shown,
               nsubs_nt = nsubs_nt, nsubs_asd = nsubs_asd,
               ntrials_nt = rep(ntrials, nsubs_nt),
               ntrials_asd = rep(ntrials, nsubs_asd),
               noptions = noptions)
  
  jags.parallel(data, inits = NULL,
                parameters.to.save = c("mu_a", "alpha_a", "mu_beta", "alpha_beta",
                                       "lambda_a_nt", "lambda_a_asd",
                                       "lambda_beta_nt", "lambda_beta_asd"),
                model.file = "group_jags.txt",
                n.chains = 3, n.iter = 5000, n.burnin = 1000,
                n.thin = 1, n.cluster = 3)
}

t0 <- Sys.time()
fit <- fit_both(sim_nt, sim_asd, struct_nt, struct_asd,
                nsubs_nt, nsubs_asd, ntrials, noptions)
Sys.time() - t0