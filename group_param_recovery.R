#------initial setup of packages and data------
install.packages("pacman")
pacman::p_load(extraDistr, parallel, readr, dplyr, truncnorm)

#had issues with R2jags, came up with this fix:
remotes::install_version("rjags", version = "4-16")
remotes::install_version("R2jags", version = "0.8-5", upgrade = "never")
library(R2jags)

#reading in the data
RL_raw <- read_csv("data/raw/RL_raw.csv")

source("hier_RW_aut.R")
ntrials  <- 200
noptions <- 4

#------necessary functions--------

#function for calculating the maximum of the posterior density (not exactly the same as the mode)
MPD <- function(x) {
  density(x)$x[which(density(x)$y==max(density(x)$y))]
}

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

#function for creating array of probability walks and shown options for simulation use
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

#function for simulating and fitting jags
recover_alpha <- function(niterations, nsubs_nt, nsubs_asd,
                          outfile = "recovery_results.rds") {
  
  #empty results table with one row per recovery sample/iteration
  #the only known values before iterating are the group differences in a and b
  res <- data.frame(
    iter = 1:niterations,
    true_mu_a = NA, true_mu_beta = NA,
    true_alpha_a = NA, true_alpha_beta = NA,
    inf_alpha_a = NA, inf_alpha_beta = NA,
    inf_mean_a = NA, inf_mean_beta = NA,
    true_sigma_a_nt = NA, true_sigma_beta_nt = NA,
    true_sigma_a_asd = NA, true_sigma_beta_asd = NA,
    inf_sigma_a_nt = NA, inf_sigma_beta_nt = NA,
    inf_sigma_a_asd = NA, inf_sigma_beta_asd = NA,
    lo_alpha_a = NA, hi_alpha_a = NA,
    lo_alpha_beta = NA, hi_alpha_beta = NA,
    #adding the worst rhat among parameters and showing failed iterations:
    max_rhat = NA, failed = FALSE
  )
  
  #adding a progress bar
  pb <- txtProgressBar(min = 0, max = niterations, style = 3)
  start_time <- Sys.time()
  
  #each iteration is one simulated experiment with its own fit
  for (i in 1:niterations) {
    
    #sampling true group-level parameters for this iteration
    #and adding to results
    mu_a    <- runif(1, 0, 1)
    mu_beta <- dtruncnorm(1, 0, , 8, 4)
    true_alpha_a <- dunif(1, -1, 1)
    true_alpha_beta <- dnorm(1, 0, 6)
    sigma_a_asd = runif(1, 0, 0.3)
    sigma_a_nt = runif(1, 0, 0.3)
    sigma_beta_asd = rnorm(1, 1, .1 )
    sigma_beta_nt = rnorm(1, 1, .1 )
    
    res$true_mu_a[i]    <- mu_a
    res$true_mu_beta[i] <- mu_beta
    res$true_alpha_a <- alpha_a
    res$true_alpha_beta <- alpha_beta
    res$true_sigma_a_asd <- sigma_a_asd
    res$true_sigma_a_nt <- sigma_a_nt
    res$true_sigma_beta_asd <- sigma_beta_asd
    res$true_sigma_beta_nt <- sigma_beta_nt
    
    
    #simulating new task structures and data for each group
    struct_nt  <- get_structure(sample(real_subs, nsubs_nt,  replace = (nsubs_nt  > length(real_subs))))
    struct_asd <- get_structure(sample(real_subs, nsubs_asd, replace = (nsubs_asd > length(real_subs))))
    
    sim_nt  <- RW_autism(struct_nt$probs,  nsubs_nt,  ntrials, noptions, struct_nt$shown,
                         mu_a = mu_a - true_alpha_a/2, sigma_a_nt = sigma_a_nt,
                         mu_beta = mu_beta - true_alpha_beta/2, sigma_beta_nt = sigma_beta_nt)
    sim_asd <- RW_autism(struct_asd$probs, nsubs_asd, ntrials, noptions, struct_asd$shown,
                         mu_a = mu_a + true_alpha_a/2, sigma_a_asd = sigma_a_asd,
                         mu_beta = mu_beta + true_alpha_beta/2, sigma_beta_asd = sigma_beta_asd)
    
    #claus gave me this
    #using tryCatch so one JAGS crash doesn't kill the whole loop
    fit <- tryCatch(
      fit_both(sim_nt, sim_asd, struct_nt, struct_asd,
               nsubs_nt, nsubs_asd, ntrials, noptions),
      error = function(e) { message("\nFit ", i, " failed: ", conditionMessage(e)); NULL }
    )
    
    if (is.null(fit)) {
      res$failed[i] <- TRUE
    } else {
      
      #storing results in res table
      X <- fit$BUGSoutput$sims.list
      S <- fit$BUGSoutput$summary
      
      ci_b <- quantile(X$alpha_beta, c(0.025, 0.975))
      ci_a <- quantile(X$alpha_a,    c(0.025, 0.975))
      
      res$inf_alpha_beta[i]  <- MPD(X$alpha_beta)
      res$inf_alpha_a[i]     <- MPD(X$alpha_a)
      res$inf_mean_a[i]      <- MPD(X$mu_alpha)
      res$inf_mean_beta[i]   <- MPD(X$mu_beta)
      res$inf_sigma_a_nt[i]  <- MPD(X$sigma_a_nt)
      res$inf_sigma_beta_nt[i]  <- MPD(X$sigma_beta_nt)
      res$inf_sigma_a_asd[i]  <- MPD(X$sigma_a_asd)
      res$inf_sigma_beta_asd[i]  <- MPD(X$sigma_beta_asd)
      res$lo_alpha_beta[i]   <- ci_b[1]; res$hi_alpha_beta[i] <- ci_b[2]
      res$lo_alpha_a[i]      <- ci_a[1]; res$hi_alpha_a[i]    <- ci_a[2]
      res$max_rhat[i] <- max(S[c("mu_a","alpha_a","mu_beta","alpha_beta"), "Rhat"])
    }
    
    #saving after every iteration and reporting progress
    saveRDS(res, outfile)
    setTxtProgressBar(pb, i)
    elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
    cat(sprintf("\nIteration %d of %d | %.1f min elapsed | about %.1f min left\n",
                i, niterations, elapsed, elapsed / i * (niterations - i)))
  }
  
  close(pb)
  res
}

#function for summarising output table
summarise_recovery <- function(res) {
  ok <- !res$failed
  with(res[ok, ], c(
    n_ok           = sum(ok),
    bias           = mean(mean_alpha_beta - true_alpha_beta),
    coverage       = mean(lo_alpha_beta <= true_alpha_beta & true_alpha_beta <= hi_alpha_beta),
    excludes_zero  = mean(lo_alpha_beta > 0 | hi_alpha_beta < 0),
    share_rhat_bad = mean(max_rhat > 1.05)
  ))
}

#------trying different sims and fits out-------
#starting out with just two iterations to check functionality
res_test <- recover_alpha(alpha_beta_true = 2, niterations = 2,
                          nsubs_nt = 15, nsubs_asd = 15,
                          outfile = "res_test.rds")

show(res_test)

#testing a null scenario in alpha_beta, 20 its
set.seed(0)
null_scenario <- recover_alpha(alpha_beta_true = 0, niterations = 20,
                               nsubs_nt = 50, nsubs_asd = 50,
                               outfile = "null_scenario.rds")

#testing an effect scenario in alpha_beta, 20 its
effect_scenario <- recover_alpha(alpha_beta_true = 2, niterations = 20,
                                 nsubs_nt = 50, nsubs_asd = 50,
                                 outfile = "effect_scenario.rds")

summarise_recovery(readRDS("null_scenario.rds"))
summarise_recovery(readRDS("effect_scenario.rds"))

real_sim <- recover_alpha(niterations = 20,
                          nsubs_nt = 79, nsubs_asd = 74,
                          outfile = "effect_scenario.rds")