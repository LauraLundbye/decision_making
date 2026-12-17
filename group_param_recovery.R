#------initial setup of packages and data------
install.packages('pacman')
pacman::p_load(extraDistr, parallel, readr, dplyr, truncnorm, ggplot2, coda)

#had issues with R2jags, came up with this fix:
remotes::install_version("rjags", version = "4-16")
remotes::install_version("R2jags", version = "0.8-5", upgrade = "never")
library(R2jags)

#reading in the data
RL_raw <- read_csv("data/raw/RL_raw.csv")

source("hier_RW_aut.R")
ntrials  <- 200
noptions <- 4
set.seed(2001)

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
  res <- data.frame(
    iter = 1:niterations,
    true_mu_a = NA, true_mu_beta = NA,
    true_alpha_a = NA, true_alpha_beta = NA,
    inf_alpha_a = NA, inf_alpha_beta = NA,
    inf_mean_a = NA, inf_mean_beta = NA,
    
    true_lambda_a_nt = NA, true_lambda_beta_nt = NA,
    true_lambda_a_asd = NA, true_lambda_beta_asd = NA,
    inf_lambda_a_nt = NA, inf_lambda_beta_nt = NA,
    inf_lambda_a_asd = NA, inf_lambda_beta_asd = NA,
    
    true_sigma_a_nt = NA, true_sigma_beta_nt = NA,
    true_sigma_a_asd = NA, true_sigma_beta_asd = NA,
    inf_sigma_a_nt = NA, inf_sigma_beta_nt = NA,
    inf_sigma_a_asd = NA, inf_sigma_beta_asd = NA,
    
    lo_alpha_a = NA, hi_alpha_a = NA,
    lo_alpha_beta = NA, hi_alpha_beta = NA,
    #adding the worst rhat among parameters and showing failed iterations:
    max_rhat = NA, failed = FALSE,
    #as well as all the rhats
    rhat_mu_a = NA, rhat_alpha_a = NA,
    rhat_mu_beta = NA, rhat_alpha_beta = NA,
    rhat_lambda_a_nt = NA, rhat_lambda_a_asd = NA,
    rhat_lambda_beta_nt = NA, rhat_lambda_beta_asd = NA,
    max_rhat_lambda = NA
  )
  
  #adding a progress bar
  pb <- txtProgressBar(min = 0, max = niterations, style = 3)
  start_time <- Sys.time()
  
  #each iteration is one simulated experiment with its own fit
  for (i in 1:niterations) {
    
    #sampling true group-level parameters for this iteration
    #and adding to results
    
    #sampling from the prior distributions
    #group means will take on impossible values occasionally, truncation at subject level deals with that
    #shouldnt happen too often with these dists
    mu_a <- rbeta(1, 2, 3)
    true_alpha_a <- rnorm(1, 0, 0.25)
    #doing something similar for mu_beta and alpha_beta
    mu_beta <- rtruncnorm(1, 0, , 4, 10)
    true_alpha_beta <- rnorm(1, 0, 4.5) 
    
    #sampling sigmas (sd) directly, scaled to each parameter
    sigma_a_nt     <- runif(1, 0.05, 0.3)
    sigma_a_asd    <- runif(1, 0.05, 0.3)
    sigma_beta_nt  <- runif(1, 0.5, 3)
    sigma_beta_asd <- runif(1, 0.5, 3)
    
    #converting sigmas into lambdas (precision)
    lambda_a_nt     <- 1 / sigma_a_nt^2
    lambda_a_asd    <- 1 / sigma_a_asd^2
    lambda_beta_nt  <- 1 / sigma_beta_nt^2
    lambda_beta_asd <- 1 / sigma_beta_asd^2
    
    #saving the sim values as true values in our res table
    res$true_mu_a[i] <- mu_a
    res$true_mu_beta[i] <- mu_beta
    res$true_alpha_a[i] <- true_alpha_a
    res$true_alpha_beta[i] <- true_alpha_beta
    
    res$true_lambda_a_asd[i] <- lambda_a_asd
    res$true_lambda_a_nt[i] <- lambda_a_nt
    res$true_lambda_beta_asd[i] <- lambda_beta_asd
    res$true_lambda_beta_nt[i] <- lambda_beta_nt
    
    res$true_sigma_a_asd[i] <- sigma_a_asd
    res$true_sigma_a_nt[i] <- sigma_a_nt
    res$true_sigma_beta_asd[i] <- sigma_beta_asd
    res$true_sigma_beta_nt[i] <- sigma_beta_nt
    
    
    #simulating new task structures and data for each group
    struct_nt  <- get_structure(sample(real_subs, nsubs_nt,  replace = (nsubs_nt  > length(real_subs))))
    struct_asd <- get_structure(sample(real_subs, nsubs_asd, replace = (nsubs_asd > length(real_subs))))
    
    sim_nt  <- RW_autism(struct_nt$probs,  nsubs_nt,  ntrials, noptions, struct_nt$shown,
                         mu_a = mu_a - true_alpha_a/2, sigma_a = sigma_a_nt,
                         mu_beta = mu_beta - true_alpha_beta/2, sigma_beta = sigma_beta_nt)
    sim_asd <- RW_autism(struct_asd$probs, nsubs_asd, ntrials, noptions, struct_asd$shown,
                         mu_a = mu_a + true_alpha_a/2, sigma_a = sigma_a_asd,
                         mu_beta = mu_beta + true_alpha_beta/2, sigma_beta = sigma_beta_asd)
    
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
      
      #saving the chains for the bad rhats for inspection
      saveRDS(fit, paste0(tools::file_path_sans_ext(outfile), "_fit_iter", i, ".rds"))
      
      ci_b <- quantile(X$alpha_beta, c(0.025, 0.975))
      ci_a <- quantile(X$alpha_a,    c(0.025, 0.975))
      
      res$inf_alpha_beta[i]  <- MPD(X$alpha_beta)
      res$inf_alpha_a[i]     <- MPD(X$alpha_a)
      res$inf_mean_a[i]      <- MPD(X$mu_a)
      res$inf_mean_beta[i]   <- MPD(X$mu_beta)
      
      res$inf_lambda_a_nt[i] <- MPD(X$lambda_a_nt)
      res$inf_lambda_beta_nt[i] <- MPD(X$lambda_beta_nt)
      res$inf_lambda_a_asd[i] <- MPD(X$lambda_a_asd)
      res$inf_lambda_beta_asd[i] <- MPD(X$lambda_beta_asd)
      
      #sigmas need to be computed from lambdas again
      #this is bc our jags model doesnt include sigma
      res$inf_sigma_a_nt[i]     <- MPD(1/sqrt(X$lambda_a_nt))
      res$inf_sigma_beta_nt[i]  <- MPD(1/sqrt(X$lambda_beta_nt))
      res$inf_sigma_a_asd[i]    <- MPD(1/sqrt(X$lambda_a_asd))
      res$inf_sigma_beta_asd[i] <- MPD(1/sqrt(X$lambda_beta_asd))
      
      res$lo_alpha_beta[i]   <- ci_b[1]; res$hi_alpha_beta[i] <- ci_b[2]
      res$lo_alpha_a[i]      <- ci_a[1]; res$hi_alpha_a[i]    <- ci_a[2]
      res$max_rhat[i] <- max(S[c("mu_a","alpha_a","mu_beta","alpha_beta"), "Rhat"])
      
      #adding rhats to our table
      res$rhat_alpha_beta[i] <- S["alpha_beta", "Rhat"]
      res$rhat_alpha_a[i]    <- S["alpha_a", "Rhat"]
      res$rhat_mu_a[i]       <- S["mu_a", "Rhat"]
      res$rhat_mu_beta[i]    <- S["mu_beta", "Rhat"]
      
      res$rhat_lambda_a_nt[i]     <- S["lambda_a_nt", "Rhat"]
      res$rhat_lambda_beta_nt[i]  <- S["lambda_beta_nt", "Rhat"]
      res$rhat_lambda_a_asd[i]    <- S["lambda_a_asd", "Rhat"]
      res$rhat_lambda_beta_asd[i] <- S["lambda_beta_asd", "Rhat"]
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

#creating a function for summarising the res table
summarise_recovery <- function(res) {
  r <- res[!res$failed, ]
  c(
    n_ok            = nrow(r),
    bias_alpha_beta = mean(r$inf_alpha_beta - r$true_alpha_beta),
    cor_alpha_beta  = cor(r$true_alpha_beta, r$inf_alpha_beta),
    cover_alpha_beta = mean(r$lo_alpha_beta <= r$true_alpha_beta & r$true_alpha_beta <= r$hi_alpha_beta),
    cor_alpha_a     = cor(r$true_alpha_a, r$inf_alpha_a),
    cover_alpha_a   = mean(r$lo_alpha_a <= r$true_alpha_a & r$true_alpha_a <= r$hi_alpha_a),
    share_rhat_bad  = mean(r$max_rhat > 1.05)
  )
}
#------trying different sims and fits out-------
#starting out with just one iterations to check functionality
#res_test <- recover_alpha(niterations = 2,
                          #nsubs_nt = 79, nsubs_asd = 75,
                          #outfile = "res_test.rds")


real_sim <- recover_alpha(niterations = 80,
                          nsubs_nt = 79, nsubs_asd = 75,
                          outfile = "results.rds")

summarise_recovery(readRDS("results.rds"))


#---------PLOTTING CHAINS AND RESULTS-----------------
ggplot(results, aes(x = true_alpha_a, y = inf_alpha_a)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(aes(colour = rhat_alpha_a > 1.05)) +
  
  
  fit <- readRDS("results_main_fit_iter3.rds")

#trace plots for the main parameters
fit <- readRDS("fits1.rds")

mcmc_obj <- as.mcmc(fit)
traceplot(mcmc_obj[, c("mu_a", "alpha_a", "mu_beta", "alpha_beta")])
  labs(x = "True alpha_beta", y = "Inferred alpha_beta",
       title = "Recovery of group difference in beta")