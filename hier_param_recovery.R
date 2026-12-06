install.packages("pacman")
pacman::p_load(hesim, extraDistr, R2jags, parallel, readr, dplyr, truncnorm)
set.seed(1995)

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
nsubs <- 30

#------creating array of probability walks and outcomes for simulation use------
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

#here we randomly choose 'nsubs' real ids to borrow probs and shown options from
#reuses data only if we simulate more subs than there are real ones
ids <- sample(real_subs, nsubs, replace = (nsubs > length(real_subs)))
struct <- get_structure(ids)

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

learn_curve(0.3, 8)#checking learning for one guy with a 0.3 learning rate and 8 inverse temp