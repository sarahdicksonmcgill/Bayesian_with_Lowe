
# Packages ----------------------------------------------------------------

library(nimble)
library(tidyverse)
library(psych)
library(MCMCvis)
library(coda)

# Read in data ------------------------------------------------------------

setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe/Data")

set.seed(20011123)

mozambique <- readRDS("mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes") %>% 
  drop_na(family_care, teacher, vendor, family_secret) %>%  ##Case complete for now
  slice_sample(n = 1000)


# Prep data for model -----------------------------------------------------

X <- model.matrix(~ ageCat5Y + residenceType + sex + wealth + education, mozambique)[,-1]  #Cleave off intercept
Y <- model.matrix(~ vendor + teacher + family_care + family_secret, mozambique)[,-1]
weights <- mozambique$surveyWgt_ind

N <- nrow(mozambique)
D <- ncol(Y)
P <- ncol(X)

nimble_constants <- list(N = N, D = D, P = P)
nimble_data      <- list(y = Y, X = X, weights = weights)


# Write NIMBLE model ------------------------------------------------------

nimble_model <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                         # intercept (probit scale), reference group
  sigma_phi ~ T(dt(0, 1, 1), 0, )               # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D)        # LKJ(2); U is the UPPER Cholesky factor of R
  
  beta_mean[1:P]  <- rep(0, P)
  beta_cov[1:P, 1:P] <- diag(P)
  beta[1:P] ~ dmnorm(beta_mean[1:P], cov = beta_cov[1:P, 1:P])   # Independent zero mean, sd=1 normals, inside a multivariate to run better
  
  alpha_mean[1:D] <- rep(mu, D)
  alpha_cov[1:D, 1:D] <- sigma_phi^2 * diag(D)
  alpha[1:D] ~ dmnorm(alpha_mean[1:D], cov = alpha_cov[1:D, 1:D]) #Prior for question specific intercept 
  
  # Likelihood: latent z, observed y = 1 if z > 0
  for (i in 1:N) {
    Xb[i] <- inprod(X[i, 1:P], beta[1:P])       # person i's covariate effect
    eta[i, 1:D] <- alpha[1:D] + Xb[i]      # one mean vector per person
    z[i, 1:D] ~ dmnorm(eta[i, 1:D], cholesky = U[1:D, 1:D], prec_param = 0)
    for (d in 1:D) {
      y[i, d] ~ dinterval(z[i, d], 0)
    }
  }
  
  # Derived quantities (Stan's generated quantities)
  R[1:D, 1:D] <- t(U[1:D, 1:D]) %*% U[1:D, 1:D]
  
  for (d in 1:D) {
    prev_q[d] <- mean(iprobit(eta[1:N, d]))
    prev_q_w[d] <- mean(iprobit(eta[1:N, d])*weights[1:N])
  }
})

#
# Gibbs sampler for z (Albert & Chib) -------------------------------------
# Draws each z[i, d] from its univariate truncated normal given the other items.

sampler_mvprobit_z <- nimbleFunction(
  name = "sampler_mvprobit_z",
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    N <- control$N
    D <- control$D
    calcNodes <- model$getDependencies(target)
  },
  run = function() {
    Q <- inverse(t(model$U) %*% model$U)        # precision matrix of R
    for (i in 1:N) {
      for (d in 1:D) {
        m <- model$eta[i,d]
        for (k in 1:D) {
          if (k != d) m <- m - Q[d, k] / Q[d, d] * (model$z[i, k] - model$eta[i,k])
        }
        s <- 1 / sqrt(Q[d, d])
        if (model$y[i, d] == 1) {               # z > 0
          p <- pnorm(0, m, s, lower.tail = FALSE)
          model$z[i, d] <<- qnorm(runif(1, 0, p), m, s, lower.tail = FALSE)
        } else {                                # z <= 0
          p <- pnorm(0, m, s)
          model$z[i, d] <<- qnorm(runif(1, 0, p), m, s)
        }
      }
    }
    model$calculate(calcNodes)
    nimCopy(from = model, to = mvSaved, row = 1, nodes = calcNodes, logProb = TRUE)
  },
  methods = list(reset = function() {})
)


# Run model ------------------------------------------

inits_fun <- function() list(
  mu        = rnorm(1, 0, 0.2),
  alpha     = qnorm(colMeans(Y)) + rnorm(D, 0, 0.1),
  beta      = rnorm(P, 0, 0.1),
  sigma_phi = 0.5,
  U         = diag(D),
  z         = ifelse(Y == 1, 0.5, -0.5))

model <- nimbleModel(nimble_model, constants = nimble_constants,
                     data = nimble_data, inits = inits_fun())

conf <- configureMCMC(model, nodes = c("sigma_phi", "U", "mu", "alpha", "beta"),
                      monitors = c("mu", "alpha", "beta", "prev_q", "sigma_phi", "R", "prev_q_w"))
conf$addSampler(target = "z", type = sampler_mvprobit_z,
                control = list(N = N, D = D))

mcmc  <- buildMCMC(conf)
Cmod  <- compileNimble(model)
Cmcmc <- compileNimble(mcmc, project = model)

samples <- runMCMC(Cmcmc, niter = 3000, nburnin = 1000, nchains = 3,
                   inits = inits_fun, samplesAsCodaMCMC = TRUE)
summary(samples)

draws <- as.matrix(samples)   # stack all chains: draws x parameters

write_rds(draws, "full_model_posterior_draws.rds")

# Model diagnostics -------------------------------------------------------
# n_chains <- 3                                         # chains you ran
# n_iter   <- nrow(draws) / n_chains                    # draws per chain
# 
# samples <- as.mcmc.list(lapply(seq_len(n_chains), function(k)
#   mcmc(draws[((k - 1) * n_iter + 1):(k * n_iter), , drop = FALSE])))

MCMCtrace(samples, params = "mu")

MCMCsummary(samples, params = "R")




