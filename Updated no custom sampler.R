
# Packages ----------------------------------------------------------------

library(nimble)
library(tidyverse)
library(psych)
library(MCMCvis)
library(coda)
library(parallel)

# Read in data ------------------------------------------------------------

setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe/Data")

set.seed(20011123)

mozambique <- readRDS("mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes") %>% 
  filter(!if_all(c(vendor, teacher, family_care, family_secret), is.na))

# Prep data for model -----------------------------------------------------
X  <- model.matrix(~ ageCat5Y + residenceType + sex + wealth + education,
                   model.frame(~ ageCat5Y + residenceType + sex + wealth + education,
                               data = mozambique, na.action = na.pass))[, -1]

Y <- model.matrix(~ vendor + teacher + family_care + family_secret,
                       model.frame(~ vendor + teacher + family_care + family_secret,
                                   data = mozambique, na.action = na.pass))[, -1]

weights <- mozambique$surveyWgt_ind

N <- nrow(mozambique)
D <- ncol(Y)
P <- ncol(X)

nimble_constants <- list(N = N, D = D, P = P)
nimble_data      <- list(y = Y, X = X, weights = weights)
R_tet <- psych::tetrachoric(Y)$rho                            # Initial values for correlations

# Write NIMBLE model ------------------------------------------------------

nimble_model_variable_beta <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                         # intercept (probit scale), reference group
  sigma_phi ~ T(dt(0, 1, 1), 0, )               # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D)        # LKJ(2); U is the UPPER Cholesky factor of R

  beta_mean[1:P] <- rep(0, P)
  beta_cov[1:P, 1:P] <- diag(P)
  for (d in 1:D) {                                                  # Different covariate effects for each stigma item
    beta[d, 1:P] ~ dmnorm(beta_mean[1:P], cov = beta_cov[1:P, 1:P]) # Independent zero mean, sd=1 normals, inside a multivariate to run better
  }
  
  alpha_mean[1:D] <- rep(mu, D)
  alpha_cov[1:D, 1:D] <- sigma_phi^2 * diag(D)
  alpha[1:D] ~ dmnorm(alpha_mean[1:D], cov = alpha_cov[1:D, 1:D]) #Prior for question specific intercept 
  
  # Likelihood: latent z, observed y = 1 if z > 0
  for (i in 1:N) {
    for (d in 1:D) {
      eta[i, d] <- alpha[d] + inprod(X[i, 1:P], beta[d, 1:P]) # one mean vector per person
    }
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

nimble_model_single_beta <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                 # intercept (probit scale), reference group
  sigma_phi ~ T(dt(0, 1, 1), 0, )        # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D) # LKJ(2); U is the UPPER Cholesky factor of R
  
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
  
  # Derived quantities 
  R[1:D, 1:D] <- t(U[1:D, 1:D]) %*% U[1:D, 1:D]
  
  for (d in 1:D) {
    prev_q[d] <- mean(iprobit(eta[1:N, d]))
    prev_q_w[d] <- sum(iprobit(eta[1:N, d]) * weights[1:N]) / sum(weights[1:N])   # updated to  weighted mean (marginalization)
  }
})

# Parellelizing -----------------------------------------------------------

# running chains in parallel -------------------------------   

run_chain <- function(chain_id, seeds, code, constants, data, inits_fun,
                      niter, nburnin, thin) {
  library(nimble)
  
  say <- function(...) {
    if (chain_id != 1) return(invisible())
    cat(format(Sys.time(), "%H:%M:%S"), "chain", chain_id, "-", ..., "\n")
    flush(stdout())
  }
  set.seed(seeds[chain_id])
  
  say("building model")
  model <- nimbleModel(code, constants = constants,
                       data = data, inits = inits_fun())
  conf <- configureMCMC(model, useConjugacy = FALSE,
                        monitors = c("mu", "alpha", "beta", "sigma_phi", "R", "prev_q_w"))
  
  mcmc <- buildMCMC(conf)
  
  say("compiling")
  Cmod  <- compileNimble(model)
  Cmcmc <- compileNimble(mcmc, project = model)
  
  say("MCMC started")
  t_start <- Sys.time()
  out <- runMCMC(Cmcmc, niter = niter, nburnin = nburnin, thin = thin,
                 inits = inits_fun, samplesAsCodaMCMC = TRUE)
  attr(out, "chain_time") <- Sys.time() - t_start
  say("MCMC done in", round(as.numeric(attr(out, "chain_time"), units = "mins"), 1), "min")
  out
}                  

# Run model in parallel ------------------------------------------

inits_fun <- function() list(
  mu        = rnorm(1, 0, 0.2),
  alpha     = qnorm(colMeans(Y, na.rm = TRUE)) + rnorm(D, 0, 0.1),
  #beta = matrix(rnorm(D * P, 0, 0.1), D, P),
  beta      = rnorm(P, 0, 0.1),
  sigma_phi = 0.5,
  U         = { lam <- runif(1, 0.5, 1); unname(chol(lam * R_tet + (1 - lam) * diag(D))) },   # Starting values shrunk by a random amount per chain
  z         = ifelse(is.na(Y), -0.5, ifelse(Y == 1, 0.5, -0.5)),
  y         = ifelse(is.na(Y), 0, NA)
)

n_chains <- 7                                                         

mcmc_settings <- list(niter = 35000, nburnin = 5000, thin = 10)       
chain_seeds <- 20011123 + seq_len(n_chains)                           

cl <- makeCluster(n_chains, outfile = "chain_progress.log")
clusterExport(cl, c("Y", "R_tet", "D", "P"))                          # supply each worker with the data

t_run_start <- Sys.time()                                             #  wall time for build + compile + MCMC, all chains

chain_list <- parLapply(cl, seq_len(n_chains), run_chain,             
                        seeds = chain_seeds, code = nimble_model_single_beta,     
                        constants = nimble_constants, data = nimble_data,   
                        inits_fun = inits_fun,    
                        niter = mcmc_settings$niter,                  
                        nburnin = mcmc_settings$nburnin,              
                        thin = mcmc_settings$thin)     

run_time <- Sys.time() - t_run_start                                 
stopCluster(cl)                                                
print(run_time)                                                       

samples <- do.call(mcmc.list, chain_list)                             

attr(samples, "beta_names") <- beta_names       

summary(samples)

draws <- as.matrix(samples)   # stack all chains: draws x parameters

write_rds(draws, "full_model_posterior_draws.rds")

# Model diagnostics -------------------------------------------------------

MCMCtrace(samples, params = "mu", pdf = F)

MCMCsummary(samples, params = "beta")

