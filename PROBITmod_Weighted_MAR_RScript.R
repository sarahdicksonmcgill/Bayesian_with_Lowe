################################################################################
########    DICK-LOWE WEIGHTING EM AND IMPUTEM EM FOR BIG PAPA RUN      ########
################################################################################

# Packages ----------------------------------------------------------------

library(nimble)
library(tidyverse)
library(psych)
library(MCMCvis)
library(coda)
library(parallel) # base R package for running chains on separate cores

# Read in data ------------------------------------------------------------

setwd("C:/Users/samul/OneDrive/Desktop/676 - Final Project") 

set.seed(20011123)

mozambique <- readRDS("mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes") %>% 
  filter(!if_all(c(vendor, teacher, family_care, family_secret), is.na)) 

# Prep data for model -----------------------------------------------------

X <- model.matrix(~ ageCat5Y + residenceType + sex + wealth + education, mozambique)[,-1]  #Cleave off intercept
X <- X[, colSums(X) > 0, drop = FALSE]     # drop all-zero dummy columns (empty age levels 60-64, 65+)
beta_names <- colnames(X)                  # beta[k] corresponds to beta_names[k]
items <- c("vendor", "teacher", "family_care", "family_secret")   # item order = columns of Y
Y <- as.matrix(mozambique[, items])        # model.matrix() would silently drop rows with NA
storage.mode(Y) <- "double"                # numeric 0/1/NA matrix
obs <- 1 * !is.na(Y)                       # 1 = item observed, 0 = missing (MAR)
stopifnot(nrow(Y) == nrow(X))              # rows of Y and X still match
stopifnot(all(rowSums(obs) > 0))           # no respondent is missing all 4 items
round(100 * colMeans(is.na(Y)), 1)         # % missing per item in the subsample
R_tet <- psych::tetrachoric(Y)$rho         # observed tetrachoric correlations (pairwise complete), kept for the U inits
round(R_tet, 2)                            # print them; compare with R
stopifnot(min(eigen(R_tet)$values) > 0)    # must be positive definite for chol() in the inits
weights <- mozambique$surveyWgt_ind

N <- nrow(mozambique)
D <- ncol(Y)
P <- ncol(X)                              

nimble_constants <- list(N = N, D = D, P = P)
nimble_data      <- list(y = Y, X = X, weights = weights)   


# Write NIMBLE model ------------------------------------------------------
# (a missing y[i, d] simply leaves z[i, d] unconstrained)
# Note: the likelihood is unweighted; weights enter only the derived prev_q_w.  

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

nimble_model_variable_beta <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                 # intercept (probit scale), reference group
  sigma_phi ~ T(dt(0, 1, 1), 0, )        # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D) # LKJ(2); U is the UPPER Cholesky factor of R
  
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
  
  # Derived quantities 
  R[1:D, 1:D] <- t(U[1:D, 1:D]) %*% U[1:D, 1:D]
  
  for (d in 1:D) {
    prev_q[d] <- mean(iprobit(eta[1:N, d]))
    prev_q_w[d] <- sum(iprobit(eta[1:N, d]) * weights[1:N]) / sum(weights[1:N])   # updated to  weighted mean (marginalization)
  }
})


# Initial values (each worker calls this after setting its own seed) ----------   

inits_fun <- function() list(
  mu        = rnorm(1, 0, 0.2),
  alpha     = qnorm(colMeans(Y, na.rm = TRUE)) + rnorm(D, 0, 0.1),     
  #beta      = rnorm(P, 0, 0.1),
  beta = matrix(rnorm(D * P, 0, 0.1), D, P),
  sigma_phi = 0.5,
  U         = { lam <- runif(1, 0.5, 1); unname(chol(lam * R_tet + (1 - lam) * diag(D))) },   # start near the observed correlations (shrunk by a random amount per chain)
  z         = ifelse(is.na(Y), 0, ifelse(Y == 1, 0.5, -0.5)),          # missing items start at 0
  y         = ifelse(is.na(Y), 0, NA))                                   # start values for missing y (0 matches z = 0)


# One chain, run start to finish inside a worker -------------------------------   # running chains in parallel
# Each worker is a separate R session, so it must load nimble, define the custom
# sampler, build and compile its own copy of the model, then run one chain.        

run_chain <- function(chain_id, seeds, code, constants, data, inits_fun,          
                      N, D, obs, niter, nburnin, thin) {                          
  library(nimble)                                                                 
  set.seed(seeds[chain_id])                                                       # different, reproducible seed per chain
  
  # Gibbs sampler for z (Albert & Chib)                                           # same code as before, now defined inside the worker
  # Draws each z[i, d] from its univariate truncated normal given the other items.
  # Missing items: z[i, d] is drawn from the untruncated conditional normal (MAR),   
  # and the imputed y[i, d] is set to match it.                                      
  sampler_mvprobit_z <- nimbleFunction(
    name = "sampler_mvprobit_z",
    contains = sampler_BASE,
    setup = function(model, mvSaved, target, control) {
      N <- control$N
      D <- control$D
      obs <- control$obs                          # 1 = observed, 0 = missing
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
          if (obs[i, d] == 0) {                     # missing item -> no truncation (MAR)
            model$z[i, d] <<- rnorm(1, m, s)        # draw from the full conditional normal
            if (model$z[i, d] > 0) {                # keep the imputed y consistent with z
              model$y[i, d] <<- 1                   # NEW
            } else {                                # NEW
              model$y[i, d] <<- 0                   # NEW
            }                                       # NEW
          } else if (model$y[i, d] == 1) {          # CHANGED: "if" -> "else if"; z > 0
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
  
  model <- nimbleModel(code, constants = constants, data = data, inits = inits_fun())   
  
  conf <- configureMCMC(model, nodes = c("sigma_phi", "U", "mu", "alpha", "beta"),      
                        monitors = c("mu", "alpha", "beta", "prev_q", "sigma_phi", "R", "prev_q_w"))
  conf$addSampler(target = "z", type = sampler_mvprobit_z,                              
                  control = list(N = N, D = D, obs = obs))   # pass the missingness indicator
  conf$addSampler(target = "U[1:4, 1:4]", type = "RW_block_lkj_corr_cholesky")        #second U update per iteration (needed for appropriate imputation with custom sampler)
  
  mcmc  <- buildMCMC(conf)                                                              
  Cmod  <- compileNimble(model)                                                        
  Cmcmc <- compileNimble(mcmc, project = model)                                         
  
  t_start <- Sys.time()                                                                 # time this chain's MCMC
  out <- runMCMC(Cmcmc, niter = niter, nburnin = nburnin, thin = thin, nchains = 1,     # one chain per worker
                 samplesAsCodaMCMC = TRUE)
  attr(out, "chain_time") <- Sys.time() - t_start                                     
  out                                                                                   
}                                                                                       


# Run model (7 chains in parallel) ------------------------------------------   # CHANGED v5
# REMOVED v5: the single-session build/compile/runMCMC block (now inside run_chain())

n_chains <- 7                                                         # 7 chains on 7 of the 8 physical cores (one left free)
detectCores(logical = FALSE)                                          # n physical cores (must have n_chains worth)

mcmc_settings <- list(niter = 35000, nburnin = 5000, thin = 10)       # full run; (35,000 - 5,000) / 10 = 3,000 draws per chain, 21,000 in total

chain_seeds <- 20011123 + seq_len(n_chains)                           

cl <- makeCluster(n_chains, outfile = "nimble_chains_log.txt")        # one worker per chain (7); progress bars and errors go to this file
clusterExport(cl, c("Y", "R_tet", "D", "P"))                          # objects inits_fun() needs inside each worker

t_run_start <- Sys.time()                                             #  wall time for build + compile + MCMC, all chains
chain_list <- parLapply(cl, seq_len(n_chains), run_chain,             
                        seeds = chain_seeds, code = nimble_model,     
                        constants = nimble_constants, data = nimble_data,   
                        inits_fun = inits_fun, N = N, D = D, obs = obs,     
                        niter = mcmc_settings$niter,                  
                        nburnin = mcmc_settings$nburnin,              
                        thin = mcmc_settings$thin)                    
run_time <- Sys.time() - t_run_start                                 
stopCluster(cl)                                                       # close the workers
print(run_time)                                                       

samples <- do.call(mcmc.list, chain_list)                             # combine the 4 chains into one mcmc.list

attr(samples, "run_time") <- list(total = run_time,                   # wall time, plus each chain's MCMC time
                                  per_chain_mcmc = sapply(chain_list, function(ch) as.numeric(attr(ch, "chain_time"), units = "mins")),
                                  settings = mcmc_settings,
                                  finished = Sys.time())
attr(samples, "beta_names") <- beta_names                   
summary(samples)

draws <- as.matrix(samples)   # stack all chains: draws x parameters

write_rds(draws, "full_model_posterior_draws.rds")
write_rds(samples, "full_model_samples_mcmclist.rds")       #  keeps the chains separate (and the run_time attribute)

# Model diagnostics -------------------------------------------------------

MCMCtrace(samples, params = "mu")

MCMCsummary(samples, params = c("mu", "sigma_phi", "alpha"))   # Rhat and n.eff for the slowest-mixing parameters

MCMCsummary(samples, params = "R")   # diagonal R[d, d] = 1, so its Rhat shows NaN; read the 6 off-diagonals

beta_summary <- MCMCsummary(samples, params = "beta")                                            
beta_summary$covariate <- beta_names[as.integer(str_extract(rownames(beta_summary), "\\d+"))]    
beta_summary                                                                                     