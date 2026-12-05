################################################################################
########    DICK-LOWE WEIGHTING EM AND IMPUTEM EM FOR BIG GRANDPAPA RUN ########
################################################################################

# Choose the model ------------------------------------------------------------

# model_type <- "edu_by_question"     # education effects vary by question
 model_type <- "all_shared"        # all covariate effects shared across questions

# Packages ----------------------------------------------------------------

library(nimble)
library(tidyverse)
library(psych)
library(MCMCvis)
library(coda)
library(parallel) 
library(mvtnorm)  

# Read in data ------------------------------------------------------------

setwd("C:/Users/samul/OneDrive/Desktop/676 - Final Project")

set.seed(20011123)

mozambique <- readRDS("mozambique.rds") %>%
  filter(year == 2015 & heardHIVAIDS == "yes") %>%
  filter(!if_all(c(vendor, teacher, family_care, family_secret), is.na))


# Prep data for model -----------------------------------------------------

X <- model.matrix(~ ageCat5Y + residenceType + sex + wealth + education, mozambique)[,-1]  #Cleave off intercept
X <- X[, colSums(X) > 0, drop = FALSE]     # drop all-zero dummy columns (empty age levels 60-64, 65+)
edu_cols   <- startsWith(colnames(X), "education")
beta_names <- colnames(X)[!edu_cols]       # beta[k] corresponds to beta_names[k] (age, residence, sex, wealth)
edu_names  <- colnames(X)[edu_cols]        # education levels, for beta_edu
X_shift    <- colMeans(X)                  # column means, used for centring and for alpha_ref
Xc <- sweep(X[, !edu_cols, drop = FALSE], 2, X_shift[!edu_cols])   # centred age, residence, sex, wealth
Xe <- sweep(X[,  edu_cols, drop = FALSE], 2, X_shift[edu_cols])    # centred education
items <- c("vendor", "teacher", "family_care", "family_secret")   # item order = columns of Y
Y <- as.matrix(mozambique[, items])        # model.matrix() would silently drop rows with NA
storage.mode(Y) <- "double"                # numeric 0/1/NA matrix
obs <- 1 * !is.na(Y)                       # 1 = item observed, 0 = missing (MAR)
stopifnot(nrow(Y) == nrow(X))              # rows of Y and X still match
stopifnot(all(rowSums(obs) > 0))           # no respondent is missing all 4 items
round(100 * colMeans(is.na(Y)), 1)         # % missing per item
R_tet <- psych::tetrachoric(Y)$rho         # observed tetrachoric correlations (pairwise complete), kept for the U inits
round(R_tet, 2)                            # print them; compare with R
stopifnot(min(eigen(R_tet)$values) > 0)    # must be positive definite for chol() in the inits
weights <- mozambique$surveyWgt_ind

N  <- nrow(mozambique)
D  <- ncol(Y)
Pc <- ncol(Xc)
Pe <- ncol(Xe)

nimble_constants <- list(N = N, D = D, Pc = Pc, Pe = Pe)
nimble_data      <- list(y = Y, Xc = Xc, Xe = Xe, weights = weights)


# Write NIMBLE models ------------------------------------------------------
# (a missing y[i, d] simply leaves z[i, d] unconstrained)
# Note: the likelihood is unweighted; weights enter only the derived prev_q_w.

# Education effects vary by question
nimble_model_edu <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                 # intercept (probit scale), average respondent
  sigma_phi ~ T(dt(0, 1, 1), 0, )        # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D) # LKJ(2); U is the UPPER Cholesky factor of R
  
  beta_mean[1:Pc]  <- rep(0, Pc)
  beta_cov[1:Pc, 1:Pc] <- diag(Pc)
  beta[1:Pc] ~ dmnorm(beta_mean[1:Pc], cov = beta_cov[1:Pc, 1:Pc])   # Independent zero mean, sd=1 normals, inside a multivariate to run better
  
  edu_mean[1:Pe] <- rep(0, Pe)
  edu_cov[1:Pe, 1:Pe] <- diag(Pe)
  beta_edu_bar[1:Pe] ~ dmnorm(edu_mean[1:Pe], cov = edu_cov[1:Pe, 1:Pe])   # mean education effect across questions
  sigma_edu ~ T(dnorm(0, sd = 1), 0, )                                     # SD of education effects across questions, half-normal(0, 1)
  beta_edu_cov[1:Pe, 1:Pe] <- sigma_edu^2 * diag(Pe)
  for (d in 1:D) {
    beta_edu[d, 1:Pe] ~ dmnorm(beta_edu_bar[1:Pe], cov = beta_edu_cov[1:Pe, 1:Pe])   # question d's education effects
  }
  
  alpha_mean[1:D] <- rep(mu, D)
  alpha_cov[1:D, 1:D] <- sigma_phi^2 * diag(D)
  alpha[1:D] ~ dmnorm(alpha_mean[1:D], cov = alpha_cov[1:D, 1:D]) #Prior for question specific intercept
  
  # Likelihood: latent z, observed y = 1 if z > 0
  for (i in 1:N) {
    Xb[i] <- inprod(Xc[i, 1:Pc], beta[1:Pc])       # person i's shared covariate effect
    for (d in 1:D) {
      eta[i, d] <- alpha[d] + Xb[i] + inprod(Xe[i, 1:Pe], beta_edu[d, 1:Pe])   # plus question-specific education effect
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
    prev_q_w[d] <- sum(iprobit(eta[1:N, d]) * weights[1:N]) / sum(weights[1:N])   # weighted mean (marginalization)
  }
})

# All covariate effects shared across questions
nimble_model_shared <- nimbleCode({
  
  # Priors
  mu ~ dnorm(0, sd = 1)                 # intercept (probit scale), average respondent
  sigma_phi ~ T(dt(0, 1, 1), 0, )        # SD of question effects, half-Cauchy(0, 1)
  U[1:D, 1:D] ~ dlkj_corr_cholesky(2, D) # LKJ(2); U is the UPPER Cholesky factor of R
  
  beta_mean[1:Pc]  <- rep(0, Pc)
  beta_cov[1:Pc, 1:Pc] <- diag(Pc)
  beta[1:Pc] ~ dmnorm(beta_mean[1:Pc], cov = beta_cov[1:Pc, 1:Pc])   # Independent zero mean, sd=1 normals, inside a multivariate to run better
  
  edu_mean[1:Pe] <- rep(0, Pe)
  edu_cov[1:Pe, 1:Pe] <- diag(Pe)
  beta_edu[1:Pe] ~ dmnorm(edu_mean[1:Pe], cov = edu_cov[1:Pe, 1:Pe])   # one education effect for all questions
  
  alpha_mean[1:D] <- rep(mu, D)
  alpha_cov[1:D, 1:D] <- sigma_phi^2 * diag(D)
  alpha[1:D] ~ dmnorm(alpha_mean[1:D], cov = alpha_cov[1:D, 1:D]) #Prior for question specific intercept
  
  # Likelihood: latent z, observed y = 1 if z > 0
  for (i in 1:N) {
    Xb[i] <- inprod(Xc[i, 1:Pc], beta[1:Pc]) + inprod(Xe[i, 1:Pe], beta_edu[1:Pe])   # person i's covariate effect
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
    prev_q_w[d] <- sum(iprobit(eta[1:N, d]) * weights[1:N]) / sum(weights[1:N])   # weighted mean (marginalization)
  }
})

# Model-specific pieces
if (model_type == "edu_by_question") {
  nimble_model <- nimble_model_edu
  edu_nodes    <- c("beta_edu", "beta_edu_bar", "sigma_edu")
} else {
  nimble_model <- nimble_model_shared
  edu_nodes    <- "beta_edu"
}
sampled_nodes <- c("sigma_phi", "U", "mu", "alpha", "beta", edu_nodes)   # z and y are left to the custom sampler
monitors      <- c("mu", "alpha", "beta", edu_nodes, "prev_q", "sigma_phi", "R", "prev_q_w")


# Initial values (each worker calls this after setting its own seed) ----------

inits_fun <- function() {
  inits <- list(
    mu        = rnorm(1, 0, 0.2),
    alpha     = qnorm(colMeans(Y, na.rm = TRUE)) + rnorm(D, 0, 0.1),
    beta      = rnorm(Pc, 0, 0.1),
    sigma_phi = 0.5,
    U         = { lam <- runif(1, 0.5, 1); unname(chol(lam * R_tet + (1 - lam) * diag(D))) },   # start near the observed correlations (shrunk by a random amount per chain)
    z         = ifelse(is.na(Y), 0, ifelse(Y == 1, 0.5, -0.5)),          # missing items start at 0
    y         = ifelse(is.na(Y), 0, NA))                                   # start values for missing y (0 matches z = 0)
  if (model_type == "edu_by_question") {
    inits$beta_edu_bar <- rnorm(Pe, 0, 0.1)
    inits$sigma_edu    <- 0.3
    inits$beta_edu     <- matrix(rnorm(D * Pe, 0, 0.1), D, Pe)
  } else {
    inits$beta_edu     <- rnorm(Pe, 0, 0.1)
  }
  inits
}


# One chain, run start to finish inside a worker -------------------------------   # running chains in parallel
# Each worker is a separate R session, so it must load nimble, define the custom
# sampler, build and compile its own copy of the model, then run one chain.

run_chain <- function(chain_id, seeds, code, constants, data, inits_fun, nodes, monitors,
                      N, D, obs, niter, nburnin, thin) {
  library(nimble)
  set.seed(seeds[chain_id])                                                       # different, reproducible seed per chain
  
  # Gibbs sampler for z (Albert & Chib)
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
              model$y[i, d] <<- 1
            } else {
              model$y[i, d] <<- 0
            }
          } else if (model$y[i, d] == 1) {          # z > 0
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
  
  conf <- configureMCMC(model, nodes = nodes, monitors = monitors)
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


# Run model (7 chains in parallel) ------------------------------------------

n_chains <- 7                                                         # 7 chains on 7 of the 8 physical cores (one left free)
detectCores(logical = FALSE)                                          # n physical cores (must have n_chains worth)

mcmc_settings <- list(niter = 65000, nburnin = 5000, thin = 15)       # (65,000 - 5,000) / 15 = 4,000 draws per chain, 28,000 in total; about 2 hours

chain_seeds <- 20011123 + seq_len(n_chains)

cl <- makeCluster(n_chains, outfile = "nimble_chains_log.txt")        # one worker per chain; progress bars and errors go to this file
clusterExport(cl, c("Y", "R_tet", "D", "Pc", "Pe", "model_type"))     # objects inits_fun() needs inside each worker

t_run_start <- Sys.time()                                             # wall time for build + compile + MCMC, all chains
chain_list <- parLapply(cl, seq_len(n_chains), run_chain,
                        seeds = chain_seeds, code = nimble_model,
                        constants = nimble_constants, data = nimble_data,
                        inits_fun = inits_fun, nodes = sampled_nodes, monitors = monitors,
                        N = N, D = D, obs = obs,
                        niter = mcmc_settings$niter,
                        nburnin = mcmc_settings$nburnin,
                        thin = mcmc_settings$thin)
run_time <- Sys.time() - t_run_start
stopCluster(cl)                                                       # close the workers
print(run_time)

samples <- do.call(mcmc.list, chain_list)                             # combine the 7 chains into one mcmc.list

attr(samples, "run_time") <- list(total = run_time,                   # wall time, plus each chain's MCMC time
                                  per_chain_mcmc = sapply(chain_list, function(ch) as.numeric(attr(ch, "chain_time"), units = "mins")),
                                  settings = mcmc_settings,
                                  finished = Sys.time())
attr(samples, "beta_names") <- beta_names
attr(samples, "edu_names")  <- edu_names
attr(samples, "items")      <- items

file_tag <- paste0("full_model_", model_type)                         # e.g. full_model_edu_by_question, full_model_all_shared
write_rds(samples, paste0(file_tag, "_samples_mcmclist.rds"))         # keeps the chains separate (and the run_time attribute)
draws <- as.matrix(samples)                                           # stack all chains: draws x parameters
write_rds(draws, paste0(file_tag, "_posterior_draws.rds"))

summary(samples)


# Model diagnostics -------------------------------------------------------

MCMCtrace(samples, params = c("mu", "alpha", "beta", edu_nodes),      # trace plots to a PDF named after the model
          pdf = TRUE, open_pdf = FALSE, filename = paste0(file_tag, "_trace"))

MCMCsummary(samples, params = c("mu", "sigma_phi", "alpha"))   # Rhat and n.eff for the slowest-mixing parameters

MCMCsummary(samples, params = "R")   # diagonal R[d, d] = 1, so its Rhat shows NaN; read the 6 off-diagonals

all_summary <- MCMCsummary(samples)                                   # flag anything with Rhat > 1.05 or n.eff < 400
all_summary <- all_summary[!rownames(all_summary) %in% paste0("R[", 1:D, ", ", 1:D, "]"), ]
flagged     <- all_summary[which(all_summary$Rhat > 1.05 | all_summary$n.eff < 400), ]
if (nrow(flagged) == 0) message("All parameters: Rhat <= 1.05 and n.eff >= 400") else flagged


# Results -------------------------------------------------------------------

beta_summary <- MCMCsummary(samples, params = "beta")
beta_summary$covariate <- beta_names[as.integer(str_extract(rownames(beta_summary), "\\d+"))]
beta_summary

beta_edu_summary <- MCMCsummary(samples, params = "beta_edu")
if (model_type == "edu_by_question") {
  edu_idx <- str_match(rownames(beta_edu_summary), "beta_edu\\[(\\d+), (\\d+)\\]")
  beta_edu_summary$item      <- items[as.integer(edu_idx[, 2])]
  beta_edu_summary$education <- edu_names[as.integer(edu_idx[, 3])]
  beta_edu_bar_summary <- MCMCsummary(samples, params = "beta_edu_bar")
  beta_edu_bar_summary$education <- edu_names[as.integer(str_extract(rownames(beta_edu_bar_summary), "\\d+"))]
  print(beta_edu_bar_summary)                                         # mean education effect across questions
  print(MCMCsummary(samples, params = "sigma_edu"))                   # near 0 = education acts the same on every question
} else {
  beta_edu_summary$education <- edu_names[as.integer(str_extract(rownames(beta_edu_summary), "\\d+"))]
}
beta_edu_summary

# Intercepts: alpha = average respondent (centred model); alpha_ref = reference group
# (age 15-19, urban, female, poorest, no education)
alpha_summary <- MCMCsummary(samples, params = "alpha")
rownames(alpha_summary) <- items
alpha_summary

edu_pars <- function(d) {                                             # names of question d's education effects
  if (model_type == "edu_by_question") sprintf("beta_edu[%d, %d]", d, seq_len(Pe)) else paste0("beta_edu[", seq_len(Pe), "]")
}
alpha_ref_draws <- sapply(seq_len(D), function(d)
  draws[, paste0("alpha[", d, "]")] -
    drop(draws[, paste0("beta[", seq_len(Pc), "]"), drop = FALSE] %*% X_shift[!edu_cols]) -
    drop(draws[, edu_pars(d), drop = FALSE] %*% X_shift[edu_cols]))
colnames(alpha_ref_draws) <- items
alpha_ref_summary <- t(apply(alpha_ref_draws, 2, function(x)
  c(mean = mean(x), sd = sd(x), quantile(x, c(0.025, 0.5, 0.975)))))
alpha_ref_summary

write_rds(list(flagged = flagged, beta = beta_summary, beta_edu = beta_edu_summary,
               alpha = alpha_summary, alpha_ref = alpha_ref_summary),
          paste0(file_tag, "_results.rds"))


# WAIC ------------------------------------------------------------------------
# NIMBLE's built-in WAIC would use p(y | z), which is just 0 or 1 here, so WAIC is
# computed from p(y_i | eta_i, R): the probability of respondent i's whole answer
# pattern with z integrated out (a multivariate normal probability; missing items are
# simply left out). Respondents with the same covariates and the same answers share
# that probability, so it is computed once per such group and weighted by group size.
# Uses an evenly spaced subset of the posterior draws (n_waic_draws), split over 7 cores.

n_waic_draws <- 500                                                   # 500 is plenty for WAIC; time scales with this number

y_code   <- ifelse(is.na(Y), 9, Y)
cell_key <- paste(apply(X, 1, paste, collapse = ""), apply(y_code, 1, paste, collapse = ""))
cells    <- unique(cell_key)                                          # unique (covariates, answers) groups
first    <- match(cells, cell_key)
n_cell   <- tabulate(match(cell_key, cells), nbins = length(cells))   # respondents per group
Xc_cell  <- Xc[first, , drop = FALSE]
Xe_cell  <- Xe[first, , drop = FALSE]
Y_cell   <- Y[first, , drop = FALSE]
obs_idx  <- lapply(seq_along(cells), function(c) which(!is.na(Y_cell[c, ])))                  # answered items
sgn      <- lapply(seq_along(cells), function(c) ifelse(Y_cell[c, obs_idx[[c]]] == 1, 1, -1))  # +1 = yes, -1 = no
draws_waic <- draws[round(seq(1, nrow(draws), length.out = n_waic_draws)), ]

waic_loglik <- function(rows) {                                       # log p(answers | parameters), draws x groups
  library(mvtnorm)
  R_names <- paste0("R[", rep(1:D, D), ", ", rep(1:D, each = D), "]")
  t(sapply(rows, function(r) {
    dr  <- draws_waic[r, ]
    R_r <- matrix(dr[R_names], D, D)
    xb  <- drop(Xc_cell %*% dr[paste0("beta[", 1:Pc, "]")])
    eb  <- if (model_type == "edu_by_question") {
      Xe_cell %*% t(matrix(dr[sprintf("beta_edu[%d, %d]", rep(1:D, Pe), rep(1:Pe, each = D))], D, Pe))
    } else {
      matrix(drop(Xe_cell %*% dr[paste0("beta_edu[", 1:Pe, "]")]), nrow(Xe_cell), D)
    }
    eta <- sweep(eb + xb, 2, dr[paste0("alpha[", 1:D, "]")], "+")
    vapply(seq_along(obs_idx), function(c) {
      o <- obs_idx[[c]]; s <- sgn[[c]]
      if (length(o) == 1) return(pnorm(s * eta[c, o], log.p = TRUE))
      p <- if (length(o) <= 3) {                                     # 2-3 answered items: exact and fast
        pmvnorm(upper = s * eta[c, o], corr = R_r[o, o] * outer(s, s), algorithm = TVPACK())
      } else {                                                        # 4 items: accurate to 0.1% of the probability
        pmvnorm(upper = s * eta[c, o], corr = R_r[o, o] * outer(s, s),
                algorithm = GenzBretz(maxpts = 25000, abseps = 1e-6, releps = 1e-3))
      }
      log(max(as.numeric(p), 1e-300))
    }, numeric(1))
  }))
}

length(cells)                                                         # number of unique groups
system.time(waic_test <- waic_loglik(1:3))                            # timing check on 3 draws, in this session
# expected total: (seconds above / 3) x n_waic_draws / 7 cores

t_waic <- Sys.time()
cl <- makeCluster(n_chains)
clusterExport(cl, c("draws_waic", "Xc_cell", "Xe_cell", "obs_idx", "sgn", "D", "Pc", "Pe", "model_type"))
clusterSetRNGStream(cl, 20011123)                                     # pmvnorm is slightly random; this makes it reproducible
chunks <- split(seq_len(nrow(draws_waic)), cut(seq_len(nrow(draws_waic)), n_chains, labels = FALSE))
ll <- do.call(rbind, parLapply(cl, chunks, waic_loglik))
stopCluster(cl)
print(Sys.time() - t_waic)

lse_mean  <- function(x) { m <- max(x); m + log(mean(exp(x - m))) }  # log(mean(exp(x))), computed stably
lppd_cell <- apply(ll, 2, lse_mean)
pwaic_cell <- apply(ll, 2, var)
waic_cell <- -2 * (lppd_cell - pwaic_cell)                            # WAIC contribution of one respondent in each group
waic      <- sum(n_cell * waic_cell)
waic_se   <- sqrt(N * (sum(n_cell * waic_cell^2) / N - (waic / N)^2))
waic_out  <- list(model_type = model_type, waic = waic, se = waic_se,
                  lppd = sum(n_cell * lppd_cell), p_waic = sum(n_cell * pwaic_cell),
                  waic_cell = waic_cell, n_cell = n_cell, cells = cells)
waic_out[c("waic", "se", "lppd", "p_waic")]                           # p_waic should be roughly the number of parameters
write_rds(waic_out, paste0(file_tag, "_waic.rds"))


# Compare the two models (run once both versions have been fitted) ------------
# Lower WAIC = better expected fit to new data. A difference larger than about
# 2 x its SE is usually treated as meaningful.

 w_edu    <- readRDS("full_model_edu_by_question_waic.rds")
 w_shared <- readRDS("full_model_all_shared_waic.rds")
 stopifnot(identical(w_edu$cells, w_shared$cells))                  # same respondents and groups
 diff_cell <- w_edu$waic_cell - w_shared$waic_cell
 n         <- w_edu$n_cell
 d_waic    <- sum(n * diff_cell)                                     # negative favours edu_by_question
 se_diff   <- sqrt(sum(n) * (sum(n * diff_cell^2) / sum(n) - (d_waic / sum(n))^2))
 c(WAIC_edu_by_question = w_edu$waic, WAIC_all_shared = w_shared$waic,
   difference = d_waic, se_difference = se_diff)