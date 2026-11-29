
# Packages ----------------------------------------------------------------

library(nimble)
library(tidyverse)
library(psych)
library(MCMCvis)

# Read in data ------------------------------------------------------------

setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe/Data")

mozambique <- readRDS("mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes") %>% 
  drop_na(family_care, teacher, vendor, family_secret) ##Case complete for now

# Prep data for model -----------------------------------------------------

X <- model.matrix(~ ageCat5Y + residenceType + sex + wealth + education, mozambique)[,-1]  #Cleave off intercept
Y <- model.matrix(~ vendor + teacher + family_care + family_secret, mozambique)[,-1]

N <- nrow(mozambique)
D <- ncol(Y)
P <- ncol(X)

nimble_constants <- list(N = N, D = D, P = P)
nimble_data      <- list(y = Y, X = X)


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
    phi_q[d] <- alpha[d] - mu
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
                      monitors = c("mu", "alpha", "beta", "phi_q", "sigma_phi", "R"))
conf$addSampler(target = "z", type = sampler_mvprobit_z,
                control = list(N = N, D = D))

mcmc  <- buildMCMC(conf)
Cmod  <- compileNimble(model)
Cmcmc <- compileNimble(mcmc, project = model)

samples <- runMCMC(Cmcmc, niter = 3000, nburnin = 1000, nchains = 4,
                   inits = inits_fun, samplesAsCodaMCMC = TRUE)
summary(samples)

draws <- as.matrix(samples)   # stack all chains: draws x parameters

write_rds(draws, "full_model_posterior_draws.rds")

# Model diagnostics -------------------------------------------------------

MCMCtrace(samples, params = "mu")

MCMCsummary(samples, params = "R")

# Output and visualizations -----------------------------------------------

### Plot function ###
plot_posterior <- function(m, x_lab, title, scale = 1, sort = FALSE, colour_by_item = FALSE,
                           ref = NULL) {
  meds <- apply(m, 2, median)
  lev  <- if (sort) colnames(m)[order(meds)] else colnames(m)
  q    <- factor(colnames(m), levels = lev)
  item <- sub(" \\|.*", "", colnames(m))                        # text before "|"
  df   <- data.frame(quantity = rep(q, each = nrow(m)), item = rep(item, each = nrow(m)),
                     value = scale * as.vector(m))
  med  <- data.frame(quantity = q, value = scale * meds)
  
  dens <- if (colour_by_item) {
    list(geom_density(aes(y = after_stat(scaled), fill = item, colour = item),
                      alpha = 0.35, show.legend = FALSE),
         scale_fill_manual(values = item_colours), scale_colour_manual(values = item_colours))
  } else {
    geom_density(aes(y = after_stat(scaled)), fill = "#0072B2", colour = "#0072B2", alpha = 0.35)
  }
  
  ref_layers <- if (!is.null(ref)) {
    rdens <- data.frame(quantity = rep(q, each = nrow(ref)), item = rep(item, each = nrow(ref)),
                        value = scale * as.vector(ref[, item]))
    geom_density(data = rdens, aes(x = value, y = after_stat(scaled), colour = item, fill = item),
                 alpha = 0.1, linetype = "dotted", linewidth = 0.7, trim = TRUE, show.legend = FALSE)
  }
  
  ggplot(df, aes(x = value)) +
    dens +
    ref_layers +
    geom_vline(data = med, aes(xintercept = value), linetype = "dashed") +
    facet_grid(quantity ~ ., scales = "free_y", switch = "y") +
    labs(title = title, subtitle = "Posterior distributions; dashed line = posterior median",
         x = x_lab, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(strip.text.y.left = element_text(angle = 0, hjust = 1),
          strip.placement    = "outside",
          axis.text.y        = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank())
}

data_order    <- c("Vendor", "Teacher", "Family care", "Family secret")    # column 1, 2, 3 of Y (the order the model saw)
pairs <- which(lower.tri(diag(D)), arr.ind = TRUE)
r_cols <- sprintf("R[%d, %d]", pairs[, 1], pairs[, 2])
estimated_corr   <- draws[, r_cols, drop = FALSE]
colnames(estimated_corr) <- paste(data_order[pairs[, 1]], "&", data_order[pairs[, 2]])

#Observed correlations
tetra_corr <- psych::tetrachoric(mozambique %>% 
                                   drop_na(family_care, teacher, vendor, family_secret) %>% 
                                   select(all_of(c("vendor", "teacher",
                                                                "family_care", "family_secret"))))$rho
observed_corrs <- data.frame(
  parameter = colnames(estimated_corr),
  value     = tetra_corr[pairs],
  quantity = factor(colnames(estimated_corr), levels = colnames(estimated_corr))
)

observed_corrs$y <- mapply(function(draws, x) {
  d <- density(draws)                                  # same default bandwidth as geom_density
  approx(d$x, d$y / max(d$y), xout = x, yleft = 0, yright = 0)$y
}, as.data.frame(estimated_corr), observed_corrs$value)

### Plot

plot_posterior(estimated_corr, x_lab = "Latent correlation",
               title = "Correlation between stigma items") +
  geom_point(data = observed_corrs, aes(x = value, y = y),
             inherit.aes = FALSE, shape = 4, size = 3, stroke = 1.2, colour = "red")