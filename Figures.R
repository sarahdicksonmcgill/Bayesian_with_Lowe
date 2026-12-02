#Data visualization


# Packages ----------------------------------------------------------------

library(tidyverse)
library(psych)
library(pbivnorm)
library(mvtnorm)
library(ggcorrplot)
library(patchwork)

# Read in data ------------------------------------------------------------

setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe")

mozambique_full <-  readRDS("Data/mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes")

mozambique <- mozambique_full %>% 
  drop_na(family_care, teacher, vendor, family_secret) ##Case complete for now

mozambique_2010_full <- readRDS("Data/mozambique.rds") %>% 
  filter(year == 2010 & heardHIVAIDS == "yes")
  
mozambique_2010 <- mozambique_2010_full %>% 
  drop_na(family_care, teacher, vendor, family_secret)

draws <- readRDS("Big Papa Run/full_model_posterior_draws.RDS")
data_order    <- c("Vendor", "Teacher", "Family care", "Family secret")
vars_order <- c("vendor", "family_care", "family_secret", "teacher")
D <- 4


# Correlations ------------------------------------------------------------

#Observed
nice <- c(vendor = "Vendor", teacher = "Teacher",
          family_care = "Family care", family_secret = "Family secret")

tetra_corr <- psych::tetrachoric(mozambique %>% select(all_of(vars)))$rho
dimnames(tetra_corr) <- list(nice[rownames(tetra_corr)], nice[colnames(tetra_corr)])

prior_corr <- ggcorrplot(tetra_corr[data_order, data_order], lab = T, title = "Observed (initial values)") +
  theme(legend.position = "none")

#Prior
prior_med <- diag(length(data_order))
dimnames(prior_med) <- list(data_order, data_order)

labs_df <- expand.grid(Var1 = factor(data_order, levels = data_order), Var2 = factor(data_order, levels = data_order))
labs_df$label <- ifelse(labs_df$Var1 == labs_df$Var2, "1", "0\n(−0.71, 0.71)")

lkj_prior_plot <- ggcorrplot(prior_med[data_order, data_order], title = "Prior: LKJ(2)") +
  geom_text(data = labs_df, aes(x = Var1, y = Var2, label = label), size = 3, inherit.aes = FALSE) +
  theme(legend.position = "none",
        axis.text.y = element_blank())

#Posterior
med <- apply(estimated_corr, 2, median)
prs <- strsplit(names(med), " & ")

post_corr <- diag(length(data_order))
dimnames(post_corr) <- list(data_order, data_order)
for (k in seq_along(med)) {
  a <- prs[[k]][1]; b <- prs[[k]][2]
  post_corr[a, b] <- post_corr[b, a] <- med[k]
}

posterior_corr <- ggcorrplot(post_corr[data_order, data_order], lab = TRUE, title = "Posterior: median estimates") +
  theme(legend.position = "none",
        axis.text.y = element_blank())

prior_corr + lkj_prior_plot + posterior_corr

# Plot 1: Posteriors -------------------------------------------------------------------

plot_posterior_simple <- function(m, x_lab, title, scale = 1, sort = FALSE, colour_by_item = FALSE,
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

pairs <- which(lower.tri(diag(D)), arr.ind = TRUE)
r_cols <- sprintf("R[%d, %d]", pairs[, 1], pairs[, 2])
estimated_corr   <- draws[, r_cols, drop = FALSE]
colnames(estimated_corr) <- paste(data_order[pairs[, 1]], "&", data_order[pairs[, 2]])


plot_posterior_simple(estimated_corr, x_lab = "Latent correlation",
               title = "Posterior estimates of latent correlation between stigma items",
               subtitle = "95% credible intervals")

prevs_w <- draws[, paste0("prev_q_w[", 1:D, "]"), drop = FALSE]
colnames(prevs_w) <- data_order

plot_posterior(prevs_w, x_lab = "Weighted prevalence of stigmatising response (%)",
               title = "Population prevalence of each stigma item",
               subtitle = "",
               scale = 100)

# Smart imputation --------------------------------------------------------

more_missing <- mozambique_2010_full %>% 
  mutate(across(vars_order,
                ~ replace(.x, sample(n(), round(0.3 * n())), NA)))

case_complete <- more_missing %>% 
  drop_na(family_care, teacher, vendor, family_secret) %>% 
  pivot_longer(c(vendor, teacher, family_care, family_secret),
               names_to = "item", values_to = "value") %>% 
  group_by(item) %>% 
  summarise(p = mean(value == 1),
            n = n()) %>% 
  mutate(se         = sqrt(p * (1 - p) / n),
         prevalence = round(100 * p, 1),
         lci        = round(100 * (p - 1.96 * se), 1),
         uci        = round(100 * (p + 1.96 * se), 1),
         method     = "Case complete") %>% 
  select(item, prevalence, lci, uci, method)

cc_prev <- setNames(case_complete$prevalence / 100, case_complete$item)   # named vector: vendor = 0.184, ...

impute_at_prev_dat <- more_missing %>% 
  mutate(missing = as.integer(if_any(c(family_care, teacher, vendor, family_secret), is.na)),
         vendor        = ifelse(is.na(vendor),        cc_prev["vendor"],        vendor),
         teacher       = ifelse(is.na(teacher),       cc_prev["teacher"],       teacher),
         family_care   = ifelse(is.na(family_care),   cc_prev["family_care"],   family_care),
         family_secret = ifelse(is.na(family_secret), cc_prev["family_secret"], family_secret))

impute_at_prev <- impute_at_prev_dat %>% 
  pivot_longer(c(vendor, teacher, family_care, family_secret),
               names_to = "item", values_to = "value") %>% 
  group_by(item) %>% 
  summarise(p = mean(value),
            n = n()) %>% 
  mutate(se         = sqrt(p * (1 - p) / n),
         prevalence = round(100 * p, 1),
         lci        = round(100 * (p - 1.96 * se), 1),
         uci        = round(100 * (p + 1.96 * se), 1),
         method     = "Impute at prevalence") %>% 
  select(item, prevalence, lci, uci, method)
  
one_if_any <- more_missing %>% 
  mutate(missing   = as.integer(if_any(c(family_care, teacher, vendor, family_secret), is.na)),
         any_other = as.integer(if_any(c(family_care, teacher, vendor, family_secret), ~ .x %in% 1)),
         across(c(vendor, teacher, family_care, family_secret),
                ~ ifelse(is.na(.x), any_other, .x)))

impute_one_if_any <- one_if_any %>% 
  pivot_longer(c(vendor, teacher, family_care, family_secret),
               names_to = "item", values_to = "value") %>% 
  group_by(item) %>% 
  summarise(p = mean(value == 1),
            n = n()) %>% 
  mutate(se         = sqrt(p * (1 - p) / n),
         prevalence = round(100 * p, 1),
         lci        = round(100 * (p - 1.96 * se), 1),
         uci        = round(100 * (p + 1.96 * se), 1),
         method     = "Impute stigma given any stigma") %>% 
  select(item, prevalence, lci, uci, method)

items <- c("vendor", "teacher", "family_care", "family_secret")   # same order as the model

set.seed(123)
s_idx <- sample(nrow(draws), 200)

# P(missing items = 1 | observed pattern), given latent means and R
cond_prob <- function(m_lat, R, y) {
  obs  <- which(!is.na(y)); miss <- which(is.na(y))
  lo   <- ifelse(y == 1, 0, -Inf); hi <- ifelse(y == 1, Inf, 0)
  den  <- if (length(obs) == 0) 1 else
    pmvnorm(lower = lo[obs], upper = hi[obs], mean = m_lat[obs], sigma = R[obs, obs, drop = FALSE])[1]
  sapply(miss, function(m) {
    if (length(obs) == 0) return(pnorm(m_lat[m]))
    idx <- c(obs, m)
    pmvnorm(lower = c(lo[obs], 0), upper = c(hi[obs], Inf),
            mean = m_lat[idx], sigma = R[idx, idx, drop = FALSE])[1] / den
  })
}

Y   <- as.matrix(mozambique_2010_full[, vars_order])
key <- apply(Y, 1, paste, collapse = "_")                    # answer pattern, e.g. "1_NA_0_1"
pats <- unique(key[rowSums(is.na(Y)) > 0])

# average the conditional probabilities over posterior draws, once per pattern
pat_probs <- lapply(pats, function(k) {
  y <- Y[match(k, key), ]
  probs <- sapply(s_idx, function(s) {
    m_lat <- qnorm(draws[s, paste0("prev_q[", 1:D, "]")])
    R     <- matrix(draws[s, sprintf("R[%d, %d]", rep(1:D, D), rep(1:D, each = D))], D, D)
    cond_prob(m_lat, R, y)
  })
  if (is.matrix(probs)) rowMeans(probs) else mean(probs)
})
names(pat_probs) <- pats

impute_corr_dat <- mozambique_2010_full %>% 
  mutate(missing = as.integer(if_any(all_of(vars_order), is.na)))

for (r in which(impute_corr_dat$missing == 1)) {
  miss <- which(is.na(Y[r, ]))
  impute_corr_dat[r, vars_order[miss]] <- as.list(pat_probs[[key[r]]])
}

do.call(rbind, lapply(pats, function(k) data.frame(pattern = k, prob = round(pat_probs[[k]], 3))))

impute_corr <- impute_corr_dat %>% 
  pivot_longer(c(vendor, teacher, family_care, family_secret),
               names_to = "item", values_to = "value") %>% 
  group_by(item) %>% 
  summarise(p = mean(value),
            n = n()) %>% 
  mutate(se         = sqrt(p * (1 - p) / n),
         prevalence = round(100 * p, 1),
         lci        = round(100 * (p - 1.96 * se), 1),
         uci        = round(100 * (p + 1.96 * se), 1),
         method     = "Smart correlation") %>% 
  select(item, prevalence, lci, uci, method)

full_df <- rbind(impute_corr,
                 impute_at_prev,
                 case_complete,
                 impute_one_if_any)

full_df %>% arrange(item) %>% mutate(diff = uci-lci)

lims <- full_df %>% 
  group_by(item) %>% 
  reframe(y = (min(lci) + max(uci)) / 2 + c(-2.5, 2.5))

true_prev <- mozambique_2010_full %>% 
  summarise(across(c(vendor, teacher, family_care, family_secret),
                   ~ 100 * mean(.x, na.rm = TRUE))) %>% 
  pivot_longer(everything(), names_to = "item", values_to = "ref")

imputation_plot <- ggplot(full_df, aes(x = 1, y = prevalence, colour = method)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lci, ymax = uci), width = 0.2,
                position = position_dodge(width = 0.5)) +
  geom_hline(data = true_prev, aes(yintercept = ref), linetype = "dashed") +
  geom_blank(data = lims, aes(x = 1, y = y), inherit.aes = FALSE) +
  facet_wrap(~ item, scales = "free_y") +
  labs(x = NULL, y = "Prevalence (%)", colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom",
        axis.text.x  = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())

ggsave("imputation_plot.png", imputation_plot, width = 10, height = 10, bg = "white")

more_missing %>%
  filter(year == "2010") %>%
  summarize(n = n(),
            across(all_of(vars_order), ~ 100* sum(is.na(.x))/n()))
