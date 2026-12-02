#Predicted probabilities

# Packages ----------------------------------------------------------------

library(tidyverse)
library(psych)
library(pbivnorm)
library(mvtnorm)
library(ggcorrplot)

setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe")

mozambique_full <-  readRDS("Data/mozambique.rds") %>% 
  filter(year == 2015 & heardHIVAIDS == "yes")

draws <- readRDS("Big Papa Run/full_model_posterior_draws.RDS")
data_order    <- c("Vendor", "Teacher", "Family care", "Family secret")
vars_order <- c("vendor", "family_care", "family_secret", "teacher")
D <- 4

# Function ----------------------------------------------------------------
plot_posterior <- function(m, x_lab, title, subtitle, colour = "#79C8D2", scale = 1, sort = FALSE, colour_by_item = FALSE,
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
    geom_density(aes(y = after_stat(scaled)), fill = colour, colour = colour, alpha = 0.35)
  }
  
  ref_layers <- if (!is.null(ref)) {
    rdens <- data.frame(quantity = rep(q, each = nrow(ref)), item = rep(item, each = nrow(ref)),
                        value = scale * as.vector(ref[, item]))
    geom_density(data = rdens, aes(x = value, y = after_stat(scaled)),
                 colour = "grey50", fill = "grey70", alpha = 0.2,
                 linetype = "dotted", linewidth = 0.7, trim = TRUE)
  }
  
  ggplot(df, aes(x = value)) +
    dens +
    ref_layers +
    geom_vline(data = med, aes(xintercept = value), linetype = "dashed") +
    facet_grid(quantity ~ ., scales = "free_y", switch = "y") +
    labs(title = title, subtitle = subtitle,
         x = x_lab, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(strip.text.y.left = element_text(angle = 0, hjust = 1),
          strip.placement    = "outside",
          axis.text.y        = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank())
}

# Latent means that reproduce each item's population prevalence
# Thin the posterior ------------------------------------------------------
set.seed(123)
S     <- 1000                                           # draws to use (raise for smoother densities)
s_idx <- sample(nrow(draws), min(S, nrow(draws)))

# Latent means that reproduce each item's population prevalence
mu <- qnorm(unclass(draws[s_idx, paste0("prev_q[", 1:4, "]"), drop = FALSE]))
colnames(mu) <- data_order

# Probabilities of all 16 full response patterns, per draw ----------------
signs <- as.matrix(expand.grid(rep(list(c(1, -1)), D)))   # 16 x 4; 1 = +, -1 = −
r_names <- sprintf("R[%d, %d]", rep(1:D, D), rep(1:D, each = D))

full <- matrix(NA_real_, length(s_idx), nrow(signs))
for (s in seq_along(s_idx)) {
  R_s <- matrix(unclass(draws[s_idx[s], r_names]), D, D)
  for (k in seq_len(nrow(signs))) {
    sg <- signs[k, ]
    full[s, k] <- pmvnorm(upper = mu[s, ] * sg, corr = R_s * outer(sg, sg), algorithm = Miwa())[1]
  }
}

### p(): probability of a response pattern, per posterior draw ###
# idx: items; sgn: 1 = stigmatising, -1 = not stigmatising
# = sum of the full patterns that agree with sgn on items idx
p <- function(idx, sgn = rep(1, length(idx))) {
  match <- apply(signs[, idx, drop = FALSE], 1, function(r) all(r == sgn))
  rowSums(full[, match, drop = FALSE])
}

### Posterior summary: median and 95% credible interval ###
summ_post <- function(m, scale = 1) {
  out <- t(apply(scale * m, 2, quantile, probs = c(0.5, 0.025, 0.975)))
  colnames(out) <- c("Median", "2.5%", "97.5%")
  round(out, 1)
}

# Prevalences (%)
prev <- unclass(draws[, paste0("prev_q[", 1:4, "]")])
colnames(prev) <- data_order
summ_post(prev, scale = 100)

# Conditional probability: P(outcome stigmatising | given items in given states)
cp <- function(outcome, given, gsgn) p(c(outcome, given), c(1, gsgn)) / p(given, gsgn)


# Observed patterns -------------------------------------------------------

# Observed responses INCLUDING missing values (same sample as the model, before drop_na),
# columns in data_order order
Y <- as.matrix(mozambique_full[, c("vendor", "teacher", "family_care", "family_secret")])

outcome_colours <- c("#FF6E29", "#FFACB7", "#79C8D2", "#25632D")   # Vendor, Teacher, Family care, Family secret


# Every +/−/missing pattern of the other items (mutually exclusive) -------

cond_for <- function(o) {
  others <- setdiff(seq_along(data_order), o)
  states <- expand.grid(rep(list(c(1, -1, 0)), length(others)))      # 1 = +, -1 = −, 0 = missing
  states <- states[order(rowSums(states == 0), -rowSums(states == 1)), , drop = FALSE]
  
  # model: missing items are not conditioned on
  m <- sapply(seq_len(nrow(states)), function(r) {
    s <- unlist(states[r, ]); keep <- s != 0
    if (!any(keep)) return(p(o))                                       # all others missing: prevalence
    cp(o, others[keep], s[keep])
  })
  colnames(m) <- apply(states, 1, function(s)
    paste0(data_order[others], c("+", "−", " ?")[match(s, c(1, -1, 0))], collapse = " "))
  
  # data: % of all respondents with exactly this pattern (sums to 100%)
  share <- sapply(seq_len(nrow(states)), function(r) {
    s <- unlist(states[r, ])
    mean(apply(Y[, others, drop = FALSE], 1, function(y)
      all(ifelse(s == 0, is.na(y), !is.na(y) & y == as.integer(s == 1)))))
  })
  attr(m, "share") <- data.frame(quantity = factor(colnames(m), levels = colnames(m)),
                                 share    = share)
  m
}


# Plot function --------------------------------------------------------------------

plot_outcome <- function(o) {
  m  <- cond_for(o)
  sh <- attr(m, "share")
  print(cbind(summ_post(m, scale = 100), `% respondents` = round(100 * sh$share, 1)))
  
  # reference = this outcome's overall prevalence, repeated under each row's label
  ref_o <- matrix(rep(prev[, o], ncol(m)), ncol = ncol(m), dimnames = list(NULL, colnames(m)))
  
  header <- data.frame(quantity = sh$quantity[1], label = "% of\nrespondents")
  
  plot_posterior(m, x_lab = paste("Probability of stigmatising response to", data_order[o], "(%)"),
                 title = paste("Predicted probability of stigma:", data_order[o]),
                 subtitle = "",
                 scale = 100, ref = ref_o, colour = outcome_colours[o]) +
    geom_text(data = sh, aes(x = 103, y = 0.35, label = sprintf("%.1f%%", 100 * share)),
              inherit.aes = FALSE, hjust = 0, size = 3.2) +
    geom_text(data = header, aes(x = 103, y = 1.25, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 0, size = 3.2, fontface = "bold") +
    scale_x_continuous(breaks = seq(0, 100, 20)) +
    coord_cartesian(xlim = c(0, 100), clip = "off") +
    labs(caption = paste0("+ stigmatising, − not stigmatising, ? missing value; ")) +
    theme(plot.margin = margin(25, 70, 5.5, 5.5),
          plot.caption = element_text(hjust = 0))
}

# Full plot ---------------------------------------------------------------

p_vendor        <- plot_outcome(1)
p_teacher       <- plot_outcome(2)
p_family_care   <- plot_outcome(3)
p_family_secret <- plot_outcome(4)

ggsave("cond_vendor.png", p_vendor, width = 10, height = 13, bg = "white")
ggsave("cond_teacher.png", p_teacher, width = 10, height = 13, bg = "white")
ggsave("cond_care.png", p_family_care, width = 10, height = 13, bg = "white")
ggsave("cond_secret.png", p_family_secret, width = 10, height = 13, bg = "white")

# Top 3 plot --------------------------------------------------------------

top_patterns <- function(p, n = 5) {
  share_df <- Filter(function(l) is.data.frame(l$data) && "share" %in% names(l$data), p$layers)[[1]]$data
  keep <- as.character(share_df$quantity[order(share_df$share, decreasing = TRUE)][1:n])   # most common first
  
  filt <- function(d) {
    if (!is.data.frame(d) || !"quantity" %in% names(d)) return(d)
    if ("label" %in% names(d) && any(grepl("respondents", d$label))) {   # header goes on the top row
      d$quantity <- factor(keep[1], levels = keep)
      return(d)
    }
    d <- d[as.character(d$quantity) %in% keep, , drop = FALSE]
    d$quantity <- factor(as.character(d$quantity), levels = keep)       # reorder rows by prevalence
    d
  }
  
  p$data <- filt(p$data)
  for (i in seq_along(p$layers)) {
    d <- p$layers[[i]]$data
    p$layers[[i]]$data <- filt(d)
    # percentages and header: pin to the right edge of the panel instead of x = 106
    if (is.data.frame(d) && ("share" %in% names(d) || "label" %in% names(d))) {
      p$layers[[i]]$mapping$x <- rlang::quo(Inf)
      p$layers[[i]]$aes_params$hjust <- -0.15
    }
  }
  
  suppressMessages(
    p + coord_cartesian(clip = "off") +                        # axis fits the data
      scale_x_continuous(breaks = scales::breaks_pretty(6))
  )
}

p_vendor_top3 <- top_patterns(p_vendor, n = 3)
p_teacher_top3       <- top_patterns(p_teacher, n = 3)
p_family_care_top3   <- top_patterns(p_family_care, n = 3)
p_family_secret_top3 <- top_patterns(p_family_secret, n = 3)

ggsave("cond_vendor3.png", p_vendor_top3, width = 10, height = 5, bg = "white")
ggsave("cond_teacher3.png", p_teacher_top3, width = 10, height = 13, bg = "white")
ggsave("cond_care3.png", p_family_care_top3, width = 10, height = 13, bg = "white")
ggsave("cond_secret3.png", p_family_secret_top3, width = 10, height = 13, bg = "white")
