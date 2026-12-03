# ============================================================
# Q7. HETEROGENEITY OF THE CONSUMPTION-AMR ASSOCIATION
# Quantile regression for 25 pairs, cluster bootstrap
# EU/EEA countries, 2015-2025
# ============================================================
library(dplyr)
library(ggplot2)
library(quantreg)
library(boot)
set.seed(123)

# ------------------------------------------------------------
# 1. LOAD DATA AND PREPARE THE ANALYTICAL SAMPLE
# ------------------------------------------------------------
# Reproduce Q6 data preparation for the same 25 pairs
q6_code <- readLines("06_Antibiotic_consumption_and_resistance.R", warn = FALSE)
end_line <- grep("amr_data\\$obs_id <-", q6_code)[1]
stopifnot(!is.na(end_line))
eval(parse(text = q6_code[1:end_line]))
# Calculate resistance percentages from isolate counts
q7_data <- amr_data %>%
  mutate(R_pct_analysis = 100 * R_n / N_tested)

# ------------------------------------------------------------
# 2. DATA VALIDATION
# ------------------------------------------------------------
# Check data completeness and valid ranges
stopifnot(n_distinct(q7_data$Pair) == 25, !anyNA(q7_data$R_pct_analysis), !anyNA(q7_data$DID_lag1),
          !anyNA(q7_data$Period), !anyNA(q7_data$Country), all(q7_data$R_pct_analysis >= 0),
          all(q7_data$R_pct_analysis <= 100), all(q7_data$N_tested >= 30), all(q7_data$DID_lag1 > 0))
# Summary of the analytical sample
q7_data %>%
  summarise(observations = n(), pairs = n_distinct(Pair), countries = n_distinct(Country),
            first_year = min(Year), last_year = max(Year), missing_AMR = sum(is.na(R_pct_analysis)),
            missing_consumption = sum(is.na(DID_lag1))) %>%
  print(width = Inf)
# Data availability by pair
sample_summary <- q7_data %>%
  group_by(Pair) %>%
  summarise(rows = n(), countries = n_distinct(Country), min_years_country = min(table(Country)),
            max_years_country = max(table(Country)), .groups = "drop")

# ------------------------------------------------------------
# 3. EXPLORATORY DATA ANALYSIS
# ------------------------------------------------------------
# 3.1. Descriptive statistics by pair
descriptive_by_pair <- q7_data %>%
  group_by(Pair) %>%
  summarise(n = n(), mean_AMR = mean(R_pct_analysis), sd_AMR = sd(R_pct_analysis),
            min_AMR = min(R_pct_analysis), q10 = quantile(R_pct_analysis, 0.10),
            q25 = quantile(R_pct_analysis, 0.25), median_AMR = median(R_pct_analysis),
            q75 = quantile(R_pct_analysis, 0.75), q90 = quantile(R_pct_analysis, 0.90),
            max_AMR = max(R_pct_analysis), mean_DID = mean(DID_lag1), sd_DID = sd(DID_lag1), .groups = "drop")
# 3.2. Check boundary values and duplicate observations
boundary_values <- q7_data %>%
  group_by(Pair) %>%
  summarise(n = n(), zero_AMR = sum(R_pct_analysis == 0), zero_pct = 100 * mean(R_pct_analysis == 0),
            full_AMR = sum(R_pct_analysis == 100), full_pct = 100 * mean(R_pct_analysis == 100),
            unique_AMR = n_distinct(R_pct_analysis), .groups = "drop")
duplicates <- q7_data %>%
  count(Pair, Country, Year) %>%
  filter(n > 1)
stopifnot(nrow(duplicates) == 0)
# 3.3. Resistance distributions by pair
dir.create("Q7_output", showWarnings = FALSE)
p_distribution <- ggplot(q7_data, aes(x = R_pct_analysis)) +
  geom_histogram(binwidth = 5, boundary = 0, fill = "steelblue", colour = "white") +
  facet_wrap(~ Pair, scales = "free_y", ncol = 5, labeller = label_wrap_gen(width = 30)) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100)) +
  labs(title = "Distribution of antimicrobial resistance",
       subtitle = "25 antibiotic-bacterium pairs, 2015-2025", x = "Resistance (%)", y = "Frequency") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(size = 20),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 13),
    strip.text = element_text(size = 12),
    panel.grid.minor = element_blank()
  )
ggsave("Q7_output/Q7_resistance_distributions.png", plot = p_distribution, width = 16, height = 12,
       dpi = 300)
# 3.4. Consumption-resistance relationship
p_relationship <- ggplot(q7_data, aes(x = DID_lag1, y = R_pct_analysis)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "steelblue", linewidth = 0.8) +
  facet_wrap(~ Pair, scales = "free_x", ncol = 5, labeller = label_wrap_gen(width = 30)) +
  labs(title = "Antibiotic consumption and subsequent resistance",
       subtitle = "Country-year observations with LOESS curves", x = "Antibiotic consumption (DID, t-1)",
       y = "Resistance (%, t)") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(size = 20),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 13),
    strip.text = element_text(size = 12),
    panel.grid.minor = element_blank()
  )
ggsave("Q7_output/Q7_consumption_resistance.png", plot = p_relationship, width = 16, height = 12,
       dpi = 300)

# ------------------------------------------------------------
# 4. FIT QUANTILE REGRESSION MODELS
# ------------------------------------------------------------
# 4.1. Model specification
taus <- c(0.25, 0.50, 0.75)
q7_data$Period <- factor(q7_data$Period, levels = c("Pre-COVID", "COVID", "Post-COVID"))
qr_models <- list()
qr_results <- data.frame()
# 4.2. Fit the model for each pair and collect coefficients
for (p in unique(q7_data$Pair)) {
  d <- q7_data %>% filter(Pair == p)
  model <- rq(R_pct_analysis ~ DID_lag1 + Period, tau = taus, data = d)
  qr_models[[p]] <- model
  beta <- coef(model)
  qr_results <- rbind(qr_results, data.frame(Pair       = p, rows       = nrow(d),
                                             countries  = n_distinct(d$Country), tau        = taus,
                                             intercept  = as.numeric(beta["(Intercept)", ]), beta_DID   = as.numeric(beta["DID_lag1", ]),
                                             beta_COVID = as.numeric(beta["PeriodCOVID", ]), beta_Post  = as.numeric(beta["PeriodPost-COVID", ])))
}
# 4.3. Model stability check
stability_results <- data.frame()
for (p in unique(q7_data$Pair)) {
  d <- q7_data %>% filter(Pair == p)
  for (t in taus) {
    warning_br <- FALSE
    fit_br <- withCallingHandlers(
      rq(R_pct_analysis ~ DID_lag1 + Period, tau = t, data = d, method = "br"),
      warning = function(w) {
        if (grepl("Solution may be nonunique", conditionMessage(w))) {
          warning_br <<- TRUE
          invokeRestart("muffleWarning")
        }
      })
    fit_fn <- rq(R_pct_analysis ~ DID_lag1 + Period, tau = t, data = d, method = "fn")
    beta_br <- unname(coef(fit_br)["DID_lag1"])
    beta_fn <- unname(coef(fit_fn)["DID_lag1"])
    stability_results <- rbind(stability_results,
                               data.frame(Pair = p, tau = t, nonunique = warning_br, beta_br = beta_br, beta_fn = beta_fn,
                                          abs_difference = abs(beta_br - beta_fn), loss_br = fit_br$rho, loss_fn = fit_fn$rho))
  }
}
stability_results %>%
  group_by(tau) %>%
  summarise(nonunique_count = sum(nonunique), mean_difference = mean(abs_difference),
            max_difference = max(abs_difference), .groups = "drop")

# ------------------------------------------------------------
# 5. COUNTRY-LEVEL CLUSTER BOOTSTRAP
# ------------------------------------------------------------
# 5.1. Bootstrap function
cluster_boot <- function(countries, indices, pair_data, taus) {
  sampled_countries <- countries[indices]
  row_groups <- split(seq_len(nrow(pair_data)), pair_data$Country)
  boot_data <- pair_data[
    unlist(row_groups[as.character(sampled_countries)], use.names = FALSE), ]
  warning_count <- 0L
  model <- withCallingHandlers(
    rq(R_pct_analysis ~ DID_lag1 + Period, tau = taus, data = boot_data, method = "br"),
    warning = function(w) {
      if (grepl("Solution may be nonunique", conditionMessage(w))) {
        warning_count <<- warning_count + 1L
        invokeRestart("muffleWarning")
      }
    })
  c(as.numeric(coef(model)["DID_lag1", ]), warning_count)
}
# 5.3. Bootstrap for all 25 pairs
set.seed(123)
B <- 2000
boot_models <- list()
boot_results <- data.frame()
boot_diagnostics <- data.frame()
for (p in unique(q7_data$Pair)) {
  d <- q7_data %>% filter(Pair == p)
  countries <- unique(d$Country)
  cat("Bootstrapping:", p, "\n")
  boot_model <- boot(data = countries, statistic = cluster_boot, R = B, pair_data = d, taus = taus)
  boot_models[[p]] <- boot_model
  boot_coefs <- boot_model$t[, 1:3, drop = FALSE]
  stopifnot(all(is.finite(boot_coefs)))
  boot_results <- rbind(boot_results,
                        data.frame(Pair = p, tau = taus, beta_DID = boot_model$t0[1:3],
                                   bias = colMeans(boot_coefs) - boot_model$t0[1:3], SE_boot = apply(boot_coefs, 2, sd),
                                   CI_lower = apply(boot_coefs, 2, quantile, probs = 0.025),
                                   CI_upper = apply(boot_coefs, 2, quantile, probs = 0.975)))
  boot_diagnostics <- rbind(boot_diagnostics,
                            data.frame(Pair = p, iterations = B, invalid_estimates = sum(!is.finite(boot_coefs)),
                                       iterations_with_warnings = sum(boot_model$t[, 4] > 0),
                                       warning_pct = 100 * mean(boot_model$t[, 4] > 0), total_warnings = sum(boot_model$t[, 4])))
}

# ------------------------------------------------------------
# 6. COMPARISON OF COEFFICIENTS ACROSS QUANTILES
# ------------------------------------------------------------
# 6.1. Joint test of coefficient equality
heterogeneity_results <- data.frame()
# Contrast matrix: Q50 - Q25 and Q75 - Q25
C <- rbind(c(-1, 1, 0), c(-1, 0, 1))
for (p in names(boot_models)) {
  boot_model <- boot_models[[p]]
  beta <- boot_model$t0[1:3]
  boot_coefs <- boot_model$t[, 1:3, drop = FALSE]
  # Observed contrasts
  differences <- C %*% beta
  # Bootstrap contrasts
  boot_differences <- boot_coefs %*% t(C)
  # Bootstrap covariance matrix
  V <- cov(boot_differences)
  # Joint Wald test
  if (qr(V)$rank == 2) {
    W <- as.numeric(t(differences) %*% solve(V, differences))
    p_value <- pchisq(W, df = 2, lower.tail = FALSE)
  } else {
    W <- NA_real_
    p_value <- NA_real_
  }
  heterogeneity_results <- rbind(heterogeneity_results,
                                 data.frame(Pair = p, beta_Q25 = beta[1], beta_Q50 = beta[2], beta_Q75 = beta[3],
                                            diff_Q50_Q25 = differences[1], diff_Q75_Q25 = differences[2], Wald = W, df = 2, p_value = p_value))
}
# Holm correction for multiple testing
heterogeneity_results <- heterogeneity_results %>%
  mutate(p_adjusted = p.adjust(p_value, method = "holm"), significant = p_adjusted < 0.05)
# Pairs with significant heterogeneity
heterogeneity_results %>%
  filter(significant) %>%
  arrange(p_adjusted)
# 6.2. Pairwise quantile comparisons for significant pairs
sig_pairs_q7 <- heterogeneity_results$Pair[
  heterogeneity_results$significant
]
contrasts <- rbind("Q50 - Q25" = c(-1, 1, 0), "Q75 - Q25" = c(-1, 0, 1), "Q75 - Q50" = c(0, -1, 1))
pairwise_results <- data.frame()
for (p in sig_pairs_q7) {
  b <- boot_models[[p]]
  differences <- as.numeric(contrasts %*% b$t0[1:3])
  boot_diff <- b$t[, 1:3] %*% t(contrasts)
  se <- apply(boot_diff, 2, sd)
  pairwise_results <- rbind(pairwise_results, data.frame(Pair = p, Comparison = rownames(contrasts),
                                                         Difference = differences, SE_boot = se, CI_lower = apply(boot_diff, 2, quantile, 0.025),
                                                         CI_upper = apply(boot_diff, 2, quantile, 0.975), p_value = 2 * pnorm(-abs(differences / se))))
}
pairwise_results <- pairwise_results %>%
  mutate(p_adjusted = p.adjust(p_value, method = "holm"), significant = p_adjusted < 0.05)

# ------------------------------------------------------------
# 7. GOODNESS OF FIT AND MODEL DIAGNOSTICS
# ------------------------------------------------------------
# 7.1. Bootstrap algorithm sensitivity
algorithm_results <- data.frame()
for (p in sig_pairs_q7) {
  d <- q7_data %>% filter(Pair == p)
  b <- boot_models[[p]]
  indices <- boot.array(b, indices = TRUE)
  fn_coefs <- t(apply(indices, 1, function(i) {
    sampled <- b$data[i]
    rows <- split(seq_len(nrow(d)), d$Country)
    boot_data <- d[unlist(rows[as.character(sampled)]), ]
    fit <- rq(R_pct_analysis ~ DID_lag1 + Period, tau = taus, data = boot_data, method = "fn")
    as.numeric(coef(fit)["DID_lag1", ])
  }))
  V <- cov(fn_coefs %*% t(C))
  differences <- C %*% b$t0[1:3]
  W <- as.numeric(t(differences) %*% solve(V, differences))
  algorithm_results <- rbind(algorithm_results, data.frame(Pair = p, tau = taus,
                                                           SE_br = apply(b$t[, 1:3], 2, sd), SE_fn = apply(fn_coefs, 2, sd),
                                                           mean_abs_difference = colMeans(abs(b$t[, 1:3] - fn_coefs)),
                                                           max_abs_difference = apply(abs(b$t[, 1:3] - fn_coefs), 2, max), Wald_fn = W,
                                                           p_fn = pchisq(W, df = 2, lower.tail = FALSE)))
}
# 7.2. Goodness of fit and prediction diagnostics
pinball_loss <- function(y, pred, tau) {
  u <- y - pred
  sum(u * (tau - (u < 0)))
}
gof_results <- data.frame()
for (p in names(qr_models)) {
  d <- q7_data %>% filter(Pair == p)
  pred <- predict(qr_models[[p]], newdata = d)
  y <- d$R_pct_analysis
  pseudo_R2 <- sapply(seq_along(taus), function(j) {
    null_pred <- quantile(y, taus[j])
    1 - pinball_loss(y, pred[, j], taus[j]) /
      pinball_loss(y, null_pred, taus[j])
  })
  crossing <- pred[, 1] > pred[, 2] + 1e-8 |
    pred[, 2] > pred[, 3] + 1e-8
  gof_results <- rbind(gof_results, data.frame(Pair = p, R2_Q25 = pseudo_R2[1], R2_Q50 = pseudo_R2[2],
                                               R2_Q75 = pseudo_R2[3], crossing_pct = 100 * mean(crossing),
                                               below_zero_pct = 100 * mean(pred < -1e-8), above_100_pct = 100 * mean(pred > 100 + 1e-8)))
}
# 7.3. Nonlinearity check for significant pairs
nonlinear_results <- data.frame()
for (p in sig_pairs_q7) {
  d <- q7_data %>% filter(Pair == p)
  linear <- qr_models[[p]]
  quadratic <- rq(R_pct_analysis ~ DID_lag1 + I(DID_lag1^2) + Period, tau = taus, data = d)
  pred_lin <- predict(linear, newdata = d)
  pred_quad <- predict(quadratic, newdata = d)
  loss_lin <- sapply(1:3, function(j)
    pinball_loss(d$R_pct_analysis, pred_lin[, j], taus[j]))
  loss_quad <- sapply(1:3, function(j)
    pinball_loss(d$R_pct_analysis, pred_quad[, j], taus[j]))
  nonlinear_results <- rbind(nonlinear_results, data.frame(Pair = p, tau = taus, loss_linear = loss_lin,
                                                           loss_quadratic = loss_quad, improvement_pct = 100 * (1 - loss_quad / loss_lin)))
}
# Quadratic model stability check
quadratic_stability <- data.frame()
for (p in sig_pairs_q7) {
  d <- q7_data %>% filter(Pair == p)
  for (t in taus) {
    fit_br <- rq(R_pct_analysis ~ DID_lag1 + I(DID_lag1^2) + Period, tau = t, data = d, method = "br")
    fit_fn <- rq(R_pct_analysis ~ DID_lag1 + I(DID_lag1^2) + Period, tau = t, data = d, method = "fn")
    quadratic_stability <- rbind(quadratic_stability,
                                 data.frame(Pair = p, tau = t, max_coef_difference = max(abs(coef(fit_br) - coef(fit_fn))),
                                            max_pred_difference = max(abs(fitted(fit_br) - fitted(fit_fn))), loss_br = fit_br$rho,
                                            loss_fn = fit_fn$rho))
  }
}


# ------------------------------------------------------------
# 8. CROSS-VALIDATION
# ------------------------------------------------------------
# Identical country folds for both algorithms
run_cv <- function(method) {
  set.seed(123)
  countries <- sort(unique(q7_data$Country))
  folds <- setNames(sample(rep(1:5, length.out = length(countries))), countries)
  cv_results <- data.frame()
  for (p in names(qr_models)) {
    d <- q7_data %>% filter(Pair == p)
    d$Fold <- folds[as.character(d$Country)]
    formulas <- list(Baseline = R_pct_analysis ~ Period, Linear = R_pct_analysis ~ DID_lag1 + Period)
    if (p %in% sig_pairs_q7) {
      formulas$Quadratic <-
        R_pct_analysis ~ DID_lag1 + I(DID_lag1^2) + Period
    }
    for (m in names(formulas)) {
      for (k in 1:5) {
        train <- d %>% filter(Fold != k)
        test <- d %>% filter(Fold == k)
        fit <- rq(formulas[[m]], tau = taus, data = train, method = method)
        pred <- predict(fit, newdata = test)
        y <- test$R_pct_analysis
        cv_results <- rbind(cv_results, data.frame(Pair = p, Model = m, Fold = k, tau = taus,
                                                   n = nrow(test), Loss = sapply(1:3, function(j)
                                                     pinball_loss(y, pred[, j], taus[j])), Below = colSums(y < pred - 1e-8),
                                                   At_or_below = colSums(y <= pred + 1e-8)))
      }
    }
  }
  cv_results %>%
    group_by(Pair, Model, tau) %>%
    summarise(Mean_loss = sum(Loss) / sum(n), Coverage_lower = sum(Below) / sum(n),
              Coverage_upper = sum(At_or_below) / sum(n), .groups = "drop")
}
cv_summary_br <- run_cv("br")
cv_summary_fn <- run_cv("fn")
cv_summary <- cv_summary_br
# 8.2. Cross-validation stability check
cv_stability <- cv_summary_br %>%
  inner_join(cv_summary_fn, by = c("Pair", "Model", "tau"), suffix = c("_br", "_fn")) %>%
  mutate(loss_difference = abs(Mean_loss_br - Mean_loss_fn), coverage_difference = pmax(
    abs(Coverage_lower_br - Coverage_lower_fn), abs(Coverage_upper_br - Coverage_upper_fn)))
cv_stability %>%
  group_by(Model) %>%
  summarise(mean_loss_difference = mean(loss_difference), max_loss_difference = max(loss_difference),
            max_coverage_difference = max(coverage_difference), .groups = "drop")
# 8.3. Nonlinear heterogeneity sensitivity
p <- grep("Klebsiella pneumoniae Carbapenems", sig_pairs_q7, value = TRUE)
d <- q7_data %>% filter(Pair == p)
d$DID_c <- d$DID_lag1 - mean(d$DID_lag1)
quadratic_boot <- function(countries, indices, pair_data) {
  rows <- split(seq_len(nrow(pair_data)), pair_data$Country)
  boot_data <- pair_data[unlist(rows[as.character(countries[indices])]), ]
  fit <- withCallingHandlers(
    rq(R_pct_analysis ~ DID_c + I(DID_c^2) + Period, tau = taus, data = boot_data, method = "br"),
    warning = function(w) {
      if (grepl("Solution may be nonunique", conditionMessage(w)))
        invokeRestart("muffleWarning")
    })
  as.numeric(t(coef(fit)[c("DID_c", "I(DID_c^2)"), ]))
}
set.seed(123)
b_quad <- boot(data = unique(d$Country), statistic = quadratic_boot, R = B, pair_data = d)
C_quad <- rbind(c(-1, 1, 0, 0, 0, 0), c(-1, 0, 1, 0, 0, 0), c(0, 0, 0, -1, 1, 0), c(0, 0, 0, -1, 0, 1))
stopifnot(all(is.finite(b_quad$t)))
differences <- C_quad %*% b_quad$t0
V <- cov(b_quad$t %*% t(C_quad))
stopifnot(qr(V)$rank == 4)
W <- as.numeric(t(differences) %*% solve(V, differences))
quadratic_heterogeneity <- data.frame(Pair = p, Wald = W, df = 4,
                                      p_value = pchisq(W, df = 4, lower.tail = FALSE))
quadratic_heterogeneity
data.frame(tau = taus, beta_linear = b_quad$t0[1:3], beta_quadratic = b_quad$t0[4:6])

# ------------------------------------------------------------
# 9. VISUALISATION
# ------------------------------------------------------------
# 9.1. Quantile regression coefficients
plot_data <- boot_results %>%
  mutate(ATC = sub(" ->.*", "", Pair), Pair_short = sub("^.* -> ", "", Pair),
         Quantile = factor(tau, levels = taus, labels = c("Q25", "Q50", "Q75")), Estimate = beta_DID * 0.1,
         Lower = CI_lower * 0.1, Upper = CI_upper * 0.1)
plot_data <- plot_data %>%
  mutate(Pair_short = gsub("Klebsiella pneumoniae", "K. pneumoniae", Pair_short),
         Pair_short = gsub("Pseudomonas aeruginosa", "P. aeruginosa", Pair_short),
         Pair_short = gsub("Escherichia coli", "E. coli", Pair_short),
         Pair_short = gsub("Enterococcus faecalis", "E. faecalis", Pair_short),
         Pair_short = gsub("Enterococcus faecium", "E. faecium", Pair_short),
         Pair_short = gsub("Streptococcus pneumoniae", "S. pneumoniae", Pair_short),
         Pair_short = gsub("Staphylococcus aureus", "S. aureus", Pair_short),
         Pair_short = gsub("Third-generation cephalosporins", "3GC", Pair_short),
         Pair_short = gsub("PiperacillinTazobactam", "Piperacillin/Tazobactam", Pair_short))
p_coefficients <- ggplot(plot_data, aes(x = Estimate, y = Pair_short, colour = Quantile)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), orientation = "y", width = 0.15,
                position = position_dodge(width = 0.6)) +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  facet_wrap(~ ATC, scales = "free", ncol = 2) +
  scale_colour_manual(
    values = c("Q25" = "#0072B2",
               "Q50" = "#009E73",
               "Q75" = "#D55E00")
  ) +
  labs(title = "Quantile regression estimates",
       subtitle = "95% country-cluster bootstrap confidence intervals",
       x = "Change in AMR (percentage points) per 0.1 DID", y = NULL, colour = "Quantile") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(size = 20),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )
ggsave("Q7_output/Q7_quantile_coefficients.png", plot = p_coefficients,
       width = 16, height = 11, dpi = 300)
# 9.2. Fitted quantile curves
curve_data <- data.frame()
for (p in sig_pairs_q7) {
  d <- q7_data %>% filter(Pair == p)
  if (grepl("Klebsiella pneumoniae Carbapenems", p)) {
    fit <- rq(R_pct_analysis ~ DID_lag1 + I(DID_lag1^2) + Period, tau = taus, data = d)
  } else {
    fit <- qr_models[[p]]
  }
  grid <- data.frame(DID_lag1 = seq(min(d$DID_lag1), max(d$DID_lag1), length.out = 200),
                     Period = factor("Pre-COVID", levels = levels(d$Period)))
  pred <- predict(fit, newdata = grid)
  for (j in seq_along(taus)) {
    curve_data <- rbind(curve_data, data.frame(Pair = p, DID_lag1 = grid$DID_lag1, tau = taus[j],
                                               Predicted = pred[, j]))
  }
}
curve_data$Quantile <- factor(curve_data$tau, levels = taus, labels = c("Q25", "Q50", "Q75"))
p_curves <- ggplot() +
  geom_point(data = q7_data %>%
               filter(Pair %in% sig_pairs_q7, Period == "Pre-COVID"), aes(x = DID_lag1, y = R_pct_analysis),
             colour = "grey50", alpha = 0.4, size = 1.5) +
  geom_line(data = curve_data, aes(x = DID_lag1, y = Predicted, colour = Quantile), linewidth = 1) +
  facet_wrap(~ Pair, scales = "free_x", ncol = 2, labeller = label_wrap_gen(width = 40)) +
  scale_colour_manual(
    values = c("Q25" = "#0072B2",
               "Q50" = "#009E73",
               "Q75" = "#D55E00")
  ) +
  labs(title = "Heterogeneity of the consumption-AMR association",
       subtitle = "Fitted conditional quantiles, Pre-COVID period", x = "Antibiotic consumption (DID, t-1)",
       y = "Resistance (%, t)", colour = "Quantile") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(size = 20),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 14),
    panel.grid.minor = element_blank()
  )
ggsave("Q7_output/Q7_fitted_quantile_curves.png", plot = p_curves, width = 12, height = 6, dpi = 300)

# ------------------------------------------------------------
# 10. SAVE RESULTS
# ------------------------------------------------------------
output_tables <- list(sample_summary = sample_summary, descriptive_statistics = descriptive_by_pair,
                      boundary_values = boundary_values, quantile_coefficients = qr_results,
                      bootstrap_estimates = boot_results, bootstrap_diagnostics = boot_diagnostics,
                      heterogeneity_tests = heterogeneity_results, pairwise_comparisons = pairwise_results,
                      algorithm_stability = stability_results, bootstrap_stability = algorithm_results,
                      goodness_of_fit = gof_results, nonlinearity = nonlinear_results,
                      quadratic_stability = quadratic_stability, cross_validation = cv_summary, cv_stability = cv_stability,
                      quadratic_heterogeneity = quadratic_heterogeneity)
for (nm in names(output_tables)) {
  write.csv(output_tables[[nm]], file.path("Q7_output", paste0("Q7_", nm, ".csv")), row.names = FALSE)
}
list.files("Q7_output")