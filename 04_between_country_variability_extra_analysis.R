# ============================================================
# Between-country variability in antibiotic consumption
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)

consumption <- readRDS("data/consumption_final.rds")

# ------------------------------------------------------------
# 1. Select total systemic antibiotic consumption
# ------------------------------------------------------------

variance_data <- consumption %>%
  filter(
    Antibiotic_group == "J01",
    Sector == "Total",
    Year >= 2014,
    Year <= 2025
  )

# ------------------------------------------------------------
# 2. Handle the previously verified data error
# ------------------------------------------------------------

variance_data <- variance_data %>%
  mutate(
    Consumption = if_else(
      Country == "Cyprus" & Year == 2023,
      NA_real_,
      Consumption
    )
  )

# ------------------------------------------------------------
# 3. Check duplicate country-year observations
# ------------------------------------------------------------

variance_duplicates <- variance_data %>%
  count(Country, Year) %>%
  filter(n > 1)

variance_duplicates

# ------------------------------------------------------------
# 4. Identify countries with complete annual observations
# ------------------------------------------------------------

variance_coverage <- variance_data %>%
  group_by(Country) %>%
  summarise(
    years_available = n_distinct(
      Year[!is.na(Consumption)]
    ),
    .groups = "drop"
  ) %>%
  arrange(years_available)

variance_coverage

variance_complete_countries <- variance_coverage %>%
  filter(years_available == 12) %>%
  pull(Country)

length(variance_complete_countries)

# ------------------------------------------------------------
# 5. Calculate country-level mean consumption by period
# ------------------------------------------------------------

variance_country_period <- variance_data %>%
  filter(
    Country %in% variance_complete_countries,
    !is.na(Consumption)
  ) %>%
  group_by(Country, Period) %>%
  summarise(
    mean_consumption = mean(Consumption),
    .groups = "drop"
  ) %>%
  mutate(
    Period = factor(
      Period,
      levels = c("Pre-COVID", "COVID", "Post-COVID")
    )
  ) %>%
  arrange(Country, Period)

variance_country_period

variance_country_period %>%
  count(Period)

# ------------------------------------------------------------
# 6. Descriptive statistics of between-country variability
# ------------------------------------------------------------

variance_summary <- variance_country_period %>%
  group_by(Period) %>%
  summarise(
    n_countries = n_distinct(Country),
    Mean = mean(mean_consumption),
    SD = sd(mean_consumption),
    Variance = var(mean_consumption),
    Median = median(mean_consumption),
    Q1 = quantile(mean_consumption, 0.25),
    Q3 = quantile(mean_consumption, 0.75),
    IQR = IQR(mean_consumption),
    CV = 100 * SD / Mean,
    Minimum = min(mean_consumption),
    Maximum = max(mean_consumption),
    .groups = "drop"
  )

print(variance_summary, width = Inf)

# ------------------------------------------------------------
# 7. Visualise consumption distributions across periods
# ------------------------------------------------------------

variance_boxplot <- ggplot(
  variance_country_period,
  aes(
    x = Period,
    y = mean_consumption
  )
) +
  geom_boxplot(
    width = 0.45,
    fill = "grey90",
    color = "black",
    outlier.shape = NA
  ) +
  geom_point(
    position = position_jitter(
      width = 0.10,
      height = 0,
      seed = 42
    ),
    size = 1.8,
    alpha = 0.65,
    color = "black"
  ) +
  labs(
    title = "Between-country variability in antibiotic consumption",
    subtitle = "Total systemic antibiotic consumption (J01)",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

variance_boxplot

# ------------------------------------------------------------
# 8. Compare variances between study periods
# ------------------------------------------------------------

variance_changes <- variance_summary %>%
  select(Period, Variance) %>%
  pivot_wider(
    names_from = Period,
    values_from = Variance
  ) %>%
  transmute(
    Pre_to_COVID = COVID - `Pre-COVID`,
    COVID_to_Post = `Post-COVID` - COVID,
    Pre_to_Post = `Post-COVID` - `Pre-COVID`,
    
    Pre_to_COVID_pct =
      100 * (COVID / `Pre-COVID` - 1),
    
    COVID_to_Post_pct =
      100 * (`Post-COVID` / COVID - 1),
    
    Pre_to_Post_pct =
      100 * (`Post-COVID` / `Pre-COVID` - 1)
  )

print(variance_changes, width = Inf)

# ------------------------------------------------------------
# 9. Calculate variance ratios
# ------------------------------------------------------------

variance_ratios <- variance_summary %>%
  select(Period, Variance) %>%
  pivot_wider(
    names_from = Period,
    values_from = Variance
  ) %>%
  transmute(
    COVID_vs_Pre = COVID / `Pre-COVID`,
    Post_vs_COVID = `Post-COVID` / COVID,
    Post_vs_Pre = `Post-COVID` / `Pre-COVID`
  )

variance_ratios

# ------------------------------------------------------------
# 10. Prepare paired country-level observations
# ------------------------------------------------------------

variance_wide <- variance_country_period %>%
  pivot_wider(
    names_from = Period,
    values_from = mean_consumption
  ) %>%
  arrange(Country)

variance_wide

stopifnot(
  nrow(variance_wide) == 22,
  all(complete.cases(variance_wide))
)

# ------------------------------------------------------------
# 11. Calculate sums and differences for paired comparisons
# ------------------------------------------------------------

variance_pairs <- bind_rows(
  variance_wide %>%
    transmute(
      Country,
      Comparison = "Pre-COVID vs COVID",
      X = `Pre-COVID`,
      Y = COVID
    ),
  
  variance_wide %>%
    transmute(
      Country,
      Comparison = "COVID vs Post-COVID",
      X = COVID,
      Y = `Post-COVID`
    ),
  
  variance_wide %>%
    transmute(
      Country,
      Comparison = "Pre-COVID vs Post-COVID",
      X = `Pre-COVID`,
      Y = `Post-COVID`
    )
) %>%
  mutate(
    Sum = X + Y,
    Difference = Y - X
  )

variance_pairs

# ------------------------------------------------------------
# 12. Assess normality of sums and differences
# ------------------------------------------------------------

variance_normality <- variance_pairs %>%
  group_by(Comparison) %>%
  summarise(
    n_countries = n_distinct(Country),
    shapiro_X = shapiro.test(X)$p.value,
    shapiro_Y = shapiro.test(Y)$p.value,
    shapiro_sum = shapiro.test(Sum)$p.value,
    shapiro_difference = shapiro.test(Difference)$p.value,
    .groups = "drop"
  )

print(variance_normality, width = Inf)

# ------------------------------------------------------------
# 13. Q-Q plots of paired sums and differences
# ------------------------------------------------------------

variance_qq_data <- variance_pairs %>%
  pivot_longer(
    cols = c(Sum, Difference),
    names_to = "Variable",
    values_to = "Value"
  )

variance_qq_plot <- ggplot(
  variance_qq_data,
  aes(sample = Value)
) +
  stat_qq(size = 1.7) +
  stat_qq_line() +
  facet_grid(
    Variable ~ Comparison,
    scales = "free"
  ) +
  labs(
    title = "Normality diagnostics for paired variance comparisons",
    x = "Theoretical quantiles",
    y = "Observed quantiles"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20),
    panel.grid.minor = element_blank()
  )

variance_qq_plot

# ------------------------------------------------------------
# 14. Assess bivariate normality using Mahalanobis distances
# ------------------------------------------------------------

variance_mahalanobis <- variance_pairs %>%
  group_by(Comparison) %>%
  group_modify(~ {
    xy <- as.matrix(.x[, c("X", "Y")])
    
    tibble(
      Country = .x$Country,
      MD_squared = mahalanobis(
        xy,
        center = colMeans(xy),
        cov = cov(xy)
      )
    )
  }) %>%
  ungroup()

variance_bivariate_qq <- ggplot(
  variance_mahalanobis,
  aes(sample = MD_squared)
) +
  stat_qq(
    distribution = qchisq,
    dparams = list(df = 2),
    size = 1.7
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +
  facet_wrap(~ Comparison) +
  labs(
    title = "Bivariate normality diagnostics",
    subtitle = "Squared Mahalanobis distances",
    x = "Theoretical chi-square quantiles",
    y = "Observed squared Mahalanobis distances"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20)
  )

variance_bivariate_qq

# ------------------------------------------------------------
# 15. Examine the relationship between sums and differences
# ------------------------------------------------------------

variance_scatter_plot <- ggplot(
  variance_pairs,
  aes(x = Sum, y = Difference)
) +
  geom_point(
    size = 2,
    alpha = 0.8
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    color = "black",
    linewidth = 0.7
  ) +
  facet_wrap(
    ~ Comparison,
    scales = "free"
  ) +
  labs(
    title = "Relationship between paired sums and differences",
    x = "Sum of period means",
    y = "Difference between period means"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20)
  )

variance_scatter_plot

# ------------------------------------------------------------
# 16. Compare paired variances using Pitman-Morgan tests
# ------------------------------------------------------------

variance_tests <- variance_pairs %>%
  group_by(Comparison) %>%
  group_modify(~ {
    
    test <- cor.test(
      .x$Sum,
      .x$Difference,
      method = "pearson",
      alternative = "two.sided"
    )
    
    tibble(
      n_countries = nrow(.x),
      variance_X = var(.x$X),
      variance_Y = var(.x$Y),
      variance_ratio = var(.x$Y) / var(.x$X),
      correlation = unname(test$estimate),
      statistic = unname(test$statistic),
      df = unname(test$parameter),
      p = test$p.value
    )
  }) %>%
  ungroup() %>%
  mutate(
    p_Holm = p.adjust(p, method = "holm"),
    significant = p_Holm < 0.05
  )

print(variance_tests, width = Inf)

# ------------------------------------------------------------
# 17. Identify potential multivariate outliers
# ------------------------------------------------------------

variance_potential_outliers <- variance_mahalanobis %>%
  mutate(
    threshold_95 = qchisq(0.95, df = 2),
    threshold_99 = qchisq(0.99, df = 2)
  ) %>%
  filter(MD_squared > threshold_95) %>%
  mutate(
    above_99 = MD_squared > threshold_99
  ) %>%
  arrange(Comparison, desc(MD_squared))

print(
  variance_potential_outliers,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 18. Leave-one-country-out sensitivity analysis
# ------------------------------------------------------------

variance_sensitivity <- variance_pairs %>%
  group_by(Comparison) %>%
  group_modify(~ {
    
    data <- .x
    
    bind_rows(
      lapply(data$Country, function(country) {
        
        reduced_data <- data %>%
          filter(Country != country)
        
        test <- cor.test(
          reduced_data$Sum,
          reduced_data$Difference,
          method = "pearson"
        )
        
        tibble(
          excluded_country = country,
          variance_ratio =
            var(reduced_data$Y) / var(reduced_data$X),
          correlation = unname(test$estimate),
          p = test$p.value
        )
      })
    )
  }) %>%
  ungroup() %>%
  group_by(excluded_country) %>%
  mutate(
    p_Holm = p.adjust(p, method = "holm"),
    significant = p_Holm < 0.05
  ) %>%
  ungroup()

variance_sensitivity

# ------------------------------------------------------------
# 19. Summarise sensitivity analysis results
# ------------------------------------------------------------

variance_sensitivity_summary <- variance_sensitivity %>%
  group_by(Comparison) %>%
  summarise(
    min_ratio = min(variance_ratio),
    max_ratio = max(variance_ratio),
    min_p_Holm = min(p_Holm),
    max_p_Holm = max(p_Holm),
    n_significant = sum(significant),
    n_iterations = n(),
    .groups = "drop"
  )

print(
  variance_sensitivity_summary,
  width = Inf
)

# ------------------------------------------------------------
# 20. Paired bootstrap confidence intervals for variance ratios
# ------------------------------------------------------------

set.seed(42)

B <- 10000

variance_bootstrap <- variance_pairs %>%
  group_by(Comparison) %>%
  group_modify(~ {
    
    data <- .x
    n <- nrow(data)
    
    bootstrap_ratios <- replicate(B, {
      
      indices <- sample.int(
        n,
        size = n,
        replace = TRUE
      )
      
      var(data$Y[indices]) /
        var(data$X[indices])
    })
    
    tibble(
      variance_ratio = var(data$Y) / var(data$X),
      CI_lower = unname(
        quantile(bootstrap_ratios, 0.025)
      ),
      CI_upper = unname(
        quantile(bootstrap_ratios, 0.975)
      )
    )
  }) %>%
  ungroup()

print(variance_bootstrap, width = Inf)

# ------------------------------------------------------------
# 21. Visualise variance ratios with confidence intervals
# ------------------------------------------------------------

variance_ratio_plot <- variance_bootstrap %>%
  mutate(
    Comparison = factor(
      Comparison,
      levels = c(
        "Pre-COVID vs COVID",
        "COVID vs Post-COVID",
        "Pre-COVID vs Post-COVID"
      )
    )
  ) %>%
  ggplot(
    aes(
      x = variance_ratio,
      y = Comparison
    )
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_segment(
    aes(
      x = CI_lower,
      xend = CI_upper,
      yend = Comparison
    ),
    linewidth = 0.8
  ) +
  geom_point(
    size = 2.5,
    color = "black"
  ) +
  scale_y_discrete(limits = rev) +
  labs(
    title = "Changes in between-country variance",
    subtitle = "Variance ratios with 95% paired bootstrap confidence intervals",
    x = "Variance ratio (later / earlier period)",
    y = NULL
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

variance_ratio_plot

