# ============================================================
# 05. ANTIMICROBIAL RESISTANCE TRENDS
# EU/EEA countries, 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(rstatix)
library(glmmTMB)
library(emmeans)
library(purrr)
library(DHARMa)
library(gt)

period_levels <- c("Pre-COVID", "COVID", "Post-COVID")


# ============================================================
# PART A. DATA PREPARATION
# ============================================================

# ------------------------------------------------------------
# 1. Load and select AMR observations
# ------------------------------------------------------------

amr <- readRDS("data/resistance_final.rds")

amr_analysis <- amr %>%
  filter(Year %in% 2014:2025) %>%
  mutate(
    Period = case_when(
      Year %in% 2014:2019 ~ "Pre-COVID",
      Year %in% 2020:2022 ~ "COVID",
      Year %in% 2023:2025 ~ "Post-COVID"
    ),
    Period = factor(Period, levels = period_levels),
    Phenotype = paste(Bacteria, Antibiotic, sep = " | ")
  )

glimpse(amr_analysis)


# ------------------------------------------------------------
# 2. Data quality assessment
# ------------------------------------------------------------

# Check duplicate country-year-phenotype observations.

qc_duplicates <- amr_analysis %>%
  count(Country, Year, Phenotype) %>%
  filter(n > 1)

qc_duplicates

stopifnot(nrow(qc_duplicates) == 0L)


# Assess missing values in isolate counts and identifiers.

qc_missing <- amr_analysis %>%
  summarise(
    n_rows = n(),
    missing_R_n = sum(is.na(R_n)),
    missing_N_tested = sum(is.na(N_tested)),
    missing_identifiers = sum(
      is.na(Country) |
        is.na(Bacteria) |
        is.na(Antibiotic)
    )
  )

qc_missing


# Check consistency of resistant and tested isolate counts.

qc_invalid_counts <- amr_analysis %>%
  filter(
    R_n < 0 |
      N_tested <= 0 |
      R_n > N_tested |
      R_n != floor(R_n) |
      N_tested != floor(N_tested)
  )

qc_invalid_counts


# Retain valid isolate counts and recalculate resistance
# percentages. Zero resistant isolates are valid observations.

amr_analysis <- amr_analysis %>%
  filter(
    !is.na(Country),
    !is.na(Bacteria),
    !is.na(Antibiotic),
    is.finite(R_n),
    is.finite(N_tested),
    R_n >= 0,
    N_tested > 0,
    R_n <= N_tested,
    R_n == floor(R_n),
    N_tested == floor(N_tested)
  ) %>%
  mutate(
    R_pct_analysis = 100 * R_n / N_tested
  )


# Describe the analytical dataset.

amr_dataset_summary <- amr_analysis %>%
  summarise(
    n_observations = n(),
    n_countries = n_distinct(Country),
    n_bacteria = n_distinct(Bacteria),
    n_phenotypes = n_distinct(Phenotype),
    n_below_30 = sum(N_tested < 30),
    first_year = min(Year),
    last_year = max(Year)
  )

amr_dataset_summary


# Valid observations with small isolate counts are retained.
# The final count-based models incorporate the number of
# tested isolates directly.


# ------------------------------------------------------------
# 3. Data coverage by phenotype
# ------------------------------------------------------------

phenotype_coverage <- amr_analysis %>%
  group_by(Phenotype) %>%
  summarise(
    n_observations = n(),
    n_countries = n_distinct(Country),
    n_years = n_distinct(Year),
    first_year = min(Year),
    last_year = max(Year),
    .groups = "drop"
  ) %>%
  arrange(desc(n_countries), desc(n_years))

print(phenotype_coverage, n = Inf)


phenotype_period_coverage <- amr_analysis %>%
  group_by(Phenotype, Period) %>%
  summarise(
    n_observations = n(),
    n_countries = n_distinct(Country),
    n_years = n_distinct(Year),
    .groups = "drop"
  )

print(phenotype_period_coverage, n = Inf)


# ============================================================
# PART B. DESCRIPTIVE ANALYSIS
# ============================================================

# ------------------------------------------------------------
# 4. Annual resistance by phenotype
# ------------------------------------------------------------

annual_amr_summary <- amr_analysis %>%
  group_by(Phenotype, Year) %>%
  summarise(
    n_countries = n_distinct(Country),
    median_R_pct = median(R_pct_analysis),
    Q1_R_pct = quantile(R_pct_analysis, 0.25),
    Q3_R_pct = quantile(R_pct_analysis, 0.75),
    mean_R_pct = mean(R_pct_analysis),
    SD_R_pct = sd(R_pct_analysis),
    min_R_pct = min(R_pct_analysis),
    max_R_pct = max(R_pct_analysis),
    total_R_n = sum(R_n),
    total_N_tested = sum(N_tested),
    pooled_R_pct = 100 * total_R_n / total_N_tested,
    .groups = "drop"
  ) %>%
  arrange(Phenotype, Year)

annual_amr_summary


# ------------------------------------------------------------
# 5. Changes in annual median resistance, 2014–2025
# ------------------------------------------------------------

# Absolute changes are expressed in percentage points.

phenotype_change_2014_2025 <- annual_amr_summary %>%
  filter(Year %in% c(2014, 2025)) %>%
  select(
    Phenotype,
    Year,
    median_R_pct
  ) %>%
  pivot_wider(
    names_from = Year,
    values_from = median_R_pct,
    names_prefix = "median_"
  ) %>%
  mutate(
    absolute_change = median_2025 - median_2014
  ) %>%
  arrange(desc(abs(absolute_change)))

print(phenotype_change_2014_2025, n = Inf)


# ------------------------------------------------------------
# 6. Annual descriptive resistance index by bacterium
# ------------------------------------------------------------

# Several resistance phenotypes may be available for the
# same bacterium. Their isolate counts are not pooled because
# susceptibility tests may involve overlapping isolates.
#
# First calculate the median resistance across phenotypes
# within each country and year, then summarise across countries.

bacteria_annual_country <- amr_analysis %>%
  group_by(Bacteria, Country, Year) %>%
  summarise(
    resistance_index = median(R_pct_analysis),
    n_phenotypes = n_distinct(Phenotype),
    .groups = "drop"
  )


bacteria_annual_summary <- bacteria_annual_country %>%
  group_by(Bacteria, Year) %>%
  summarise(
    n_countries = n_distinct(Country),
    median_R_pct = median(resistance_index),
    Q1_R_pct = quantile(resistance_index, 0.25),
    Q3_R_pct = quantile(resistance_index, 0.75),
    median_n_phenotypes = median(n_phenotypes),
    .groups = "drop"
  )

bacteria_annual_summary


# The resulting index is a descriptive summary rather than
# a pooled bacterium-level resistance probability.
# Changes in country and phenotype coverage may affect
# the observed temporal patterns.

bacteria_annual_plot <- ggplot(
  bacteria_annual_summary,
  aes(x = Year, y = median_R_pct)
) +
  geom_ribbon(
    aes(ymin = Q1_R_pct, ymax = Q3_R_pct),
    fill = "grey75",
    alpha = 0.55
  ) +
  geom_line(
    linewidth = 0.8,
    colour = "black"
  ) +
  geom_point(
    size = 1.7,
    colour = "black"
  ) +
  facet_wrap(
    ~ Bacteria,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(breaks = 2014:2025) +
  labs(
    title = "Annual AMR patterns by bacterium in European countries, 2014–2025",
    subtitle = "Across-country median and IQR of within-country phenotype medians",
    x = NULL,
    y = "Resistance summary (%)",
    caption = "Shaded bands represent interquartile ranges, not confidence intervals."
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(
      size = 20,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 20
    ),
    panel.spacing = grid::unit(1, "lines"),
    plot.caption = element_text(
      size = 16,
      hjust = 0
    )
  )

bacteria_annual_plot


# ------------------------------------------------------------
# 7. Aggregate isolate counts within study periods
# ------------------------------------------------------------

# Resistance percentages within each country and period
# are calculated from the summed resistant and tested counts.

amr_period <- amr_analysis %>%
  group_by(
    Phenotype,
    Bacteria,
    Antibiotic,
    Country,
    Period
  ) %>%
  summarise(
    R_n_period = sum(R_n),
    N_tested_period = sum(N_tested),
    years_available = n_distinct(Year),
    .groups = "drop"
  ) %>%
  mutate(
    R_pct_period = 100 * R_n_period / N_tested_period
  )

amr_period


# Assess annual coverage within country-period observations.

country_period_coverage <- amr_period %>%
  count(
    Period,
    years_available,
    name = "n_country_phenotype_observations"
  )

country_period_coverage


# ------------------------------------------------------------
# 8. Period-level descriptive statistics
# ------------------------------------------------------------

period_amr_summary <- amr_period %>%
  group_by(
    Phenotype,
    Bacteria,
    Antibiotic,
    Period
  ) %>%
  summarise(
    n_countries = n_distinct(Country),
    median_R_pct = median(R_pct_period),
    Q1_R_pct = quantile(R_pct_period, 0.25),
    Q3_R_pct = quantile(R_pct_period, 0.75),
    mean_R_pct = mean(R_pct_period),
    SD_R_pct = sd(R_pct_period),
    .groups = "drop"
  )

period_amr_summary


# Calculate differences between period-specific medians.

period_amr_change <- period_amr_summary %>%
  select(
    Phenotype,
    Period,
    median_R_pct
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = median_R_pct
  ) %>%
  mutate(
    Pre_to_COVID = COVID - `Pre-COVID`,
    COVID_to_Post = `Post-COVID` - COVID,
    Pre_to_Post = `Post-COVID` - `Pre-COVID`
  ) %>%
  arrange(desc(abs(Pre_to_Post)))

print(period_amr_change, n = Inf, width = Inf)


# ------------------------------------------------------------
# 9. Resistance patterns by bacterium and antibiotic group
# ------------------------------------------------------------

bacteria_antibiotic_plot <- ggplot(
  period_amr_summary,
  aes(
    x = Period,
    y = median_R_pct,
    group = Antibiotic,
    colour = Antibiotic
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.6) +
  facet_wrap(
    ~ Bacteria,
    scales = "free_y"
  ) +
  labs(
    title = "Resistance by bacterium and antibiotic group",
    subtitle = "Median country-level resistance across study periods",
    x = NULL,
    y = "Median resistance (%)",
    colour = "Antibiotic group"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.position = "bottom",
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16)
  )

bacteria_antibiotic_plot


# ============================================================
# PART C. METHOD SELECTION
# ============================================================

# ------------------------------------------------------------
# 10. Explore a repeated-measures approach
# ------------------------------------------------------------

# Repeated-measures ANOVA is initially considered for
# comparing country-level resistance percentages.
# Countries must have observations in all three periods
# for the paired diagnostics.

amr_period_wide <- amr_period %>%
  select(
    Phenotype,
    Country,
    Period,
    R_pct_period
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = R_pct_period
  ) %>%
  drop_na(
    `Pre-COVID`,
    COVID,
    `Post-COVID`
  )


phenotype_complete_n <- amr_period_wide %>%
  count(
    Phenotype,
    name = "n_countries"
  )

print(phenotype_complete_n, n = Inf)


# Calculate within-country differences between periods.

amr_differences_long <- amr_period_wide %>%
  transmute(
    Phenotype,
    Country,
    COVID_minus_Pre = COVID - `Pre-COVID`,
    Post_minus_COVID = `Post-COVID` - COVID,
    Post_minus_Pre = `Post-COVID` - `Pre-COVID`
  ) %>%
  pivot_longer(
    cols = -c(Phenotype, Country),
    names_to = "Contrast",
    values_to = "Difference"
  ) %>%
  mutate(
    Contrast = factor(
      Contrast,
      levels = c(
        "COVID_minus_Pre",
        "Post_minus_COVID",
        "Post_minus_Pre"
      ),
      labels = c(
        "COVID minus Pre-COVID",
        "Post-COVID minus COVID",
        "Post-COVID minus Pre-COVID"
      )
    )
  )


# ------------------------------------------------------------
# 11. Normality and outlier diagnostics
# ------------------------------------------------------------

amr_normality <- amr_differences_long %>%
  group_by(Phenotype, Contrast) %>%
  summarise(
    n_countries = n(),
    shapiro_p = shapiro.test(Difference)$p.value,
    .groups = "drop"
  )

print(amr_normality, n = Inf)


amr_outliers <- amr_differences_long %>%
  group_by(Phenotype, Contrast) %>%
  rstatix::identify_outliers(Difference) %>%
  ungroup()

amr_outliers


# Summarise normality and outlier diagnostics by phenotype.

rm_anova_diagnostics <- amr_normality %>%
  group_by(Phenotype) %>%
  summarise(
    n_non_normal = sum(shapiro_p < 0.05),
    min_shapiro_p = min(shapiro_p),
    .groups = "drop"
  ) %>%
  left_join(
    amr_outliers %>%
      group_by(Phenotype) %>%
      summarise(
        n_outliers = n(),
        n_extreme = sum(is.extreme),
        .groups = "drop"
      ),
    by = "Phenotype"
  ) %>%
  mutate(
    n_outliers = replace_na(n_outliers, 0L),
    n_extreme = replace_na(n_extreme, 0L)
  )

print(rm_anova_diagnostics, n = Inf)


# Overall diagnostic summary.

rm_anova_summary <- rm_anova_diagnostics %>%
  summarise(
    n_phenotypes = n(),
    n_non_normal_contrasts = sum(n_non_normal),
    n_affected_phenotypes = sum(n_non_normal > 0),
    n_outliers = sum(n_outliers),
    n_extreme = sum(n_extreme)
  )

rm_anova_summary


# ------------------------------------------------------------
# 12. Illustrative Q-Q plots
# ------------------------------------------------------------

amr_qq_plot <- amr_differences_long %>%
  filter(Phenotype %in% qq_phenotypes) %>%
  ggplot(aes(sample = Difference)) +
  stat_qq(size = 1.1) +
  stat_qq_line() +
  facet_grid(
    Phenotype ~ Contrast,
    scales = "free",
    switch = "y"
  ) +
  labs(
    title = "Q-Q diagnostics of within-country AMR differences",
    x = "Theoretical quantiles",
    y = "Sample quantiles"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    axis.title = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 14),
    strip.text.x = element_text(size = 16),
    strip.text.y.left = element_text(
      size = 14,
      angle = 0,
      hjust = 0.5
    ),
    strip.placement = "outside",
    plot.margin = margin(15, 20, 15, 15)
  )

amr_qq_plot


# A percentage-based repeated-measures analysis may be
# affected by distributional deviations and outlying differences.
#
# More importantly, resistance percentages are based on
# different numbers of tested isolates. A count-based model
# preserves this denominator information and allows
# incomplete country coverage.


# ------------------------------------------------------------
# 13. Assess extra-binomial variation
# ------------------------------------------------------------

# Preliminary binomial GLMs include country and period
# as fixed effects. Pearson dispersion is assessed
# separately for each phenotype.

phenotype_overdispersion <- amr_period %>%
  group_by(Phenotype) %>%
  group_modify(~ {
    
    model <- glm(
      cbind(
        R_n_period,
        N_tested_period - R_n_period
      ) ~ Country + Period,
      family = binomial(link = "logit"),
      data = .x
    )
    
    pearson_chisq <- sum(
      residuals(model, type = "pearson")^2
    )
    
    df <- df.residual(model)
    
    tibble(
      pearson_chisq = pearson_chisq,
      df = df,
      dispersion = pearson_chisq / df,
      p = pchisq(
        pearson_chisq,
        df,
        lower.tail = FALSE
      )
    )
    
  }) %>%
  ungroup() %>%
  arrange(desc(dispersion))

print(phenotype_overdispersion, n = Inf)


phenotype_overdispersion_summary <- phenotype_overdispersion %>%
  summarise(
    min_dispersion = min(dispersion),
    median_dispersion = median(dispersion),
    max_dispersion = max(dispersion),
    n_above_1_5 = sum(dispersion > 1.5),
    n_above_2 = sum(dispersion > 2)
  )

phenotype_overdispersion_summary


# The beta-binomial distribution is considered to account
# for extra-binomial variation, with a country random
# intercept to account for repeated country observations.


# ============================================================
# PART D. BETA-BINOMIAL MIXED MODELS
# ============================================================

# ------------------------------------------------------------
# 14. Fit null and period-effect models
# ------------------------------------------------------------

# Models are fitted separately for each resistance phenotype.
#
# H0: beta_COVID = beta_Post-COVID = 0.
# H1: At least one period coefficient differs from zero.
#
# Pre-COVID is the reference period.
# Country is included as a random intercept.

phenotype_data <- split(
  amr_period,
  amr_period$Phenotype
)


fit_phenotype_models <- function(dat) {
  
  model_null <- glmmTMB(
    cbind(
      R_n_period,
      N_tested_period - R_n_period
    ) ~ 1 + (1 | Country),
    family = betabinomial(link = "logit"),
    data = dat
  )
  
  model_period <- glmmTMB(
    cbind(
      R_n_period,
      N_tested_period - R_n_period
    ) ~ Period + (1 | Country),
    family = betabinomial(link = "logit"),
    data = dat
  )
  
  list(
    null = model_null,
    period = model_period
  )
}


phenotype_models <- lapply(
  phenotype_data,
  fit_phenotype_models
)


# ------------------------------------------------------------
# 15. Numerical model diagnostics
# ------------------------------------------------------------

# Convergence and Hessian diagnostics are assessed before
# performing likelihood-ratio tests.

model_diagnostics <- imap_dfr(
  phenotype_models,
  function(models, phenotype) {
    
    tibble(
      Phenotype = phenotype,
      null_convergence = models$null$fit$convergence,
      period_convergence = models$period$fit$convergence,
      null_pdHess = models$null$sdr$pdHess,
      period_pdHess = models$period$sdr$pdHess
    )
    
  }
)

print(model_diagnostics, n = Inf, width = Inf)


final_model_problems <- model_diagnostics %>%
  filter(
    null_convergence != 0 |
      period_convergence != 0 |
      !null_pdHess |
      !period_pdHess
  )

final_model_problems

stopifnot(nrow(final_model_problems) == 0L)


# ------------------------------------------------------------
# 16. Simulation-based residual diagnostics
# ------------------------------------------------------------

# Numerical convergence does not establish model adequacy.
# Residual diagnostics are performed for all full models.
#
# Simulations are conditional on fitted country random effects.

amr_residuals <- map(
  phenotype_models,
  ~ DHARMa::simulateResiduals(
    fittedModel = .x$period,
    n = 1000,
    simulateREs = "conditional",
    seed = 123,
    plot = FALSE
  )
)


residual_diagnostics <- imap_dfr(
  amr_residuals,
  function(res, phenotype) {
    
    tibble(
      Phenotype = phenotype,
      
      Uniformity_p = DHARMa::testUniformity(
        res,
        plot = FALSE
      )$p.value,
      
      Dispersion_p = DHARMa::testDispersion(
        res,
        plot = FALSE
      )$p.value,
      
      Outliers_p = DHARMa::testOutliers(
        res,
        plot = FALSE
      )$p.value
    )
    
  }
) %>%
  mutate(
    Uniformity_p_FDR = p.adjust(
      Uniformity_p,
      method = "BH"
    ),
    Dispersion_p_FDR = p.adjust(
      Dispersion_p,
      method = "BH"
    ),
    Outliers_p_FDR = p.adjust(
      Outliers_p,
      method = "BH"
    )
  )

print(residual_diagnostics, n = Inf, width = Inf)


# Summarise diagnostic results before and after BH adjustment.

residual_diagnostics_summary <- residual_diagnostics %>%
  summarise(
    Uniformity_raw = sum(Uniformity_p < 0.05),
    Uniformity_FDR = sum(Uniformity_p_FDR < 0.05),
    Dispersion_raw = sum(Dispersion_p < 0.05),
    Dispersion_FDR = sum(Dispersion_p_FDR < 0.05),
    Outliers_raw = sum(Outliers_p < 0.05),
    Outliers_FDR = sum(Outliers_p_FDR < 0.05)
  )

residual_diagnostics_summary


# Identify phenotypes requiring closer diagnostic inspection.
# Diagnostic flags do not automatically justify exclusion.

residual_flags <- residual_diagnostics %>%
  filter(
    Uniformity_p < 0.05 |
      Dispersion_p < 0.05 |
      Outliers_p < 0.05
  )

print(residual_flags, n = Inf, width = Inf)


# ------------------------------------------------------------
# 17. Illustrative residual diagnostic plots
# ------------------------------------------------------------

for (i in seq_along(qq_phenotypes)) {
  
  phenotype <- qq_phenotypes[i]
  
  png(
    filename = file.path(
      "Q5_output",
      paste0("Q5_DHARMa_", i, ".png")
    ),
    width = 2400,
    height = 1400,
    res = 200
  )
  
  plot(amr_residuals[[phenotype]])
  
  dev.off()
}


# ------------------------------------------------------------
# 18. Examine residual distributions across study periods
# ------------------------------------------------------------

# Overall residual tests may not reveal differences
# between individual study periods.

period_residual_diagnostics <- imap_dfr(
  amr_residuals,
  function(res, phenotype) {
    
    model_data <- model.frame(
      phenotype_models[[phenotype]]$period
    )
    
    residual_data <- tibble(
      Period = model_data$Period,
      Residual = res$scaledResiduals
    )
    
    levene_result <- car::leveneTest(
      Residual ~ Period,
      data = residual_data
    )
    
    tibble(
      Phenotype = phenotype,
      Levene_p = levene_result[1, "Pr(>F)"]
    )
    
  }
) %>%
  mutate(
    Levene_p_FDR = p.adjust(
      Levene_p,
      method = "BH"
    )
  ) %>%
  arrange(Levene_p)

print(period_residual_diagnostics, n = Inf, width = Inf)


period_residual_diagnostics %>%
  summarise(
    n_significant_raw = sum(Levene_p < 0.05),
    n_significant_FDR = sum(Levene_p_FDR < 0.05)
  )


# Inspect the illustrative phenotypes and those showing
# significant residual deviations after BH adjustment.

diagnostic_phenotypes <- unique(
  c(
    qq_phenotypes,
    
    residual_diagnostics %>%
      filter(
        Uniformity_p_FDR < 0.05 |
          Dispersion_p_FDR < 0.05 |
          Outliers_p_FDR < 0.05
      ) %>%
      pull(Phenotype),
    
    period_residual_diagnostics %>%
      filter(Levene_p_FDR < 0.05) %>%
      pull(Phenotype)
  )
)


# Save residual diagnostic plots by study period
# in the existing Q5_output folder.

for (i in seq_along(diagnostic_phenotypes)) {
  
  phenotype <- diagnostic_phenotypes[i]
  
  cat("\nPhenotype:", phenotype, "\n")
  
  model_data <- model.frame(
    phenotype_models[[phenotype]]$period
  )
  
  png(
    filename = file.path(
      "Q5_output",
      paste0("Q5_DHARMa_period_", i, ".png")
    ),
    width = 2400,
    height = 1400,
    res = 200
  )
  
  DHARMa::plotResiduals(
    simulationOutput = amr_residuals[[phenotype]],
    form = model_data$Period
  )
  
  dev.off()
}


# The models use aggregated country-period observations.
# Annual temporal dependence cannot be assessed directly
# from these residuals.
# ============================================================
# PART E. STATISTICAL HYPOTHESIS TESTING
# ============================================================

# ------------------------------------------------------------
# 19. Overall period likelihood-ratio tests
# ------------------------------------------------------------

# Compare the model containing the period effect with
# the corresponding null model.
# BH adjustment is applied across the phenotype-level tests.

phenotype_lrt_mixed <- imap_dfr(
  phenotype_models,
  function(models, phenotype) {
    
    lrt <- anova(
      models$null,
      models$period
    )
    
    tibble(
      Phenotype = phenotype,
      chisq = lrt$Chisq[2],
      df = lrt$`Chi Df`[2],
      p = lrt$`Pr(>Chisq)`[2],
      AIC_null = AIC(models$null),
      AIC_period = AIC(models$period)
    )
    
  }
) %>%
  mutate(
    p_FDR = p.adjust(
      p,
      method = "BH"
    )
  ) %>%
  arrange(p_FDR)

print(phenotype_lrt_mixed, n = Inf, width = Inf)


# Summary of overall period tests.

phenotype_lrt_summary <- phenotype_lrt_mixed %>%
  summarise(
    n_tested = n(),
    n_significant_raw = sum(p < 0.05),
    n_significant_FDR = sum(p_FDR < 0.05)
  )

phenotype_lrt_summary


# Identify phenotypes with significant overall period effects.

significant_phenotypes_mixed <- phenotype_lrt_mixed %>%
  filter(p_FDR < 0.05)

print(significant_phenotypes_mixed, n = Inf, width = Inf)


# Combine model results with residual diagnostics.

model_results_diagnostics <- phenotype_lrt_mixed %>%
  select(
    Phenotype,
    chisq,
    p_FDR
  ) %>%
  left_join(
    residual_diagnostics,
    by = "Phenotype"
  ) %>%
  left_join(
    period_residual_diagnostics,
    by = "Phenotype"
  )

print(model_results_diagnostics, n = Inf, width = Inf)


# ------------------------------------------------------------
# 20. Holm-adjusted post-hoc comparisons
# ------------------------------------------------------------

# Pairwise comparisons are performed for phenotypes with
# significant overall period effects after BH adjustment.

significant_models <- phenotype_models[
  significant_phenotypes_mixed$Phenotype
]


phenotype_emmeans <- map(
  significant_models,
  ~ emmeans(
    .x$period,
    ~ Period,
    component = "cond",
    df = Inf
  )
)


period_contrasts <- list(
  Pre_vs_COVID = c(1, -1, 0),
  Pre_vs_Post = c(1, 0, -1),
  COVID_vs_Post = c(0, 1, -1)
)


# Pairwise Wald tests are performed on the logit scale.
# Back-transformed contrasts represent odds ratios.
# Holm adjustment is applied within each phenotype.

phenotype_posthoc_mixed <- imap_dfr(
  phenotype_emmeans,
  function(emm, phenotype) {
    
    contrast(
      emm,
      method = period_contrasts,
      adjust = "holm"
    ) %>%
      summary(type = "response") %>%
      as_tibble() %>%
      mutate(
        Phenotype = phenotype,
        .before = 1
      )
    
  }
)

print(phenotype_posthoc_mixed, n = Inf, width = Inf)


phenotype_posthoc_summary <- phenotype_posthoc_mixed %>%
  summarise(
    n_comparisons = n(),
    n_missing_p = sum(is.na(p.value)),
    n_significant = sum(p.value < 0.05, na.rm = TRUE)
  )

phenotype_posthoc_summary


# ------------------------------------------------------------
# 21. Model-based resistance estimates and 95% CIs
# ------------------------------------------------------------

# Estimates are conditional on a country random intercept
# of zero, rather than population-averaged probabilities.
#
# Individual Wald confidence intervals are calculated on
# the logit scale and back-transformed to percentages.

phenotype_emm <- imap_dfr(
  phenotype_emmeans,
  function(emm, phenotype) {
    
    estimates <- summary(
      emm,
      type = "link"
    ) %>%
      as_tibble()
    
    estimates %>%
      transmute(
        Phenotype = phenotype,
        Period,
        estimate = 100 * plogis(emmean),
        lower = 100 * plogis(
          emmean - qnorm(0.975) * SE
        ),
        upper = 100 * plogis(
          emmean + qnorm(0.975) * SE
        )
      )
    
  }
)

print(phenotype_emm, n = Inf, width = Inf)


# ------------------------------------------------------------
# 22. Compact significance letters
# ------------------------------------------------------------

# Shared letters indicate no statistically detected
# pairwise difference, not statistical equivalence.
#
# The three-digit pattern represents the significance of:
# 1. Pre-COVID vs COVID
# 2. Pre-COVID vs Post-COVID
# 3. COVID vs Post-COVID

phenotype_posthoc_compact <- phenotype_posthoc_mixed %>%
  transmute(
    Phenotype,
    contrast,
    significant = p.value < 0.05
  ) %>%
  pivot_wider(
    names_from = contrast,
    values_from = significant
  ) %>%
  mutate(
    pattern = paste0(
      as.integer(Pre_vs_COVID),
      as.integer(Pre_vs_Post),
      as.integer(COVID_vs_Post)
    )
  )

phenotype_posthoc_compact


letter_key <- tibble(
  pattern = c(
    "000",
    "001",
    "010",
    "011",
    "100",
    "101",
    "110",
    "111"
  ),
  
  Pre_letter = c(
    "a", "ab", "a", "a",
    "a", "a", "a", "a"
  ),
  
  COVID_letter = c(
    "a", "a", "ab", "a",
    "b", "b", "b", "b"
  ),
  
  Post_letter = c(
    "a", "b", "b", "b",
    "ab", "a", "b", "c"
  )
)


phenotype_letters <- phenotype_posthoc_compact %>%
  left_join(
    letter_key,
    by = "pattern"
  ) %>%
  select(
    Phenotype,
    Pre_letter,
    COVID_letter,
    Post_letter
  ) %>%
  pivot_longer(
    cols = ends_with("_letter"),
    names_to = "Period",
    values_to = "Letters"
  ) %>%
  mutate(
    Period = recode(
      Period,
      Pre_letter = "Pre-COVID",
      COVID_letter = "COVID",
      Post_letter = "Post-COVID"
    )
  )

phenotype_letters


# ============================================================
# PART F. FINAL RESULTS
# ============================================================

# ------------------------------------------------------------
# 23. Combine model estimates and significance letters
# ------------------------------------------------------------

phenotype_reporting_data <- phenotype_emm %>%
  left_join(
    phenotype_letters,
    by = c("Phenotype", "Period")
  ) %>%
  mutate(
    Period = factor(
      Period,
      levels = period_levels
    )
  )

print(phenotype_reporting_data, n = Inf, width = Inf)


# ------------------------------------------------------------
# 24. Changes in model-based resistance estimates
# ------------------------------------------------------------

# Differences between estimated probabilities are expressed
# in percentage points. These are descriptive point estimates;
# formal pairwise inference is based on the Wald contrasts.

phenotype_model_change <- phenotype_emm %>%
  select(
    Phenotype,
    Period,
    estimate
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = estimate
  ) %>%
  mutate(
    Pre_to_COVID = COVID - `Pre-COVID`,
    COVID_to_Post = `Post-COVID` - COVID,
    Pre_to_Post = `Post-COVID` - `Pre-COVID`
  ) %>%
  arrange(desc(abs(Pre_to_Post)))

print(phenotype_model_change, n = Inf, width = Inf)


# ------------------------------------------------------------
# 25. Prepare the final results table
# ------------------------------------------------------------

phenotype_results_table <- phenotype_reporting_data %>%
  mutate(
    estimate_ci = sprintf(
      "%.2f%% [%.2f–%.2f] %s",
      estimate,
      lower,
      upper,
      Letters
    )
  ) %>%
  select(
    Phenotype,
    Period,
    estimate_ci
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = estimate_ci
  ) %>%
  left_join(
    significant_phenotypes_mixed %>%
      select(
        Phenotype,
        chisq,
        p_FDR
      ),
    by = "Phenotype"
  ) %>%
  arrange(p_FDR)

phenotype_results_table


# Shorten phenotype names for the report.

phenotype_results_table_clean <- phenotype_results_table %>%
  mutate(
    Phenotype = str_replace_all(
      Phenotype,
      c(
        "Escherichia coli" = "E. coli",
        "Klebsiella pneumoniae" = "K. pneumoniae",
        "Pseudomonas aeruginosa" = "P. aeruginosa",
        "Enterococcus faecalis" = "E. faecalis",
        "Enterococcus faecium" = "E. faecium",
        "Staphylococcus aureus" = "S. aureus",
        "Meticillin \\(MRSA\\)" = "MRSA",
        "Third-generation cephalosporins" =
          "3rd-gen cephalosporins"
      )
    ),
    
    p_FDR_display = if_else(
      p_FDR < 0.001,
      "<0.001",
      sprintf("%.3f", p_FDR)
    )
  ) %>%
  select(
    Phenotype,
    all_of(period_levels),
    chisq,
    p_FDR_display
  )

print(
  phenotype_results_table_clean,
  n = Inf,
  width = Inf
)


# ------------------------------------------------------------
# 26. Publication-style results table
# ------------------------------------------------------------

phenotype_results_gt <- phenotype_results_table_clean %>%
  gt() %>%
  cols_label(
    Phenotype = "Phenotype",
    chisq = html("&chi;<sup>2</sup>"),
    p_FDR_display = "FDR-adjusted p"
  ) %>%
  fmt_number(
    columns = chisq,
    decimals = 2
  ) %>%
  cols_align(
    align = "left",
    columns = Phenotype
  ) %>%
  cols_align(
    align = "center",
    columns = c(
      all_of(period_levels),
      chisq,
      p_FDR_display
    )
  ) %>%
  tab_header(
    title = "Temporal changes in antimicrobial resistance by phenotype",
    subtitle = "Conditional resistance estimates with pointwise 95% confidence intervals"
  ) %>%
  tab_source_note(
    source_note = md(
      paste(
        "*Estimates are conditional on a country random",
        "intercept of zero.",
        "Periods sharing at least one letter have no",
        "statistically detected pairwise difference.",
        "Periods with no letters in common differ",
        "significantly after Holm adjustment.",
        "Overall likelihood-ratio p-values were adjusted",
        "using the Benjamini–Hochberg procedure.*"
      )
    )
  ) %>%
  tab_options(
    table.font.size = 11,
    heading.title.font.size = 14,
    heading.subtitle.font.size = 11,
    data_row.padding = px(4)
  )

phenotype_results_gt


##########################################
# Dataset characteristics
amr_dataset_summary

# Method selection
rm_anova_summary
phenotype_overdispersion_summary

# Model diagnostics
final_model_problems

residual_diagnostics_summary
print(residual_flags, n = Inf, width = Inf)

print(
  period_residual_diagnostics,
  n = Inf,
  width = Inf
)

# Hypothesis testing
phenotype_lrt_summary

# Pairwise comparisons
phenotype_posthoc_summary

# Model-based changes
print(
  phenotype_model_change,
  n = Inf,
  width = Inf
)

# Final results
print(
  phenotype_results_table_clean,
  n = Inf,
  width = Inf
)

phenotype_results_gt

