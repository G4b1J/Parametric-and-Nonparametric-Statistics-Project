# ============================================================
# 5. AMR trends, 2014–2025
# ============================================================


library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(rstatix)
library(glmmTMB)
library(emmeans)
library(purrr)
library(gt)


# ============================================================
# DATA PREPARATION AND QUALITY CHECKS
# ============================================================


# ------------------------------------------------------------
# 1. Load data
# ------------------------------------------------------------

amr <- readRDS("data/resistance_final.rds")


# ------------------------------------------------------------
# 2. Define periods and bacterial-antibiotic phenotypes
# ------------------------------------------------------------

amr_analysis <- amr %>%
  filter(Year >= 2014, Year <= 2025) %>%
  mutate(
    Period = case_when(
      Year %in% 2014:2019 ~ "Pre-COVID",
      Year %in% 2020:2022 ~ "COVID",
      Year %in% 2023:2025 ~ "Post-COVID"
    ),
    Period = factor(
      Period,
      levels = c("Pre-COVID", "COVID", "Post-COVID")
    ),
    Phenotype = paste(Bacteria, Antibiotic, sep = " | ")
  )


# ------------------------------------------------------------
# 3. Dataset structure
# ------------------------------------------------------------

dim(amr_analysis)

n_distinct(amr_analysis$Country)

n_distinct(amr_analysis$Bacteria)

n_distinct(amr_analysis$Phenotype)

range(amr_analysis$Year)


# ------------------------------------------------------------
# 4. Check duplicate Country × Year × Phenotype records
# ------------------------------------------------------------

qc_duplicates <- amr_analysis %>%
  count(Country, Year, Phenotype, name = "n") %>%
  filter(n > 1)

qc_duplicates


# ------------------------------------------------------------
# 5. Check missing values in isolate counts
# ------------------------------------------------------------

qc_missing <- amr_analysis %>%
  summarise(
    n_rows = n(),
    missing_R_n = sum(is.na(R_n)),
    missing_N_tested = sum(is.na(N_tested))
  )

qc_missing


# ------------------------------------------------------------
# 6. Check count consistency
# ------------------------------------------------------------

qc_invalid_counts <- amr_analysis %>%
  filter(
    R_n < 0 |
      N_tested <= 0 |
      R_n > N_tested
  )

qc_invalid_counts


# ------------------------------------------------------------
# 7. Recalculate AMR percentages from isolate counts
# ------------------------------------------------------------

amr_analysis <- amr_analysis %>%
  mutate(
    R_pct_analysis = 100 * R_n / N_tested
  )


# ============================================================
# COVERAGE AND DESCRIPTIVE ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 8. Coverage by phenotype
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
  arrange(
    desc(n_countries),
    desc(n_years)
  )

phenotype_coverage


# ------------------------------------------------------------
# 9. Coverage by phenotype and study period
# ------------------------------------------------------------

phenotype_period_coverage <- amr_analysis %>%
  group_by(Phenotype, Period) %>%
  summarise(
    n_observations = n(),
    n_countries = n_distinct(Country),
    n_years = n_distinct(Year),
    .groups = "drop"
  )

phenotype_period_coverage


# ------------------------------------------------------------
# 10. Number of observed years per country and period
# ------------------------------------------------------------

country_period_coverage <- amr_analysis %>%
  group_by(Phenotype, Country, Period) %>%
  summarise(
    years_available = n_distinct(Year),
    .groups = "drop"
  )

country_period_coverage


# ------------------------------------------------------------
# 11. Annual AMR descriptive statistics by phenotype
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
# 12. Change in annual median resistance, 2014 to 2025
# ------------------------------------------------------------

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

phenotype_change_2014_2025


# ============================================================
# MAIN DESCRIPTIVE FIGURE: ANNUAL TRENDS BY BACTERIUM
# ============================================================

# A bacterium may have several antibiotic resistance phenotypes.
# To avoid adding counts from different susceptibility tests,
# first calculate the median phenotype-level resistance within
# each country and year, then summarize across countries.
#
# This is a descriptive index, not an overall bacterium-level
# resistance probability or a phenotype-level model estimate.


# ------------------------------------------------------------
# 13. Country-year resistance index for each bacterium
# ------------------------------------------------------------

bacteria_annual_country <- amr_analysis %>%
  group_by(Bacteria, Country, Year) %>%
  summarise(
    resistance_index = median(R_pct_analysis),
    n_phenotypes = n_distinct(Phenotype),
    .groups = "drop"
  )

bacteria_annual_country


# ------------------------------------------------------------
# 14. Annual country-level median and IQR by bacterium
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# 15. Annual AMR overview by bacterium
# ------------------------------------------------------------

bacteria_annual_plot <- ggplot(
  bacteria_annual_summary,
  aes(
    x = Year,
    y = median_R_pct
  )
) +
  geom_ribbon(
    aes(
      ymin = Q1_R_pct,
      ymax = Q3_R_pct
    ),
    fill = "grey75",
    alpha = 0.55
  ) +
  geom_line(
    linewidth = 0.8,
    color = "black"
  ) +
  geom_point(
    size = 1.7,
    color = "black"
  ) +
  facet_wrap(
    ~ Bacteria,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(
    breaks = 2014:2025
  ) +
  labs(
    title = "Annual AMR patterns by bacterium in European countries, 2014–2025",
    subtitle = "Country-level medians and interquartile ranges of within-country phenotype medians",
    x = NULL,
    y = "Resistance summary (%)",
    caption = "Descriptive summary across available resistance phenotypes."
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(
      size = 9,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8
    ),
    panel.spacing = grid::unit(1.0, "lines"),
    plot.caption = element_text(
      size = 8,
      hjust = 0
    )
  )

bacteria_annual_plot

# ============================================================
# PERIOD-LEVEL DESCRIPTIVES
# ============================================================


# ------------------------------------------------------------
# 16. Aggregate resistant/tested counts within country-period
#     for each phenotype
# ------------------------------------------------------------

amr_period <- amr_analysis %>%
  group_by(
    Phenotype,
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


# ------------------------------------------------------------
# 17. Period-level summary by phenotype
# ------------------------------------------------------------

period_amr_summary <- amr_period %>%
  group_by(
    Phenotype,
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


# ------------------------------------------------------------
# 18. Descriptive changes between periods
# ------------------------------------------------------------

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

period_amr_change


# ------------------------------------------------------------
# 19. Optional descriptive figure by bacterium and antibiotic
#     Suitable for appendix
# ------------------------------------------------------------

bacteria_antibiotic_summary <- amr_analysis %>%
  group_by(
    Bacteria,
    Antibiotic,
    Country,
    Period
  ) %>%
  summarise(
    R_n_period = sum(R_n),
    N_tested_period = sum(N_tested),
    .groups = "drop"
  ) %>%
  mutate(
    R_pct_period = 100 * R_n_period / N_tested_period
  ) %>%
  group_by(
    Bacteria,
    Antibiotic,
    Period
  ) %>%
  summarise(
    n_countries = n_distinct(Country),
    median_R_pct = median(R_pct_period),
    .groups = "drop"
  )

bacteria_antibiotic_plot <- ggplot(
  bacteria_antibiotic_summary,
  aes(
    x = Period,
    y = median_R_pct,
    group = Antibiotic,
    color = Antibiotic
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
    color = "Antibiotic group"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 9),
    legend.position = "bottom",
    legend.text = element_text(size = 8)
  )

bacteria_antibiotic_plot


# ============================================================
# METHOD SELECTION: CANDIDATE 1 - REPEATED-MEASURES ANOVA
# ============================================================

# Country-level phenotype percentages are explored as a
# possible repeated-measures outcome.
#
# Normality and outlier diagnostics inform method choice.
# Shapiro-Wilk results alone do not prove RM-ANOVA invalid.


# ------------------------------------------------------------
# 20. Complete repeated-measures samples by phenotype
# ------------------------------------------------------------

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
  filter(
    !is.na(`Pre-COVID`),
    !is.na(COVID),
    !is.na(`Post-COVID`)
  )

phenotype_complete_n <- amr_period_wide %>%
  count(
    Phenotype,
    name = "n_countries"
  )

phenotype_complete_n


# ------------------------------------------------------------
# 21. Within-country differences between study periods
# ------------------------------------------------------------

amr_differences_long <- amr_period_wide %>%
  mutate(
    COVID_minus_Pre = COVID - `Pre-COVID`,
    Post_minus_COVID = `Post-COVID` - COVID,
    Post_minus_Pre = `Post-COVID` - `Pre-COVID`
  ) %>%
  select(
    Phenotype,
    Country,
    COVID_minus_Pre,
    Post_minus_COVID,
    Post_minus_Pre
  ) %>%
  pivot_longer(
    cols = c(
      COVID_minus_Pre,
      Post_minus_COVID,
      Post_minus_Pre
    ),
    names_to = "Contrast",
    values_to = "Difference"
  )

amr_differences_long


# ------------------------------------------------------------
# 22. Shapiro-Wilk diagnostics of paired differences
# ------------------------------------------------------------

amr_normality <- amr_differences_long %>%
  group_by(
    Phenotype,
    Contrast
  ) %>%
  summarise(
    n_countries = n(),
    
    shapiro_p = if (
      n() >= 3 &&
      n_distinct(Difference) >= 2
    ) {
      shapiro.test(Difference)$p.value
    } else {
      NA_real_
    },
    
    .groups = "drop"
  )

amr_normality


# ------------------------------------------------------------
# 23. Outlier diagnostics of paired differences
# ------------------------------------------------------------

amr_outliers <- amr_differences_long %>%
  group_by(
    Phenotype,
    Contrast
  ) %>%
  rstatix::identify_outliers(Difference)

amr_outliers


# ------------------------------------------------------------
# 24. Diagnostic summary across phenotypes
# ------------------------------------------------------------

rm_anova_diagnostics <- amr_normality %>%
  group_by(Phenotype) %>%
  summarise(
    n_non_normal = sum(
      shapiro_p < 0.05,
      na.rm = TRUE
    ),
    
    n_unavailable_shapiro = sum(
      is.na(shapiro_p)
    ),
    
    min_shapiro_p = if (
      all(is.na(shapiro_p))
    ) {
      NA_real_
    } else {
      min(shapiro_p, na.rm = TRUE)
    },
    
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

rm_anova_diagnostics


# ------------------------------------------------------------
# 25. Illustrative Q-Q plots for selected phenotypes
# ------------------------------------------------------------

qq_phenotypes <- c(
  "Klebsiella pneumoniae | Carbapenems",
  "Escherichia coli | Fluoroquinolones",
  "Staphylococcus aureus | Meticillin (MRSA)"
)

amr_qq_plot <- amr_differences_long %>%
  filter(
    Phenotype %in% qq_phenotypes
  ) %>%
  ggplot(
    aes(sample = Difference)
  ) +
  stat_qq(size = 1.1) +
  stat_qq_line() +
  facet_grid(
    Phenotype ~ Contrast,
    scales = "free"
  ) +
  labs(
    title = "Q-Q diagnostics of within-country AMR differences",
    x = "Theoretical quantiles",
    y = "Sample quantiles"
  ) +
  theme_minimal() +
  theme(
    strip.text.y = element_text(size = 8)
  )

amr_qq_plot


# Decision:
#
# Normality and outlier diagnostics indicate that RM-ANOVA
# is not an attractive primary method for these percentages.
#
# Count-based models also preserve the actual number of
# resistant and tested isolates.


# ============================================================
# METHOD SELECTION: CANDIDATE 2 - BINOMIAL MODEL
# ============================================================


# ------------------------------------------------------------
# 26. Pearson dispersion diagnostic for a binomial GLM
# ------------------------------------------------------------

check_overdispersion <- function(model) {
  
  pearson_chisq <- sum(
    residuals(
      model,
      type = "pearson"
    )^2
  )
  
  residual_df <- df.residual(model)
  
  tibble(
    pearson_chisq = pearson_chisq,
    df = residual_df,
    
    dispersion = pearson_chisq / residual_df,
    
    p = pchisq(
      pearson_chisq,
      residual_df,
      lower.tail = FALSE
    )
  )
}


# ------------------------------------------------------------
# 27. Test binomial overdispersion by phenotype
# ------------------------------------------------------------

phenotype_overdispersion <- amr_period %>%
  group_by(Phenotype) %>%
  group_modify(~ {
    
    binomial_model <- glm(
      cbind(
        R_n_period,
        N_tested_period - R_n_period
      ) ~ Country + Period,
      
      family = binomial(link = "logit"),
      data = .x
    )
    
    check_overdispersion(binomial_model)
    
  }) %>%
  ungroup() %>%
  arrange(desc(dispersion))

phenotype_overdispersion


# ------------------------------------------------------------
# 28. Summary of overdispersion diagnostics
# ------------------------------------------------------------

phenotype_overdispersion_summary <- phenotype_overdispersion %>%
  summarise(
    min_dispersion = min(dispersion),
    median_dispersion = median(dispersion),
    max_dispersion = max(dispersion),
    
    n_above_1_5 = sum(dispersion > 1.5),
    n_above_2 = sum(dispersion > 2)
  )

phenotype_overdispersion_summary


# Decision:
#
# Strong overdispersion makes ordinary binomial GLM
# likelihood-based inference unsuitable.
#
# A beta-binomial model is used to allow extra-binomial
# variation, with country included as a random intercept.


# ============================================================
# FINAL INFERENCE: BETA-BINOMIAL MIXED MODELS
# ============================================================

# H0: The three study periods have equal resistance probability.
# H1: At least one period differs.
#
# Models are fitted separately for each bacterial-antibiotic
# phenotype, with country as a random intercept.


# ------------------------------------------------------------
# 29. Fit nested models for all phenotypes
# ------------------------------------------------------------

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
# 30. Overall period likelihood-ratio tests and BH-FDR
# ------------------------------------------------------------

phenotype_lrt_mixed <- purrr::imap_dfr(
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
      AIC_period = AIC(models$period),
      
      null_convergence =
        models$null$fit$convergence,
      
      period_convergence =
        models$period$fit$convergence,
      
      null_pdHess =
        models$null$sdr$pdHess,
      
      period_pdHess =
        models$period$sdr$pdHess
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

phenotype_lrt_mixed


# ------------------------------------------------------------
# 31. Check convergence and positive-definite Hessians
# ------------------------------------------------------------

final_model_problems <- phenotype_lrt_mixed %>%
  filter(
    null_convergence != 0 |
      period_convergence != 0 |
      !null_pdHess |
      !period_pdHess
  )

final_model_problems


# ------------------------------------------------------------
# 32. Summary of omnibus tests
# ------------------------------------------------------------

phenotype_lrt_summary <- phenotype_lrt_mixed %>%
  summarise(
    n_tested = n(),
    
    n_significant_raw = sum(
      p < 0.05,
      na.rm = TRUE
    ),
    
    n_significant_FDR = sum(
      p_FDR < 0.05,
      na.rm = TRUE
    ),
    
    min_p = min(
      p,
      na.rm = TRUE
    ),
    
    max_p = max(
      p,
      na.rm = TRUE
    )
  )

phenotype_lrt_summary


# ------------------------------------------------------------
# 33. Phenotypes with significant overall period effects
# ------------------------------------------------------------

significant_phenotypes_mixed <- phenotype_lrt_mixed %>%
  filter(
    p_FDR < 0.05
  ) %>%
  select(
    Phenotype,
    chisq,
    df,
    p,
    p_FDR,
    AIC_null,
    AIC_period
  )

significant_phenotypes_mixed


significant_models <- phenotype_models[
  significant_phenotypes_mixed$Phenotype
]


# ------------------------------------------------------------
# 34. Holm-adjusted post-hoc comparisons
# ------------------------------------------------------------

period_contrasts <- list(
  Pre_vs_COVID = c(1, -1, 0),
  Pre_vs_Post = c(1, 0, -1),
  COVID_vs_Post = c(0, 1, -1)
)

phenotype_posthoc_mixed <- purrr::imap_dfr(
  significant_models,
  
  function(models, phenotype) {
    
    emm <- emmeans(
      models$period,
      ~ Period
    )
    
    comparisons <- contrast(
      emm,
      method = period_contrasts,
      adjust = "holm"
    )
    
    as.data.frame(
      summary(
        comparisons,
        type = "response"
      )
    ) %>%
      mutate(
        Phenotype = phenotype,
        .before = 1
      )
  }
)

phenotype_posthoc_mixed


# ------------------------------------------------------------
# 35. Check post-hoc results
# ------------------------------------------------------------

phenotype_posthoc_summary <- phenotype_posthoc_mixed %>%
  summarise(
    n_comparisons = n(),
    
    n_missing_p = sum(
      is.na(p.value)
    ),
    
    n_significant = sum(
      p.value < 0.05,
      na.rm = TRUE
    )
  )

phenotype_posthoc_summary


# ------------------------------------------------------------
# 36. Model-adjusted resistance estimates and 95% CIs
# ------------------------------------------------------------

phenotype_emm <- purrr::imap_dfr(
  significant_models,
  
  function(models, phenotype) {
    
    emm <- emmeans(
      models$period,
      ~ Period
    )
    
    out <- as.data.frame(
      confint(
        emm,
        type = "response"
      )
    )
    
    estimate_col <- setdiff(
      names(out),
      c(
        "Period",
        "SE",
        "df",
        "asymp.LCL",
        "asymp.UCL",
        "lower.CL",
        "upper.CL"
      )
    )[1]
    
    lower_col <- intersect(
      c(
        "asymp.LCL",
        "lower.CL"
      ),
      names(out)
    )[1]
    
    upper_col <- intersect(
      c(
        "asymp.UCL",
        "upper.CL"
      ),
      names(out)
    )[1]
    
    tibble(
      Phenotype = phenotype,
      Period = out$Period,
      
      estimate = 100 * out[[estimate_col]],
      lower = 100 * out[[lower_col]],
      upper = 100 * out[[upper_col]]
    )
  }
)

phenotype_emm


# ------------------------------------------------------------
# 37. Identify significant period contrasts
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# 38. Compact letters for pairwise comparisons
# ------------------------------------------------------------

# Shared letters: no statistically detected difference.
# No shared letters: significant difference after Holm correction.
#
# The letters refer to significance groups within each phenotype,
# not to particular study periods.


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


# ------------------------------------------------------------
# 39. Combine model estimates and significance letters
# ------------------------------------------------------------

phenotype_reporting_data <- phenotype_emm %>%
  left_join(
    phenotype_letters,
    by = c(
      "Phenotype",
      "Period"
    )
  ) %>%
  mutate(
    Period = factor(
      Period,
      levels = c(
        "Pre-COVID",
        "COVID",
        "Post-COVID"
      )
    )
  )

phenotype_reporting_data


# ============================================================
# FINAL REPORT TABLE
# ============================================================


# ------------------------------------------------------------
# 40. Prepare the significant-phenotype results table
# ------------------------------------------------------------

phenotype_results_table <- phenotype_reporting_data %>%
  mutate(
    estimate_ci = sprintf(
      "%.1f%% [%.1f–%.1f] %s",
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


# ------------------------------------------------------------
# 41. Format names and FDR-adjusted p-values
# ------------------------------------------------------------

phenotype_results_table_clean <- phenotype_results_table %>%
  mutate(
    Phenotype = str_replace_all(
      Phenotype,
      c(
        "Escherichia coli" =
          "E. coli",
        
        "Klebsiella pneumoniae" =
          "K. pneumoniae",
        
        "Pseudomonas aeruginosa" =
          "P. aeruginosa",
        
        "Enterococcus faecalis" =
          "E. faecalis",
        
        "Enterococcus faecium" =
          "E. faecium",
        
        "Staphylococcus aureus" =
          "S. aureus",
        
        "Meticillin \\(MRSA\\)" =
          "MRSA",
        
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
    `Pre-COVID`,
    COVID,
    `Post-COVID`,
    chisq,
    p_FDR_display
  )

phenotype_results_table_clean


# ------------------------------------------------------------
# 42. Publication-style results table
# ------------------------------------------------------------

phenotype_results_gt <- phenotype_results_table_clean %>%
  gt::gt() %>%
  
  gt::cols_label(
    Phenotype = "Phenotype",
    
    `Pre-COVID` = "Pre-COVID",
    
    COVID = "COVID",
    
    `Post-COVID` = "Post-COVID",
    
    chisq = gt::html(
      "&chi;<sup>2</sup>"
    ),
    
    p_FDR_display = "FDR-adjusted p"
  ) %>%
  
  gt::fmt_number(
    columns = chisq,
    decimals = 2
  ) %>%
  
  gt::cols_align(
    align = "left",
    columns = Phenotype
  ) %>%
  
  gt::cols_align(
    align = "center",
    columns = c(
      `Pre-COVID`,
      COVID,
      `Post-COVID`,
      chisq,
      p_FDR_display
    )
  ) %>%
  
  gt::tab_header(
    title =
      "Temporal changes in antimicrobial resistance by phenotype",
    
    subtitle =
      "Model-adjusted resistance estimates with 95% confidence intervals"
  ) %>%
  
  gt::tab_source_note(
    source_note = gt::md(
      paste0(
        "*Values are model-adjusted resistance percentages ",
        "with 95% confidence intervals. ",
        "Letters indicate pairwise significance groups ",
        "within each phenotype. ",
        "Periods sharing at least one letter have no ",
        "statistically detected difference; ",
        "periods with no letters in common differ ",
        "significantly after Holm adjustment (p < 0.05). ",
        "Overall period-effect p-values were adjusted ",
        "using the Benjamini–Hochberg FDR procedure.*"
      )
    )
  ) %>%
  
  gt::tab_options(
    table.font.size = 11,
    heading.title.font.size = 14,
    heading.subtitle.font.size = 11,
    data_row.padding = gt::px(4)
  )

phenotype_results_gt