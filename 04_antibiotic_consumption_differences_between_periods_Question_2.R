# ============================================================
# 04. ANTIBIOTIC CONSUMPTION ACROSS PANDEMIC PERIODS
# EU/EEA countries, 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)

period_levels <- c("Pre-COVID", "COVID", "Post-COVID")
sector_levels <- c("Total", "Community", "Hospital")


# ============================================================
# PART A. DATA PREPARATION
# ============================================================

# ------------------------------------------------------------
# 1. Load and select systemic antibiotic consumption data
# ------------------------------------------------------------

consumption_analysis <- readRDS("data/consumption_final.rds") %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% sector_levels,
    Year %in% 2014:2025,
    !is.na(Country),
    !is.na(Period)
  ) %>%
  mutate(
    Sector = factor(Sector, levels = sector_levels),
    Period = factor(Period, levels = period_levels)
  )


# ------------------------------------------------------------
# 2. Data quality assessment
# ------------------------------------------------------------

# Check duplicate country-year-sector observations.

consumption_duplicates <- consumption_analysis %>%
  count(Country, Year, Sector) %>%
  filter(n > 1)

consumption_duplicates

stopifnot(nrow(consumption_duplicates) == 0L)


# Identify zero consumption values across all countries.

zero_consumption <- consumption_analysis %>%
  filter(Consumption == 0) %>%
  arrange(Country, Year, Sector)

zero_consumption


# The only zero J01 observation (Cyprus, Total, 2023)
# was previously verified against the original ECDC source
# and identified as missing rather than zero consumption.

consumption_analysis <- consumption_analysis %>%
  mutate(
    Consumption = na_if(Consumption, 0)
  )


# Screen for unusually large changes between consecutive years.
# The 50% threshold is used for screening only.

qc_annual_changes <- consumption_analysis %>%
  group_by(Country, Sector) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    Previous_year = lag(Year),
    Previous_consumption = lag(Consumption),
    Absolute_change = Consumption - Previous_consumption,
    Relative_change_percent =
      100 * (Consumption / Previous_consumption - 1)
  ) %>%
  ungroup() %>%
  filter(
    Year - Previous_year == 1,
    is.finite(Relative_change_percent),
    abs(Relative_change_percent) > 50
  ) %>%
  select(
    Country, Year, Sector,
    Previous_consumption, Consumption,
    Absolute_change, Relative_change_percent
  ) %>%
  arrange(desc(abs(Relative_change_percent)))

print(qc_annual_changes, n = Inf, width = Inf)


# ------------------------------------------------------------
# 3. Calculate country-level period means
# ------------------------------------------------------------

consumption_period <- consumption_analysis %>%
  group_by(Country, Sector, Period) %>%
  summarise(
    Mean_consumption = if (all(is.na(Consumption))) {
      NA_real_
    } else {
      mean(Consumption, na.rm = TRUE)
    },
    Years_available = n_distinct(
      Year[!is.na(Consumption)]
    ),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 4. Assess data availability across study periods
# ------------------------------------------------------------

coverage_by_country <- consumption_period %>%
  select(Country, Sector, Period, Years_available) %>%
  pivot_wider(
    names_from = Period,
    values_from = Years_available,
    names_expand = TRUE,
    values_fill = 0L
  ) %>%
  arrange(Sector, Country)

print(coverage_by_country, n = Inf)


# Distribution of available years within each period.

coverage_distribution <- consumption_period %>%
  count(Sector, Period, Years_available) %>%
  arrange(Sector, Period, desc(Years_available))

print(coverage_distribution, n = Inf)


# ============================================================
# PART B. DESCRIPTIVE ANALYSIS AND SAMPLE DEFINITION
# ============================================================

# ------------------------------------------------------------
# 5. Descriptive statistics using all available period means
# ------------------------------------------------------------

# These summaries describe all available observations
# and do not define the primary inferential sample.

descriptive_table <- consumption_period %>%
  group_by(Sector, Period) %>%
  summarise(
    Countries = sum(!is.na(Mean_consumption)),
    Mean = mean(Mean_consumption, na.rm = TRUE),
    SD = sd(Mean_consumption, na.rm = TRUE),
    Median = median(Mean_consumption, na.rm = TRUE),
    Q1 = quantile(Mean_consumption, 0.25, na.rm = TRUE),
    Q3 = quantile(Mean_consumption, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

print(descriptive_table, n = Inf, width = Inf)


# ------------------------------------------------------------
# 6. Define the primary and sensitivity samples
# ------------------------------------------------------------

# The primary sample requires complete annual coverage:
# Pre-COVID: 6 years; COVID: 3 years; Post-COVID: 3 years.

complete_countries <- coverage_by_country %>%
  filter(
    `Pre-COVID` == 6,
    COVID == 3,
    `Post-COVID` == 3
  ) %>%
  select(Country, Sector)


# Prepare matched country-level observations.

consumption_wide <- consumption_period %>%
  select(Country, Sector, Period, Mean_consumption) %>%
  pivot_wider(
    names_from = Period,
    values_from = Mean_consumption,
    names_expand = TRUE
  ) %>%
  arrange(Sector, Country)


consumption_primary <- consumption_wide %>%
  semi_join(
    complete_countries,
    by = c("Country", "Sector")
  )


# The sensitivity sample requires at least one valid
# observation in each of the three study periods.

consumption_sensitivity <- consumption_wide %>%
  filter(
    if_all(all_of(period_levels), ~ !is.na(.x))
  )


# Compare the analytical sample sizes.

primary_n <- consumption_primary %>%
  count(Sector, name = "Countries_primary")

sensitivity_n <- consumption_sensitivity %>%
  count(Sector, name = "Countries_sensitivity")

sample_size_comparison <- primary_n %>%
  left_join(sensitivity_n, by = "Sector")

sample_size_comparison


# ------------------------------------------------------------
# 7. Descriptive statistics for the primary sample
# ------------------------------------------------------------

primary_long <- consumption_primary %>%
  pivot_longer(
    cols = all_of(period_levels),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  mutate(
    Period = factor(Period, levels = period_levels)
  )


primary_period_summary <- primary_long %>%
  group_by(Sector, Period) %>%
  summarise(
    Countries = n(),
    Mean = mean(Consumption),
    SD = sd(Consumption),
    Median = median(Consumption),
    Q1 = quantile(Consumption, 0.25),
    Q3 = quantile(Consumption, 0.75),
    .groups = "drop"
  )

print(primary_period_summary, n = Inf, width = Inf)


# ============================================================
# PART C. ASSUMPTION CHECKS AND METHOD SELECTION
# ============================================================

# ------------------------------------------------------------
# 8. Calculate within-country period differences
# ------------------------------------------------------------

# Normality is assessed for within-country contrasts
# when considering a parametric repeated-measures approach.

differences <- consumption_primary %>%
  transmute(
    Country,
    Sector,
    `COVID minus Pre-COVID` = COVID - `Pre-COVID`,
    `Post-COVID minus COVID` = `Post-COVID` - COVID,
    `Post-COVID minus Pre-COVID` =
      `Post-COVID` - `Pre-COVID`
  )


contrast_levels <- c(
  "COVID minus Pre-COVID",
  "Post-COVID minus COVID",
  "Post-COVID minus Pre-COVID"
)


differences_long <- differences %>%
  pivot_longer(
    cols = all_of(contrast_levels),
    names_to = "Contrast",
    values_to = "Difference"
  ) %>%
  mutate(
    Contrast = factor(Contrast, levels = contrast_levels)
  )


# ------------------------------------------------------------
# 9. Normality and outlier diagnostics
# ------------------------------------------------------------

normality_table <- differences_long %>%
  group_by(Sector, Contrast) %>%
  group_modify(~ {
    test <- shapiro.test(.x$Difference)
    
    tibble(
      W = unname(test$statistic),
      P_value = test$p.value
    )
  }) %>%
  ungroup()

print(normality_table, n = Inf)


outlier_table <- differences_long %>%
  group_by(Sector, Contrast) %>%
  identify_outliers(Difference) %>%
  ungroup()

print(outlier_table, n = Inf)


# ------------------------------------------------------------
# 10. Q-Q plots of within-country differences
# ------------------------------------------------------------

qq_plot <- ggplot(
  differences_long,
  aes(sample = Difference)
) +
  stat_qq() +
  stat_qq_line() +
  facet_grid(
    Sector ~ Contrast,
    scales = "free"
  ) +
  labs(
    title = "Q-Q plots of within-country period differences",
    x = "Theoretical quantiles",
    y = "Observed quantiles"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20)
  )

qq_plot


# Normality was not consistently supported, and several
# outlying within-country differences were identified.
# A rank-based repeated-measures approach was therefore
# selected instead of repeated-measures ANOVA.
#
# Independence between countries is a design assumption.
# Valid outlying observations are retained.


# ============================================================
# PART D. STATISTICAL HYPOTHESIS TESTING
# ============================================================

# ------------------------------------------------------------
# 11. Friedman test and Kendall's W effect size
# ------------------------------------------------------------

# H0: Consumption distributions do not differ across periods.
# H1: At least one period differs.
#
# Kendall's W = Friedman statistic / [n * (k - 1)],
# where n is the number of countries and k is the
# number of study periods.

run_friedman <- function(data) {
  
  data %>%
    group_by(Sector) %>%
    group_modify(~ {
      
      test <- friedman.test(
        as.matrix(.x[, period_levels])
      )
      
      n_countries <- nrow(.x)
      k <- length(period_levels)
      
      tibble(
        Countries = n_countries,
        Statistic = unname(test$statistic),
        DF = unname(test$parameter),
        P_value = test$p.value,
        Kendalls_W =
          unname(test$statistic) / (n_countries * (k - 1))
      )
      
    }) %>%
    ungroup()
}


friedman_results <- run_friedman(consumption_primary)

print(friedman_results, width = Inf)


# ------------------------------------------------------------
# 12. Paired Wilcoxon signed-rank post-hoc tests
# ------------------------------------------------------------

# Pairwise comparisons preserve the matching by country.
# Holm adjustment is applied across the three contrasts
# within each sector.

comparisons <- list(
  c("Pre-COVID", "COVID"),
  c("COVID", "Post-COVID"),
  c("Pre-COVID", "Post-COVID")
)


run_wilcoxon <- function(data) {
  
  data %>%
    group_by(Sector) %>%
    group_modify(~ {
      
      sector_data <- .x
      
      bind_rows(
        lapply(comparisons, function(comparison) {
          
          first <- comparison[1]
          second <- comparison[2]
          
          difference <-
            sector_data[[second]] - sector_data[[first]]
          
          test <- wilcox.test(
            sector_data[[second]],
            sector_data[[first]],
            paired = TRUE,
            alternative = "two.sided",
            exact = FALSE
          )
          
          tibble(
            Comparison = paste(second, "minus", first),
            Countries = length(difference),
            Median_difference = median(difference),
            Statistic = unname(test$statistic),
            P_value = test$p.value
          )
          
        })
      )
      
    }) %>%
    mutate(
      Adjusted_p_Holm = p.adjust(P_value, method = "holm"),
      Significant = Adjusted_p_Holm < 0.05
    ) %>%
    ungroup()
}


wilcoxon_results <- run_wilcoxon(consumption_primary)

print(wilcoxon_results, n = Inf, width = Inf)


# ------------------------------------------------------------
# 13. Main results table
# ------------------------------------------------------------

primary_results_table <- primary_period_summary %>%
  mutate(
    Median_Q1_Q3 = sprintf(
      "%.2f [%.2f–%.2f]",
      Median, Q1, Q3
    )
  ) %>%
  select(Sector, Period, Median_Q1_Q3) %>%
  pivot_wider(
    names_from = Period,
    values_from = Median_Q1_Q3
  ) %>%
  left_join(
    friedman_results %>%
      select(
        Sector, Countries, Statistic,
        DF, P_value, Kendalls_W
      ),
    by = "Sector"
  ) %>%
  select(
    Sector, Countries,
    all_of(period_levels),
    Statistic, DF, P_value, Kendalls_W
  )

print(primary_results_table, width = Inf)


# ============================================================
# PART E. MISSING-DATA SENSITIVITY ANALYSIS
# ============================================================

# ------------------------------------------------------------
# 14. Compare period means between analytical samples
# ------------------------------------------------------------

sensitivity_long <- consumption_sensitivity %>%
  pivot_longer(
    cols = all_of(period_levels),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  mutate(
    Period = factor(Period, levels = period_levels)
  )


sensitivity_means <- sensitivity_long %>%
  group_by(Sector, Period) %>%
  summarise(
    Mean_sensitivity = mean(Consumption),
    .groups = "drop"
  )


sensitivity_mean_comparison <- primary_period_summary %>%
  select(
    Sector,
    Period,
    Mean_primary = Mean
  ) %>%
  left_join(
    sensitivity_means,
    by = c("Sector", "Period")
  ) %>%
  mutate(
    Absolute_difference = Mean_sensitivity - Mean_primary,
    Relative_difference =
      100 * Absolute_difference / Mean_primary
  )

print(sensitivity_mean_comparison, n = Inf, width = Inf)


# ------------------------------------------------------------
# 15. Repeat statistical tests in the sensitivity sample
# ------------------------------------------------------------

friedman_sensitivity <- run_friedman(consumption_sensitivity)

wilcoxon_sensitivity <- run_wilcoxon(consumption_sensitivity)

print(friedman_sensitivity, width = Inf)

print(wilcoxon_sensitivity, n = Inf, width = Inf)


# ------------------------------------------------------------
# 16. Compare primary and sensitivity Friedman results
# ------------------------------------------------------------

friedman_comparison <- friedman_results %>%
  select(
    Sector,
    Countries_primary = Countries,
    P_primary = P_value,
    W_primary = Kendalls_W
  ) %>%
  left_join(
    friedman_sensitivity %>%
      select(
        Sector,
        Countries_sensitivity = Countries,
        P_sensitivity = P_value,
        W_sensitivity = Kendalls_W
      ),
    by = "Sector"
  ) %>%
  mutate(
    Same_conclusion =
      (P_primary < 0.05) == (P_sensitivity < 0.05)
  )

print(friedman_comparison, width = Inf)


# ------------------------------------------------------------
# 17. Compare primary and sensitivity post-hoc results
# ------------------------------------------------------------

wilcoxon_comparison <- wilcoxon_results %>%
  select(
    Sector,
    Comparison,
    Adjusted_p_Holm_primary = Adjusted_p_Holm
  ) %>%
  left_join(
    wilcoxon_sensitivity %>%
      select(
        Sector,
        Comparison,
        Adjusted_p_Holm_sensitivity = Adjusted_p_Holm
      ),
    by = c("Sector", "Comparison")
  ) %>%
  mutate(
    Same_conclusion =
      (Adjusted_p_Holm_primary < 0.05) ==
      (Adjusted_p_Holm_sensitivity < 0.05)
  )

print(wilcoxon_comparison, n = Inf, width = Inf)


# ============================================================
# PART F. VISUALISATION
# ============================================================

# ------------------------------------------------------------
# 18. Country-level consumption trajectories across periods
# ------------------------------------------------------------

# Thin lines represent individual countries.
# The thick line represents the country-level mean.
# Only countries from the primary analytical sample are shown.

p_period <- ggplot(
  primary_long,
  aes(x = Period, y = Consumption)
) +
  geom_line(
    aes(group = Country),
    colour = "grey75",
    alpha = 0.5,
    linewidth = 0.4
  ) +
  geom_point(
    colour = "grey70",
    alpha = 0.5,
    size = 1.2
  ) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "line",
    colour = "#365E73",
    linewidth = 1
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    colour = "#365E73",
    size = 2.5
  ) +
  facet_wrap(
    ~ Sector,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    title = "Antibiotic consumption across COVID-19 periods",
    subtitle = "Country-level period means; thin lines represent countries",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    strip.text = element_text(size = 20),
    panel.grid.minor = element_blank()
  )

p_period
