# ============================================================
# TOPIC 2 | Antibiotic consumption across COVID-19 periods
# 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)


period_levels <- c(
  "Pre-COVID",
  "COVID",
  "Post-COVID"
)

sector_levels <- c(
  "Total",
  "Community",
  "Hospital"
)


# ============================================================
# 1. LOAD DATA
# ============================================================

consumption_analysis <- readRDS(
  "data/consumption_final.rds"
) %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% sector_levels
  ) %>%
  mutate(
    Sector = factor(
      Sector,
      levels = sector_levels
    ),
    Period = factor(
      Period,
      levels = period_levels
    )
  ) %>%
  filter(
    !is.na(Country),
    !is.na(Period)
  )


# Basic check
dim(consumption_analysis)

unique(consumption_analysis$Sector)

range(
  consumption_analysis$Year,
  na.rm = TRUE
)


# ============================================================
# 2. INITIAL DATA QUALITY CONTROL
# ============================================================

# ------------------------------------------------------------
# 2A. Zero or negative consumption values
# ------------------------------------------------------------

qc_zero_negative <- consumption_analysis %>%
  filter(
    !is.na(Consumption),
    Consumption <= 0
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Consumption,
    Period
  ) %>%
  arrange(
    Country,
    Sector,
    Year
  )

qc_zero_negative


# ------------------------------------------------------------
# 2B. Missing observations
# ------------------------------------------------------------

qc_missing <- consumption_analysis %>%
  filter(
    is.na(Consumption)
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Period
  ) %>%
  arrange(
    Sector,
    Country,
    Year
  )

qc_missing


# ------------------------------------------------------------
# 2C. Large year-to-year changes
#
# >50% is used only as a screening rule.
# A flagged observation is not automatically removed.
# ------------------------------------------------------------

qc_annual_changes <- consumption_analysis %>%
  arrange(
    Country,
    Sector,
    Year
  ) %>%
  group_by(
    Country,
    Sector
  ) %>%
  mutate(
    Previous_consumption =
      lag(Consumption),
    
    Absolute_change =
      Consumption -
      Previous_consumption,
    
    Relative_change_percent =
      100 *
      (Consumption -
         Previous_consumption) /
      Previous_consumption
  ) %>%
  ungroup() %>%
  filter(
    !is.na(Relative_change_percent),
    is.finite(Relative_change_percent),
    abs(Relative_change_percent) > 50
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Previous_consumption,
    Consumption,
    Absolute_change,
    Relative_change_percent
  ) %>%
  arrange(
    desc(
      abs(Relative_change_percent)
    )
  )

qc_annual_changes


# ============================================================
# 3. VERIFIED DATA CORRECTION
# ============================================================

# The initial QC identified Cyprus 2023 Total J01 = 0.
#
# The original ECDC source was checked and confirmed that
# Cyprus did not report total J01 consumption for 2023.
#
# Therefore the value is treated as missing rather than zero.

consumption_analysis <- consumption_analysis %>%
  mutate(
    Consumption = if_else(
      Country == "Cyprus" &
        Year == 2023 &
        Sector == "Total",
      NA_real_,
      Consumption
    )
  )


# ============================================================
# 4. QC AFTER VERIFIED CORRECTION
# ============================================================

# ------------------------------------------------------------
# 4A. Zero or negative values
# ------------------------------------------------------------

qc_zero_negative_after <- consumption_analysis %>%
  filter(
    !is.na(Consumption),
    Consumption <= 0
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Consumption
  )

qc_zero_negative_after


# ------------------------------------------------------------
# 4B. Large year-to-year changes
# ------------------------------------------------------------

qc_annual_changes_after <- consumption_analysis %>%
  arrange(
    Country,
    Sector,
    Year
  ) %>%
  group_by(
    Country,
    Sector
  ) %>%
  mutate(
    Previous_consumption =
      lag(Consumption),
    
    Absolute_change =
      Consumption -
      Previous_consumption,
    
    Relative_change_percent =
      100 *
      (Consumption -
         Previous_consumption) /
      Previous_consumption
  ) %>%
  ungroup() %>%
  filter(
    !is.na(Relative_change_percent),
    is.finite(Relative_change_percent),
    abs(Relative_change_percent) > 50
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Previous_consumption,
    Consumption,
    Absolute_change,
    Relative_change_percent
  ) %>%
  arrange(
    desc(
      abs(Relative_change_percent)
    )
  )

qc_annual_changes_after


# ------------------------------------------------------------
# 4C. Missing observations after correction
# ------------------------------------------------------------

qc_missing_after <- consumption_analysis %>%
  filter(
    is.na(Consumption)
  ) %>%
  select(
    Country,
    Year,
    Sector,
    Period
  ) %>%
  arrange(
    Sector,
    Country,
    Year
  )

qc_missing_after


# ============================================================
# 5. COUNTRY-LEVEL PERIOD MEANS
# ============================================================

consumption_period <- consumption_analysis %>%
  group_by(
    Country,
    Sector,
    Period
  ) %>%
  summarise(
    
    Mean_consumption = if (
      all(is.na(Consumption))
    ) {
      NA_real_
    } else {
      mean(
        Consumption,
        na.rm = TRUE
      )
    },
    
    Years_available =
      sum(
        !is.na(Consumption)
      ),
    
    .groups = "drop"
  )


# ============================================================
# 6. PERIOD COVERAGE
# ============================================================

# ------------------------------------------------------------
# 6A. Distribution of available years
# ------------------------------------------------------------

coverage_distribution <- consumption_period %>%
  count(
    Sector,
    Period,
    Years_available
  ) %>%
  arrange(
    Sector,
    Period,
    desc(Years_available)
  )

coverage_distribution


# ------------------------------------------------------------
# 6B. Coverage by country
# ------------------------------------------------------------

coverage_by_country <- consumption_period %>%
  select(
    Country,
    Sector,
    Period,
    Years_available
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = Years_available
  ) %>%
  arrange(
    Sector,
    Country
  )

coverage_by_country


# ------------------------------------------------------------
# 6C. Incomplete country-period combinations
# ------------------------------------------------------------

coverage_incomplete <- coverage_by_country %>%
  filter(
    `Pre-COVID` < 6 |
      COVID < 3 |
      `Post-COVID` < 3
  )

coverage_incomplete


# ============================================================
# 7. DESCRIPTIVE STATISTICS
#
# Uses all available country-level period means.
# This is descriptive only and does not define the
# inferential sample.
# ============================================================

descriptive_table <- consumption_period %>%
  group_by(
    Sector,
    Period
  ) %>%
  summarise(
    
    Countries =
      sum(
        !is.na(Mean_consumption)
      ),
    
    Mean =
      mean(
        Mean_consumption,
        na.rm = TRUE
      ),
    
    SD =
      sd(
        Mean_consumption,
        na.rm = TRUE
      ),
    
    Median =
      median(
        Mean_consumption,
        na.rm = TRUE
      ),
    
    Q1 =
      quantile(
        Mean_consumption,
        probs = 0.25,
        na.rm = TRUE
      ),
    
    Q3 =
      quantile(
        Mean_consumption,
        probs = 0.75,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

descriptive_table


# ============================================================
# 8. PRIMARY INFERENTIAL SAMPLE
#
# Primary analysis requires complete annual observations
# within all three study periods:
#
# Pre-COVID:   6/6 years
# COVID:       3/3 years
# Post-COVID:  3/3 years
# ============================================================

consumption_primary <- consumption_period %>%
  mutate(
    
    Full_period = case_when(
      
      Period == "Pre-COVID" &
        Years_available == 6 ~ TRUE,
      
      Period == "COVID" &
        Years_available == 3 ~ TRUE,
      
      Period == "Post-COVID" &
        Years_available == 3 ~ TRUE,
      
      TRUE ~ FALSE
    )
  ) %>%
  group_by(
    Country,
    Sector
  ) %>%
  filter(
    all(Full_period)
  ) %>%
  ungroup() %>%
  select(
    Country,
    Sector,
    Period,
    Mean_consumption
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = Mean_consumption
  )


# Number of countries in primary sample
primary_n <- consumption_primary %>%
  count(
    Sector,
    name = "Countries_primary"
  )

primary_n


# ============================================================
# 9. ASSUMPTION CHECKS
# ============================================================

# Repeated-measures ANOVA concerns differences within countries,
# therefore normality is assessed for within-country contrasts.


# ------------------------------------------------------------
# 9A. Calculate within-country differences
# ------------------------------------------------------------

differences <- consumption_primary %>%
  transmute(
    Country,
    Sector,
    
    Pre_to_COVID =
      COVID -
      `Pre-COVID`,
    
    COVID_to_Post =
      `Post-COVID` -
      COVID,
    
    Pre_to_Post =
      `Post-COVID` -
      `Pre-COVID`
  )


differences_long <- differences %>%
  pivot_longer(
    cols = c(
      Pre_to_COVID,
      COVID_to_Post,
      Pre_to_Post
    ),
    names_to = "Contrast",
    values_to = "Difference"
  ) %>%
  mutate(
    Contrast = recode(
      Contrast,
      
      Pre_to_COVID =
        "COVID minus Pre-COVID",
      
      COVID_to_Post =
        "Post-COVID minus COVID",
      
      Pre_to_Post =
        "Post-COVID minus Pre-COVID"
    )
  )


# ------------------------------------------------------------
# 9B. Shapiro-Wilk normality tests
# ------------------------------------------------------------

normality_table <- differences_long %>%
  group_by(
    Sector,
    Contrast
  ) %>%
  summarise(
    
    W =
      shapiro.test(
        Difference
      )$statistic,
    
    P_value =
      shapiro.test(
        Difference
      )$p.value,
    
    .groups = "drop"
  )

normality_table


# ------------------------------------------------------------
# 9C. Outlier screening for within-country differences
# ------------------------------------------------------------

outlier_table <- differences_long %>%
  group_by(
    Sector,
    Contrast
  ) %>%
  identify_outliers(
    Difference
  ) %>%
  ungroup()

outlier_table


# ------------------------------------------------------------
# 9D. Q-Q plots
# ------------------------------------------------------------

qq_plot <- ggplot(
  differences_long,
  aes(
    sample = Difference
  )
) +
  stat_qq() +
  stat_qq_line() +
  facet_grid(
    Sector ~ Contrast,
    scales = "free"
  ) +
  labs(
    title =
      "Q-Q plots of within-country period differences",
    x =
      "Theoretical quantiles",
    y =
      "Observed quantiles"
  ) +
  theme_minimal()

qq_plot

normality_table
outlier_table
qq_plot
anova_diagnostics

# ============================================================
# 10. PRIMARY INFERENTIAL ANALYSIS
# Friedman test
# ============================================================

friedman_results <- list()

for (s in sector_levels) {
  
  data_sector <- consumption_primary %>%
    filter(Sector == s)
  
  friedman_results[[s]] <- friedman.test(
    as.matrix(
      data_sector %>%
        select(
          `Pre-COVID`,
          COVID,
          `Post-COVID`
        )
    )
  )
}

friedman_results


# ============================================================
# 11. POST-HOC PAIRED WILCOXON TESTS
# Holm correction within each sector
# ============================================================

comparisons <- list(
  c("Pre-COVID", "COVID"),
  c("COVID", "Post-COVID"),
  c("Pre-COVID", "Post-COVID")
)


wilcoxon_results <- bind_rows(
  lapply(
    sector_levels,
    function(s) {
      
      data_sector <- consumption_primary %>%
        filter(Sector == s)
      
      bind_rows(
        lapply(
          comparisons,
          function(comparison) {
            
            first <- comparison[1]
            second <- comparison[2]
            
            test <- wilcox.test(
              data_sector[[second]],
              data_sector[[first]],
              paired = TRUE,
              exact = FALSE
            )
            
            tibble(
              Sector = s,
              Comparison = paste(
                second,
                "minus",
                first
              ),
              P_value = test$p.value
            )
          }
        )
      )
    }
  )
) %>%
  group_by(Sector) %>%
  mutate(
    Adjusted_p_Holm = p.adjust(
      P_value,
      method = "holm"
    )
  ) %>%
  ungroup()

wilcoxon_results

# ============================================================
# 12. FRIEDMAN EFFECT SIZE
# Kendall's W
# ============================================================

friedman_effect_size <- list()

for (s in sector_levels) {
  
  data_long <- consumption_primary %>%
    filter(Sector == s) %>%
    select(
      Country,
      `Pre-COVID`,
      COVID,
      `Post-COVID`
    ) %>%
    pivot_longer(
      cols = c(
        `Pre-COVID`,
        COVID,
        `Post-COVID`
      ),
      names_to = "Period",
      values_to = "Consumption"
    ) %>%
    mutate(
      Period = factor(
        Period,
        levels = period_levels
      )
    )
  
  friedman_effect_size[[s]] <- data_long %>%
    friedman_effsize(
      Consumption ~ Period | Country
    )
}

friedman_effect_size

primary_period_summary <- consumption_primary %>%
  pivot_longer(
    cols = c(
      `Pre-COVID`,
      COVID,
      `Post-COVID`
    ),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  group_by(
    Sector,
    Period
  ) %>%
  summarise(
    Median = median(Consumption),
    Q1 = quantile(Consumption, 0.25),
    Q3 = quantile(Consumption, 0.75),
    .groups = "drop"
  )

primary_period_summary

# ============================================================
# 13. MISSING-DATA SENSITIVITY ANALYSIS
#
# Primary analysis used only countries with complete annual
# coverage in all three periods.
#
# Sensitivity analysis includes countries with at least one
# available observation in each period.
# ============================================================

consumption_sensitivity <- consumption_period %>%
  select(
    Country,
    Sector,
    Period,
    Mean_consumption
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = Mean_consumption
  ) %>%
  filter(
    !is.na(`Pre-COVID`),
    !is.na(COVID),
    !is.na(`Post-COVID`)
  )


# ------------------------------------------------------------
# 13A. Compare sample sizes
# ------------------------------------------------------------

sensitivity_n <- consumption_sensitivity %>%
  count(
    Sector,
    name = "Countries_sensitivity"
  )


sample_size_comparison <- primary_n %>%
  left_join(
    sensitivity_n,
    by = "Sector"
  )

sample_size_comparison


# ------------------------------------------------------------
# 13B. Compare period means between primary and
# sensitivity samples
# ------------------------------------------------------------

primary_means <- consumption_primary %>%
  pivot_longer(
    cols = c(
      `Pre-COVID`,
      COVID,
      `Post-COVID`
    ),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  group_by(
    Sector,
    Period
  ) %>%
  summarise(
    Mean_primary =
      mean(Consumption),
    .groups = "drop"
  )


sensitivity_means <- consumption_sensitivity %>%
  pivot_longer(
    cols = c(
      `Pre-COVID`,
      COVID,
      `Post-COVID`
    ),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  group_by(
    Sector,
    Period
  ) %>%
  summarise(
    Mean_sensitivity =
      mean(Consumption),
    .groups = "drop"
  )


sensitivity_mean_comparison <- primary_means %>%
  left_join(
    sensitivity_means,
    by = c(
      "Sector",
      "Period"
    )
  ) %>%
  mutate(
    Absolute_difference =
      Mean_sensitivity -
      Mean_primary,
    
    Relative_difference =
      100 *
      Absolute_difference /
      Mean_primary
  )

sensitivity_mean_comparison


# ============================================================
# 14. SENSITIVITY: FRIEDMAN TESTS
# ============================================================

friedman_sensitivity <- list()

for (s in sector_levels) {
  
  data_sector <- consumption_sensitivity %>%
    filter(
      Sector == s
    )
  
  friedman_sensitivity[[s]] <- friedman.test(
    as.matrix(
      data_sector %>%
        select(
          `Pre-COVID`,
          COVID,
          `Post-COVID`
        )
    )
  )
}

friedman_sensitivity


# ============================================================
# 15. SENSITIVITY: FRIEDMAN EFFECT SIZE
# Kendall's W
# ============================================================

friedman_effect_size_sensitivity <- list()

for (s in sector_levels) {
  
  data_long <- consumption_sensitivity %>%
    filter(
      Sector == s
    ) %>%
    select(
      Country,
      `Pre-COVID`,
      COVID,
      `Post-COVID`
    ) %>%
    pivot_longer(
      cols = c(
        `Pre-COVID`,
        COVID,
        `Post-COVID`
      ),
      names_to = "Period",
      values_to = "Consumption"
    ) %>%
    mutate(
      Period = factor(
        Period,
        levels = period_levels
      )
    )
  
  friedman_effect_size_sensitivity[[s]] <-
    data_long %>%
    friedman_effsize(
      Consumption ~ Period | Country
    )
}

friedman_effect_size_sensitivity


# ============================================================
# 16. SENSITIVITY: PAIRED WILCOXON POST-HOC TESTS
# Holm correction within each sector
# ============================================================

wilcoxon_sensitivity <- bind_rows(
  lapply(
    sector_levels,
    function(s) {
      
      data_sector <- consumption_sensitivity %>%
        filter(
          Sector == s
        )
      
      bind_rows(
        lapply(
          comparisons,
          function(comparison) {
            
            first <- comparison[1]
            second <- comparison[2]
            
            test <- wilcox.test(
              data_sector[[second]],
              data_sector[[first]],
              paired = TRUE,
              exact = FALSE
            )
            
            tibble(
              Sector = s,
              
              Comparison =
                paste(
                  second,
                  "minus",
                  first
                ),
              
              P_value =
                test$p.value
            )
          }
        )
      )
    }
  )
) %>%
  group_by(
    Sector
  ) %>%
  mutate(
    Adjusted_p_Holm =
      p.adjust(
        P_value,
        method = "holm"
      )
  ) %>%
  ungroup()

wilcoxon_sensitivity


# ============================================================
# 17. COMPARE PRIMARY AND SENSITIVITY POST-HOC RESULTS
# ============================================================

wilcoxon_comparison <- wilcoxon_results %>%
  select(
    Sector,
    Comparison,
    Adjusted_p_Holm_primary =
      Adjusted_p_Holm
  ) %>%
  left_join(
    wilcoxon_sensitivity %>%
      select(
        Sector,
        Comparison,
        Adjusted_p_Holm_sensitivity =
          Adjusted_p_Holm
      ),
    by = c(
      "Sector",
      "Comparison"
    )
  )

wilcoxon_comparison
