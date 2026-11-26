# =============================================================================
# Antibiotic class contributions to consumption changes (2014–2025)
# =============================================================================
# Total sector (community and hospital combined).
# Country-level period means; countries weighted equally.
# Pre-COVID (2014–2019), COVID (2020–2022), Post-COVID (2023–2025).
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)

# =============================================================================
# PART A: DATA PREPARATION AND VALIDATION
# =============================================================================

consumption <- readRDS("consumption_final.rds")

str(consumption)

sort(unique(consumption$Antibiotic_group))

unique(consumption$Sector)

sort(unique(consumption$Year))

# Missing observations by sector and antibiotic group.

group_coverage <- consumption %>%
  group_by(Sector, Antibiotic_group) %>%
  summarise(
    Countries = n_distinct(Country),
    Years = n_distinct(Year),
    Observations = n(),
    Available = sum(!is.na(Consumption)),
    Missing = sum(is.na(Consumption)),
    Missing_pct = round(
      100 * mean(is.na(Consumption)), 2
    ),
    .groups = "drop"
  )

print(group_coverage, n = Inf)

# Incomplete coverage.

# ---- Complete annual coverage ----

# Country coverage across 2014-2025

complete_coverage <- consumption %>%
  filter(Year %in% 2014:2025) %>%
  group_by(Sector, Antibiotic_group, Country) %>%
  summarise(
    Years_available = n_distinct(
      Year[!is.na(Consumption)]
    ),
    Complete = Years_available == 12,
    .groups = "drop"
  ) %>%
  group_by(Sector, Antibiotic_group) %>%
  summarise(
    Countries = n(),
    Complete_countries = sum(Complete),
    .groups = "drop"
  )

print(complete_coverage, n = Inf)

# ---- 4. Panel ----

# For all antibiotic classes compared using the same countries and years.

groups <- c(
  "J01A", "J01B", "J01C", "J01D", "J01E",
  "J01F", "J01G", "J01M", "J01R", "J01X"
)

years <- 2014:2025

topic4_data <- consumption %>%
  filter(
    Sector == "Total",
    Antibiotic_group %in% c("J01", groups),
    Year %in% years
  )

stopifnot(
  !anyDuplicated(
    topic4_data[c(
      "Country", "Year", "Antibiotic_group"
    )]
  )
)


complete_countries <- topic4_data %>%
  group_by(Country) %>%
  summarise(
    Expected = length(years) * (length(groups) + 1),
    Available = sum(!is.na(Consumption)),
    Complete = Available == Expected,
    .groups = "drop"
  )

print(complete_countries, n = Inf)


topic4_balanced <- topic4_data %>%
  filter(
    Country %in% complete_countries$Country[
      complete_countries$Complete
    ]
  )

stopifnot(
  nrow(topic4_balanced) > 0,
  !anyNA(topic4_balanced$Consumption)
)

cat(
  "Countries retained:",
  n_distinct(topic4_balanced$Country), "\n"
)

cat(
  "Observations retained:",
  nrow(topic4_balanced), "\n"
)

# 23 complete countries.

# ---- 5. Verify additive consistency ----

# Determine whether individual antibiotic classes
# account for total J01 consumption.

additivity_check <- topic4_balanced %>%
  group_by(Country, Year) %>%
  summarise(
    Total_J01 = sum(
      Consumption[Antibiotic_group == "J01"]
    ),
    Sum_classes = sum(
      Consumption[Antibiotic_group %in% groups]
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Difference = Total_J01 - Sum_classes,
    Absolute_difference = abs(Difference)
  )

additivity_summary <- additivity_check %>%
  summarise(
    Observations = n(),
    Mean_difference = mean(Difference),
    Mean_absolute_difference = mean(Absolute_difference),
    Max_absolute_difference = max(Absolute_difference),
    RMSE = sqrt(mean(Difference^2))
  )

print(additivity_summary)

# Largest discrepancies

additivity_check %>%
  arrange(desc(Absolute_difference)) %>%
  head(10) %>%
  print()

# Within rounding tolerance.

# =============================================================================
# PART B: DESCRIPTIVE ANALYSIS
# =============================================================================

# ---- 6. Consumption by period ----

# How does consumption vary across study periods?


period_levels <- c(
  "Pre-COVID", "COVID", "Post-COVID"
)

topic4_balanced <- topic4_balanced %>%
  mutate(
    Period = factor(
      case_when(
        Year <= 2019 ~ "Pre-COVID",
        Year <= 2022 ~ "COVID",
        TRUE ~ "Post-COVID"
      ),
      levels = period_levels
    )
  )

# Country-level period averages.

country_period <- topic4_balanced %>%
  group_by(Country, Antibiotic_group, Period) %>%
  summarise(
    Mean_consumption = mean(Consumption),
    .groups = "drop"
  )

# Descriptive statistics across countries.

descriptive_results <- country_period %>%
  group_by(Antibiotic_group, Period) %>%
  summarise(
    Countries = n(),
    Mean = mean(Mean_consumption),
    SD = sd(Mean_consumption),
    Median = median(Mean_consumption),
    IQR = IQR(Mean_consumption),
    Minimum = min(Mean_consumption),
    Maximum = max(Mean_consumption),
    .groups = "drop"
  )

print(descriptive_results, n = Inf)

# Partial recovery.

# ---- 7. Antibiotic consumption shares ----

# Which antibiotic classes dominate consumption?


total_period <- descriptive_results %>%
  filter(Antibiotic_group == "J01") %>%
  select(Period, Total_consumption = Mean)

consumption_shares <- descriptive_results %>%
  filter(Antibiotic_group != "J01") %>%
  left_join(total_period, by = "Period") %>%
  mutate(
    Share_pct = 100 * Mean / Total_consumption
  ) %>%
  select(
    Antibiotic_group, Period,
    Mean, Total_consumption, Share_pct
  ) %>%
  arrange(Period, desc(Share_pct))

print(consumption_shares, n = Inf)

consumption_shares %>%
  group_by(Period) %>%
  summarise(
    Total_share = sum(Share_pct),
    .groups = "drop"
  ) %>%
  print()

ggplot(
  consumption_shares,
  aes(
    x = Period,
    y = Share_pct,
    fill = Antibiotic_group
  )
) +
  geom_col(width = 0.65) +
  labs(
    title = "Composition of antibiotic consumption",
    x = NULL,
    y = "Consumption share (%)",
    fill = "ATC group"
  ) +
  theme_minimal()

# Penicillin predominance.

# =============================================================================
# PART C: CONTRIBUTION DECOMPOSITION
# =============================================================================

# ---- 8. Class-level contributions to changes ----

# Which classes account for changes in total consumption?


period_wide <- country_period %>%
  pivot_wider(
    names_from = Period,
    values_from = Mean_consumption
  )

paired_changes <- bind_rows(
  period_wide %>%
    mutate(
      Comparison = "Pre-COVID vs COVID",
      Difference = COVID - `Pre-COVID`
    ),
  period_wide %>%
    mutate(
      Comparison = "COVID vs Post-COVID",
      Difference = `Post-COVID` - COVID
    ),
  period_wide %>%
    mutate(
      Comparison = "Pre-COVID vs Post-COVID",
      Difference = `Post-COVID` - `Pre-COVID`
    )
) %>%
  select(
    Country, Antibiotic_group,
    Comparison, Difference
  ) %>%
  mutate(Comparison = factor(Comparison, levels = c(
    "Pre-COVID vs COVID", "COVID vs Post-COVID",
    "Pre-COVID vs Post-COVID"
  )))

contribution_results <- paired_changes %>%
  group_by(Antibiotic_group, Comparison) %>%
  summarise(
    Countries = n(),
    Mean_change = mean(Difference),
    Median_change = median(Difference),
    SD_change = sd(Difference),
    .groups = "drop"
  )

print(contribution_results, n = Inf)


relative_contributions <- contribution_results %>%
  filter(Antibiotic_group != "J01") %>%
  group_by(Comparison) %>%
  mutate(
    Absolute_contribution_pct =
      100 * abs(Mean_change) /
      sum(abs(Mean_change)),
    Direction = case_when(
      Mean_change > 0 ~ "Increase",
      Mean_change < 0 ~ "Decrease",
      TRUE ~ "Unchanged"
    )
  ) %>%
  ungroup() %>%
  arrange(Comparison, desc(Absolute_contribution_pct))

print(relative_contributions, n = Inf)

# Penicillin-driven recovery.
# Sustained quinolone decline.

ggplot(
  relative_contributions,
  aes(
    x = Mean_change,
    y = Antibiotic_group,
    fill = Direction
  )
) +
  geom_col() +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  facet_wrap(~ Comparison, ncol = 1) +
  scale_fill_manual(
    values = c(
      "Increase" = "#B55D4C",
      "Decrease" = "#468B82",
      "Unchanged" = "grey60"
    )
  ) +
  labs(
    title = "Antibiotic class contributions to consumption changes",
    x = "Mean change (DDD per 1,000 inhabitants per day)",
    y = "ATC group",
    fill = "Direction"
  ) +
  theme_minimal()

# =============================================================================
# PART D: STATISTICAL DIAGNOSTICS
# =============================================================================

# ---- 9. Normality of paired differences ----

# H0: Paired differences follow a normal distribution.
# H1: Paired differences do not follow a normal distribution.

normality_results <- paired_changes %>%
  filter(Antibiotic_group != "J01") %>%
  group_by(Antibiotic_group, Comparison) %>%
  summarise(
    Countries = n(),
    Shapiro_p = if (sd(Difference) > 0) {
      shapiro.test(Difference)$p.value
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(
    Normality_rejected = Shapiro_p < 0.05
  )

print(normality_results, n = Inf)

# Frequent non-normality (20 out of 30).

normality_results %>%
  group_by(Comparison) %>%
  summarise(
    Tests = n(),
    Rejected = sum(Normality_rejected, na.rm = TRUE),
    Not_rejected = sum(
      !Normality_rejected, na.rm = TRUE
    ),
    Not_tested = sum(is.na(Shapiro_p)),
    .groups = "drop"
  ) %>%
  print()

ggplot(
  paired_changes %>%
    filter(Antibiotic_group != "J01"),
  aes(sample = Difference)
) +
  stat_qq() +
  stat_qq_line(colour = "red") +
  facet_grid(
    Antibiotic_group ~ Comparison,
    scales = "free"
  ) +
  labs(
    title = "Normality of paired consumption differences",
    x = "Theoretical quantiles",
    y = "Observed quantiles"
  ) +
  theme_bw()

# Skewness and outliers.

# =============================================================================
# PART E: CONCLUSIONS
# =============================================================================

# 1. The balanced panel contains 23 countries and 3,036 observations.
# 2. Class totals reproduce J01 consumption within rounding tolerance.
# 3. Mean total consumption fell by 1.97 DDD/1,000 inhabitants/day during
#    COVID and recovered by 1.36 afterward, remaining 0.608 below baseline.
# 4. Penicillins (J01C) were the largest class and the largest contributor
#    to both the pandemic-period decline and subsequent recovery.
# 5. Quinolones (J01M) had the largest absolute mean class-level change
#    between pre- and post-COVID periods (-0.554).
# 6. Normality was rejected in 20 of 30 paired-difference diagnostics.
