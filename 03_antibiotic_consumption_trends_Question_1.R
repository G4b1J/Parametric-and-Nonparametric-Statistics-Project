# ============================================================
# 03. ANTIBIOTIC CONSUMPTION TRENDS
# EU/EEA countries, 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)


# ============================================================
# PART A. DATA PREPARATION
# ============================================================

# ------------------------------------------------------------
# 1. Load and select systemic antibiotic consumption data
# ------------------------------------------------------------

consumption <- readRDS("data/consumption_final.rds")

consumption_j01 <- consumption %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% c("Total", "Community", "Hospital"),
    Year %in% 2014:2025
  )

unique(consumption_j01$Country)


# ------------------------------------------------------------
# 2. Data quality assessment
# ------------------------------------------------------------

# Check duplicate country-year-sector observations.

consumption_duplicates <- consumption_j01 %>%
  count(Country, Year, Sector) %>%
  filter(n > 1)

consumption_duplicates

stopifnot(nrow(consumption_duplicates) == 0L)


# Identify zero consumption values across all countries.

zero_consumption <- consumption_j01 %>%
  filter(Consumption == 0) %>%
  arrange(Country, Year, Sector)

zero_consumption


# The only zero J01 observation (Cyprus, Total, 2023)
# was previously verified against the original ECDC source
# and identified as missing rather than zero consumption.

consumption_j01 <- consumption_j01 %>%
  mutate(
    Consumption = na_if(Consumption, 0)
  )


# ------------------------------------------------------------
# 3. Annual data availability by sector
# ------------------------------------------------------------

coverage_by_year <- consumption_j01 %>%
  group_by(Year, Sector) %>%
  summarise(
    countries_with_data = n_distinct(
      Country[!is.na(Consumption)]
    ),
    .groups = "drop"
  ) %>%
  arrange(Sector, Year)

print(coverage_by_year, n = Inf)


# ============================================================
# PART B. DESCRIPTIVE ANALYSIS
# ============================================================

# ------------------------------------------------------------
# 4. Annual descriptive statistics by sector
# ------------------------------------------------------------

# All available observations are included.
# Countries receive equal weight in annual summaries.

descriptive_by_year <- consumption_j01 %>%
  group_by(Year, Sector) %>%
  summarise(
    n = sum(!is.na(Consumption)),
    mean = mean(Consumption, na.rm = TRUE),
    sd = sd(Consumption, na.rm = TRUE),
    median = median(Consumption, na.rm = TRUE),
    q1 = quantile(Consumption, 0.25, na.rm = TRUE),
    q3 = quantile(Consumption, 0.75, na.rm = TRUE),
    min = min(Consumption, na.rm = TRUE),
    max = max(Consumption, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Sector, Year)

print(descriptive_by_year, n = Inf, width = Inf)


# ------------------------------------------------------------
# 5. Annual absolute and relative changes
# ------------------------------------------------------------

annual_change <- descriptive_by_year %>%
  group_by(Sector) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    absolute_change = mean - lag(mean),
    percent_change = 100 * (mean / lag(mean) - 1)
  ) %>%
  ungroup()

print(annual_change, n = Inf, width = Inf)


# ------------------------------------------------------------
# 6. Overall consumption changes between 2014 and 2025
# ------------------------------------------------------------

overall_change <- descriptive_by_year %>%
  filter(Year %in% c(2014, 2025)) %>%
  select(Year, Sector, mean) %>%
  pivot_wider(
    names_from = Year,
    values_from = mean,
    names_prefix = "mean_"
  ) %>%
  mutate(
    absolute_change_2014_2025 = mean_2025 - mean_2014,
    percent_change_2014_2025 =
      100 * (mean_2025 / mean_2014 - 1)
  )

overall_change


# ============================================================
# PART C. BALANCED-PANEL SENSITIVITY ANALYSIS
# ============================================================

# ------------------------------------------------------------
# 7. Identify countries with complete annual observations
# ------------------------------------------------------------

# The balanced panel is defined separately for each sector
# to assess the influence of changing country coverage.

balanced_countries <- consumption_j01 %>%
  group_by(Country, Sector) %>%
  summarise(
    years_with_data = n_distinct(
      Year[!is.na(Consumption)]
    ),
    .groups = "drop"
  ) %>%
  filter(years_with_data == length(2014:2025))

balanced_countries %>%
  count(Sector, name = "n_countries")


consumption_balanced <- consumption_j01 %>%
  semi_join(
    balanced_countries,
    by = c("Country", "Sector")
  )


# ------------------------------------------------------------
# 8. Annual descriptive statistics for the balanced panel
# ------------------------------------------------------------

balanced_by_year <- consumption_balanced %>%
  group_by(Year, Sector) %>%
  summarise(
    n = sum(!is.na(Consumption)),
    mean = mean(Consumption, na.rm = TRUE),
    sd = sd(Consumption, na.rm = TRUE),
    median = median(Consumption, na.rm = TRUE),
    q1 = quantile(Consumption, 0.25, na.rm = TRUE),
    q3 = quantile(Consumption, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Sector, Year)

print(balanced_by_year, n = Inf)


# ------------------------------------------------------------
# 9. Compare available-case and balanced-panel estimates
# ------------------------------------------------------------

comparison_means <- descriptive_by_year %>%
  select(
    Year,
    Sector,
    mean_available = mean
  ) %>%
  left_join(
    balanced_by_year %>%
      select(
        Year,
        Sector,
        mean_balanced = mean
      ),
    by = c("Year", "Sector")
  ) %>%
  mutate(
    difference = mean_available - mean_balanced,
    relative_difference =
      100 * abs(difference) / mean_available
  )

print(comparison_means, n = Inf)


# Summarise differences between the two sample definitions.

balanced_impact <- comparison_means %>%
  group_by(Sector) %>%
  summarise(
    mean_absolute_difference = mean(abs(difference)),
    max_absolute_difference = max(abs(difference)),
    mean_relative_difference = mean(relative_difference),
    max_relative_difference = max(relative_difference),
    .groups = "drop"
  )

print(balanced_impact, width = Inf)


# ------------------------------------------------------------
# 10. Overall consumption changes in the balanced panel
# ------------------------------------------------------------

overall_change_balanced <- balanced_by_year %>%
  filter(Year %in% c(2014, 2025)) %>%
  select(Year, Sector, mean) %>%
  pivot_wider(
    names_from = Year,
    values_from = mean,
    names_prefix = "mean_"
  ) %>%
  mutate(
    absolute_change_2014_2025 = mean_2025 - mean_2014,
    percent_change_2014_2025 =
      100 * (mean_2025 / mean_2014 - 1)
  )

overall_change_balanced


# ============================================================
# PART D. VISUALISATION
# ============================================================

# ------------------------------------------------------------
# Common theme for report figures
# ------------------------------------------------------------

report_theme <- theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text = element_text(size = 20),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20),
    strip.text = element_text(size = 20),
    panel.grid.minor = element_blank()
  )

# ------------------------------------------------------------
# 11. Annual consumption trends
# ------------------------------------------------------------

p_annual <- ggplot(
  descriptive_by_year,
  aes(x = Year, y = mean, colour = Sector)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "Antibiotic consumption in EU/EEA countries, 2014–2025",
    x = "Year",
    y = "DDD per 1,000 inhabitants per day",
    colour = "Sector"
  ) +
  theme_minimal(base_size = 16)

p_annual


# ------------------------------------------------------------
# 12. Annual consumption trends in the balanced panel
# ------------------------------------------------------------

p_balanced <- ggplot(
  balanced_by_year,
  aes(x = Year, y = mean, colour = Sector)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "Antibiotic consumption trends, 2014–2025",
    subtitle = "Balanced sample of EU/EEA countries",
    x = "Year",
    y = "DDD per 1,000 inhabitants per day",
    colour = "Sector"
  ) +
  theme_minimal(base_size = 16)

p_balanced


# ------------------------------------------------------------
# 13. Annual mean estimates and 95% confidence intervals
# ------------------------------------------------------------

plot_data <- descriptive_by_year %>%
  mutate(
    se = sd / sqrt(n),
    ci_low = mean - 1.96 * se,
    ci_high = mean + 1.96 * se
  )

print(plot_data, n = Inf, width = Inf)


# ------------------------------------------------------------
# 14. Annual consumption trends with confidence intervals
# ------------------------------------------------------------

p_annual_ci <- ggplot(
  plot_data,
  aes(x = Year, y = mean)
) +
  geom_ribbon(
    aes(ymin = ci_low, ymax = ci_high),
    alpha = 0.15
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(
    ~ Sector,
    scales = "free_y",
    ncol = 1
  ) +
  scale_x_continuous(breaks = 2014:2025) +
  labs(
    title = "Antibiotic consumption trends in EU/EEA countries, 2014–2025",
    subtitle = "Country-level mean with 95% confidence intervals",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
  ) +
  theme_minimal(base_size = 22) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_annual_ci

