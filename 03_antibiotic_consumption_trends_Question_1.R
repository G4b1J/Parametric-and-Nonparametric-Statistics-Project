# ============================================================
# 03. ANTIBIOTIC CONSUMPTION TRENDS
# EU/EEA countries, 2014–2025
# ============================================================

library(dplyr)
library(ggplot2)

# 1. Load data -----------------------------------------------------------

consumption <- readRDS("data/consumption_final.rds")

unique(consumption$Country)

# 2. Select total J01 consumption ---------------------------------------

consumption_j01 <- consumption %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% c("Total", "Community", "Hospital")
  )


# 3. Check data availability --------------------------------------------

coverage_by_year <- consumption_j01 %>%
  group_by(Year, Sector) %>%
  summarise(
    countries_with_data = sum(!is.na(Consumption)),
    .groups = "drop"
  )

coverage_by_year

# 4. Balanced sample -----------------------------------------------------

balanced_countries <- consumption_j01 %>%
  group_by(Country, Sector) %>%
  summarise(
    years_with_data = sum(!is.na(Consumption)),
    .groups = "drop"
  ) %>%
  filter(years_with_data == length(2014:2025))

consumption_balanced <- consumption_j01 %>%
  inner_join(
    balanced_countries %>% select(Country, Sector),
    by = c("Country", "Sector")
  )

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
  )

balanced_by_year

balanced_countries %>%
  count(Sector)

comparison_means <- descriptive_by_year %>%
  select(Year, Sector, mean_available = mean) %>%
  left_join(
    balanced_by_year %>%
      select(Year, Sector, mean_balanced = mean),
    by = c("Year", "Sector")
  ) %>%
  mutate(
    difference = mean_available - mean_balanced
  )

comparison_means

comparison_means <- comparison_means %>%
  mutate(
    relative_difference =
      100 * abs(mean_available - mean_balanced) / mean_available
  )

comparison_means %>%
  group_by(Sector) %>%
  summarise(
    mean_relative_difference = mean(relative_difference),
    max_relative_difference = max(relative_difference),
    .groups = "drop"
  )

# 4. Descriptive statistics by year and sector --------------------------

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
  )

descriptive_by_year


# 5. Annual absolute and percentage change ------------------------------

annual_change <- descriptive_by_year %>%
  group_by(Sector) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    absolute_change = mean - lag(mean),
    percent_change = 100 * (mean - lag(mean)) / lag(mean)
  ) %>%
  ungroup()

annual_change


# 6. Overall change: 2014 to 2025 ----------------------------------------

overall_change <- descriptive_by_year %>%
  filter(Year %in% c(2014, 2025)) %>%
  select(Year, Sector, mean) %>%
  tidyr::pivot_wider(
    names_from = Year,
    values_from = mean,
    names_prefix = "mean_"
  ) %>%
  mutate(
    absolute_change_2014_2025 = mean_2025 - mean_2014,
    percent_change_2014_2025 =
      100 * (mean_2025 - mean_2014) / mean_2014
  )

overall_change


# 7. Trend plot ----------------------------------------------------------

p1 <- ggplot(
  descriptive_by_year,
  aes(x = Year, y = mean, group = Sector, colour = Sector)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  labs(
    title = "Antibiotic consumption in EU/EEA countries, 2014–2025",
    x = "Year",
    y = "DDD per 1,000 inhabitants per day",
    colour = "Sector"
  ) +
  theme_minimal(base_size = 11)

p1

overall_change_balanced <- balanced_by_year %>%
  filter(Year %in% c(2014, 2025)) %>%
  select(Year, Sector, mean) %>%
  tidyr::pivot_wider(
    names_from = Year,
    values_from = mean,
    names_prefix = "mean_"
  ) %>%
  mutate(
    absolute_change_2014_2025 = mean_2025 - mean_2014,
    percent_change_2014_2025 =
      100 * (mean_2025 - mean_2014) / mean_2014
  )

overall_change_balanced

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
  theme_minimal(base_size = 11)

p_balanced

balanced_impact <- comparison_means %>%
  group_by(Sector) %>%
  summarise(
    mean_absolute_difference = mean(abs(difference)),
    max_absolute_difference = max(abs(difference)),
    .groups = "drop"
  )

balanced_impact

plot_data <- consumption_j01 %>%
  group_by(Year, Sector) %>%
  summarise(
    n = sum(!is.na(Consumption)),
    mean = mean(Consumption, na.rm = TRUE),
    sd = sd(Consumption, na.rm = TRUE),
    se = sd / sqrt(n),
    ci_low = mean - 1.96 * se,
    ci_high = mean + 1.96 * se,
    .groups = "drop"
  )

p1 <- ggplot(plot_data, aes(x = Year, y = mean)) +
  geom_ribbon(
    aes(ymin = ci_low, ymax = ci_high),
    alpha = 0.15
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~ Sector, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = 2014:2025) +
  labs(
    title = "Antibiotic consumption trends in EU/EEA countries, 2014–2025",
    subtitle = "Country-level mean with 95% confidence intervals",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p1
