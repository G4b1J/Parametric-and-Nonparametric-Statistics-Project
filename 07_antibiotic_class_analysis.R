# ============================================================
# 7. Changes in Antibiotic Consumption by Antibiotic Class
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)


# 1. Load prepared data
consumption <- readRDS("data/consumption_final.rds")

# ------------------------------------------------------------
# 2. Inspect dataset structure
# ------------------------------------------------------------

names(consumption)

glimpse(consumption)

# ------------------------------------------------------------
# 3. Inspect antibiotic groups and sectors
# ------------------------------------------------------------

consumption %>%
  count(Antibiotic_group, sort = TRUE)

consumption %>%
  count(Sector, sort = TRUE)


# ------------------------------------------------------------
# 4. Check coverage by antibiotic group and sector
# ------------------------------------------------------------

group_coverage <- consumption %>%
  filter(Year >= 2014, Year <= 2025) %>%
  group_by(Antibiotic_group, Sector) %>%
  summarise(
    n_observations = sum(!is.na(Consumption)),
    n_countries = n_distinct(Country[!is.na(Consumption)]),
    n_years = n_distinct(Year[!is.na(Consumption)]),
    n_missing = sum(is.na(Consumption)),
    .groups = "drop"
  ) %>%
  arrange(Antibiotic_group, Sector)

group_coverage

# ------------------------------------------------------------
# 5. Prepare antibiotic class consumption data
# ------------------------------------------------------------

antibiotic_groups <- c(
  "J01A", "J01B", "J01C", "J01D", "J01E",
  "J01F", "J01G", "J01M", "J01R", "J01X"
)

class_consumption <- consumption %>%
  filter(
    Sector == "Total",
    Antibiotic_group %in% c("J01", antibiotic_groups),
    Year >= 2014,
    Year <= 2025
  )

# ------------------------------------------------------------
# 6. Check duplicate country-year-group records
# ------------------------------------------------------------

class_duplicates <- class_consumption %>%
  count(
    Country,
    Year,
    Antibiotic_group
  ) %>%
  filter(n > 1)

class_duplicates
stopifnot(nrow(class_duplicates) == 0L)


# ------------------------------------------------------------
# 7. Check whether missing values occur in the same years
# ------------------------------------------------------------

class_missing <- class_consumption %>%
  group_by(Country, Year) %>%
  summarise(
    n_missing = sum(is.na(Consumption)),
    n_groups = n_distinct(Antibiotic_group),
    .groups = "drop"
  ) %>%
  count(n_groups, n_missing)

class_missing


# ------------------------------------------------------------
# 8. Compare the sum of antibiotic groups with total J01
# ------------------------------------------------------------

class_wide <- class_consumption %>%
  select(
    Country,
    Year,
    Antibiotic_group,
    Consumption
  ) %>%
  pivot_wider(
    names_from = Antibiotic_group,
    values_from = Consumption
  ) %>%
  mutate(
    Sum_groups = rowSums(
      across(all_of(antibiotic_groups)),
      na.rm = FALSE
    ),
    Difference = J01 - Sum_groups
  )

class_decomposition_check <- class_wide %>%
  summarise(
    n_complete = sum(!is.na(Difference)),
    mean_difference = mean(Difference, na.rm = TRUE),
    max_absolute_difference = max(abs(Difference), na.rm = TRUE),
    n_above_0_01 = sum(
      abs(Difference) > 0.01,
      na.rm = TRUE
    )
  )

class_decomposition_check

# Inspect discrepancies for every country before excluding any records.
class_country_check <- class_wide %>%
  group_by(Country) %>%
  summarise(
    n_complete = sum(!is.na(Difference)),
    n_above_0_01 = sum(abs(Difference) > 0.01, na.rm = TRUE),
    max_absolute_difference = if (any(!is.na(Difference)))
      max(abs(Difference), na.rm = TRUE) else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(desc(n_above_0_01), desc(max_absolute_difference))

print(class_country_check, n = Inf)

class_discrepancies <- class_wide %>%
  filter(!is.na(Difference), abs(Difference) > 0.01) %>%
  arrange(desc(abs(Difference)))

print(class_discrepancies, n = Inf)

# ------------------------------------------------------------
# 9. Correct the source-verified Cyprus 2023 data error
# ------------------------------------------------------------

# Retain the source-verified exclusion documented in the original script.
# A discrepancy alone is not sufficient evidence to exclude a record.
class_consumption <- class_consumption %>%
  mutate(
    Consumption = if_else(
      Country == "Cyprus" & Year == 2023,
      NA_real_, Consumption
    )
  )

class_analysis <- class_consumption %>%
  filter(Antibiotic_group %in% antibiotic_groups, !is.na(Consumption))

# ------------------------------------------------------------
# 10. Annual descriptive statistics by antibiotic group
# ------------------------------------------------------------

class_annual_summary <- class_analysis %>%
  group_by(
    Antibiotic_group,
    Year
  ) %>%
  summarise(
    n_countries = n_distinct(Country),
    
    mean_consumption = mean(Consumption),
    SD_consumption = sd(Consumption),
    
    median_consumption = median(Consumption),
    Q1 = quantile(Consumption, 0.25),
    Q3 = quantile(Consumption, 0.75),
    
    min_consumption = min(Consumption),
    max_consumption = max(Consumption),
    
    .groups = "drop"
  ) %>%
  arrange(
    Antibiotic_group,
    Year
  )

class_annual_summary


# ------------------------------------------------------------
# 11. Annual consumption trends by antibiotic group
# ------------------------------------------------------------

class_annual_plot <- ggplot(
  class_annual_summary,
  aes(
    x = Year,
    y = mean_consumption
  )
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
    ~ Antibiotic_group,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(
    breaks = 2014:2025
  ) +
  labs(
    title = "Annual antibiotic consumption by antibiotic class, 2014–2025",
    subtitle = "Mean across available countries",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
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
    panel.spacing = grid::unit(1.0, "lines")
  )

class_annual_plot
# ------------------------------------------------------------
# 12. Check country coverage across study periods
# ------------------------------------------------------------

class_period_coverage <- class_analysis %>%
  group_by(
    Antibiotic_group,
    Country,
    Period
  ) %>%
  summarise(
    years_available = n_distinct(Year),
    .groups = "drop"
  )

class_period_coverage


# ------------------------------------------------------------
# 13. Identify countries with complete annual coverage
#     across all three study periods
# ------------------------------------------------------------

class_complete_countries <- class_analysis %>%
  group_by(
    Antibiotic_group,
    Country
  ) %>%
  summarise(
    years_available = n_distinct(Year),
    .groups = "drop"
  ) %>%
  filter(
    years_available == 12
  )

class_complete_summary <- class_complete_countries %>%
  count(
    Antibiotic_group,
    name = "n_complete_countries"
  )

class_complete_summary

# ------------------------------------------------------------
# 14. Identify countries with complete coverage in every class
# ------------------------------------------------------------

complete_countries <- class_complete_countries %>%
  group_by(Country) %>%
  summarise(n_complete_classes = n_distinct(Antibiotic_group), .groups = "drop") %>%
  filter(n_complete_classes == length(antibiotic_groups)) %>%
  pull(Country)

length(complete_countries)
stopifnot(length(complete_countries) >= 3L)


# ------------------------------------------------------------
# 15. Country-level mean consumption by group and period
# ------------------------------------------------------------

class_country_period <- class_analysis %>%
  filter(Country %in% complete_countries) %>%
  group_by(
    Antibiotic_group,
    Country,
    Period
  ) %>%
  summarise(
    mean_consumption = mean(Consumption),
    .groups = "drop"
  )

class_country_period


# ------------------------------------------------------------
# 16. Descriptive statistics by antibiotic group and period
# ------------------------------------------------------------

# ------------------------------------------------------------
# 16. Descriptive statistics by antibiotic group and period
# ------------------------------------------------------------

class_period_summary <- class_country_period %>%
  group_by(Antibiotic_group, Period) %>%
  summarise(
    n_countries = n_distinct(Country),
    
    SD_consumption = sd(mean_consumption),
    median_consumption = median(mean_consumption),
    Q1 = quantile(mean_consumption, 0.25),
    Q3 = quantile(mean_consumption, 0.75),
    
    mean_consumption = mean(mean_consumption),
    
    .groups = "drop"
  ) %>%
  select(
    Antibiotic_group,
    Period,
    n_countries,
    mean_consumption,
    SD_consumption,
    median_consumption,
    Q1,
    Q3
  )

class_period_summary


# ------------------------------------------------------------
# 17. Absolute and relative changes between periods
# ------------------------------------------------------------

class_period_changes <- class_period_summary %>%
  select(
    Antibiotic_group,
    Period,
    mean_consumption
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = mean_consumption
  ) %>%
  mutate(
    Pre_to_COVID = COVID - `Pre-COVID`,
    
    COVID_to_Post = `Post-COVID` - COVID,
    
    Pre_to_Post = `Post-COVID` - `Pre-COVID`,
    
    Pre_to_COVID_pct = if_else(
      `Pre-COVID` > 0,
      100 * Pre_to_COVID / `Pre-COVID`,
      NA_real_
    ),
    
    COVID_to_Post_pct = if_else(
      COVID > 0,
      100 * COVID_to_Post / COVID,
      NA_real_
    ),
    
    Pre_to_Post_pct = if_else(
      `Pre-COVID` > 0,
      100 * Pre_to_Post / `Pre-COVID`,
      NA_real_
    )
  )

class_period_changes


# ------------------------------------------------------------
# 18. Rank antibiotic groups by absolute changes
# ------------------------------------------------------------

class_change_ranking <- class_period_changes %>%
  select(
    Antibiotic_group,
    Pre_to_COVID,
    COVID_to_Post,
    Pre_to_Post
  ) %>%
  pivot_longer(
    cols = -Antibiotic_group,
    names_to = "Comparison",
    values_to = "Change_DDD"
  ) %>%
  group_by(Comparison) %>%
  arrange(
    desc(abs(Change_DDD)),
    .by_group = TRUE
  ) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

class_change_ranking

# ============================================================
# REPEATED-MEASURES ANOVA ASSUMPTION CHECKS
# Diagnostics inform method choice; Friedman results are reported below.
# Independence between countries is a design assumption, not tested here.
# ============================================================

# ------------------------------------------------------------
# 19. Prepare complete repeated-measures data
# ------------------------------------------------------------

class_rm_data <- class_country_period %>%
  mutate(
    Country = factor(Country),
    Period = factor(
      Period,
      levels = c("Pre-COVID", "COVID", "Post-COVID")
    )
  )

class_rm_data <- class_rm_data %>%
  arrange(Antibiotic_group, Period, Country)

stopifnot(!anyNA(class_rm_data$Period))
class_rm_check <- class_rm_data %>%
  count(Antibiotic_group, Country, name = "n_periods")
stopifnot(all(class_rm_check$n_periods == 3L))

class_rm_data %>%
  count(Antibiotic_group, Period)


# ------------------------------------------------------------
# 20. Calculate within-country period differences
# ------------------------------------------------------------

class_differences <- class_rm_data %>%
  select(
    Antibiotic_group,
    Country,
    Period,
    mean_consumption
  ) %>%
  pivot_wider(
    names_from = Period,
    values_from = mean_consumption
  ) %>%
  mutate(
    COVID_minus_Pre = COVID - `Pre-COVID`,
    Post_minus_COVID = `Post-COVID` - COVID,
    Post_minus_Pre = `Post-COVID` - `Pre-COVID`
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

class_differences


# ------------------------------------------------------------
# 21. Shapiro-Wilk normality tests of paired differences
# ------------------------------------------------------------

class_normality <- class_differences %>%
  group_by(
    Antibiotic_group,
    Contrast
  ) %>%
  summarise(
    n_countries = n(),
    n_distinct_values = n_distinct(Difference),
    
    shapiro_p = if (
      n() >= 3 && n_distinct(Difference) > 1
    ) {
      shapiro.test(Difference)$p.value
    } else {
      NA_real_
    },
    
    .groups = "drop"
  ) %>%
  arrange(
    Antibiotic_group,
    Contrast
  )

print(class_normality, n = Inf)


# ------------------------------------------------------------
# 22. Identify outliers in paired differences
# ------------------------------------------------------------

class_outliers <- class_differences %>%
  group_by(
    Antibiotic_group,
    Contrast
  ) %>%
  identify_outliers(Difference)

class_outliers


# ------------------------------------------------------------
# 23. Summarise normality and outlier diagnostics
# ------------------------------------------------------------

class_diagnostic_summary <- class_normality %>%
  left_join(
    class_outliers %>%
      group_by(
        Antibiotic_group,
        Contrast
      ) %>%
      summarise(
        n_outliers = n(),
        n_extreme = sum(is.extreme),
        .groups = "drop"
      ),
    by = c("Antibiotic_group", "Contrast")
  ) %>%
  mutate(
    n_outliers = replace_na(n_outliers, 0L),
    n_extreme = replace_na(n_extreme, 0L)
  )

print(class_diagnostic_summary, n = Inf)


# ------------------------------------------------------------
# 24. Q-Q plots of within-country differences
# ------------------------------------------------------------

class_qq_plot <- ggplot(
  class_differences,
  aes(sample = Difference)
) +
  stat_qq(size = 1.1) +
  stat_qq_line() +
  facet_grid(
    Antibiotic_group ~ Contrast,
    scales = "free",
    labeller = labeller(
      Contrast = c(
        "COVID_minus_Pre" = "COVID vs Pre-COVID",
        "Post_minus_COVID" = "Post-COVID vs COVID",
        "Post_minus_Pre" = "Post-COVID vs Pre-COVID"
      )
    )
  ) +
  scale_y_continuous(n.breaks = 3) +
  labs(
    title = "Normality diagnostics for antibiotic-class changes",
    subtitle = "Within-country differences between study periods",
    x = "Theoretical quantiles",
    y = "Observed quantiles"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(size = 22),
    plot.subtitle = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12),
    strip.text.y = element_text(size = 16),
    strip.text.x = element_text(size = 18),
    panel.spacing.y = grid::unit(0.7, "lines"),
    panel.grid.minor = element_blank()
  )

class_qq_plot

ggsave(
  "Q4_class_QQ.png",
  plot = class_qq_plot,
  width = 12,
  height = 16,
  units = "in",
  dpi = 300
)

# ------------------------------------------------------------
# 25. Fit repeated-measures ANOVA models for diagnostics
# ------------------------------------------------------------

class_anova <- class_rm_data %>%
  group_by(Antibiotic_group) %>%
  anova_test(
    dv = mean_consumption,
    wid = Country,
    within = Period
  )

class_anova


# ------------------------------------------------------------
# 26. Examine sphericity: Mauchly's test
# ------------------------------------------------------------

class_sphericity <- class_anova %>%
  mutate(
    mauchly_p = purrr::map_dbl(
      anova,
      function(x) {
        if (is.null(x$`Mauchly's Test for Sphericity`)) {
          NA_real_
        } else {
          x$`Mauchly's Test for Sphericity`$p[1]
        }
      }
    )
  ) %>%
  select(
    Antibiotic_group,
    mauchly_p
  )

class_sphericity


# ------------------------------------------------------------
# 27. Examine Greenhouse-Geisser corrected ANOVA results
# ------------------------------------------------------------

class_anova_results <- get_anova_table(
  class_anova,
  correction = "GG"
)

class_anova_results


# ------------------------------------------------------------
# 28. Summarise assumption checks
# ------------------------------------------------------------

class_assumption_summary <- class_diagnostic_summary %>%
  group_by(Antibiotic_group) %>%
  summarise(
    min_shapiro_p = if (all(is.na(shapiro_p))) NA_real_ else min(shapiro_p, na.rm = TRUE),
    n_non_normal = sum(
      shapiro_p < 0.05,
      na.rm = TRUE
    ),
    n_outliers = sum(n_outliers),
    n_extreme = sum(n_extreme),
    .groups = "drop"
  ) %>%
  left_join(
    class_sphericity,
    by = "Antibiotic_group"
  )

print(class_assumption_summary, n = Inf)

# ------------------------------------------------------------
# 29. Friedman tests across three periods for all classes
# ------------------------------------------------------------

class_friedman <- class_rm_data %>%
  group_by(Antibiotic_group) %>%
  rstatix::friedman_test(
    mean_consumption ~ Period | Country
  ) %>%
  ungroup() %>%
  mutate(
    p_BH = p.adjust(p, method = "BH"),
    significant = p_BH < 0.05
  ) %>%
  arrange(p_BH)

print(class_friedman, n = Inf)

# ------------------------------------------------------------
# 30. Identify antibiotic classes significant in Friedman tests
# ------------------------------------------------------------

significant_classes <- class_friedman %>%
  filter(p_BH < 0.05) %>%
  pull(Antibiotic_group)

significant_classes


# ------------------------------------------------------------
# 31. Pairwise Wilcoxon signed-rank tests
#     for significant antibiotic classes (Holm within each class)
# ------------------------------------------------------------

# Pair explicitly by country rather than relying on row order.
class_pairwise <- class_differences %>%
  filter(Antibiotic_group %in% significant_classes) %>%
  group_by(Antibiotic_group, Contrast) %>%
  summarise(
    n_countries = n(),
    median_difference = median(Difference),
    statistic = if (all(Difference == 0)) 0 else
      unname(wilcox.test(Difference, mu = 0, exact = FALSE)$statistic),
    p = if (all(Difference == 0)) 1 else
      wilcox.test(Difference, mu = 0, exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  group_by(Antibiotic_group) %>%
  mutate(p.adj = p.adjust(p, method = "holm"),
         significant = p.adj < 0.05) %>%
  ungroup() %>%
  arrange(Antibiotic_group, Contrast)

print(class_pairwise, n = Inf)

# ------------------------------------------------------------
# 32. Kendall's W effect sizes for all classes
# ------------------------------------------------------------

class_effect_sizes <- class_rm_data %>%
  group_by(Antibiotic_group) %>%
  rstatix::friedman_effsize(
    mean_consumption ~ Period | Country
  ) %>%
  ungroup() %>%
  select(
    Antibiotic_group,
    effsize,
    magnitude
  ) %>%
  arrange(desc(effsize))

print(class_effect_sizes, n = Inf)

# ------------------------------------------------------------
# 33. Combine Friedman and effect-size results
# ------------------------------------------------------------

class_test_summary <- class_friedman %>%
  select(
    Antibiotic_group,
    statistic,
    df,
    p,
    p_BH,
    significant
  ) %>%
  left_join(
    class_effect_sizes,
    by = "Antibiotic_group"
  ) %>%
  arrange(p_BH)

print(class_test_summary, n = Inf)

# ------------------------------------------------------------
# 34. Antibiotic class labels
# ------------------------------------------------------------

class_labels <- c(
  "J01A" = "Tetracyclines",
  "J01B" = "Amphenicols",
  "J01C" = "Beta-lactam antibacterials, penicillins",
  "J01D" = "Other beta-lactam antibacterials",
  "J01E" = "Sulfonamides and trimethoprim",
  "J01F" = "Macrolides, lincosamides and streptogramins",
  "J01G" = "Aminoglycosides",
  "J01M" = "Quinolone antibacterials",
  "J01R" = "Combinations of antibacterials",
  "J01X" = "Other antibacterials"
)


# ------------------------------------------------------------
# 35. Annual means and 95% confidence intervals
# ------------------------------------------------------------

class_annual_ci <- class_annual_summary %>%
  mutate(
    sd_consumption = SD_consumption,
    se_consumption = sd_consumption / sqrt(n_countries),
    critical_t = qt(0.975, df = pmax(n_countries - 1, 1)),
    ci_lower = if_else(n_countries >= 2,
      mean_consumption - critical_t * se_consumption, NA_real_),
    ci_upper = if_else(n_countries >= 2,
      mean_consumption + critical_t * se_consumption, NA_real_)
  ) %>%
  mutate(
    Antibiotic_class = factor(
      Antibiotic_group,
      levels = names(class_labels),
      labels = unname(class_labels)
    )
  )

class_annual_ci

# ------------------------------------------------------------
# 36. Annual antibiotic consumption with 95% CIs
# ------------------------------------------------------------

class_annual_ci_plot <- ggplot(
  class_annual_ci,
  aes(
    x = Year,
    y = mean_consumption
  )
) +
  geom_ribbon(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),
    fill = "grey80",
    alpha = 0.7
  ) +
  geom_line(
    linewidth = 0.7,
    color = "black"
  ) +
  geom_point(
    size = 1.6,
    color = "black"
  ) +
  facet_wrap(
    ~ Antibiotic_class,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(
    breaks = 2014:2025
  ) +
  labs(
    title = "Antibiotic consumption trends by antibiotic class in EU/EEA countries, 2014–2025",
    subtitle = "Mean across available countries with 95% confidence intervals",
    x = NULL,
    y = "DDD per 1,000 inhabitants per day"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    plot.title = element_text(
      size = 22,
      face = "plain"
    ),
    plot.subtitle = element_text(size = 20),
    strip.text = element_text(
      size = 20,
      face = "bold"
    ),
    axis.text = element_text(size = 20),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 20
    ),
    axis.title.y = element_text(size = 20),
    panel.spacing = grid::unit(1.0, "lines"),
    panel.grid.minor = element_blank()
  )

class_annual_ci_plot

