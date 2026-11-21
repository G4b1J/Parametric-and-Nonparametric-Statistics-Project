# TOPIC 2 | Temporal variation in antibiotic consumption (2014–2024)
# First run the data-preparation script to create `consumption_all`.
# Required columns: Country, Year, Antibiotic_group, Sector, Consumption
#
# Analytical workflow:
# 1. Summarise country-level mean consumption in each period.
# 2. Describe the distribution and data coverage.
# 3. Compare the three periods using repeated-measures ANOVA and Friedman tests.
# 4. Use paired t-tests as ANOVA follow-ups, with Holm adjustment.
# 5. Export concise tables and two figures for the report/presentation.
# Scope: Pitman–Morgan and z-tests are excluded from the final analysis.
# Descriptive summaries use available observations; inferential tests use matched countries.

# ---- 0. Packages and output folder ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)

dir.create("Topic2_output", showWarnings = FALSE, recursive = TRUE)

period_levels <- c("Pre-COVID", "COVID", "Post-COVID")
sector_levels <- c("Total", "Community", "Hospital")

# ---- 1. Prepare data and define periods ----
consumption_analysis <- consumption_all %>%
  filter(
    Year >= 2014,
    Year <= 2024,
    Antibiotic_group == "J01",
    Sector %in% sector_levels
  ) %>%
  mutate(
    Period = case_when(
      Year <= 2019 ~ "Pre-COVID",
      Year <= 2022 ~ "COVID",
      Year <= 2024 ~ "Post-COVID",
      TRUE ~ NA_character_
    ),
    Period = factor(Period, levels = period_levels),
    Sector = factor(Sector, levels = sector_levels)
  ) %>%
  filter(!is.na(Period), !is.na(Country))

# Basic check: make sure the expected data are present.
if (nrow(consumption_analysis) == 0) {
  stop("No rows remain. Check the column names and filter values.")
}

# ---- 2. Calculate country-level period averages ----
# Each country contributes one mean per sector and period.
consumption_period <- consumption_analysis %>%
  group_by(Country, Sector, Period) %>%
  summarise(
    Mean_consumption = if (all(is.na(Consumption))) NA_real_
                       else mean(Consumption, na.rm = TRUE),
    Years_available = sum(!is.na(Consumption)),
    .groups = "drop"
  )

# Descriptive table across countries. Values are country-level period means.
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
  ) %>%
  mutate(across(c(Mean, SD, Median, Q1, Q3), ~ round(.x, 3)))

# Coverage table: how many countries have data in each period.
coverage_table <- consumption_period %>%
  group_by(Sector, Period) %>%
  summarise(
    Countries_with_data = sum(!is.na(Mean_consumption)),
    .groups = "drop"
  )

# ---- 3. Create matched (complete-case) dataset for repeated-measures tests ----
consumption_wide <- consumption_period %>%
  select(Country, Sector, Period, Mean_consumption) %>%
  pivot_wider(names_from = Period, values_from = Mean_consumption)

consumption_complete <- consumption_wide %>%
  filter(
    !is.na(`Pre-COVID`),
    !is.na(COVID),
    !is.na(`Post-COVID`)
  )

complete_case_n <- consumption_complete %>%
  count(Sector, name = "Complete_countries")

# ---- 4. Repeated-measures ANOVA and Friedman tests ----
# Finding (ANOVA): Period differences detected in all sectors.
# Finding (Friedman): Period differences confirmed in all sectors.
anova_results <- list()
friedman_results <- list()

for (s in sector_levels) {
  data_sector <- consumption_complete %>%
    filter(Sector == s)

  if (nrow(data_sector) < 2) {
    warning(paste("Too few complete countries for sector:", s))
    next
  }

  long_sector <- data_sector %>%
    select(Country, `Pre-COVID`, COVID, `Post-COVID`) %>%
    pivot_longer(
      cols = c(`Pre-COVID`, COVID, `Post-COVID`),
      names_to = "Period",
      values_to = "Consumption"
    ) %>%
    mutate(Period = factor(Period, levels = period_levels))

  # Test mean differences across periods, accounting for country-level pairing.
  # Review sphericity diagnostics and any applicable correction in the ANOVA output.
  anova_results[[s]] <- anova_test(
    data = long_sector,
    dv = Consumption,
    wid = Country,
    within = Period
  ) %>%
    get_anova_table()

  # Nonparametric comparison that preserves within-country matching.
  friedman_results[[s]] <- friedman.test(
    as.matrix(data_sector %>% select(`Pre-COVID`, COVID, `Post-COVID`))
  )
}

# ---- 5. Pairwise paired t-tests ----
# Finding: COVID-period decline; subsequent recovery varies by sector.
# Differences are defined as SECOND period minus FIRST period.
comparisons <- list(
  c("Pre-COVID", "COVID"),
  c("COVID", "Post-COVID"),
  c("Pre-COVID", "Post-COVID")
)

pairwise_results <- bind_rows(lapply(sector_levels, function(s) {
  data_sector <- consumption_complete %>% filter(Sector == s)

  bind_rows(lapply(comparisons, function(comparison) {
    first <- comparison[1]
    second <- comparison[2]

    x <- data_sector[[first]]
    y <- data_sector[[second]]
    test <- t.test(x, y, paired = TRUE)

    # Reverse the t-test confidence limits to report the difference as after minus before.
    tibble(
      Sector = s,
      Comparison = paste(second, "minus", first),
      Mean_difference = mean(y - x),
      CI_lower = -unname(test$conf.int[2]),
      CI_upper = -unname(test$conf.int[1]),
      P_value = test$p.value
    )
  }))
})) %>%
  group_by(Sector) %>%
  mutate(Adjusted_p_Holm = p.adjust(P_value, method = "holm")) %>%
  ungroup() %>%
  mutate(across(c(Mean_difference, CI_lower, CI_upper), ~ round(.x, 3)),
         P_value = signif(P_value, 3),
         Adjusted_p_Holm = signif(Adjusted_p_Holm, 3))

# ---- 6. Descriptive percentage changes between periods ----
# These are calculated for countries with all three period averages.
country_changes <- consumption_complete %>%
  mutate(
    COVID_change_percent =
      100 * (COVID - `Pre-COVID`) / `Pre-COVID`,
    Post_vs_COVID_percent =
      100 * (`Post-COVID` - COVID) / COVID,
    Post_vs_Pre_percent =
      100 * (`Post-COVID` - `Pre-COVID`) / `Pre-COVID`
  )

change_summary <- country_changes %>%
  group_by(Sector) %>%
  summarise(
    Countries = n(),
    Mean_pre_to_COVID_percent = mean(COVID_change_percent),
    Median_pre_to_COVID_percent = median(COVID_change_percent),
    Mean_COVID_to_post_percent = mean(Post_vs_COVID_percent),
    Mean_pre_to_post_percent = mean(Post_vs_Pre_percent),
    .groups = "drop"
  ) %>%
  mutate(across(c(Mean_pre_to_COVID_percent, Median_pre_to_COVID_percent,
                  Mean_COVID_to_post_percent, Mean_pre_to_post_percent),
                ~ round(.x, 2)))

# ---- 7. Figure 1: matched-country consumption trajectories ----
# Thin lines show individual countries; thick line shows the mean across
# countries. This makes the repeated/matched structure visible.
plot_data <- consumption_complete %>%
  select(Country, Sector, `Pre-COVID`, COVID, `Post-COVID`) %>%
  pivot_longer(
    cols = c(`Pre-COVID`, COVID, `Post-COVID`),
    names_to = "Period",
    values_to = "Consumption"
  ) %>%
  mutate(Period = factor(Period, levels = period_levels))

p1 <- ggplot(plot_data, aes(x = Period, y = Consumption, group = Country)) +
  geom_line(alpha = 0.18, linewidth = 0.4, colour = "grey45") +
  geom_point(alpha = 0.18, size = 1) +
  stat_summary(
    aes(group = 1), fun = mean, geom = "line",
    linewidth = 1.1, colour = "#1F5A85"
  ) +
  stat_summary(
    aes(group = 1), fun = mean, geom = "point",
    size = 2.8, colour = "#1F5A85"
  ) +
  facet_wrap(~ Sector, scales = "free_y") +
  labs(
    title = "Antibiotic consumption across COVID-19 periods",
    subtitle = "Country-level period means; thin lines represent countries",
    x = NULL,
    y = "Consumption (DDD per 1,000 inhabitants per day)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")

ggsave("Topic2_output/Figure1_period_trends.png",
       p1, width = 9, height = 5.5, dpi = 300)

# ---- 8. Figure 2: country-level consumption distributions ----
p2 <- ggplot(plot_data, aes(x = Period, y = Consumption)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.10, alpha = 0.45, size = 1.2) +
  facet_wrap(~ Sector, scales = "free_y") +
  labs(
    title = "Distribution of country-level antibiotic consumption",
    x = NULL,
    y = "Consumption (DDD per 1,000 inhabitants per day)"
  ) +
  theme_minimal(base_size = 11)

ggsave("Topic2_output/Figure2_period_distributions.png",
       p2, width = 9, height = 5.5, dpi = 300)

# ---- 9. Export reproducible tables and test results ----
write.csv(descriptive_table, "Topic2_output/Table1_descriptive_statistics.csv",
          row.names = FALSE)
write.csv(coverage_table, "Topic2_output/Table2_data_coverage.csv",
          row.names = FALSE)
write.csv(complete_case_n, "Topic2_output/Table3_complete_case_counts.csv",
          row.names = FALSE)
write.csv(pairwise_results, "Topic2_output/Table4_pairwise_comparisons.csv",
          row.names = FALSE)
write.csv(change_summary, "Topic2_output/Table5_percentage_changes.csv",
          row.names = FALSE)

sink("Topic2_output/Statistical_test_results.txt")
cat("REPEATED-MEASURES ANOVA\n")
for (s in names(anova_results)) {
  cat("\nSector:", s, "\n")
  print(anova_results[[s]])
}
cat("\n\nFRIEDMAN TESTS\n")
for (s in names(friedman_results)) {
  cat("\nSector:", s, "\n")
  print(friedman_results[[s]])
}
cat("\n\nPAIRWISE PAIRED T-TESTS (HOLM-ADJUSTED)\n")
print(pairwise_results)
sink()

# ---- 10. Display key outputs in R ----
descriptive_table
coverage_table
complete_case_n
pairwise_results
change_summary
p1
p2
