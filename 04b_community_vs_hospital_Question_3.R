# ============================================================
# 4.3 COMMUNITY VERSUS HOSPITAL CONSUMPTION
# Did the change in J01 consumption across the COVID-19
# periods differ between the community and hospital sectors?
# EU/EEA countries, 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)

dir.create("Q3_output", showWarnings = FALSE)

period_levels <- c("Pre-COVID", "COVID", "Post-COVID")
sector_levels <- c("Community", "Hospital")

contrast_labels <- c(
  pre_to_covid  = "COVID vs Pre-COVID",
  covid_to_post = "Post-COVID vs COVID",
  pre_to_post   = "Post-COVID vs Pre-COVID"
)


# ============================================================
# 1. LOAD DATA
# ============================================================

consumption <- readRDS("data/consumption_final.rds") %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% sector_levels
  ) %>%
  mutate(
    Sector = factor(Sector, levels = sector_levels),
    Period = factor(Period, levels = period_levels)
  )

indicators <- readRDS("data/indicators_final.rds") %>%
  mutate(Period = factor(Period, levels = period_levels))


# ============================================================
# 2. ANALYTICAL SAMPLES
# ============================================================

# Primary sample: complete annual observations in both sectors
# for all 12 years, consistent with the primary sample in 4.2.
# Sensitivity sample: at least one year with both sectors
# reported in every period.

years_per_country <- consumption %>%
  select(Country, Year, Period, Sector, Consumption) %>%
  pivot_wider(names_from = Sector, values_from = Consumption) %>%
  filter(!is.na(Community), !is.na(Hospital))

primary_countries <- years_per_country %>%
  count(Country) %>%
  filter(n == length(2014:2025)) %>%
  pull(Country)

sensitivity_countries <- years_per_country %>%
  distinct(Country, Period) %>%
  count(Country) %>%
  filter(n == 3) %>%
  pull(Country)

length(primary_countries)
length(sensitivity_countries)

# Countries in the sensitivity sample only
setdiff(sensitivity_countries, primary_countries)


# ============================================================
# 3. COUNTRY-LEVEL PERIOD MEANS
# ============================================================

period_means <- function(country_list) {
  years_per_country %>%
    filter(Country %in% country_list) %>%
    pivot_longer(
      c(Community, Hospital),
      names_to = "Sector",
      values_to = "Consumption"
    ) %>%
    group_by(Country, Sector, Period) %>%
    summarise(
      Mean_consumption = mean(Consumption),
      .groups = "drop"
    ) %>%
    mutate(Sector = factor(Sector, levels = sector_levels))
}

consumption_period <- period_means(primary_countries)


# ============================================================
# 4. RELATIVE CHANGES BETWEEN PERIODS
# ============================================================

# Community consumption is about ten times hospital consumption,
# so the sectors are compared on relative (%) change within
# each country, not on absolute DDD.

relative_changes <- function(period_data) {
  period_data %>%
    pivot_wider(names_from = Period, values_from = Mean_consumption) %>%
    mutate(
      pre_to_covid  = 100 * (COVID / `Pre-COVID` - 1),
      covid_to_post = 100 * (`Post-COVID` / COVID - 1),
      pre_to_post   = 100 * (`Post-COVID` / `Pre-COVID` - 1)
    ) %>%
    select(Country, Sector, pre_to_covid, covid_to_post, pre_to_post) %>%
    pivot_longer(
      c(pre_to_covid, covid_to_post, pre_to_post),
      names_to = "Contrast",
      values_to = "Change_pct"
    )
}

changes <- relative_changes(consumption_period)

# Paired data: one row per country and contrast.
# Difference = community change minus hospital change.
paired_changes <- changes %>%
  pivot_wider(names_from = Sector, values_from = Change_pct) %>%
  mutate(Difference = Community - Hospital)


# ============================================================
# 5. DESCRIPTIVE STATISTICS
# ============================================================

descriptive_levels <- consumption_period %>%
  group_by(Sector, Period) %>%
  summarise(
    Countries = n(),
    Mean = mean(Mean_consumption),
    SD = sd(Mean_consumption),
    Median = median(Mean_consumption),
    Q1 = quantile(Mean_consumption, 0.25),
    Q3 = quantile(Mean_consumption, 0.75),
    .groups = "drop"
  ) %>%
  mutate(across(Mean:Q3, ~ round(.x, 2)))

descriptive_levels

descriptive_changes <- changes %>%
  group_by(Contrast, Sector) %>%
  summarise(
    Countries = n(),
    Mean = mean(Change_pct),
    SD = sd(Change_pct),
    Median = median(Change_pct),
    Q1 = quantile(Change_pct, 0.25),
    Q3 = quantile(Change_pct, 0.75),
    Countries_decreasing = sum(Change_pct < 0),
    .groups = "drop"
  ) %>%
  mutate(
    Contrast = factor(contrast_labels[Contrast], levels = contrast_labels),
    across(Mean:Q3, ~ round(.x, 2))
  ) %>%
  arrange(Contrast, Sector)

descriptive_changes


# ============================================================
# 6. ASSUMPTION CHECKS
# ============================================================

# Paired t-test assumes the community-minus-hospital differences
# are approximately normal. Independence between countries is a
# design assumption, not tested here.

# ------------------------------------------------------------
# 6A. Shapiro-Wilk tests of paired differences
# ------------------------------------------------------------

normality <- paired_changes %>%
  group_by(Contrast) %>%
  summarise(
    W = shapiro.test(Difference)$statistic,
    p = shapiro.test(Difference)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    Contrast = contrast_labels[Contrast],
    Normality_rejected = p < 0.05
  )

normality

# ------------------------------------------------------------
# 6B. IQR outliers in paired differences
# ------------------------------------------------------------

outliers <- paired_changes %>%
  group_by(Contrast) %>%
  identify_outliers(Difference) %>%
  ungroup() %>%
  select(Contrast, Country, Community, Hospital, Difference, is.extreme)

outliers

# ------------------------------------------------------------
# 6C. Q-Q plots of paired differences
# ------------------------------------------------------------

p_qq <- ggplot(
  paired_changes %>%
    mutate(Contrast = factor(contrast_labels[Contrast], levels = contrast_labels)),
  aes(sample = Difference)
) +
  stat_qq() +
  stat_qq_line() +
  facet_wrap(~ Contrast, scales = "free") +
  labs(
    title = "Q-Q plots of community minus hospital relative change",
    x = "Theoretical quantiles",
    y = "Difference (percentage points)"
  ) +
  theme_minimal(base_size = 11)

ggsave("Q3_output/Figure_4.3.1_qq_plots.png", p_qq, width = 9, height = 3.8, dpi = 300)


# ============================================================
# 7. POINT ESTIMATES, CONFIDENCE INTERVALS AND TESTS
# ============================================================

# H0: the mean (median) relative change is the same in both
#     sectors, i.e. the community-minus-hospital difference is 0.
# H1: the difference is not 0.
# Holm adjustment across the three period contrasts.

compare_sectors <- function(paired_data) {
  paired_data %>%
    group_by(Contrast) %>%
    summarise(
      Countries = n(),
      Mean_community = mean(Community),
      Mean_hospital = mean(Hospital),
      
      # Parametric: paired t-test, mean difference and 95% CI
      Mean_difference = mean(Difference),
      t_CI_lower = t.test(Community, Hospital, paired = TRUE)$conf.int[1],
      t_CI_upper = t.test(Community, Hospital, paired = TRUE)$conf.int[2],
      t = t.test(Community, Hospital, paired = TRUE)$statistic,
      t_p = t.test(Community, Hospital, paired = TRUE)$p.value,
      
      # Nonparametric: Wilcoxon signed-rank test and
      # Hodges-Lehmann estimate of the median difference
      HL_estimate = wilcox.test(Community, Hospital, paired = TRUE,
                                conf.int = TRUE, exact = FALSE)$estimate,
      HL_CI_lower = wilcox.test(Community, Hospital, paired = TRUE,
                                conf.int = TRUE, exact = FALSE)$conf.int[1],
      HL_CI_upper = wilcox.test(Community, Hospital, paired = TRUE,
                                conf.int = TRUE, exact = FALSE)$conf.int[2],
      V = wilcox.test(Community, Hospital, paired = TRUE, exact = FALSE)$statistic,
      Wilcoxon_p = wilcox.test(Community, Hospital, paired = TRUE, exact = FALSE)$p.value,
      .groups = "drop"
    ) %>%
    mutate(
      t_p_Holm = p.adjust(t_p, method = "holm"),
      Wilcoxon_p_Holm = p.adjust(Wilcoxon_p, method = "holm"),
      Contrast = factor(contrast_labels[Contrast], levels = contrast_labels)
    ) %>%
    arrange(Contrast)
}

sector_comparison <- compare_sectors(paired_changes)

sector_comparison %>%
  mutate(across(where(is.numeric), ~ signif(.x, 3))) %>%
  print(width = Inf)


# ============================================================
# 8. SPEARMAN CORRELATION BETWEEN SECTOR CHANGES
# ============================================================

# Did countries with a larger community change also have a
# larger hospital change?
# H0: rho = 0; H1: rho != 0.

spearman_results <- paired_changes %>%
  group_by(Contrast) %>%
  summarise(
    rho = cor.test(Community, Hospital, method = "spearman", exact = FALSE)$estimate,
    S = cor.test(Community, Hospital, method = "spearman", exact = FALSE)$statistic,
    p = cor.test(Community, Hospital, method = "spearman", exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_Holm = p.adjust(p, method = "holm"),
    Contrast = factor(contrast_labels[Contrast], levels = contrast_labels)
  ) %>%
  arrange(Contrast)

spearman_results


# ============================================================
# 9. NONPARAMETRIC ESTIMATION: KERNEL DENSITY
# ============================================================

# Gaussian kernel density of country-level relative change,
# by sector. Bandwidth: Sheather-Jones plug-in.

kde_data <- changes %>%
  filter(Contrast %in% c("pre_to_covid", "covid_to_post"))

kde_summary <- kde_data %>%
  group_by(Contrast, Sector) %>%
  summarise(
    Bandwidth = bw.SJ(Change_pct),
    Mode = {
      dens <- density(Change_pct, bw = "SJ", kernel = "gaussian")
      dens$x[which.max(dens$y)]
    },
    Median = median(Change_pct),
    .groups = "drop"
  ) %>%
  mutate(
    Contrast = factor(contrast_labels[Contrast], levels = contrast_labels),
    across(c(Bandwidth, Mode, Median), ~ round(.x, 2))
  ) %>%
  arrange(Contrast, Sector)

kde_summary

kde_curves <- kde_data %>%
  group_by(Contrast, Sector) %>%
  group_modify(~ {
    dens <- density(.x$Change_pct, bw = "SJ", kernel = "gaussian")
    tibble(x = dens$x, density = dens$y)
  }) %>%
  ungroup() %>%
  mutate(Contrast = factor(contrast_labels[Contrast], levels = contrast_labels))

p_kde <- ggplot(kde_curves, aes(x = x, y = density, colour = Sector, fill = Sector)) +
  geom_area(alpha = 0.15, position = "identity") +
  geom_line(linewidth = 0.9) +
  geom_rug(
    data = kde_data %>%
      mutate(Contrast = factor(contrast_labels[Contrast], levels = contrast_labels)),
    aes(x = Change_pct, colour = Sector),
    inherit.aes = FALSE,
    alpha = 0.7
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~ Contrast, scales = "free_x") +
  labs(
    title = "Kernel density of country-level relative change in J01 consumption",
    subtitle = "Gaussian kernel, Sheather-Jones bandwidth; rug marks show individual countries",
    x = "Relative change between period means (%)",
    y = "Estimated density"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("Q3_output/Figure_4.3.2_kernel_density.png", p_kde, width = 9, height = 4.5, dpi = 300)


# ============================================================
# 10. FIGURE: SECTOR TRAJECTORIES INDEXED TO PRE-COVID
# ============================================================

indexed <- consumption_period %>%
  group_by(Country, Sector) %>%
  mutate(Index = 100 * Mean_consumption / Mean_consumption[Period == "Pre-COVID"]) %>%
  ungroup()

p_index <- ggplot(indexed, aes(x = Period, y = Index, colour = Sector, group = Sector)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey40") +
  geom_line(aes(group = interaction(Country, Sector)), alpha = 0.15) +
  stat_summary(fun = mean, geom = "line", linewidth = 1.2) +
  stat_summary(
    fun.data = function(y) {
      half_width <- qt(0.975, length(y) - 1) * sd(y) / sqrt(length(y))
      data.frame(y = mean(y), ymin = mean(y) - half_width, ymax = mean(y) + half_width)
    },
    geom = "pointrange"
  ) +
  labs(
    title = "Community and hospital J01 consumption relative to the pre-COVID period",
    subtitle = "Country-level period means indexed to pre-COVID = 100; mean with 95% CI",
    x = NULL,
    y = "Index (pre-COVID = 100)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("Q3_output/Figure_4.3.3_indexed_trajectories.png", p_index, width = 7.5, height = 5, dpi = 300)


# ============================================================
# 11. QUALITY INDICATORS
# ============================================================

# Hospital: % broad-spectrum antibacterials in hospital use.
# Community: ratio of broad- to narrow-spectrum consumption.
# Both are skewed (e.g. Hungary community ratio 97.9 in 2023),
# so rank-based methods are used.
# H0: the indicator does not differ across the three periods.

indicator_period <- indicators %>%
  filter(!is.na(Value)) %>%
  group_by(Indicator, Country, Period) %>%
  summarise(
    Mean_value = mean(Value),
    Years_available = n(),
    .groups = "drop"
  ) %>%
  mutate(
    Full_period = (Period == "Pre-COVID" & Years_available == 6) |
      (Period %in% c("COVID", "Post-COVID") & Years_available == 3)
  ) %>%
  group_by(Indicator, Country) %>%
  filter(n() == 3, all(Full_period)) %>%
  ungroup()

indicator_descriptive <- indicator_period %>%
  group_by(Indicator, Period) %>%
  summarise(
    Countries = n(),
    Median = median(Mean_value),
    Q1 = quantile(Mean_value, 0.25),
    Q3 = quantile(Mean_value, 0.75),
    .groups = "drop"
  ) %>%
  mutate(across(Median:Q3, ~ round(.x, 2)))

indicator_descriptive

indicator_friedman <- indicator_period %>%
  group_by(Indicator) %>%
  friedman_test(Mean_value ~ Period | Country)

indicator_kendall <- indicator_period %>%
  group_by(Indicator) %>%
  friedman_effsize(Mean_value ~ Period | Country)

indicator_friedman
indicator_kendall

indicator_wilcoxon <- indicator_period %>%
  arrange(Indicator, Country, Period) %>%
  group_by(Indicator) %>%
  wilcox_test(Mean_value ~ Period, paired = TRUE, p.adjust.method = "holm")

indicator_wilcoxon

p_indicators <- ggplot(indicator_period, aes(x = Period, y = Mean_value)) +
  geom_line(aes(group = Country), alpha = 0.2, colour = "grey45") +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.6, fill = "#1F5A85") +
  facet_wrap(
    ~ Indicator,
    scales = "free_y",
    labeller = as_labeller(c(
      community_broad_to_narrow_ratio = "Community: broad- to narrow-spectrum ratio",
      hospital_broad_spectrum_pct = "Hospital: broad-spectrum antibacterials (%)"
    ))
  ) +
  scale_y_log10() +
  labs(
    title = "Antibiotic-use quality indicators across COVID-19 periods",
    subtitle = "Country-level period means (log scale); lines connect countries",
    x = NULL,
    y = "Indicator value (log scale)"
  ) +
  theme_minimal(base_size = 11)

ggsave("Q3_output/Figure_4.3.4_quality_indicators.png", p_indicators, width = 9, height = 4.5, dpi = 300)


# ============================================================
# 12. SENSITIVITY ANALYSIS: WIDER SAMPLE
# ============================================================

sensitivity_comparison <- period_means(sensitivity_countries) %>%
  relative_changes() %>%
  pivot_wider(names_from = Sector, values_from = Change_pct) %>%
  mutate(Difference = Community - Hospital) %>%
  compare_sectors()

sensitivity_comparison %>%
  select(Contrast, Countries, Mean_difference, t_CI_lower, t_CI_upper,
         t_p_Holm, HL_estimate, Wilcoxon_p_Holm) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 3)))


# ============================================================
# 13. EXPORT TABLES AND TEST RESULTS
# ============================================================

write.csv(descriptive_levels, "Q3_output/Table_4.3.1_period_levels.csv", row.names = FALSE)
write.csv(descriptive_changes, "Q3_output/Table_4.3.2_relative_changes.csv", row.names = FALSE)
write.csv(sector_comparison, "Q3_output/Table_4.3.3_sector_comparison.csv", row.names = FALSE)
write.csv(spearman_results, "Q3_output/Table_4.3.4_spearman.csv", row.names = FALSE)
write.csv(kde_summary, "Q3_output/Table_4.3.5_kernel_density.csv", row.names = FALSE)
write.csv(indicator_descriptive, "Q3_output/Table_4.3.6_indicator_descriptives.csv", row.names = FALSE)
write.csv(sensitivity_comparison, "Q3_output/Table_4.3.7_sensitivity.csv", row.names = FALSE)

sink("Q3_output/Statistical_test_results.txt")
cat("PRIMARY SAMPLE:", length(primary_countries), "countries\n")
cat("SENSITIVITY SAMPLE:", length(sensitivity_countries), "countries\n\n")
cat("SHAPIRO-WILK, PAIRED DIFFERENCES\n"); print(normality)
cat("\nIQR OUTLIERS\n"); print(outliers)
cat("\nPAIRED T-TESTS AND WILCOXON SIGNED-RANK TESTS\n"); print(sector_comparison, width = Inf)
cat("\nSPEARMAN CORRELATIONS\n"); print(spearman_results)
cat("\nKERNEL DENSITY SUMMARY\n"); print(kde_summary)
cat("\nQUALITY INDICATORS: FRIEDMAN\n"); print(indicator_friedman); print(indicator_kendall)
cat("\nQUALITY INDICATORS: PAIRED WILCOXON (HOLM)\n"); print(indicator_wilcoxon)
cat("\nSENSITIVITY: SECTOR COMPARISON\n"); print(sensitivity_comparison, width = Inf)
sink()
