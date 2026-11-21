# TOPIC 5 | Temporal variation in antimicrobial resistance (2014–2024)
# First run 01_data_preparation.R to create `resistance_clean`.
# Install once, if needed: install.packages(c("dplyr", "tidyr", "purrr", "ggplot2", "writexl"))

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(writexl)

output_dir <- "Topic5_output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(123)

# 1. Validate surveillance data and define study periods -----------------------------------
required <- c("Year", "Country", "Bacteria", "Antibiotic", "R_pct")
missing_columns <- setdiff(required, names(resistance_clean))
if (length(missing_columns)) stop("Missing columns: ", paste(missing_columns, collapse = ", "))

amr_topic5 <- resistance_clean %>%
  filter(Year >= 2014, Year <= 2024) %>%
  mutate(
    Period = case_when(
      Year <= 2019 ~ "Pre-COVID",
      Year <= 2022 ~ "COVID",
      TRUE ~ "Post-COVID"
    ),
    Period = factor(Period, levels = c("Pre-COVID", "COVID", "Post-COVID"))
  )

if (anyDuplicated(amr_topic5[c("Country", "Year", "Bacteria", "Antibiotic")])) {
  stop("Duplicate country-year-phenotype rows found; inspect data preparation.")
}
if (any(amr_topic5$R_pct < 0 | amr_topic5$R_pct > 100, na.rm = TRUE)) {
  stop("R_pct contains values outside 0–100.")
}

# 2. Assess reporting coverage and summarize resistance --------------------------------------
phenotype_coverage <- amr_topic5 %>%
  group_by(Bacteria, Antibiotic) %>%
  summarise(Countries = n_distinct(Country), Observations = n(),
            Years_available = n_distinct(Year),
            Available_R_pct = sum(!is.na(R_pct)),
            Missing_R_pct = sum(is.na(R_pct)), .groups = "drop") %>%
  arrange(Bacteria, Antibiotic)

annual_coverage <- amr_topic5 %>%
  group_by(Year) %>%
  summarise(Countries = n_distinct(Country),
            Phenotypes = n_distinct(paste(Bacteria, Antibiotic, sep = " | ")),
            Observations = n(), Available_R_pct = sum(!is.na(R_pct)),
            .groups = "drop")

count_availability <- tibble(
  Measure = c("Total rows", "Reported resistance percentages",
              "Resistant isolate counts", "Tested isolate counts", "Both isolate counts"),
  Number = c(nrow(amr_topic5), sum(!is.na(amr_topic5$R_pct)),
             if ("R_n" %in% names(amr_topic5)) sum(!is.na(amr_topic5$R_n)) else NA_integer_,
             if ("N_tested" %in% names(amr_topic5)) sum(!is.na(amr_topic5$N_tested)) else NA_integer_,
             if (all(c("R_n", "N_tested") %in% names(amr_topic5)))
               sum(!is.na(amr_topic5$R_n) & !is.na(amr_topic5$N_tested)) else NA_integer_)
)

amr_analysis <- amr_topic5 %>% filter(!is.na(R_pct))

period_summary <- amr_analysis %>%
  group_by(Bacteria, Antibiotic, Period) %>%
  summarise(Mean_resistance = mean(R_pct), Median_resistance = median(R_pct),
            SD = sd(R_pct), Countries = n_distinct(Country),
            Observations = n(), .groups = "drop")

# 3. Construct matched country-level period means -----------------------------------
# Each country contributes one mean per period and phenotype, regardless of
# the number of years reported within that period.
country_period <- amr_analysis %>%
  group_by(Bacteria, Antibiotic, Country, Period) %>%
  summarise(Resistance = mean(R_pct), .groups = "drop")

matched_data <- country_period %>%
  pivot_wider(names_from = Period, values_from = Resistance) %>%
  filter(!is.na(`Pre-COVID`), !is.na(COVID), !is.na(`Post-COVID`))

# 4. Friedman tests with Holm adjustment across phenotypes -----------------------
# Finding: Eight phenotypes show adjusted period differences.
friedman_results <- matched_data %>%
  group_by(Bacteria, Antibiotic) %>%
  group_modify(~ {
    x <- as.matrix(.x[, c("Pre-COVID", "COVID", "Post-COVID")])
    if (nrow(x) < 2) return(tibble(Countries = nrow(x), Statistic = NA_real_, P_value = NA_real_))
    test <- friedman.test(x)
    tibble(Countries = nrow(x), Statistic = unname(test$statistic), P_value = test$p.value)
  }) %>%
  ungroup() %>%
  mutate(P_adjusted = p.adjust(P_value, method = "holm"),
         Significant = !is.na(P_adjusted) & P_adjusted < 0.05) %>%
  arrange(P_adjusted)

# 5. Paired Wilcoxon follow-up tests for selected phenotypes ---
significant_data <- matched_data %>%
  semi_join(friedman_results %>% filter(Significant),
            by = c("Bacteria", "Antibiotic"))

comparisons <- list(c("Pre-COVID", "COVID"),
                    c("COVID", "Post-COVID"),
                    c("Pre-COVID", "Post-COVID"))

# Finding: Fourteen of 24 follow-up comparisons are significant after adjustment.
pairwise_results <- significant_data %>%
  group_by(Bacteria, Antibiotic) %>%
  group_modify(~ map_dfr(comparisons, function(pair) {
    before <- .x[[pair[1]]]
    after <- .x[[pair[2]]]
    test <- suppressWarnings(wilcox.test(after, before, paired = TRUE, exact = FALSE))
    tibble(Comparison = paste(pair, collapse = " vs "), Countries = length(before),
           Mean_change_pp = mean(after - before),
           Median_change_pp = median(after - before), P_value = test$p.value)
  })) %>%
  ungroup() %>%
  mutate(P_adjusted = p.adjust(P_value, method = "holm"),
         Significant = !is.na(P_adjusted) & P_adjusted < 0.05) %>%
  arrange(P_adjusted)

# 6. Bootstrap percentile confidence intervals for paired mean changes -----------------
# Resample countries' paired differences; these CIs are NOT multiplicity-adjusted.
# Finding: Both increases and decreases in resistance are observed.
bootstrap_results <- significant_data %>%
  group_by(Bacteria, Antibiotic) %>%
  group_modify(~ map_dfr(comparisons, function(pair) {
    differences <- .x[[pair[2]]] - .x[[pair[1]]]
    bootstrap_means <- replicate(2000, mean(sample(differences, replace = TRUE)))
    ci <- quantile(bootstrap_means, c(0.025, 0.975), names = FALSE)
    tibble(Comparison = paste(pair, collapse = " vs "),
           Countries = length(differences), Mean_change_pp = mean(differences),
           CI_lower = ci[1], CI_upper = ci[2])
  })) %>%
  ungroup()

# Combine adjusted Wilcoxon p-values with unadjusted bootstrap intervals.
report_changes <- pairwise_results %>%
  left_join(bootstrap_results,
            by = c("Bacteria", "Antibiotic", "Comparison", "Countries", "Mean_change_pp")) %>%
  arrange(Bacteria, Antibiotic, Comparison)

# 7. Exploratory sign tests for Friedman-selected phenotypes -----------
# Compare the numbers of countries with increasing and decreasing resistance.
# Exclude unchanged countries; apply Holm correction across sign tests.
# Phenotype selection by Friedman makes these exploratory follow-up tests.
# Finding: Directional changes are detected among selected phenotypes.
sign_test_results <- significant_data %>%
  group_by(Bacteria, Antibiotic) %>%
  group_modify(~ {

    differences <- .x$`Post-COVID` - .x$`Pre-COVID`

    n_increase <- sum(differences > 0)
    n_decrease <- sum(differences < 0)
    n_unchanged <- sum(differences == 0)

    n_effective <- n_increase + n_decrease

    p_value <- if (n_effective > 0) {
      binom.test(n_increase, n_effective, p = 0.5,
                 alternative = "two.sided")$p.value
    } else NA_real_

    tibble(
      Countries = length(differences),
      Increased = n_increase,
      Decreased = n_decrease,
      Unchanged = n_unchanged,
      Median_change_pp = median(differences),
      P_value = p_value
    )
  }) %>%
  ungroup() %>%
  mutate(
    P_adjusted = p.adjust(P_value, method = "holm"),
    Significant = !is.na(P_adjusted) & P_adjusted < 0.05
  ) %>%
  arrange(P_adjusted)


# 8. Visualization of temporal resistance patterns --------------------------------------------------------------
forest_data <- bootstrap_results %>%
  filter(Comparison == "Pre-COVID vs Post-COVID") %>%
  mutate(Phenotype = reorder(paste(Bacteria, Antibiotic, sep = " — "), Mean_change_pp))

p_forest <- ggplot(forest_data, aes(x = Mean_change_pp, y = Phenotype)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper), orientation = "y", width = 0.2) +
  geom_point(size = 2.5, color = "#2166AC") +
  labs(title = "Changes in antimicrobial resistance",
       subtitle = "Post-COVID minus Pre-COVID; 95% bootstrap CIs",
       x = "Mean change in resistance (percentage points)", y = NULL,
       caption = "Country-level paired changes; confidence intervals not adjusted for multiple comparisons") +
  theme_minimal(base_size = 11)

annual_trends <- amr_analysis %>%
  group_by(Bacteria, Antibiotic, Year) %>%
  summarise(Mean_resistance = mean(R_pct), Countries = n_distinct(Country),
            .groups = "drop") %>%
  semi_join(friedman_results %>% filter(Significant),
            by = c("Bacteria", "Antibiotic")) %>%
  mutate(Phenotype = paste(Bacteria, Antibiotic, sep = " — "))

p_trends <- ggplot(annual_trends, aes(x = Year, y = Mean_resistance)) +
  annotate("rect", xmin = 2019.5, xmax = 2022.5,
           ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
  geom_line(color = "#2166AC", linewidth = 0.8) +
  geom_point(color = "#2166AC", size = 1.5) +
  facet_wrap(~ Phenotype, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = c(2014, 2017, 2020, 2022, 2024)) +
  labs(title = "Annual antimicrobial resistance trends, 2014–2024",
       subtitle = "Phenotypes with significant Friedman tests",
       x = "Year", y = "Mean resistance (%)",
       caption = "Shaded region: 2020–2022. Annual means are unweighted across reporting countries.") +
  theme_minimal(base_size = 10)

# 9. Export analysis outputs --------------------------------------------------------
write_xlsx(
  list(Coverage_by_phenotype = phenotype_coverage,
       Annual_coverage = annual_coverage,
       Count_availability = count_availability,
       Period_descriptives = period_summary,
       Matched_country_period = matched_data,
       Friedman = friedman_results,
       Pairwise_Wilcoxon = pairwise_results,
       Sign_tests = sign_test_results,
       Bootstrap_CIs = bootstrap_results,
       Report_changes = report_changes,
       Annual_trends = annual_trends),
  path = file.path(output_dir, "Topic5_results.xlsx")
)

ggsave(file.path(output_dir, "Topic5_bootstrap_forest.png"),
       p_forest, width = 11, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Topic5_annual_trends.png"),
       p_trends, width = 12, height = 12, dpi = 300)

print(friedman_results, n = Inf)
print(pairwise_results, n = Inf)
print(sign_test_results, n = Inf)
print(p_forest)
print(p_trends)
cat("\nTopic 5 complete. Outputs saved in:", normalizePath(output_dir), "\n")

# METHOD NOTES FOR REPORT:
# - Descriptive period_summary averages available country-year observations;
#   tests use matched country-period averages. Their means need not coincide.
# - Friedman, paired Wilcoxon and sign tests respect country-level pairing.
# - Sign tests are exploratory after selecting Friedman-significant phenotypes.
# - Holm correction is across all Friedman phenotypes and, separately,
#   across all follow-up Wilcoxon comparisons.
# - Bootstrap percentile CIs are not multiple-comparison-adjusted.
# - These tests compare periods; they do not establish causal COVID effects.
# - Original z-test and Kruskal-Wallis are omitted: pooled z-tests risk
#   ignoring country/year clustering; Kruskal-Wallis assumes independent groups.
# - If country coverage changes over time, descriptive annual trends can shift
#   partly because of changing reporting composition.
