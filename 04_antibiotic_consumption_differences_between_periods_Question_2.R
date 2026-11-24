# ============================================================
# TOPIC 2 | Temporal variation in antibiotic consumption
# Period: 2014–2025
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(rstatix)

dir.create("Topic2_output", showWarnings = FALSE, recursive = TRUE)

period_levels <- c("Pre-COVID", "COVID", "Post-COVID")
sector_levels <- c("Total", "Community", "Hospital")


# ------------------------------------------------------------
# 1. LOAD DATA
# ------------------------------------------------------------

consumption_analysis <- readRDS("data/consumption_final.rds") %>%
  filter(
    Antibiotic_group == "J01",
    Sector %in% sector_levels
  ) %>%
  mutate(
    Period = factor(Period, levels = period_levels),
    Sector = factor(Sector, levels = sector_levels)
  ) %>%
  filter(!is.na(Period), !is.na(Country))

if (nrow(consumption_analysis) == 0) {
  stop("No rows remain. Check the input data and filter values.")
}


# ------------------------------------------------------------
# 2. COUNTRY-LEVEL PERIOD MEANS
# ------------------------------------------------------------

consumption_period <- consumption_analysis %>%
  group_by(Country, Sector, Period) %>%
  summarise(
    Mean_consumption = if (all(is.na(Consumption))) {
      NA_real_
    } else {
      mean(Consumption, na.rm = TRUE)
    },
    Years_available = sum(!is.na(Consumption)),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 2A. PERIOD-LEVEL DATA COVERAGE
# ------------------------------------------------------------

period_coverage <- consumption_period %>%
  select(Country, Sector, Period, Years_available)

coverage_distribution <- period_coverage %>%
  count(Sector, Period, Years_available) %>%
  arrange(Sector, Period, desc(Years_available))

coverage_distribution


# Wide coverage table by country
coverage_by_country <- period_coverage %>%
  pivot_wider(
    names_from = Period,
    values_from = Years_available
  ) %>%
  arrange(Sector, Country)

coverage_by_country


# Country-sector combinations with incomplete coverage
coverage_incomplete <- coverage_by_country %>%
  filter(
    `Pre-COVID` < 6 |
      COVID < 3 |
      `Post-COVID` < 3
  ) %>%
  arrange(Sector, Country)

coverage_incomplete


# ------------------------------------------------------------
# 2B. DESCRIPTIVE STATISTICS
# ------------------------------------------------------------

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
  mutate(
    across(
      c(Mean, SD, Median, Q1, Q3),
      ~ round(.x, 3)
    )
  )

descriptive_table


# ------------------------------------------------------------
# 3. PRIMARY INFERENTIAL SAMPLE
# Full annual coverage in all three periods
# ------------------------------------------------------------

consumption_primary <- consumption_period %>%
  mutate(
    Full_period = case_when(
      Period == "Pre-COVID" & Years_available == 6 ~ TRUE,
      Period == "COVID" & Years_available == 3 ~ TRUE,
      Period == "Post-COVID" & Years_available == 3 ~ TRUE,
      TRUE ~ FALSE
    )
  ) %>%
  group_by(Country, Sector) %>%
  filter(all(Full_period)) %>%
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

primary_n <- consumption_primary %>%
  count(
    Sector,
    name = "Countries_primary"
  )

primary_n


# ------------------------------------------------------------
# 4. PRIMARY REPEATED-MEASURES ANALYSIS
# ------------------------------------------------------------

anova_results <- list()
friedman_results <- list()
anova_diagnostics <- list()

for (s in sector_levels) {
  
  data_sector <- consumption_primary %>%
    filter(Sector == s)
  
  if (nrow(data_sector) < 3) {
    warning(paste("Too few countries for sector:", s))
    next
  }
  
  long_sector <- data_sector %>%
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
  
  # Repeated-measures ANOVA
  anova_full <- anova_test(
    data = long_sector,
    dv = Consumption,
    wid = Country,
    within = Period
  )
  
  anova_results[[s]] <- get_anova_table(anova_full)
  
  anova_diagnostics[[s]] <- anova_full
  
  
  # Friedman test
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


# ------------------------------------------------------------
# 5. PAIRWISE PAIRED T-TESTS
# ------------------------------------------------------------

comparisons <- list(
  c("Pre-COVID", "COVID"),
  c("COVID", "Post-COVID"),
  c("Pre-COVID", "Post-COVID")
)

pairwise_results <- bind_rows(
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
            
            x <- data_sector[[first]]
            y <- data_sector[[second]]
            
            test <- t.test(
              x,
              y,
              paired = TRUE
            )
            
            tibble(
              Sector = s,
              Comparison = paste(
                second,
                "minus",
                first
              ),
              Mean_difference = mean(y - x),
              CI_lower = -unname(test$conf.int[2]),
              CI_upper = -unname(test$conf.int[1]),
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
  ungroup() %>%
  mutate(
    across(
      c(
        Mean_difference,
        CI_lower,
        CI_upper
      ),
      ~ round(.x, 3)
    ),
    P_value = signif(P_value, 3),
    Adjusted_p_Holm = signif(
      Adjusted_p_Holm,
      3
    )
  )

pairwise_results


# ------------------------------------------------------------
# 6. COUNTRY-LEVEL PERCENTAGE CHANGES
# Primary sample
# ------------------------------------------------------------

country_changes <- consumption_primary %>%
  mutate(
    Pre_to_COVID_percent =
      100 * (COVID - `Pre-COVID`) / `Pre-COVID`,
    
    COVID_to_Post_percent =
      100 * (`Post-COVID` - COVID) / COVID,
    
    Pre_to_Post_percent =
      100 * (`Post-COVID` - `Pre-COVID`) / `Pre-COVID`
  )


change_summary <- country_changes %>%
  group_by(Sector) %>%
  summarise(
    Countries = n(),
    
    Mean_Pre_to_COVID =
      mean(Pre_to_COVID_percent),
    
    Median_Pre_to_COVID =
      median(Pre_to_COVID_percent),
    
    Mean_COVID_to_Post =
      mean(COVID_to_Post_percent),
    
    Median_COVID_to_Post =
      median(COVID_to_Post_percent),
    
    Mean_Pre_to_Post =
      mean(Pre_to_Post_percent),
    
    Median_Pre_to_Post =
      median(Pre_to_Post_percent),
    
    .groups = "drop"
  ) %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 2)
    )
  )

change_summary


# ------------------------------------------------------------
# 7. FIGURE 1
# Country-level matched period trajectories
# ------------------------------------------------------------

plot_data <- consumption_primary %>%
  select(
    Country,
    Sector,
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


p1 <- ggplot(
  plot_data,
  aes(
    x = Period,
    y = Consumption,
    group = Country
  )
) +
  geom_line(
    alpha = 0.18,
    linewidth = 0.4,
    colour = "grey45"
  ) +
  geom_point(
    alpha = 0.18,
    size = 1
  ) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "line",
    linewidth = 1.1,
    colour = "#1F5A85"
  ) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "point",
    size = 2.8,
    colour = "#1F5A85"
  ) +
  facet_wrap(
    ~ Sector,
    scales = "free_y"
  ) +
  labs(
    title =
      "Antibiotic consumption across COVID-19 periods",
    subtitle =
      "Country-level period means; thin lines represent countries",
    x = NULL,
    y =
      "Consumption (DDD per 1,000 inhabitants per day)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "none"
  )

p1


# ------------------------------------------------------------
# 8. SENSITIVITY ANALYSIS
# Available-period means
# At least one observation in every period
# ------------------------------------------------------------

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


sensitivity_n <- consumption_sensitivity %>%
  count(
    Sector,
    name = "Countries_sensitivity"
  )

sample_comparison <- primary_n %>%
  left_join(
    sensitivity_n,
    by = "Sector"
  )

sample_comparison


# ------------------------------------------------------------
# 8A. SENSITIVITY: RM-ANOVA AND FRIEDMAN
# ------------------------------------------------------------

anova_sensitivity <- list()
friedman_sensitivity <- list()

for (s in sector_levels) {
  
  data_sector <- consumption_sensitivity %>%
    filter(Sector == s)
  
  long_sector <- data_sector %>%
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
  
  anova_sensitivity[[s]] <- anova_test(
    data = long_sector,
    dv = Consumption,
    wid = Country,
    within = Period
  ) %>%
    get_anova_table()
  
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


# ------------------------------------------------------------
# 8B. SENSITIVITY: PERIOD MEANS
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


sensitivity_comparison <- primary_means %>%
  left_join(
    sensitivity_means,
    by = c(
      "Sector",
      "Period"
    )
  ) %>%
  mutate(
    Absolute_difference =
      Mean_sensitivity - Mean_primary,
    
    Relative_difference =
      100 *
      Absolute_difference /
      Mean_primary
  ) %>%
  mutate(
    across(
      c(
        Mean_primary,
        Mean_sensitivity,
        Absolute_difference,
        Relative_difference
      ),
      ~ round(.x, 3)
    )
  )

sensitivity_comparison

# ------------------------------------------------------------
# 8C. SENSITIVITY: PAIRWISE PAIRED T-TESTS
# ------------------------------------------------------------

pairwise_sensitivity <- bind_rows(
  lapply(
    sector_levels,
    function(s) {
      
      data_sector <- consumption_sensitivity %>%
        filter(Sector == s)
      
      bind_rows(
        lapply(
          comparisons,
          function(comparison) {
            
            first <- comparison[1]
            second <- comparison[2]
            
            x <- data_sector[[first]]
            y <- data_sector[[second]]
            
            test <- t.test(
              x,
              y,
              paired = TRUE
            )
            
            tibble(
              Sector = s,
              Comparison = paste(
                second,
                "minus",
                first
              ),
              Mean_difference = mean(y - x),
              CI_lower = -unname(test$conf.int[2]),
              CI_upper = -unname(test$conf.int[1]),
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
  ungroup() %>%
  mutate(
    across(
      c(
        Mean_difference,
        CI_lower,
        CI_upper
      ),
      ~ round(.x, 3)
    ),
    P_value = signif(P_value, 3),
    Adjusted_p_Holm = signif(
      Adjusted_p_Holm,
      3
    )
  )

pairwise_sensitivity

pairwise_comparison <- pairwise_results %>%
  select(
    Sector,
    Comparison,
    Mean_difference_primary = Mean_difference,
    Adjusted_p_Holm_primary = Adjusted_p_Holm
  ) %>%
  left_join(
    pairwise_sensitivity %>%
      select(
        Sector,
        Comparison,
        Mean_difference_sensitivity = Mean_difference,
        Adjusted_p_Holm_sensitivity = Adjusted_p_Holm
      ),
    by = c("Sector", "Comparison")
  )

pairwise_comparison

# ------------------------------------------------------------
# 9. EXPORT RESULTS
# ------------------------------------------------------------

write.csv(
  descriptive_table,
  "Topic2_output/Table1_descriptive_statistics.csv",
  row.names = FALSE
)

write.csv(
  coverage_distribution,
  "Topic2_output/Table2_coverage_distribution.csv",
  row.names = FALSE
)

write.csv(
  coverage_incomplete,
  "Topic2_output/Table3_incomplete_coverage.csv",
  row.names = FALSE
)

write.csv(
  primary_n,
  "Topic2_output/Table4_primary_sample_size.csv",
  row.names = FALSE
)

write.csv(
  pairwise_results,
  "Topic2_output/Table5_pairwise_comparisons.csv",
  row.names = FALSE
)

write.csv(
  change_summary,
  "Topic2_output/Table6_percentage_changes.csv",
  row.names = FALSE
)

write.csv(
  sample_comparison,
  "Topic2_output/Table7_sensitivity_sample_sizes.csv",
  row.names = FALSE
)

write.csv(
  sensitivity_comparison,
  "Topic2_output/Table8_sensitivity_mean_comparison.csv",
  row.names = FALSE
)


ggsave(
  "Topic2_output/Figure1_period_trends.png",
  p1,
  width = 9,
  height = 5.5,
  dpi = 300
)

anova_results
friedman_results
anova_sensitivity
friedman_sensitivity


# ------------------------------------------------------------
# 10. EXPORT TEST RESULTS
# ------------------------------------------------------------

sink(
  "Topic2_output/Statistical_test_results.txt"
)

cat("PRIMARY ANALYSIS\n")
cat("================\n")

cat("\nREPEATED-MEASURES ANOVA\n")

for (s in names(anova_results)) {
  
  cat(
    "\nSector:",
    s,
    "\n"
  )
  
  print(
    anova_results[[s]]
  )
}


cat("\n\nFRIEDMAN TESTS\n")

for (s in names(friedman_results)) {
  
  cat(
    "\nSector:",
    s,
    "\n"
  )
  
  print(
    friedman_results[[s]]
  )
}


cat(
  "\n\nPAIRWISE PAIRED T-TESTS (HOLM-ADJUSTED)\n"
)

print(
  pairwise_results
)


cat(
  "\n\nSENSITIVITY ANALYSIS\n"
)

cat(
  "====================\n"
)

cat(
  "\nREPEATED-MEASURES ANOVA\n"
)

for (s in names(anova_sensitivity)) {
  
  cat(
    "\nSector:",
    s,
    "\n"
  )
  
  print(
    anova_sensitivity[[s]]
  )
}


cat(
  "\n\nFRIEDMAN TESTS\n"
)

for (s in names(friedman_sensitivity)) {
  
  cat(
    "\nSector:",
    s,
    "\n"
  )
  
  print(
    friedman_sensitivity[[s]]
  )
}

sink()


# ------------------------------------------------------------
# 11. DISPLAY KEY OUTPUTS
# ------------------------------------------------------------

descriptive_table

coverage_distribution

coverage_incomplete

primary_n

pairwise_results

change_summary

sample_comparison

sensitivity_comparison

p1