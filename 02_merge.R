# ============================================================
# 02. MERGE AND ANALYSIS DATASETS
# Adds the pandemic period to all datasets and links
# antibiotic consumption (year t-1) to resistance (year t)
# Input:  cleaned data saved by 01_data_preparation.R
# Output: final datasets used by each member's analysis
# ============================================================

library(dplyr)
library(stringr)


# ------------------------------------------------------------
# 1. LOAD CLEANED DATA
# ------------------------------------------------------------

consumption_all  <- readRDS("data/consumption_clean.rds")
indicators       <- readRDS("data/indicators_clean.rds")
resistance_clean <- readRDS("data/resistance_clean.rds")


# ------------------------------------------------------------
# 2. PANDEMIC PERIOD
# ------------------------------------------------------------

# Pre-COVID:  2014–2019
# COVID:      2020–2022 (WHO declared the pandemic in March 2020)
# Post-COVID: 2023–2025 (WHO ended the public health emergency
#             in May 2023)

add_period <- function(df) {
  df %>%
    mutate(Period = cut(
      Year,
      breaks = c(2013, 2019, 2022, 2025),
      labels = c("Pre-COVID", "COVID", "Post-COVID")
    ))
}

consumption_final <- add_period(consumption_all)
indicators_final  <- add_period(indicators)
resistance_final  <- add_period(resistance_clean)

# Check: every year has a period (no NA)
table(consumption_final$Year, consumption_final$Period, useNA = "ifany")


# ------------------------------------------------------------
# 3. CONSUMPTION -> RESISTANCE PAIRS
# ------------------------------------------------------------

# Biologically plausible pairs: consumption of an antibiotic group
# is linked to resistance to that group in the bacteria where
# it is clinically relevant.
# Patterns match the START of the EARS-Net name ("^"), so that
# combined phenotypes (e.g. "Combined resistance to ...") are not
# matched by accident.
# NOTE: at ATC level 3, J01D contains both cephalosporins and
# carbapenems, so the J01D pairs use the whole group.

pairs <- tribble(
  ~Antibiotic_group, ~Bacteria_pattern,           ~Antibiotic_pattern,
  "J01M",            "^Escherichia coli",          "^Fluoroquinolones",
  "J01M",            "^Klebsiella pneumoniae",     "^Fluoroquinolones",
  "J01M",            "^Pseudomonas aeruginosa",    "^Fluoroquinolones",
  "J01D",            "^Escherichia coli",          "^Third-generation cephalosporins",
  "J01D",            "^Klebsiella pneumoniae",     "^Third-generation cephalosporins",
  "J01D",            "^Klebsiella pneumoniae",     "^Carbapenems",
  "J01F",            "^Streptococcus pneumoniae",  "^Macrolides",
  "J01G",            "^Escherichia coli",          "^Aminoglycosides",
  "J01X",            "^Enterococcus faecium",      "^Vancomycin"
)

# Find the resistance rows that belong to each pair
amr_pairs <- lapply(seq_len(nrow(pairs)), function(i) {
  resistance_final %>%
    filter(
      str_detect(Bacteria,   regex(pairs$Bacteria_pattern[i],   ignore_case = TRUE)),
      str_detect(Antibiotic, regex(pairs$Antibiotic_pattern[i], ignore_case = TRUE))
    ) %>%
    mutate(Antibiotic_group = pairs$Antibiotic_group[i])
}) %>%
  bind_rows()

# Check: which phenotypes were matched to which group.
# Each pair should appear once; a missing pair means the
# name in the data differs from the pattern above.
amr_pairs %>% count(Antibiotic_group, Bacteria, Antibiotic)


# ------------------------------------------------------------
# 4. LAGGED CONSUMPTION (t-1)
# ------------------------------------------------------------

# Total care consumption of each group, shifted one year forward:
# consumption in 2020 is matched to resistance in 2021.

consumption_lag <- consumption_final %>%
  filter(Sector == "Total") %>%
  transmute(
    Country,
    Antibiotic_group,
    Year = Year + 1L,
    DID_lag1 = Consumption
  )


# ------------------------------------------------------------
# 5. MERGE: RESISTANCE (t) + CONSUMPTION (t-1)
# ------------------------------------------------------------

amr_model_data <- amr_pairs %>%
  left_join(consumption_lag, by = c("Country", "Antibiotic_group", "Year")) %>%
  # 2014 resistance has no 2013 consumption -> start in 2015
  filter(Year >= 2015) %>%
  # flag small samples (rule from the plan: >= 30 isolates)
  mutate(Enough_isolates = !is.na(N_tested) & N_tested >= 30) %>%
  select(Country, Year, Period, Antibiotic_group, Bacteria, Antibiotic,
         R_n, N_tested, R_pct, DID_lag1, Enough_isolates)


# ------------------------------------------------------------
# 6. CHECKS
# ------------------------------------------------------------

dim(amr_model_data)

# Rows per pair and how many have both resistance and consumption
amr_model_data %>%
  group_by(Antibiotic_group, Bacteria, Antibiotic) %>%
  summarise(
    rows          = n(),
    with_DID      = sum(!is.na(DID_lag1)),
    with_counts   = sum(!is.na(R_n) & !is.na(N_tested)),
    enough_isol   = sum(Enough_isolates),
    .groups = "drop"
  )

# Missing lagged consumption (expected for countries without
# total care data, e.g. Germany)
amr_model_data %>%
  filter(is.na(DID_lag1)) %>%
  count(Country, name = "rows_without_DID")


# ------------------------------------------------------------
# 7. SAVE FINAL DATASETS
# ------------------------------------------------------------

saveRDS(consumption_final, "data/consumption_final.rds")  # Members 1-2 (rows 1-4)
saveRDS(indicators_final,  "data/indicators_final.rds")   # Member 2 (row 3)
saveRDS(resistance_final,  "data/resistance_final.rds")   # Member 3 (row 5)
saveRDS(amr_model_data,    "data/amr_model_data.rds")     # Members 4-5 (rows 6-7)