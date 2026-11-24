# ============================================================
# 02. PREPARE ANALYSIS DATASETS
# ============================================================

library(dplyr)

# 1. Load cleaned data ---------------------------------------------------

consumption <- readRDS("data/consumption_clean.rds")
indicators  <- readRDS("data/indicators_clean.rds")
resistance  <- readRDS("data/resistance_clean.rds")


# 2. Add study period ----------------------------------------------------

add_period <- function(data) {
  
  data %>%
    mutate(
      Period = case_when(
        Year >= 2014 & Year <= 2019 ~ "Pre-COVID",
        Year >= 2020 & Year <= 2022 ~ "COVID",
        Year >= 2023 & Year <= 2025 ~ "Post-COVID",
        TRUE ~ NA_character_
      ),
      Period = factor(
        Period,
        levels = c("Pre-COVID", "COVID", "Post-COVID")
      )
    )
}


consumption_final <- add_period(consumption)
indicators_final  <- add_period(indicators)
resistance_final  <- add_period(resistance)


# 3. Basic check ---------------------------------------------------------

stopifnot(
  !any(is.na(consumption_final$Period)),
  !any(is.na(indicators_final$Period)),
  !any(is.na(resistance_final$Period))
)


table(consumption_final$Year, consumption_final$Period)
table(indicators_final$Year, indicators_final$Period)
table(resistance_final$Year, resistance_final$Period)


# 4. Save analysis datasets ---------------------------------------------

saveRDS(
  consumption_final,
  "data/consumption_final.rds"
)

saveRDS(
  indicators_final,
  "data/indicators_final.rds"
)

saveRDS(
  resistance_final,
  "data/resistance_final.rds"
)

