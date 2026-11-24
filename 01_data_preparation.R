# ============================================================
# 01. DATA PREPARATION
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)

years <- 2014:2025


# 1. Antibiotic consumption ---------------------------------------------

consumption_files <- list.files(
  "data",
  pattern = "^Trend of the consumption.*\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(consumption_files) == 0) {
  stop("No antibiotic consumption files found.")
}

consumption <- map_dfr(consumption_files, function(file) {
  
  file_name <- basename(file)
  
  antibiotic_group <- if_else(
    str_detect(
      file_name,
      regex("Community|Hospital|J01 total", ignore_case = TRUE)
    ),
    "J01",
    str_extract(file_name, "J01[A-Z]")
  )
  
  sector <- case_when(
    str_detect(file_name, regex("Community", ignore_case = TRUE)) ~ "Community",
    str_detect(file_name, regex("Hospital", ignore_case = TRUE))  ~ "Hospital",
    TRUE ~ "Total"
  )
  
  read_excel(file) %>%
    select(-Country) %>%
    pivot_longer(
      cols = -Year,
      names_to = "Country",
      values_to = "Consumption",
      values_transform = list(Consumption = as.character)
    ) %>%
    mutate(
      Year = as.integer(Year),
      Country = trimws(Country),
      Consumption = as.numeric(
        na_if(trimws(Consumption), "-")
      ),
      Sector = sector,
      Antibiotic_group = antibiotic_group
    ) %>%
    filter(Year %in% years)
})


# 2. Secondary indicators -----------------------------------------------

indicator_files <- list.files(
  "data",
  pattern = "secondary indica.*\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(indicator_files) == 0) {
  stop("No secondary indicator files found.")
}

indicators <- map_dfr(indicator_files, function(file) {
  
  file_name <- basename(file)
  
  sector <- str_to_title(
    str_extract(
      str_to_lower(file_name),
      "community|hospital"
    )
  )
  
  indicator <- case_when(
    sector == "Hospital"  ~ "hospital_broad_spectrum_pct",
    sector == "Community" ~ "community_broad_to_narrow_ratio",
    TRUE ~ NA_character_
  )
  
  read_excel(file) %>%
    rename(Value = 2) %>%
    mutate(
      Year = as.integer(str_extract(file_name, "\\d{4}")),
      Country = trimws(Country),
      
      Value = as.character(Value),
      Value = str_remove(Value, fixed("%")),
      Value = as.numeric(
        na_if(trimws(Value), "-")
      ),
      
      Sector = sector,
      Indicator = indicator
    ) %>%
    filter(Year %in% years)
})


# 3. Antimicrobial resistance -------------------------------------------

resistance_long <- read.csv(
  "data/ECDC_surveillance_data_Antimicrobial_resistance.csv",
  stringsAsFactors = FALSE
) %>%
  mutate(
    Indicator = trimws(Indicator)
  ) %>%
  filter(
    Time %in% years,
    Indicator %in% c(
      "R - resistant isolates, percentage",
      "R - resistant isolates",
      "Total tested isolates"
    )
  ) %>%
  separate(
    Population,
    into = c("Bacteria", "Antibiotic"),
    sep = "\\|",
    extra = "merge",
    fill = "right"
  ) %>%
  transmute(
    Year = as.integer(Time),
    Country = trimws(RegionName),
    Bacteria = trimws(Bacteria),
    Antibiotic = trimws(Antibiotic),
    
    Indicator = recode(
      Indicator,
      "R - resistant isolates, percentage" = "R_pct",
      "R - resistant isolates"             = "R_n",
      "Total tested isolates"              = "N_tested"
    ),
    
    Value = as.numeric(
      na_if(trimws(as.character(NumValue)), "-")
    )
  )


# Check AMR duplicates before reshaping
resistance_duplicates <- resistance_long %>%
  count(
    Country,
    Year,
    Bacteria,
    Antibiotic,
    Indicator
  ) %>%
  filter(n > 1)

stopifnot(
  nrow(resistance_duplicates) == 0
)


resistance <- resistance_long %>%
  pivot_wider(
    names_from = Indicator,
    values_from = Value
  )


# 4. Study population ----------------------------------------------------

# United Kingdom is excluded because data are not available
# across all pre-COVID, COVID and post-COVID study periods.

consumption <- consumption %>%
  filter(Country != "United Kingdom")

indicators <- indicators %>%
  filter(Country != "United Kingdom")

resistance <- resistance %>%
  filter(Country != "United Kingdom")


# 5. Basic data quality checks -------------------------------------------

# Duplicate observations

consumption_duplicates <- consumption %>%
  count(
    Country,
    Year,
    Sector,
    Antibiotic_group
  ) %>%
  filter(n > 1)

indicator_duplicates <- indicators %>%
  count(
    Country,
    Year,
    Sector,
    Indicator
  ) %>%
  filter(n > 1)

stopifnot(
  nrow(consumption_duplicates) == 0,
  nrow(indicator_duplicates) == 0
)


# Plausible value ranges

stopifnot(
  all(
    is.na(consumption$Consumption) |
      consumption$Consumption >= 0
  )
)

stopifnot(
  all(
    is.na(resistance$R_pct) |
      between(resistance$R_pct, 0, 100)
  )
)

stopifnot(
  all(
    is.na(resistance$R_n) |
      resistance$R_n >= 0
  )
)

stopifnot(
  all(
    is.na(resistance$N_tested) |
      resistance$N_tested >= 0
  )
)

stopifnot(
  all(
    is.na(resistance$R_n) |
      is.na(resistance$N_tested) |
      resistance$R_n <= resistance$N_tested
  )
)


# Hospital indicator is a percentage

stopifnot(
  all(
    indicators$Indicator != "hospital_broad_spectrum_pct" |
      is.na(indicators$Value) |
      between(indicators$Value, 0, 100)
  )
)


# Community broad:narrow indicator is a ratio

stopifnot(
  all(
    indicators$Indicator != "community_broad_to_narrow_ratio" |
      is.na(indicators$Value) |
      indicators$Value >= 0
  )
)


# 6. Basic structural checks ---------------------------------------------

consumption %>%
  distinct(Sector, Antibiotic_group) %>%
  arrange(Sector, Antibiotic_group)

indicators %>%
  distinct(Sector, Indicator)

n_distinct(consumption$Country)
n_distinct(indicators$Country)
n_distinct(resistance$Country)

sort(unique(consumption$Year))
sort(unique(indicators$Year))
sort(unique(resistance$Year))

setdiff(
  unique(consumption$Country),
  unique(resistance$Country)
)

setdiff(
  unique(resistance$Country),
  unique(consumption$Country)
)


# 7. Save cleaned datasets -----------------------------------------------

saveRDS(
  consumption,
  "data/consumption_clean.rds"
)

saveRDS(
  indicators,
  "data/indicators_clean.rds"
)

saveRDS(
  resistance,
  "data/resistance_clean.rds"
)
