
# ============================================================
# 01. DATA PREPARATION
# Antibiotic consumption and antimicrobial resistance
# Data sources: ECDC ESAC-Net and EARS-Net
# Period: 2014–2025
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)


# ------------------------------------------------------------
# 1. ANTIBIOTIC CONSUMPTION (ESAC-Net)
# ------------------------------------------------------------

# Original data: 10 Excel files, one per antibiotic group.
# Unit: DDD per 1,000 inhabitants per day.
# Sector: Total care (community + hospital).
# Convert wide data to long format and combine all groups.

files <- list.files(
  "data",
  pattern = "\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

consumption_all <- lapply(files, function(file) {
  
  group <- str_extract(basename(file), "J01[A-Z]")
  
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
      Consumption = as.numeric(na_if(Consumption, "-")),
      Antibiotic_group = group
    ) %>%
    select(Year, Country, Antibiotic_group, Consumption)
  
}) %>%
  bind_rows()


# ------------------------------------------------------------
# 2. ANTIMICROBIAL RESISTANCE (EARS-Net)
# ------------------------------------------------------------

# Original data: ECDC antimicrobial resistance CSV.
# Keep resistance percentages for 2014–2025.
# Separate bacteria and antibiotic categories.
# Convert "-" to NA.

resistance_raw <- read.csv(
  "data/ECDC_surveillance_data_Antimicrobial_resistance.csv"
)

resistance_clean <- resistance_raw %>%
  filter(
    trimws(Indicator) == "R - resistant isolates, percentage",
    Time >= 2014,
    Time <= 2025
  ) %>%
  separate(
    Population,
    into = c("Bacteria", "Antibiotic"),
    sep = "\\|"
  ) %>%
  transmute(
    Year = Time,
    Country = RegionName,
    Bacteria,
    Antibiotic,
    Resistance = as.numeric(na_if(trimws(NumValue), "-"))
  )


# ------------------------------------------------------------
# 3. BASIC DATA QUALITY CHECKS
# ------------------------------------------------------------

# Dataset dimensions
dim(consumption_all)
dim(resistance_clean)

# Missing values
sum(is.na(consumption_all$Consumption))
sum(is.na(resistance_clean$Resistance))

# Check duplicate resistance records
resistance_clean %>%
  count(Year, Country, Bacteria, Antibiotic) %>%
  filter(n > 1)

# NOTE:
# Missing values have not been removed or imputed.
# Datasets have not yet been merged.
# Antibiotic group mappings still need to be defined.
