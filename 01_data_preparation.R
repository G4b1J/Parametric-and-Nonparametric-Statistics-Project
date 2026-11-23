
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

# Only the consumption files - all start with "Trend of the consumption".

files <- list.files(
  "data",
  pattern = "^Trend of the consumption.*\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

consumption_all <- lapply(files, function(file) {
  
  name <- basename(file)
  
  # Antibiotic group:
  # - Community, Hospital and J01 total files contain all J01 -> "J01"
  # - group files contain the ATC code in the name (e.g. J01M)
  group <- case_when(
    str_detect(name, "Community|Hospital|J01 total") ~ "J01",
    TRUE ~ str_extract(name, "J01[A-Z]")
  )
  
  # Sector, taken from the file name.
  # Group files (J01A ... J01X) are total care (community + hospital).
  sector <- case_when(
    str_detect(name, "Community") ~ "Community",
    str_detect(name, "Hospital")  ~ "Hospital",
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
      Consumption = as.numeric(na_if(trimws(Consumption), "-")),
      Antibiotic_group = group,
      Sector = sector             
    ) %>%
    select(Year, Country, Sector, Antibiotic_group, Consumption)
  
}) %>%
  bind_rows()

# ------------------------------------------------------------
# 2. QUALITY INDICATORS (ECDC/EFSA/EMA secondary indicators)
# ------------------------------------------------------------

# Original data: one Excel file per sector and year (2014–2025).
# - hospital: broad-spectrum antibacterials, % of hospital J01 consumption
# - community: ratio of broad- to narrow-spectrum antibacterials

ind_files <- list.files(
  "data",
  pattern = "secondary indica.*\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

indicators <- lapply(ind_files, function(file) {
  
  read_excel(file) %>%
    rename(Value = 2) %>%
    mutate(
      Value  = as.numeric(sub("%", "", Value)),
      Year   = as.integer(str_extract(basename(file), "\\d{4}")),
      Sector = str_to_title(str_extract(basename(file), "community|hospital"))
    ) %>%
    select(Year, Country, Sector, Value)
  
}) %>%
  bind_rows()

# ------------------------------------------------------------
# 3. ANTIMICROBIAL RESISTANCE (EARS-Net)
# ------------------------------------------------------------

# Original data: ECDC antimicrobial resistance CSV.
# Keep %R and, if downloaded, the isolate counts.
# Separate bacteria and antibiotic categories.
# Convert "-" to NA.

resistance_raw <- read.csv(
  "data/ECDC_surveillance_data_Antimicrobial_resistance.csv"
)

# Check the exact indicator labels before filtering
unique(trimws(resistance_raw$Indicator))

resistance_clean <- resistance_raw %>%
  mutate(Indicator = trimws(Indicator)) %>%
  # Keep %R AND the isolate counts: the counts are needed for
  # the Wilson CI, the two-proportion z-test and the binomial GLMM.
  # If the counts are not in the file, only %R is kept.
  filter(
    Indicator %in% c("R - resistant isolates, percentage",
                     "R - resistant isolates",
                     "Total tested isolates"),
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
    # remove spaces left around "|" after separate(); otherwise
    # later joins on these names fail silently
    Bacteria = trimws(Bacteria),
    Antibiotic = trimws(Antibiotic),
    # short column names for the three indicators
    Indicator = recode(Indicator,
                       "R - resistant isolates, percentage" = "R_pct",
                       "R - resistant isolates"             = "R_n",
                       "Total tested isolates"              = "N_tested"),
    Value = as.numeric(na_if(trimws(as.character(NumValue)), "-"))
  ) %>%
  # one row per country, year and phenotype, one column per indicator
  pivot_wider(names_from = Indicator, values_from = Value)

# ------------------------------------------------------------
# 4. COUNTRY SELECTION
# ------------------------------------------------------------

# Excluded countries:
# - United Kingdom: left the EU, no data from 2020 onwards,
#   so it cannot be compared across the three periods
# - Liechtenstein: hospital data missing for 11 of 12 years
# Result: 29 EU/EEA countries (EU27 + Iceland + Norway)

excluded_countries <- c("United Kingdom", "Liechtenstein")

consumption_all  <- consumption_all  %>% filter(!Country %in% excluded_countries)
indicators       <- indicators       %>% filter(!Country %in% excluded_countries)
resistance_clean <- resistance_clean %>% filter(!Country %in% excluded_countries)

# Check: should be 29 in each dataset
n_distinct(consumption_all$Country)
n_distinct(indicators$Country)
n_distinct(resistance_clean$Country)

# ------------------------------------------------------------
# 5. BASIC DATA QUALITY CHECKS
# ------------------------------------------------------------

# ------------------------------------------------------------
# 6. SAVE CLEANED DATA
# ------------------------------------------------------------
saveRDS(consumption_all,  "data/consumption_clean.rds")
saveRDS(indicators,       "data/indicators_clean.rds")
saveRDS(resistance_clean, "data/resistance_clean.rds")

# Dataset dimensions
dim(consumption_all)
dim(indicators)
dim(resistance_clean)

# Files read: should list 11 groups for Total + J01 for Community and Hospital
consumption_all %>% distinct(Sector, Antibiotic_group)

# Country columns in consumption data: check for "EU/EEA" or empty columns
unique(consumption_all$Country)

# Indicator rows per sector
count(indicators, Sector)

# Columns in resistance data: R_n and N_tested missing = counts not downloaded
names(resistance_clean)

# Missing values
consumption_all %>%
  group_by(Sector, Antibiotic_group) %>%
  summarise(n_missing = sum(is.na(Consumption)), .groups = "drop")
sum(is.na(indicators$Value))
sum(is.na(resistance_clean$R_pct))

# Countries with missing hospital data
# (needed for the decision: exclude or impute)
consumption_all %>%
  filter(Sector == "Hospital", is.na(Consumption)) %>%
  count(Country, name = "missing_years")

# Country names that differ between the two sources (should be empty);
# a mismatch would silently drop the country when merging
setdiff(unique(consumption_all$Country), unique(resistance_clean$Country))
setdiff(unique(resistance_clean$Country), unique(consumption_all$Country))

# Check duplicate resistance records (should be 0 rows)
resistance_clean %>%
  count(Year, Country, Bacteria, Antibiotic) %>%
  filter(n > 1)

# NOTE:
# Missing values have not been removed or imputed.
# Datasets have not yet been merged (next script: 02_merge.R --
# region, period, lag t-1, consumption-resistance pairs).
