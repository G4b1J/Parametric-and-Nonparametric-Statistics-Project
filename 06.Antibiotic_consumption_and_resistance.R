# ============================================================
# Q6. ANTIBIOTIC CONSUMPTION (t-1) AND RESISTANCE (t)
# Binomial GLMM for 9 pairs, odds ratios, jackknife
# ============================================================

library(dplyr)
library(lme4)


# ------------------------------------------------------------
# 1. LOAD DATA AND DEFINE THE PAIRS
# ------------------------------------------------------------

consumption <- readRDS("data/consumption_final.rds")
resistance  <- readRDS("data/resistance_final.rds")

# Hypothesis: more use of this antibiotic class in year t-1 -> more resistance to it in this bacterium in year t.
# Limitation: at ATC level 3, J01D includes cephalosporins and carbapenems, and J01X includes vancomycin and other drugs.

pairs <- data.frame(
  atc_group = c("J01M", "J01M", "J01M",
                "J01D", "J01D", "J01D",
                "J01F", "J01G", "J01X"),
  bacterium = c("Escherichia coli", "Klebsiella pneumoniae", "Pseudomonas aeruginosa",
                "Escherichia coli", "Klebsiella pneumoniae", "Klebsiella pneumoniae",
                "Streptococcus pneumoniae", "Escherichia coli", "Enterococcus faecium"),
  antibiotic = c("Fluoroquinolones", "Fluoroquinolones", "Fluoroquinolones",
                 "Third-generation cephalosporins", "Third-generation cephalosporins",
                 "Carbapenems",
                 "Macrolides", "Aminoglycosides", "Vancomycin")
)

pairs


# ------------------------------------------------------------
# 2. PREPARE THE DATA FOR ALL PAIRS
# ------------------------------------------------------------

amr_data <- data.frame()   

for (i in 1:nrow(pairs)) {
  
  res <- resistance %>%
    filter(Bacteria == pairs$bacterium[i],
           Antibiotic == pairs$antibiotic[i])
  
  cons <- consumption %>%
    filter(Sector == "Total", Antibiotic_group == pairs$atc_group[i]) %>%
    mutate(Year = Year + 1) %>%
    select(Country, Year, DID_lag1 = Consumption)
  
  d <- res %>%
    left_join(cons, by = c("Country", "Year")) %>%
    filter(
      Year >= 2015,          # 2014 has no 2013 consumption
      !is.na(DID_lag1),      # consumption available
      !is.na(R_n),           # resistance counts available
      N_tested >= 30         # enough isolates for a reliable %R
    ) %>%
    mutate(Pair = paste(pairs$atc_group[i], "->", pairs$bacterium[i],
                        pairs$antibiotic[i]))
  
  amr_data <- rbind(amr_data, d)
}

amr_data$obs_id <- 1:nrow(amr_data)   

amr_data %>%
  group_by(Pair) %>%
  summarise(rows = n(), countries = n_distinct(Country))


# ------------------------------------------------------------
# 3. FIT THE MODEL FOR EACH PAIR AND COLLECT THE RESULTS
# ------------------------------------------------------------

results <- data.frame()   

for (p in unique(amr_data$Pair)) {
  
  d <- amr_data %>% filter(Pair == p)
  
  model <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
      (1 | Country) + (1 | obs_id),
    family = binomial,
    data = d
  )
  
  beta <- fixef(model)["DID_lag1"]
  se   <- summary(model)$coefficients["DID_lag1", "Std. Error"]
  pval <- summary(model)$coefficients["DID_lag1", "Pr(>|z|)"]
  
  results <- rbind(results, data.frame(
    Pair      = p,
    rows      = nrow(d),
    countries = length(unique(d$Country)),
    OR        = exp(beta),
    CI_lower  = exp(beta - 1.96 * se),
    CI_upper  = exp(beta + 1.96 * se),
    OR_per_0.1_DID = exp(0.1 * beta),   
    p_value   = pval,
    singular  = isSingular(model)       
  ))
}

# Holm correction because 9 pairs are tested
results$p_holm <- p.adjust(results$p_value, method = "holm")

results


# ------------------------------------------------------------
# 4. MAIN PAIR: FULL MODEL AND MODEL CHECK
# ------------------------------------------------------------

main_pair <- "J01M -> Escherichia coli Fluoroquinolones"
d_main <- amr_data %>% filter(Pair == main_pair)

main_model <- glmer(
  cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
    (1 | Country) + (1 | obs_id),
  family = binomial,
  data = d_main
)

summary(main_model)

# The model assumes country effects are roughly normal:
# points close to the line = OK
country_effects <- ranef(main_model)$Country[, 1]
qqnorm(country_effects, main = "Country random effects (main pair)")
qqline(country_effects)


# ------------------------------------------------------------
# 5. JACKKNIFE FOR THE MAIN PAIR (NONPARAMETRIC ESTIMATION)
# ------------------------------------------------------------

beta_main <- fixef(main_model)["DID_lag1"]
se_main   <- summary(main_model)$coefficients["DID_lag1", "Std. Error"]

countries <- unique(d_main$Country)
n_c <- length(countries)
beta_without <- numeric(n_c)

for (i in 1:n_c) {
  d_i <- d_main %>% filter(Country != countries[i])
  m_i <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
      (1 | Country) + (1 | obs_id),
    family = binomial,
    data = d_i
  )
  beta_without[i] <- fixef(m_i)["DID_lag1"]
}

# Jackknife 
se_jack <- sqrt((n_c - 1) / n_c * sum((beta_without - mean(beta_without))^2))

se_main   
se_jack   

# 95% CI for the OR using the jackknife SE
exp(beta_main - 1.96 * se_jack)
exp(beta_main + 1.96 * se_jack)

# Countries that change the result most when left out
influence <- data.frame(Country = countries,
                        change  = beta_without - beta_main)
head(influence[order(-abs(influence$change)), ], 5)