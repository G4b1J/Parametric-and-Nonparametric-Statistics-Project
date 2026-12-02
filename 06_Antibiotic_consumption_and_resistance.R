# ============================================================
# Q6. ANTIBIOTIC CONSUMPTION (t-1) AND RESISTANCE (t)
# Binomial GLMM for 25 pairs, odds ratios, jackknife
# ============================================================

library(dplyr)
library(lme4)


# ------------------------------------------------------------
# 1. LOAD DATA AND DEFINE THE PAIRS
# ------------------------------------------------------------

consumption <- readRDS("data/consumption_final.rds")
resistance  <- readRDS("data/resistance_final.rds")

consumption <- consumption %>%
  mutate(Consumption = ifelse(Country == "Cyprus" & Year == 2023 & Sector == "Total",
                              NA, Consumption))

pairs <- data.frame(
  atc_group = c(rep("J01M", 4), rep("J01D", 6), rep("J01G", 6),
                rep("J01C", 6), "J01F", rep("J01X", 2)),
  bacterium = c(
    # J01M quinolones
    "Acinetobacter spp.", "Escherichia coli", "Klebsiella pneumoniae", "Pseudomonas aeruginosa",
    # J01D other beta-lactams
    "Escherichia coli", "Klebsiella pneumoniae",
    "Acinetobacter spp.", "Klebsiella pneumoniae", "Pseudomonas aeruginosa",
    "Pseudomonas aeruginosa",
    # J01G aminoglycosides
    "Acinetobacter spp.", "Escherichia coli", "Klebsiella pneumoniae", "Pseudomonas aeruginosa",
    "Enterococcus faecalis", "Enterococcus faecium",
    # J01C penicillins
    "Escherichia coli", "Enterococcus faecalis", "Enterococcus faecium",
    "Pseudomonas aeruginosa", "Streptococcus pneumoniae", "Staphylococcus aureus",
    # J01F macrolides
    "Streptococcus pneumoniae",
    # J01X other antibacterials
    "Enterococcus faecalis", "Enterococcus faecium"),
  antibiotic = c(
    rep("Fluoroquinolones", 4),
    "Third-generation cephalosporins", "Third-generation cephalosporins",
    rep("Carbapenems", 3), "Ceftazidime",
    rep("Aminoglycosides", 4), "High-level gentamicin", "High-level gentamicin",
    "Aminopenicillins", "Aminopenicillins", "Aminopenicillins",
    "PiperacillinTazobactam", "Penicillins", "Meticillin (MRSA)",
    "Macrolides",
    "Vancomycin", "Vancomycin")
)

nrow(pairs)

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
      !is.na(DID_lag1),      
      !is.na(R_n),           
      N_tested >= 30         # enough isolates for a reliable %R/ 30 is a common rule of thumb ins AMR surveillance
    ) %>%
    mutate(Pair = paste(pairs$atc_group[i], "->", pairs$bacterium[i],
                        pairs$antibiotic[i]))
  
  amr_data <- rbind(amr_data, d)
}

amr_data$obs_id <- 1:nrow(amr_data)   

amr_data %>%
  group_by(Pair) %>%
  summarise(rows = n(), countries = n_distinct(Country))

# Checking assumptions: is a binomial GLMM suitabl

# 1. Binomial outcome
sum(amr_data$R_n < 0 | amr_data$R_n > amr_data$N_tested)

# 2. Clustering: several years per country, and enough countries per pair
amr_data %>%
  group_by(Pair) %>%
  summarise(countries         = n_distinct(Country),
            min_years_country = min(table(Country)),
            max_years_country = max(table(Country)))

# 3. Enough isolates per row (after the >= 30 filter)
summary(amr_data$N_tested)

# 4. No impossible consumption values left
sum(amr_data$DID_lag1 <= 0)  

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

# Holm correction 
results$p_holm <- p.adjust(results$p_value, method = "holm")

results


# ------------------------------------------------------------
# 4. SIGNIFICANT PAIRS: FULL MODEL, QQ-PLOT AND JACKKNIFE
# ------------------------------------------------------------

sig_pairs <- results$Pair[results$p_holm < 0.05]
sig_pairs

# Save all Q6 plots as PNG files in the "Q6_output" folder
dir.create("Q6_output", showWarnings = FALSE)      
unlink("Q6_output/*.png")                         
png("Q6_output/Q6_plot_%02d.png", width = 1600, height = 1100, res = 200)
par(cex.main = 0.8)                                

jack_results <- data.frame()                                   

for (pair in sig_pairs) {                                      
  
  d_pair <- amr_data %>% filter(Pair == pair)                  
  
  pair_model <- glmer(                                         
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
      (1 | Country) + (1 | obs_id),
    family = binomial,
    data = d_pair
  )
  
  print(pair)                                                  
  print(summary(pair_model))                                  
  
  # Country effects roughly normal
  country_effects <- ranef(pair_model)$Country[, 1]
  qqnorm(country_effects, main = paste("Country random effects:", pair))
  qqline(country_effects)
  
  # Jackknife
  beta_full <- fixef(pair_model)["DID_lag1"]
  se_model  <- summary(pair_model)$coefficients["DID_lag1", "Std. Error"]
  
  countries <- unique(d_pair$Country)
  n_c <- length(countries)
  beta_without <- numeric(n_c)
  
  for (i in 1:n_c) {
    d_i <- d_pair %>% filter(Country != countries[i])
    m_i <- glmer(
      cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
        (1 | Country) + (1 | obs_id),
      family = binomial,
      data = d_i
    )
    beta_without[i] <- fixef(m_i)["DID_lag1"]
  }
  
  se_jack <- sqrt((n_c - 1) / n_c * sum((beta_without - mean(beta_without))^2))
  
  influence <- data.frame(Country = countries,
                          change  = beta_without - beta_full)
  print(head(influence[order(-abs(influence$change)), ], 5))   
  
  jack_results <- rbind(jack_results, data.frame(
    Pair          = pair,
    OR            = exp(beta_full),
    se_model      = se_model,
    se_jack       = se_jack,
    CI_jack_lower = exp(beta_full - 1.96 * se_jack),
    CI_jack_upper = exp(beta_full + 1.96 * se_jack)
  ))
}

jack_results   

# ------------------------------------------------------------
# 5. ASSUMPTION CHECKS: DOES MODEL FIT THE DATA
# ------------------------------------------------------------

for (pair in sig_pairs) {
  
  d_pair <- amr_data %>% filter(Pair == pair)
  
  full <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period +
      (1 | Country) + (1 | obs_id),
    family = binomial, data = d_pair
  )
  
  print(pair)
  
  # 1. Is the country random effect needed?
  no_country <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period + (1 | obs_id),
    family = binomial, data = d_pair
  )
  lrt <- anova(full, no_country)
  print(lrt)
  cat("Country RE, halved p-value:", lrt$`Pr(>Chisq)`[2] / 2, "\n")
  
  # 2. Overdispersion: is (1 | obs_id) needed?
  no_obs <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_lag1 + Period + (1 | Country),
    family = binomial, data = d_pair
  )
  ratio <- sum(residuals(no_obs, type = "pearson")^2) / df.residual(no_obs)
  cat("Dispersion ratio without obs_id:", ratio, "\n")
  
  # 3. Residuals: Pearson residuals vs. fitted values
  plot(fitted(full), residuals(full, type = "pearson"),
       xlab = "Fitted probability of resistance",
       ylab = "Pearson residuals", main = pair)
  abline(h = 0, lty = 2)
  
  # 4. Linearity of DID
  quad <- update(full, . ~ . + I(DID_lag1^2))
  print(anova(full, quad))
  print(fixef(quad)[c("DID_lag1", "I(DID_lag1^2)")])
  
}

dev.off()  

# ------------------------------------------------------------
# 6. SENSITIVITY: WITHIN- VS BETWEEN-COUNTRY EFFECTS
# ------------------------------------------------------------

wb_results <- data.frame()

for (pair in sig_pairs) {
  
  d_pair <- amr_data %>%
    filter(Pair == pair) %>%
    group_by(Country) %>%                                  # work country by country
    mutate(DID_between = mean(DID_lag1),                    # the country's average
           DID_within  = DID_lag1 - DID_between) %>%        # this year minus the average
    ungroup()
  
  print(pair)
  print(summary(tapply(d_pair$DID_within, d_pair$Country, mean)))
  
  wb_model <- glmer(
    cbind(R_n, N_tested - R_n) ~ DID_within + DID_between + Period +
      (1 | Country) + (1 | obs_id),
    family = binomial,
    data = d_pair
  )
  
  coefs <- summary(wb_model)$coefficients
  
  for (term in c("DID_within", "DID_between")) {
    b  <- coefs[term, "Estimate"]
    se <- coefs[term, "Std. Error"]
    wb_results <- rbind(wb_results, data.frame(
      Pair     = pair,
      Effect   = term,
      OR       = exp(b),
      CI_lower = exp(b - 1.96 * se),
      CI_upper = exp(b + 1.96 * se),
      p_value  = coefs[term, "Pr(>|z|)"]
    ))
  }
}

wb_results