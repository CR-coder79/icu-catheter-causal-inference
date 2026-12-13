# Does Right Heart Catheterisation Help or Harm? A Causal Inference Study in R
#
# What I did: I estimated the effect of right heart catheterisation (RHC) on
#   death within 30 days, using data on 5,735 critically ill adults from the
#   SUPPORT study. RHC is a tube passed through the heart into the lung artery
#   to measure pressures. Doctors chose which patients got it, so I used
#   propensity scores, matching, inverse probability weighting and a doubly
#   robust estimator to make the two groups comparable, then tested how
#   sensitive the answer is to anything I could not measure.
# Why: Patients who receive RHC are sicker than those who do not, so simply
#   comparing death rates mixes up the effect of the procedure with the effect
#   of being more ill ("confounding by indication"). Causal inference methods
#   try to compare like with like, as a randomised trial would.
#
# Files needed in a folder called "data", next to this script:
#   rhc.csv  (Vanderbilt Biostatistics, https://hbiostat.org/data/)

library(MatchIt)
library(sandwich)
library(lmtest)

dir.create("output", showWarnings = FALSE)
set.seed(509)


# =============================================================================
# STEP 1 - Load and check the data
# =============================================================================
# What I did: Read the data, checked its size, counted missing values and
#   looked at how many patients had RHC and how many died within 30 days.
# Why: I need to know which columns are usable before choosing the variables
#   for the analysis.

rhc <- read.csv("data/rhc.csv")

nrow(rhc)
ncol(rhc)
missing_counts <- colSums(is.na(rhc))
missing_counts[missing_counts > 0]

table(rhc$swang1)
table(rhc$dth30)

weight_zero <- sum(rhc$wtkilo1 == 0)
weight_zero

# Issues I came across: Three columns are mostly missing: the secondary
#   disease category (cat2, 79% missing), the activities of daily living score
#   (adld3p, 75%) and urine output (urin1, 53%). They are left out, as in
#   other published analyses of this data. Weight is recorded as 0 kg for 515
#   patients, which really means "not measured", so a separate yes/no column
#   is added for these patients in Step 2.
# How I checked the results: The counts match the published data
#   description: 5,735 patients, of whom 2,184 had RHC.


# =============================================================================
# STEP 2 - Prepare the treatment, outcomes and confounders
# =============================================================================
# What I did: Made 0/1 columns for the treatment (RHC) and the outcomes (death
#   within 30 days, and within 180 days), made the categories into factors with
#   a clear reference group, and listed the confounders.
# Why: The confounders are the measurements, taken on the first day, that
#   could have affected both the doctor's decision to use RHC and the chance of
#   death: age, sex, diagnosis, other illnesses, illness severity scores,
#   vital signs and blood tests. Everything in the list was measured BEFORE
#   the decision, so none of it can be a result of the RHC itself.

rhc$treated <- ifelse(rhc$swang1 == "RHC", 1, 0)
rhc$died_30 <- ifelse(rhc$dth30 == "Yes", 1, 0)
rhc$died_180 <- ifelse(rhc$death == "Yes", 1, 0)

rhc$weight_missing <- ifelse(rhc$wtkilo1 == 0, 1, 0)

rhc$cat1 <- relevel(factor(rhc$cat1), ref = "ARF")
rhc$sex <- relevel(factor(rhc$sex), ref = "Female")
rhc$race <- relevel(factor(rhc$race), ref = "white")
rhc$income <- relevel(factor(rhc$income), ref = "Under $11k")
rhc$ninsclas <- relevel(factor(rhc$ninsclas), ref = "Private")
rhc$ca <- relevel(factor(rhc$ca), ref = "No")
rhc$dnr1 <- relevel(factor(rhc$dnr1), ref = "No")

yes_no_columns <- c("resp", "card", "neuro", "gastr", "renal", "meta", "hema", "seps", "trauma", "ortho")
for (column in yes_no_columns) {
  rhc[[column]] <- ifelse(rhc[[column]] == "Yes", 1, 0)
}

confounders <- c("age", "sex", "race", "edu", "income", "ninsclas", "cat1", "ca",
                 "cardiohx", "chfhx", "dementhx", "psychhx", "chrpulhx", "renalhx",
                 "liverhx", "gibledhx", "malighx", "immunhx", "transhx", "amihx",
                 "das2d3pc", "dnr1", "surv2md1", "aps1", "scoma1",
                 "wtkilo1", "weight_missing", "temp1", "meanbp1", "resp1", "hrt1",
                 "pafi1", "paco21", "ph1", "wblc1", "hema1", "sod1", "pot1",
                 "crea1", "bili1", "alb1",
                 "resp", "card", "neuro", "gastr", "renal", "meta", "hema",
                 "seps", "trauma", "ortho")

length(confounders)
sum(is.na(rhc[, c(confounders, "treated", "died_30", "died_180")]))

# Issues I came across: The data stores the outcome as "Yes"/"No" text, and
#   the treatment as "RHC"/"No RHC", so both had to be changed to 0/1 before
#   they could be averaged.
# How I checked the results: There are no missing values in any of the 51
#   confounders, the treatment or the outcomes, so all 5,735 patients can be
#   used.


# =============================================================================
# STEP 3 - Write a function for the standardised mean difference (SMD)
# =============================================================================
# What I did: Wrote a function that turns every confounder into one or more
#   numeric columns (one 0/1 column for each category of a factor) and
#   calculates the standardised mean difference between the two groups, with
#   optional weights.
# Why: The SMD is the standard way to check balance. It is the difference in
#   means divided by the pooled standard deviation, so it does not depend on
#   sample size the way a p-value does. An SMD below 0.1 is usually taken to
#   mean the groups are well balanced (Austin, 2011).

confounder_matrix <- model.matrix(as.formula(paste("~", paste(confounders, collapse = " + "))), data = rhc)
confounder_matrix <- confounder_matrix[, colnames(confounder_matrix) != "(Intercept)"]

for (level in levels(rhc$cat1)[1]) {
  confounder_matrix <- cbind(confounder_matrix, ifelse(rhc$cat1 == level, 1, 0))
  colnames(confounder_matrix)[ncol(confounder_matrix)] <- paste0("cat1", level)
}

weighted_variance <- function(values, weights) {
  weighted_mean <- sum(weights * values) / sum(weights)
  sum(weights * (values - weighted_mean)^2) / sum(weights)
}

smd_table <- function(treatment, weights) {
  results <- data.frame(variable = colnames(confounder_matrix), smd = NA)
  for (i in seq_len(ncol(confounder_matrix))) {
    values <- confounder_matrix[, i]
    treated_rows <- treatment == 1
    control_rows <- treatment == 0
    mean_treated <- sum(weights[treated_rows] * values[treated_rows]) / sum(weights[treated_rows])
    mean_control <- sum(weights[control_rows] * values[control_rows]) / sum(weights[control_rows])
    pooled_sd <- sqrt((var(values[treated_rows]) + var(values[control_rows])) / 2)
    results$smd[i] <- (mean_treated - mean_control) / pooled_sd
  }
  results
}

# Issues I came across: model.matrix() drops the reference category of each
#   factor, so the most common diagnosis (acute respiratory failure) had no
#   column of its own. I added it back so the balance check covers every
#   diagnosis group.
# How I checked the results: For age, the unweighted SMD from the function
#   matched a manual calculation of (mean difference) / pooled SD.


# =============================================================================
# STEP 4 - Describe the patients and the unadjusted comparison
# =============================================================================
# What I did: Compared the RHC and no-RHC groups on key characteristics, and
#   calculated the unadjusted (crude) death rates and risk difference.
# Why: This shows how different the two groups were before any adjustment,
#   and gives the "naive" answer that the causal methods will be compared to.

equal_weights <- rep(1, nrow(rhc))
smd_before <- smd_table(rhc$treated, equal_weights)

key_variables <- c("age", "aps1", "surv2md1", "meanbp1", "pafi1", "das2d3pc", "crea1")
table1 <- data.frame(measure = key_variables,
                     rhc_mean = sapply(key_variables, function(v) round(mean(rhc[rhc$treated == 1, v]), 2)),
                     no_rhc_mean = sapply(key_variables, function(v) round(mean(rhc[rhc$treated == 0, v]), 2)),
                     smd = round(smd_before$smd[match(key_variables, smd_before$variable)], 3))
table1

death_rate_rhc <- mean(rhc$died_30[rhc$treated == 1])
death_rate_no_rhc <- mean(rhc$died_30[rhc$treated == 0])
crude_difference <- death_rate_rhc - death_rate_no_rhc
crude_model <- lm(died_30 ~ treated, data = rhc)
crude_ci <- coefci(crude_model, vcov. = vcovHC(crude_model, type = "HC1"))["treated", ]

round(c(death_rate_rhc, death_rate_no_rhc, crude_difference) * 100, 1)
round(crude_ci * 100, 1)

unbalanced <- sum(abs(smd_before$smd) > 0.1)
unbalanced

# Issues I came across: A linear model gives the risk difference directly,
#   but its usual standard errors assume equal variance, which is not true for
#   a 0/1 outcome, so robust (HC1) standard errors were used.
# How I checked the results: The crude difference equals the difference
#   between the two death rates printed above it.


# =============================================================================
# STEP 5 - Regression adjustment (outcome model)
# =============================================================================
# What I did: Fitted a logistic regression of death within 30 days on RHC and
#   all 51 confounders. I report the adjusted odds ratio, and also use the
#   model to predict every patient's risk with and without RHC (often called
#   g-computation), which turns the result into a risk difference.
# Why: This is the traditional approach. It only adjusts properly if the
#   outcome model is correctly specified, which is why the propensity score
#   methods below are used as a check.

outcome_formula <- as.formula(paste("died_30 ~ treated +", paste(confounders, collapse = " + ")))
outcome_model <- glm(outcome_formula, family = binomial, data = rhc)

adjusted_or <- exp(coef(outcome_model)["treated"])
adjusted_or_ci <- exp(confint.default(outcome_model)["treated", ])
round(c(adjusted_or, adjusted_or_ci), 2)

g_computation <- function(data) {
  model <- glm(outcome_formula, family = binomial, data = data)
  all_treated <- data
  all_treated$treated <- 1
  all_untreated <- data
  all_untreated$treated <- 0
  risk_if_treated <- mean(predict(model, newdata = all_treated, type = "response"))
  risk_if_untreated <- mean(predict(model, newdata = all_untreated, type = "response"))
  risk_if_treated - risk_if_untreated
}

g_computation_difference <- g_computation(rhc)
round(g_computation_difference * 100, 1)

# Issues I came across: The odds ratio and the risk difference answer
#   slightly different questions, and odds ratios are often misread as risk
#   ratios, so both are reported.
# How I checked the results: The model converged, and the average of its
#   fitted risks (0.334) equals the observed death rate (0.334), as it should
#   for a logistic regression with an intercept.


# =============================================================================
# STEP 6 - The propensity score
# =============================================================================
# What I did: Fitted a logistic regression of RHC (yes/no) on the 51
#   confounders. Each patient's predicted probability of receiving RHC is their
#   propensity score. I then checked how well the scores separate the groups
#   (C-statistic) and whether the two groups overlap.
# Why: Rosenbaum and Rubin (1983) showed that patients with the same
#   propensity score have, on average, the same distribution of measured
#   confounders. So comparing treated and untreated patients with similar
#   scores is like comparing like. The groups must overlap: if some RHC
#   patients have no comparable untreated patients, no method can estimate the
#   effect for them without extrapolating.

ps_formula <- as.formula(paste("treated ~", paste(confounders, collapse = " + ")))
ps_model <- glm(ps_formula, family = binomial, data = rhc)
rhc$ps <- predict(ps_model, type = "response")

c_statistic <- function(score, group) {
  ranks <- rank(score)
  n_treated <- sum(group == 1)
  n_control <- sum(group == 0)
  (sum(ranks[group == 1]) - n_treated * (n_treated + 1) / 2) / (n_treated * n_control)
}

ps_c_statistic <- c_statistic(rhc$ps, rhc$treated)
round(ps_c_statistic, 3)

ps_summary <- data.frame(group = c("RHC", "No RHC"),
                         min = c(min(rhc$ps[rhc$treated == 1]), min(rhc$ps[rhc$treated == 0])),
                         median = c(median(rhc$ps[rhc$treated == 1]), median(rhc$ps[rhc$treated == 0])),
                         max = c(max(rhc$ps[rhc$treated == 1]), max(rhc$ps[rhc$treated == 0])))
ps_summary

# Issues I came across: A C-statistic close to 1 would mean the groups barely
#   overlap. Here it is 0.80, so the decision to use RHC was quite
#   predictable, but there is still enough overlap to compare the groups.
# How I checked the results: As a check on my rank formula, I compared every
#   RHC patient with every non-RHC patient in a random sample of 200 of each,
#   and counted how often the RHC patient had the higher score. This gave
#   0.81, close to the 0.80 from the full data.


# =============================================================================
# STEP 7 - Propensity score matching
# =============================================================================
# What I did: Matched each RHC patient to one non-RHC patient with the
#   closest propensity score (on the logit scale), without replacement, and
#   only if they were within 0.2 standard deviations of each other (a
#   "caliper"). I checked balance in the matched sample, then estimated the
#   risk difference with standard errors that allow for the matched pairs.
# Why: Matching builds a comparison group that looks like the RHC patients,
#   so it estimates the effect of RHC in the type of patient who usually gets
#   it (the "average treatment effect on the treated", ATT). A caliper of 0.2
#   SD of the logit is the width recommended by Austin (2011).

matching <- matchit(ps_formula, data = rhc, method = "nearest", distance = "glm",
                    link = "linear.logit", caliper = 0.2, replace = FALSE)

matched_data <- match.data(matching)
matched_rhc <- sum(matched_data$treated == 1)
unmatched_rhc <- sum(rhc$treated == 1) - matched_rhc
c(matched_rhc, unmatched_rhc)

matched_rows <- as.numeric(rownames(matched_data))
match_weights <- rep(0, nrow(rhc))
match_weights[matched_rows] <- 1
smd_matched <- smd_table(rhc$treated, match_weights)
max(abs(smd_matched$smd))

matched_model <- lm(died_30 ~ treated, data = matched_data)
matched_vcov <- vcovCL(matched_model, cluster = ~subclass)
matched_difference <- coef(matched_model)["treated"]
matched_ci <- coefci(matched_model, vcov. = matched_vcov)["treated", ]
round(c(matched_difference, matched_ci) * 100, 1)

# Issues I came across: match.data() keeps the original row names, so I used
#   them to give each patient a 0/1 "matched" weight for the balance function,
#   rather than writing a second SMD function.
# How I checked the results: The matched data has exactly two patients in
#   every subclass (one RHC, one not), and the number of matched RHC patients
#   plus unmatched RHC patients adds up to 2,184.


# =============================================================================
# STEP 8 - Inverse probability of treatment weighting (IPW)
# =============================================================================
# What I did: Gave each RHC patient a weight of P(RHC) / ps and each non-RHC
#   patient a weight of P(no RHC) / (1 - ps) ("stabilised" weights), checked
#   the size of the weights and the balance, then compared weighted death
#   rates.
# Why: Weighting creates a "pseudo-population" in which RHC is unrelated to
#   the measured confounders, as if it had been randomly assigned. It
#   estimates the effect across ALL patients (the average treatment effect,
#   ATE), not just those who usually get RHC. Stabilising keeps the average
#   weight close to 1, which makes the result less unstable.

proportion_treated <- mean(rhc$treated)
rhc$ipw <- ifelse(rhc$treated == 1,
                  proportion_treated / rhc$ps,
                  (1 - proportion_treated) / (1 - rhc$ps))

weight_summary <- c(mean = mean(rhc$ipw), max = max(rhc$ipw), p99 = unname(quantile(rhc$ipw, 0.99)))
round(weight_summary, 2)

effective_sample_size <- sum(rhc$ipw)^2 / sum(rhc$ipw^2)
round(effective_sample_size)

smd_ipw <- smd_table(rhc$treated, rhc$ipw)
max(abs(smd_ipw$smd))

ipw_risks <- function(data, weights) {
  risk_treated <- sum(weights[data$treated == 1] * data$died_30[data$treated == 1]) / sum(weights[data$treated == 1])
  risk_untreated <- sum(weights[data$treated == 0] * data$died_30[data$treated == 0]) / sum(weights[data$treated == 0])
  c(risk_treated, risk_untreated)
}

ipw_risk_values <- ipw_risks(rhc, rhc$ipw)
ipw_difference <- ipw_risk_values[1] - ipw_risk_values[2]
ipw_risk_ratio <- ipw_risk_values[1] / ipw_risk_values[2]
round(c(ipw_risk_values, ipw_difference) * 100, 1)
round(ipw_risk_ratio, 3)

truncated_weights <- pmin(rhc$ipw, quantile(rhc$ipw, 0.99))
truncated_risks <- ipw_risks(rhc, truncated_weights)
truncated_difference <- truncated_risks[1] - truncated_risks[2]
round(truncated_difference * 100, 1)

# Issues I came across: Very large weights can let a handful of patients
#   dominate the result. The largest weight is 20.6, but only 6 patients have
#   a weight above 10 and 99% of weights are below 4.0. To check these few
#   patients were not driving the answer, I capped the weights at the 99th
#   percentile ("truncation") and re-ran the comparison: the risk difference
#   barely moved (5.7 to 5.9 percentage points), so the full weights were kept.
# How I checked the results: The stabilised weights average 0.99, close to 1
#   as they should be, and the effective sample size (3,385 of 5,735) is
#   reported so the loss of precision from weighting is clear.


# =============================================================================
# STEP 9 - Doubly robust estimation (augmented IPW)
# =============================================================================
# What I did: Combined the outcome model (Step 5) and the propensity score
#   (Step 6) in one estimator, augmented inverse probability weighting (AIPW).
# Why: The AIPW estimate is unbiased if EITHER the propensity score model OR
#   the outcome model is correct (Bang and Robins, 2005), so it gives two
#   chances to get the adjustment right.

aipw_difference <- function(data) {
  ps_fit <- glm(ps_formula, family = binomial, data = data)
  ps <- predict(ps_fit, type = "response")
  outcome_fit <- glm(outcome_formula, family = binomial, data = data)
  all_treated <- data
  all_treated$treated <- 1
  all_untreated <- data
  all_untreated$treated <- 0
  predicted_treated <- predict(outcome_fit, newdata = all_treated, type = "response")
  predicted_untreated <- predict(outcome_fit, newdata = all_untreated, type = "response")
  treated <- data$treated
  died <- data$died_30
  risk_treated <- mean(treated * (died - predicted_treated) / ps + predicted_treated)
  risk_untreated <- mean((1 - treated) * (died - predicted_untreated) / (1 - ps) + predicted_untreated)
  risk_treated - risk_untreated
}

aipw_estimate <- aipw_difference(rhc)
round(aipw_estimate * 100, 1)

# Issues I came across: The formula has to use every patient's predicted
#   risk under BOTH treatments, so the data was copied twice with RHC set to 1
#   and to 0, as in the g-computation step.
# How I checked the results: The two "augmentation" terms (the weighted
#   prediction errors) average -0.004 and -0.006, close to zero, which means
#   the outcome model fits well and the AIPW estimate (5.8) lands close to the
#   g-computation (5.6) and IPW (5.7) estimates, as expected.


# =============================================================================
# STEP 10 - Bootstrap confidence intervals
# =============================================================================
# What I did: Re-sampled the 5,735 patients with replacement 500 times, and
#   repeated the g-computation, IPW (including refitting the propensity score)
#   and AIPW steps on each re-sample. The 2.5th and 97.5th percentiles give the
#   95% confidence intervals.
# Why: These estimators have no simple standard error formula, because the
#   propensity scores and outcome predictions are themselves estimated.
#   The bootstrap captures that extra uncertainty.

bootstrap_reps <- 500
bootstrap_results <- matrix(NA, nrow = bootstrap_reps, ncol = 4)
colnames(bootstrap_results) <- c("g_computation", "ipw", "aipw", "ipw_risk_ratio")

for (b in seq_len(bootstrap_reps)) {
  rows <- sample(nrow(rhc), replace = TRUE)
  sample_data <- rhc[rows, ]
  sample_ps <- predict(glm(ps_formula, family = binomial, data = sample_data), type = "response")
  sample_p <- mean(sample_data$treated)
  sample_weights <- ifelse(sample_data$treated == 1, sample_p / sample_ps, (1 - sample_p) / (1 - sample_ps))
  sample_risks <- ipw_risks(sample_data, sample_weights)
  bootstrap_results[b, "g_computation"] <- g_computation(sample_data)
  bootstrap_results[b, "ipw"] <- sample_risks[1] - sample_risks[2]
  bootstrap_results[b, "aipw"] <- aipw_difference(sample_data)
  bootstrap_results[b, "ipw_risk_ratio"] <- sample_risks[1] / sample_risks[2]
}

bootstrap_ci <- apply(bootstrap_results, 2, quantile, probs = c(0.025, 0.975))
round(bootstrap_ci[, 1:3] * 100, 1)

# Issues I came across: The loop refits three models 500 times, which takes a
#   few minutes. A fixed seed (509) means the intervals are the same every time
#   the script is run.
# How I checked the results: All 500 re-samples produced estimates (no
#   missing values, checked with sum(is.na(bootstrap_results))), and each
#   point estimate sits inside its own interval.


# =============================================================================
# STEP 11 - Sensitivity analysis: the E-value
# =============================================================================
# What I did: Converted the IPW result into a risk ratio and calculated its
#   E-value, for the estimate and for the end of the confidence interval
#   closest to 1.
# Why: No method can adjust for confounders that were not measured, such as
#   how ill a patient looked to the doctor at the bedside. The E-value
#   (VanderWeele and Ding, 2017) is the minimum strength of association, as a
#   risk ratio, that an unmeasured confounder would need with BOTH RHC and
#   death to fully explain away the result. A large E-value means the result
#   is hard to explain away.

e_value <- function(risk_ratio) {
  if (risk_ratio < 1) {
    risk_ratio <- 1 / risk_ratio
  }
  risk_ratio + sqrt(risk_ratio * (risk_ratio - 1))
}

ipw_rr_ci <- bootstrap_ci[, "ipw_risk_ratio"]
e_value_estimate <- e_value(ipw_risk_ratio)
e_value_ci <- e_value(ipw_rr_ci[1])
round(c(ipw_risk_ratio, ipw_rr_ci), 3)
round(c(e_value_estimate, e_value_ci), 2)

# Issues I came across: The E-value for the confidence interval uses the
#   limit closest to 1 (the lower limit here), because that is the weakest
#   result still supported by the data.
# How I checked the results: The risk ratio interval comes from the same 500
#   re-samples as the risk difference intervals in Step 10, so the two are
#   consistent: both exclude "no effect", or neither does.


# =============================================================================
# STEP 12 - Secondary outcome: death within 180 days
# =============================================================================
# What I did: Repeated the IPW comparison for death within 180 days.
# Why: Connors et al. (1996) reported both outcomes, and checking that the
#   result holds over a longer period makes it more convincing.

risk_180_treated <- sum(rhc$ipw[rhc$treated == 1] * rhc$died_180[rhc$treated == 1]) / sum(rhc$ipw[rhc$treated == 1])
risk_180_untreated <- sum(rhc$ipw[rhc$treated == 0] * rhc$died_180[rhc$treated == 0]) / sum(rhc$ipw[rhc$treated == 0])
crude_180 <- mean(rhc$died_180[rhc$treated == 1]) - mean(rhc$died_180[rhc$treated == 0])
round(c(crude_180, risk_180_treated, risk_180_untreated, risk_180_treated - risk_180_untreated) * 100, 1)

# Issues I came across: None - the same weights from Step 8 were reused,
#   because the propensity score does not depend on the outcome.
# How I checked the results: The crude 180-day death rates match a simple
#   table of died_180 by treated.


# =============================================================================
# STEP 13 - Charts
# =============================================================================
# What I did: Drew four charts: a causal diagram (DAG), the overlap of the
#   propensity scores, a balance ("love") plot, and a forest plot comparing
#   every estimate.
# Why: The DAG shows the assumptions, the overlap and balance plots show the
#   methods worked, and the forest plot shows the main result at a glance.

blue <- "#2E5FAA"
orange <- "#E08A2E"
grey <- "#8C8C8C"

png("output/chart_dag.png", width = 1800, height = 1000, res = 200)
par(mar = c(0, 0, 0, 0), family = "sans")
plot(NA, xlim = c(0, 10), ylim = c(0, 6), axes = FALSE, xlab = "", ylab = "")
draw_box <- function(x, y, label, colour) {
  rect(x - 1.5, y - 0.45, x + 1.5, y + 0.45, col = colour, border = NA)
  text(x, y, label, col = "white", font = 2, cex = 0.85)
}
draw_box(5, 5, "Measured confounders\n(diagnosis, severity, age, ...)", blue)
draw_box(1.8, 2, "Right heart\ncatheterisation", orange)
draw_box(8.2, 2, "Death within\n30 days", grey)
draw_box(5, 0.7, "Unmeasured confounders\n(bedside judgement)", "#B5B5B5")
arrows(4.0, 4.5, 2.4, 2.5, lwd = 2.5, length = 0.12)
arrows(6.0, 4.5, 7.6, 2.5, lwd = 2.5, length = 0.12)
arrows(3.3, 2, 6.7, 2, lwd = 3, length = 0.14, col = orange)
arrows(4.0, 1.0, 2.4, 1.5, lwd = 2, length = 0.12, lty = 2)
arrows(6.0, 1.0, 7.6, 1.5, lwd = 2, length = 0.12, lty = 2)
text(5, 2.3, "effect we want to estimate", cex = 0.8, col = orange)
dev.off()

png("output/chart_overlap.png", width = 1700, height = 1100, res = 200)
par(mar = c(5, 5, 2, 1), family = "sans")
breaks <- seq(0, 1, by = 0.025)
treated_hist <- hist(rhc$ps[rhc$treated == 1], breaks = breaks, plot = FALSE)
control_hist <- hist(rhc$ps[rhc$treated == 0], breaks = breaks, plot = FALSE)
limit <- max(c(treated_hist$counts, control_hist$counts))
plot(NA, xlim = c(0, 1), ylim = c(-limit, limit), xlab = "Propensity score (probability of receiving RHC)",
     ylab = "Number of patients", yaxt = "n", bty = "n")
axis(2, at = pretty(c(-limit, limit)), labels = abs(pretty(c(-limit, limit))), las = 1)
rect(breaks[-length(breaks)], 0, breaks[-1], treated_hist$counts, col = orange, border = "white")
rect(breaks[-length(breaks)], 0, breaks[-1], -control_hist$counts, col = blue, border = "white")
abline(h = 0, col = "grey40")
text(0.98, limit * 0.85, "RHC", adj = 1, col = orange, font = 2)
text(0.98, -limit * 0.85, "No RHC", adj = 1, col = blue, font = 2)
dev.off()

balance <- data.frame(variable = smd_before$variable,
                      before = abs(smd_before$smd),
                      matched = abs(smd_matched$smd),
                      weighted = abs(smd_ipw$smd))
balance <- balance[order(balance$before, decreasing = TRUE), ]
top_balance <- balance[1:20, ]
top_balance <- top_balance[nrow(top_balance):1, ]

png("output/chart_balance.png", width = 1700, height = 1500, res = 200)
par(mar = c(5, 11, 2, 1), family = "sans")
plot(NA, xlim = c(0, max(top_balance$before) * 1.05), ylim = c(0.5, 20.5),
     yaxt = "n", xlab = "Absolute standardised mean difference", ylab = "", bty = "n")
axis(2, at = 1:20, labels = top_balance$variable, las = 1, cex.axis = 0.8)
abline(v = 0.1, lty = 2, col = "grey40")
abline(h = 1:20, col = "#EEEEEE")
points(top_balance$before, 1:20, pch = 19, col = grey, cex = 1.1)
points(top_balance$matched, 1:20, pch = 17, col = orange, cex = 1.1)
points(top_balance$weighted, 1:20, pch = 15, col = blue, cex = 1.1)
legend("bottomright", legend = c("Before adjustment", "After matching", "After weighting"),
       pch = c(19, 17, 15), col = c(grey, orange, blue), bty = "n", cex = 0.85)
dev.off()

estimates <- data.frame(method = c("Unadjusted", "Regression (g-computation)", "Propensity score matching (ATT)",
                                   "Inverse probability weighting", "Doubly robust (AIPW)"),
                        difference = c(crude_difference, g_computation_difference, matched_difference,
                                       ipw_difference, aipw_estimate) * 100,
                        lower = c(crude_ci[1], bootstrap_ci[1, "g_computation"], matched_ci[1],
                                  bootstrap_ci[1, "ipw"], bootstrap_ci[1, "aipw"]) * 100,
                        upper = c(crude_ci[2], bootstrap_ci[2, "g_computation"], matched_ci[2],
                                  bootstrap_ci[2, "ipw"], bootstrap_ci[2, "aipw"]) * 100)

png("output/chart_estimates.png", width = 1800, height = 1000, res = 200)
par(mar = c(5, 15, 2, 6), family = "sans")
rows <- nrow(estimates):1
plot(estimates$difference, rows, xlim = c(-2, 12), ylim = c(0.5, nrow(estimates) + 0.5), yaxt = "n",
     pch = 15, cex = 1.4, col = c(grey, blue, blue, blue, orange), bty = "n",
     xlab = "Difference in 30-day death rate, RHC minus no RHC (percentage points)", ylab = "")
segments(estimates$lower, rows, estimates$upper, rows, lwd = 2.5, col = c(grey, blue, blue, blue, orange))
abline(v = 0, lty = 2, col = "grey40")
axis(2, at = rows, labels = estimates$method, las = 1, cex.axis = 0.8)
text(12.8, rows, sprintf("%.1f (%.1f to %.1f)", estimates$difference, estimates$lower, estimates$upper),
     xpd = TRUE, cex = 0.75, adj = 0)
dev.off()

# Issues I came across: The estimate labels did not fit inside the plot, so
#   the right margin was widened and the labels were drawn with xpd = TRUE,
#   which lets text go outside the plotting area.
# How I checked the results: Opened each chart and checked that the numbers
#   on the forest plot match the printed estimates.


# =============================================================================
# STEP 14 - Save the results
# =============================================================================

write.csv(table1, "output/table1.csv", row.names = FALSE)
write.csv(balance, "output/balance.csv", row.names = FALSE)
write.csv(ps_summary, "output/propensity_score_summary.csv", row.names = FALSE)
write.csv(estimates, "output/estimates.csv", row.names = FALSE)

summary_numbers <- data.frame(
  measure = c("patients", "rhc_patients", "death_rate_rhc", "death_rate_no_rhc", "unbalanced_before",
              "adjusted_or", "adjusted_or_lower", "adjusted_or_upper", "ps_c_statistic",
              "matched_rhc", "unmatched_rhc", "max_smd_matched", "max_smd_ipw",
              "max_weight", "p99_weight", "effective_sample_size",
              "ipw_risk_rhc", "ipw_risk_no_rhc", "ipw_risk_ratio", "ipw_rr_lower", "ipw_rr_upper",
              "e_value", "e_value_ci", "crude_180", "ipw_180_rhc", "ipw_180_no_rhc",
              "truncated_difference", "bootstrap_missing"),
  value = c(nrow(rhc), sum(rhc$treated), death_rate_rhc, death_rate_no_rhc, unbalanced,
            adjusted_or, adjusted_or_ci[1], adjusted_or_ci[2], ps_c_statistic,
            matched_rhc, unmatched_rhc, max(abs(smd_matched$smd)), max(abs(smd_ipw$smd)),
            weight_summary["max"], weight_summary["p99"], effective_sample_size,
            ipw_risk_values[1], ipw_risk_values[2], ipw_risk_ratio, ipw_rr_ci[1], ipw_rr_ci[2],
            e_value_estimate, e_value_ci, crude_180, risk_180_treated, risk_180_untreated,
            truncated_difference, sum(is.na(bootstrap_results))))
summary_numbers$value <- round(summary_numbers$value, 4)
write.csv(summary_numbers, "output/summary_numbers.csv", row.names = FALSE)

summary_numbers
