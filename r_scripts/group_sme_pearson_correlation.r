# ==============================================================================
# TRIAL-TO-TRIAL VARIABILITY: Does encoding-related neural variability predict
# participant-level recall ability?
# (Power columns are already log-scored -- no log() transform needed)
# ==============================================================================

library(dplyr)
library(lme4)
library(lmerTest)

regions <- c("Theta_LAI_RAI", "Alpha_LPS_RPS", "Gamma_LPS_RPS")

# ---- 1. Fit base mixed model on (already-logged) power and extract
#         random-effect-adjusted values ----
compute_adjusted_logpower <- function(data, power_col, model) {
  re <- ranef(model)

  subject_re <- re$Subject
  subject_re$Subject <- rownames(subject_re)
  names(subject_re)[names(subject_re) == "(Intercept)"] <- "Subject_RE"

  serial_re <- re$Serial_Position
  serial_re$Serial_Position <- rownames(serial_re)
  names(serial_re)[names(serial_re) == "(Intercept)"] <- "Serial_RE"

  list_re <- re$List_Number
  list_re$List_Number <- rownames(list_re)
  names(list_re)[names(list_re) == "(Intercept)"] <- "List_RE"

  data %>%
    select(Subject, Serial_Position, List_Number,
           LogPower = all_of(power_col)) %>%
    left_join(subject_re, by = "Subject") %>%
    left_join(serial_re,  by = "Serial_Position") %>%
    left_join(list_re,    by = "List_Number") %>%
    mutate(
      Subject_RE        = ifelse(is.na(Subject_RE), 0, Subject_RE),
      Serial_RE         = ifelse(is.na(Serial_RE),  0, Serial_RE),
      List_RE           = ifelse(is.na(List_RE),    0, List_RE),
      Adjusted_LogPower = LogPower - Subject_RE - Serial_RE - List_RE
    )
}

# ---- 2. Fit models, adjust, and compute per-subject SD for each region ----
variability_results <- list()
variability_models  <- list()

for (region in regions) {
  cat(sprintf("\nFitting variability model for: %s\n", region))

  formula <- as.formula(paste0(
    "`", region, "` ~ Recalled + (1 | Subject) + (1 | Serial_Position) + (1 | List_Number)"
  ))

  m <- tryCatch(
    lmer(formula, data = df, REML = TRUE,
         control = lmerControl(optimizer = "bobyqa",
                                optCtrl = list(maxfun = 2e5),
                                check.conv.singular = .makeCC("warning", tol = 1e-3))),
    error = function(e) {
      cat(sprintf("  ERROR fitting %s: %s\n", region, conditionMessage(e)))
      NULL
    }
  )

  if (is.null(m)) next
  variability_models[[region]] <- m

  adjusted_df <- compute_adjusted_logpower(df, region, m)

  subject_sd <- adjusted_df %>%
    group_by(Subject) %>%
    summarise(
      SD_Adjusted_LogPower = sd(Adjusted_LogPower, na.rm = TRUE),
      n_trials              = sum(!is.na(Adjusted_LogPower)),
      .groups = "drop"
    ) %>%
    mutate(Region = region)

  variability_results[[region]] <- subject_sd
}

variability_df <- bind_rows(variability_results)

# ---- 3. Merge with trait-level recall rate ----
variability_df <- variability_df %>%
  left_join(subject_recall_rates %>% select(Subject, MeanParticipantRecallRate),
            by = "Subject")

# ---- 4. Pearson correlation: SD of adjusted log-power vs. recall rate ----
correlation_results <- variability_df %>%
  group_by(Region) %>%
  summarise(
    r       = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$estimate,
    t_stat  = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$statistic,
    df      = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$parameter,
    p       = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$p.value,
    ci_low  = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$conf.int[1],
    ci_high = cor.test(SD_Adjusted_LogPower, MeanParticipantRecallRate,
                        method = "pearson")$conf.int[2],
    n       = n(),
    .groups = "drop"
  ) %>%
  mutate(
    r       = round(r, 3),
    t_stat  = round(t_stat, 3),
    ci_low  = round(ci_low, 3),
    ci_high = round(ci_high, 3),
    p_fmt   = case_when(p < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p)),
    writeup = sprintf("r(%d) = %.3f, 95%% CI [%.3f, %.3f], p%s",
                       df, r, ci_low, ci_high,
                       ifelse(p < 0.001, "<0.001", sprintf("=%.3f", p)))
  )

cat("\n=== TRIAL-TO-TRIAL VARIABILITY x RECALL RATE (Pearson correlation) ===\n")
print(correlation_results %>% select(Region, r, t_stat, df, p_fmt, ci_low, ci_high, n),
      row.names = FALSE)

cat("\n=== Write-up strings (correlation) ===\n")
correlation_results %>% select(Region, writeup) %>% print(row.names = FALSE)

# ---- 5. Export correlation results ----
write_json(variability_df, "./R_output/subject_logpower_variability.json", pretty = TRUE)
write_json(correlation_results, "./R_output/variability_recall_correlation.json", pretty = TRUE)

# ---- 6. Adjusted T-Statistics (SME mean-difference, reusing base models above) ----
# NOTE: this is a distinct analysis from the correlation above -- it reports
# the recalled-vs-forgotten adjusted SME t-test for each region, not the
# variability/recall-rate correlation. Kept separate below so the two
# analyses' output isn't conflated.
region_adj_tstat_list <- list()

for (region in regions) {
  if (is.null(variability_models[[region]])) {
    cat(sprintf("\nSkipping adjusted t-stat for %s (model failed to fit)\n", region))
    region_adj_tstat_list[[region]] <- data.frame(
      Band = region, t_adj = NA, df_adj = NA,
      p_adj = NA, mean_diff = NA, SE_adj = NA, n_subjects = NA
    )
    next
  }

  region_adj_tstat_list[[region]] <- compute_adjusted_tstat(
    df, region, variability_models[[region]]
  )
}

region_adj_tstat <- bind_rows(region_adj_tstat_list) %>%
  mutate(
    t_adj     = round(t_adj, 3),
    mean_diff = round(mean_diff, 4),
    SE_adj    = round(SE_adj, 4),
    p_fmt_adj = case_when(p_adj < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p_adj))
  )

cat("\n=== SME ADJUSTED T-STATISTICS (recalled vs. forgotten, base models) ===\n")
print(region_adj_tstat, row.names = FALSE)

# ---- 7. Export adjusted t-stats under a distinct filename ----
# (kept separate from the earlier consolidated-SME script's output file
# so the two analyses don't overwrite one another)
write_json(region_adj_tstat, "./R_output/variability_script_adj_tstat.json", pretty = TRUE)