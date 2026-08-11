# ==============================================================================
# TRAIT-LEVEL SME: Recall Status × Mean Participant Recall Rate
# ==============================================================================

library(dplyr)
library(lme4)
library(lmerTest)

# ---- 1. Compute each participant's overall (trait-level) recall rate ----
# NOTE: computed once per subject, collapsing across all trials/lists
subject_recall_rates <- df %>%
  group_by(Subject) %>%
  summarise(
    MeanParticipantRecallRate = mean(Recalled == TRUE, na.rm = TRUE),
    .groups = "drop"
  )

# Mean-center the trait predictor -- important for interpretability of the
# Recalled main effect and for model stability with the random slope
subject_recall_rates <- subject_recall_rates %>%
  mutate(MeanParticipantRecallRate_c = as.numeric(scale(MeanParticipantRecallRate, scale = FALSE)))

# ---- 2. Merge trait-level predictor back into trial-level df ----
df <- df %>%
  left_join(subject_recall_rates, by = "Subject")

# ---- 3. Model-fitting function for the trait-SME interaction ----
fit_trait_sme_model <- function(data, region, REML = TRUE) {
  formula <- as.formula(paste0(
    "`", region, "` ~ Recalled * MeanParticipantRecallRate_c + ",
    "(1 + Recalled | Subject) + ",
    "(1 | Serial_Position) + ",
    "(1 | List_Number)"
  ))
  lmer(formula, data = data, REML = REML,
       control = lmerControl(optimizer = "bobyqa",
                              optCtrl = list(maxfun = 2e5),
                              check.conv.singular = .makeCC("warning", tol = 1e-3)))
}

extract_trait_sme_stats <- function(model, region) {
  coefs <- as.data.frame(summary(model)$coefficients)

  target_rows <- c(
    "RecalledTRUE",
    "MeanParticipantRecallRate_c",
    "RecalledTRUE:MeanParticipantRecallRate_c"
  )

  # ---- t-based stats (Estimate, SE, t, p) straight from the coefficient table
  coef_stats <- data.frame(
    Region   = region,
    Term     = target_rows,
    Estimate = coefs[target_rows, "Estimate"],
    SE       = coefs[target_rows, "Std. Error"],
    t        = coefs[target_rows, "t value"],
    p_t      = coefs[target_rows, "Pr(>|t|)"]
  )

  # ---- F-based stats (F, NumDF, DenDF, p) from the Type III ANOVA table
  anova_tbl <- as.data.frame(anova(model))  # lmerTest default: Satterthwaite DDF, Type III

  # Row names in the ANOVA table use ':' for interactions but no factor-level suffix
  anova_terms <- c(
    "Recalled",
    "MeanParticipantRecallRate_c",
    "Recalled:MeanParticipantRecallRate_c"
  )

  f_stats <- data.frame(
    Term   = target_rows,  # align back to same naming as coef_stats for merge
    F      = anova_tbl[anova_terms, "F value"],
    NumDF  = anova_tbl[anova_terms, "NumDF"],
    DenDF  = anova_tbl[anova_terms, "DenDF"],
    p_F    = anova_tbl[anova_terms, "Pr(>F)"]
  )

  out <- left_join(coef_stats, f_stats, by = "Term")
  rownames(out) <- NULL
  out
}

# ---- 4. Run for all three consolidated regions ----
regions <- c("Theta_LAI_RAI", "Alpha_LPS_RPS", "Gamma_LPS_RPS")

trait_sme_models  <- list()
trait_sme_results <- list()

for (region in regions) {
  cat(sprintf("\nFitting trait-SME model for: %s\n", region))

  m <- tryCatch(
    fit_trait_sme_model(df, region, REML = TRUE),
    error = function(e) {
      cat(sprintf("  ERROR fitting %s: %s\n", region, conditionMessage(e)))
      NULL
    }
  )

  if (!is.null(m)) {
    trait_sme_models[[region]]  <- m
    trait_sme_results[[region]] <- extract_trait_sme_stats(m, region)
  } else {
    trait_sme_results[[region]] <- data.frame(
      Region = region,
      Term   = c("RecalledTRUE", "MeanParticipantRecallRate_c",
                 "RecalledTRUE:MeanParticipantRecallRate_c"),
      Estimate = NA, SE = NA, t = NA, p = NA
    )
  }
}

# ---- 5. Combine and display ----
trait_sme_summary <- bind_rows(lapply(names(trait_sme_models), function(region) {
  extract_trait_sme_stats(trait_sme_models[[region]], region)
})) %>%
  mutate(
    Estimate  = round(Estimate, 5),
    SE        = round(SE, 5),
    t         = round(t, 3),
    F         = round(F, 3),
    DenDF     = round(DenDF, 1),
    p_fmt     = case_when(p_F < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p_F)),
    writeup   = sprintf(
      "\u03b2 = %.4f \u00b1 %.4f; F(%d,%.1f)=%.3f; p%s",
      Estimate, SE, NumDF, DenDF, F,
      ifelse(p_F < 0.001, "<0.001", sprintf("=%.3f", p_F))
    )
  )

cat("\n=== TRAIT-LEVEL SME: Full Stats (t-test + F-test) ===\n")
print(trait_sme_summary %>% select(Region, Term, Estimate, SE, t, F, NumDF, DenDF, p_fmt),
      row.names = FALSE)

cat("\n=== Write-up strings (interaction term only) ===\n")
trait_sme_summary %>%
  filter(Term == "RecalledTRUE:MeanParticipantRecallRate_c") %>%
  select(Region, writeup) %>%
  print(row.names = FALSE)

# (write_json for trait_sme_summary moved to Section 7, removed here)

# ---- 6. Adjusted T-Statistics (base model, same regions) ----
region_adj_tstat_list <- list()

for (region in regions) {
  cat(sprintf("\nFitting base model for adjusted t-stat: %s\n", region))

  m_base <- tryCatch(
    fit_base_model(df, region, REML = TRUE),
    error = function(e) {
      cat(sprintf("  ERROR fitting base model for %s: %s\n", region, conditionMessage(e)))
      NULL
    }
  )

  if (!is.null(m_base)) {
    region_adj_tstat_list[[region]] <- compute_adjusted_tstat(df, region, m_base)
    rm(m_base)
  } else {
    region_adj_tstat_list[[region]] <- data.frame(
      Band = region, t_adj = NA, df_adj = NA,
      p_adj = NA, mean_diff = NA, SE_adj = NA, n_subjects = NA
    )
  }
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

# ---- 7. Export ----
write_json(region_adj_tstat, "./R_output/trait_script_adj_tstat.json", pretty = TRUE)
write_json(trait_sme_summary, "./R_output/trait_sme_interaction_full_stats.json", pretty = TRUE)