# ==============================================================================
# GROUP LEVEL SME — ROI × FREQUENCY (UNCONSOLIDATED)
# Power ~ Recalled + (1 | Subject) + (1 | Serial_Position) + (1 | List_Number)
#                                                           [+ (1 | Session)]
# ==============================================================================

# ---- 1. Libraries ----
library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(readr)
library(ggplot2)
library(jsonlite)

# ---- 2. Constants ----
DATA_PATH <- "../data/powers_ltpFR2_FULL.csv"

ROI_ORDER <- c("LAI","RAI","LAS","RAS","LPS","RPS","LPI","RPI")

BANDS <- names(df) |>
    grep(
        paste0("^(", paste(ROI_ORDER, collapse="|"), ")_"),
        x = _,
        value = TRUE
    )

FREQ_ORDER <- sort(unique(
    as.numeric(sub("^[A-Z]+_", "", BANDS))
))

# ---- 2b. Checkpoint Setup ----
CHECKPOINT_PATH <- "sme_checkpoint_NEW_FINAL.rds"

if (file.exists(CHECKPOINT_PATH)) {
  cat("Resuming from checkpoint...\n")
  checkpoint      <- readRDS(CHECKPOINT_PATH)
  results_list    <- checkpoint$results_list
  lrt_list        <- checkpoint$lrt_list
  adj_tstat_list  <- checkpoint$adj_tstat_list
  completed_bands <- checkpoint$completed_bands
  cat(sprintf("  Resuming after %d / %d bands completed.\n",
              length(completed_bands), length(BANDS)))
} else {
  results_list    <- list()
  lrt_list        <- list()
  adj_tstat_list  <- list()
  completed_bands <- c()
}

# ---- 3. Load & Prepare Data ----
df <- read_csv(DATA_PATH) %>%
  mutate(
    Recalled        = factor(Recalled, levels = c(FALSE, TRUE)),
    Subject         = factor(Subject),
    Serial_Position = factor(Serial_Position),
    List_Number     = factor(List_Number),
    Session         = factor(Session)
  )

# ---- 4. Helper Functions ----
fit_base_model <- function(data, band, REML = TRUE) {
  formula <- as.formula(paste0(
    "`", band, "` ~ Recalled + ",
    "(1 | Subject) + ",
    "(1 | Serial_Position) + ",
    "(1 | List_Number)"
  ))
  lmer(formula, data = data, REML = REML,
       control = lmerControl(optimizer  = "bobyqa",
                             optCtrl    = list(maxfun = 2e5),
                             check.conv.singular = .makeCC("warning", tol = 1e-3)))
}

fit_session_model <- function(data, band, REML = TRUE) {
  formula <- as.formula(paste0(
    "`", band, "` ~ Recalled + ",
    "(1 | Subject) + ",
    "(1 | Serial_Position) + ",
    "(1 | List_Number) + ",
    "(1 | Session)"
  ))
  lmer(formula, data = data, REML = REML,
       control = lmerControl(optimizer  = "bobyqa",
                             optCtrl    = list(maxfun = 2e5),
                             check.conv.singular = .makeCC("warning", tol = 1e-3)))
}

extract_grouplevel_stats <- function(model, band) {
  coefs <- as.data.frame(summary(model)$coefficients)
  row   <- grep("^RecalledTRUE$", rownames(coefs), value = TRUE, perl = TRUE)

  if (length(row) == 0) {
    warning(sprintf("RecalledTRUE not found for band %s", band))
    return(data.frame(Band = band, Estimate = NA, SE = NA, t = NA,
                      F = NA, NumDF = NA, DenDF = NA, p = NA))
  }

  anova_tbl <- as.data.frame(anova(model))
  anova_row <- anova_tbl["Recalled", ]

  data.frame(
    Band     = band,
    Estimate = coefs[row, "Estimate"],
    SE       = coefs[row, "Std. Error"],
    t        = coefs[row, "t value"],
    F        = anova_row[["F value"]],
    NumDF    = anova_row[["NumDF"]],
    DenDF    = round(anova_row[["DenDF"]], 1),
    p        = anova_row[["Pr(>F)"]]
  )
}

compute_adjusted_tstat <- function(data, band, model) {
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

  adjusted <- data %>%
    select(Subject, Serial_Position, List_Number, Recalled,
           Power = all_of(band)) %>%
    left_join(subject_re, by = "Subject") %>%
    left_join(serial_re,  by = "Serial_Position") %>%
    left_join(list_re,    by = "List_Number") %>%
    mutate(
      Subject_RE     = ifelse(is.na(Subject_RE), 0, Subject_RE),
      Serial_RE      = ifelse(is.na(Serial_RE),  0, Serial_RE),
      List_RE        = ifelse(is.na(List_RE),     0, List_RE),
      Adjusted_Power = Power - Subject_RE - Serial_RE - List_RE
    )

  subject_means <- adjusted %>%
    group_by(Subject, Recalled) %>%
    summarise(Mean_Adj_Power = mean(Adjusted_Power, na.rm = TRUE),
              .groups = "drop") %>%
    pivot_wider(names_from  = Recalled,
                values_from = Mean_Adj_Power,
                names_prefix = "Recalled_") %>%
    mutate(SME_diff = Recalled_TRUE - Recalled_FALSE) %>%
    filter(!is.na(SME_diff))

  ttest <- t.test(subject_means$SME_diff, mu = 0)

  # SE of the mean difference -- same quantity t.test uses internally
  # (t = mean_diff / SE), computed explicitly here for clarity/portability
  se_adj <- sd(subject_means$SME_diff, na.rm = TRUE) / sqrt(nrow(subject_means))

  data.frame(
    Band       = band,
    t_adj      = ttest$statistic,
    df_adj     = ttest$parameter,
    p_adj      = ttest$p.value,
    mean_diff  = mean(subject_means$SME_diff),
    SE_adj     = se_adj,
    n_subjects = nrow(subject_means)
  )
}

# ---- 5. Run All Bands ----
bands_to_run <- setdiff(BANDS, completed_bands)
cat(sprintf("Bands remaining: %d\n", length(bands_to_run)))

for (band in bands_to_run) {
  cat(sprintf("Fitting %s (REML) ... [%d / %d]\n",
              band,
              length(completed_bands) + 1,
              length(BANDS)))

  m_reml <- tryCatch(
    fit_base_model(df, band, REML = TRUE),
    error = function(e) {
      cat(sprintf("  ERROR fitting %s: %s\n", band, conditionMessage(e)))
      NULL
    }
  )

  if (!is.null(m_reml)) {
    results_list[[band]]   <- extract_grouplevel_stats(m_reml, band)
    adj_tstat_list[[band]] <- compute_adjusted_tstat(df, band, m_reml)
    rm(m_reml)
  } else {
    results_list[[band]]   <- data.frame(Band = band, Estimate = NA, SE = NA,
                                          t = NA, F = NA, NumDF = NA,
                                          DenDF = NA, p = NA)
    adj_tstat_list[[band]] <- data.frame(Band = band, t_adj = NA, df_adj = NA,
                                          p_adj = NA, mean_diff = NA,
                                          n_subjects = NA)
  }

  cat(sprintf("  Running LRT for %s ...\n", band))
  lrt_list[[band]] <- tryCatch({
    m_base    <- fit_base_model(df, band, REML = FALSE)
    m_session <- fit_session_model(df, band, REML = FALSE)
    lrt       <- anova(m_base, m_session)
    lrt_row   <- lrt[2, ]
    result <- data.frame(
      Band         = band,
      logLik_base  = as.numeric(logLik(m_base)),
      logLik_sess  = as.numeric(logLik(m_session)),
      delta_logLik = as.numeric(logLik(m_session)) - as.numeric(logLik(m_base)),
      Chisq        = lrt_row[["Chisq"]],
      Df           = lrt_row[["Df"]],
      p_lrt        = lrt_row[["Pr(>Chisq)"]]
    )
    rm(m_base, m_session)
    result
  }, error = function(e) {
    cat(sprintf("  LRT ERROR for %s: %s\n", band, conditionMessage(e)))
    data.frame(Band = band, logLik_base = NA, logLik_sess = NA,
               delta_logLik = NA, Chisq = NA, Df = NA, p_lrt = NA)
  })

  completed_bands <- c(completed_bands, band)
  saveRDS(
    list(results_list    = results_list,
         lrt_list        = lrt_list,
         adj_tstat_list  = adj_tstat_list,
         completed_bands = completed_bands),
    CHECKPOINT_PATH
  )

  if (length(completed_bands) %% 20 == 0) gc()
}

cat(sprintf("\nAll %d bands complete.\n", length(completed_bands)))

# ---- 6. Format Results ----
results <- bind_rows(results_list) %>%
  mutate(
    Estimate = round(Estimate, 4),
    SE       = round(SE, 4),
    t        = round(t, 3),
    F        = round(F, 3),
    NumDF    = as.integer(NumDF),
    DenDF    = round(DenDF, 1),
    p_fmt    = case_when(p < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p))
  ) %>%
  select(Band, Estimate, SE, t, F, NumDF, DenDF, p, p_fmt)

lrt_results <- bind_rows(lrt_list) %>%
  mutate(
    Chisq = round(Chisq, 3),
    p_fmt = case_when(p_lrt < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p_lrt)),
    sig   = case_when(
      p_lrt < 0.001 ~ "***", p_lrt < 0.01 ~ "**",
      p_lrt < 0.05  ~ "*",   TRUE          ~ "ns"
    )
  )

adj_tstat_results <- bind_rows(adj_tstat_list) %>%
  mutate(
    t_adj     = round(t_adj, 3),
    mean_diff = round(mean_diff, 4),
    p_fmt_adj = case_when(p_adj < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p_adj))
  )

# ---- 7. Console Display ----
cat("\n=== GROUP LEVEL SME ===\n")
cat("Formula: band ~ Recalled + (1|Subject) + (1|Serial_Position) + (1|List_Number)\n")
cat("Estimate: recalled vs forgotten power (positive = encoding enhancement)\n\n")
print(results, row.names = FALSE)

cat("\n=== LRT: Base vs. Base + (1|Session) ===\n")
print(lrt_results %>% select(Band, delta_logLik, Chisq, Df, p_fmt, sig),
      row.names = FALSE)

cat("\n=== ADJUSTED T-STATISTICS ===\n")
cat("Random intercepts subtracted; one-sample t-test on per-subject SME diff\n\n")
print(adj_tstat_results, row.names = FALSE)

# ---- 8. Export JSON ----
write_json(results %>% mutate(Band = as.character(Band), p = as.numeric(p)),
           "./R_output/sme_grouplevel_results.json",     pretty = TRUE)
write_json(lrt_results,
           "./R_output/sme_grouplevel_lrt_results.json", pretty = TRUE)
write_json(adj_tstat_results,
           "./R_output/sme_grouplevel_adj_tstat.json",   pretty = TRUE)

# ---- 9. Heatmap — Adjusted T-Statistics (ROI × Frequency) ----
plot_df <- results %>%
  left_join(adj_tstat_results %>% select(Band, t_adj, p_adj), by = "Band") %>%
  mutate(
    ROI       = sub("_[0-9.]+$", "", Band),
    Frequency = as.numeric(sub("^[A-Z]+_", "", Band))
  ) %>%
  mutate(
    ROI       = factor(ROI, levels = ROI_ORDER),
    Frequency = factor(Frequency, levels = FREQ_ORDER),
    sig_label = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ ""
    )
  )

abs_max <- max(abs(plot_df$t_adj), na.rm = TRUE)

p_heatmap <- ggplot(plot_df, aes(x = ROI, y = Frequency, fill = t_adj)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = sig_label), size = 2.2, color = "black") +
  scale_fill_gradient2(
    low      = "steelblue",
    mid      = "white",
    high     = "firebrick",
    midpoint = 0,
    limits   = c(-abs_max, abs_max),
    name     = "SME\nt-stat"
  ) +
  labs(
    title    = "Group Level SME — ROI × Frequency",
    subtitle = paste0(
      "Adjusted t-statistic: per-subject SME difference (random intercepts removed)\n",
      "ROI: L/R × AI/AS/PS/PI  |  *** p<0.001  ** p<0.01  * p<0.05"
    ),
    x = NULL,
    y = "Frequency (Hz)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x     = element_text(face = "bold", angle = 45, hjust = 1),
    axis.text.y     = element_text(size = 7),
    panel.grid      = element_blank(),
    plot.title      = element_text(face = "bold"),
    legend.position = "right"
  )

print(p_heatmap)
ggsave("./R_output/sme_heatmap_roi_x_freq.png", p_heatmap,
       width = 9, height = 10, dpi = 300, bg = "white")