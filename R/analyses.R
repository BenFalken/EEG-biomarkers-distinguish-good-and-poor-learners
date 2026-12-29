# ==============================================================================
# All inferential statistics in the manuscript (A1-A5 and the Figure 2 cell grid).
#
# Usage: Rscript R/analyses.R <derived_dir> <results_dir> --power-csv <file> --stamp <sha256>
#                              [--cores N] [--skip-fig2]
#
# Reads  <derived_dir>/trial_primary.csv  (one row per retained encoding event; built by run_all.py)
#        the original trial-level power CSV (8 ROIs x 48 frequencies; Figure 2 only, read-only)
# Writes <results_dir>/stats_r.json and per-participant / per-cell CSVs used by the figures.
#
# Models are fit with lme4 + lmerTest (Satterthwaite df). Coefficients use REML; the
# likelihood-ratio tests refit with ML. p values are reported uncorrected and BH-FDR corrected
# within the families named in each output block.
# ==============================================================================

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
  library(readr)
  library(jsonlite)
  library(parallel)
})

args        <- commandArgs(trailingOnly = TRUE)
derived_dir <- args[1]
results_dir <- args[2]
n_cores     <- if ("--cores" %in% args) as.integer(args[which(args == "--cores") + 1]) else 1L
skip_fig2   <- "--skip-fig2" %in% args
arg_value   <- function(flag) if (flag %in% args) args[which(args == flag) + 1] else NA_character_
power_csv   <- arg_value("--power-csv")
power_stamp <- arg_value("--stamp")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

PRIMARY  <- c("anterior_theta", "posterior_alpha", "posterior_gamma")
PAIRS    <- list(c("LAI", "RAI"), c("LAS", "RAS"), c("LPS", "RPS"), c("LPI", "RPI"))
BANDS    <- c("theta", "alpha", "gamma")
CTRL     <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

prep <- function(d) {
  d %>% mutate(
    Participant    = factor(Participant),
    Session        = factor(Session),
    ListNumber     = factor(ListNumber),
    SerialPosition = factor(SerialPosition),
    Recalled       = as.numeric(Recalled)
  )
}

# Fit a model and keep every warning/message lme4 emits, plus singularity / convergence status
fit_logged <- function(formula, data, REML) {
  msgs <- character(0)
  fit <- withCallingHandlers(
    lmer(formula, data = data, REML = REML, control = CTRL),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }
  )
  list(fit = fit,
       diagnostics = list(singular = isSingular(fit),
                          warnings = unique(trimws(c(msgs, fit@optinfo$conv$lme4$messages))),
                          optimizer_code = fit@optinfo$conv$opt))
}

coef_stats <- function(fit, term) {
  cs <- summary(fit)$coefficients
  an <- anova(fit, type = 3, ddf = "Satterthwaite")
  aterm <- term
  b  <- cs[term, "Estimate"]; se <- cs[term, "Std. Error"]; df <- cs[term, "df"]
  list(term = term, beta = b, se = se, t = cs[term, "t value"], df_t = df,
       ci95_low = b - qt(0.975, df) * se, ci95_high = b + qt(0.975, df) * se,
       F = an[aterm, "F value"], df_num = an[aterm, "NumDF"], df_den = an[aterm, "DenDF"],
       p = an[aterm, "Pr(>F)"])
}

add_fdr <- function(lst, family) {
  p <- vapply(lst, function(x) x$p, numeric(1))
  q <- p.adjust(p, method = "BH")
  for (i in seq_along(lst)) { lst[[i]]$p_fdr <- q[i]; lst[[i]]$fdr_family <- family; lst[[i]]$fdr_family_size <- length(p) }
  lst
}

adjusted_power <- function(fit, d, y) {
  re  <- ranef(fit)
  get <- function(name, key) { v <- re[[name]][, "(Intercept)"]; names(v) <- rownames(re[[name]]); unname(v[as.character(key)]) }
  d[[y]] - get("Participant", d$Participant) - get("ListNumber", d$ListNumber) - get("SerialPosition", d$SerialPosition)
}

BASE_RHS <- "Recalled + (1 | Participant) + (1 | ListNumber) + (1 | SerialPosition)"

# ------------------------------------------------------------------------------
cat("Reading trial_primary.csv ...\n")
dp <- prep(read_csv(file.path(derived_dir, "trial_primary.csv"), show_col_types = FALSE, progress = FALSE))
out <- list(n_events_modelled = nrow(dp), n_participants = nlevels(dp$Participant))

# ---- A1. Hemispheric symmetry: one-sample t tests on per-participant mean L-R power ----
a1 <- list()
for (pr in PAIRS) for (band in BANDS) {
  l <- paste0(pr[1], "_", band); r <- paste0(pr[2], "_", band)
  per_p <- dp %>% group_by(Participant) %>%
    summarise(diff = mean(.data[[l]] - .data[[r]], na.rm = TRUE), .groups = "drop")
  tt <- t.test(per_p$diff, mu = 0)
  a1[[paste0(pr[1], "-", pr[2], "_", band)]] <- list(
    pair = paste0(pr[1], "-", pr[2]), band = band, n = nrow(per_p),
    mean_diff = mean(per_p$diff), sd_diff = sd(per_p$diff),
    t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value)
}
a1 <- add_fdr(a1, "A1_hemispheric_symmetry")
out$A1 <- list(tests = a1,
               min_p = min(sapply(a1, `[[`, "p")), min_p_fdr = min(sapply(a1, `[[`, "p_fdr")),
               max_abs_mean_diff = max(abs(sapply(a1, `[[`, "mean_diff"))))

# ---- A2 / A4 / A5 (all built on the group-level model) ----
a2 <- list(); a3 <- list(); a5 <- list(); lrt <- list(); a4_rows <- list(); a5_rows <- list()
for (y in PRIMARY) {
  cat("A2:", y, "\n")
  d  <- dp[!is.na(dp[[y]]), ]
  m  <- fit_logged(as.formula(paste(y, "~", BASE_RHS)), d, REML = TRUE)
  a2[[y]] <- c(coef_stats(m$fit, "Recalled"), list(n_events = nrow(d), diagnostics = m$diagnostics))

  # Likelihood-ratio tests for a session random intercept (ML fits). Two codings are reported:
  # session number crossed with participant (as in the original analysis), and session nested in participant.
  m0 <- fit_logged(as.formula(paste(y, "~", BASE_RHS)), d, REML = FALSE)
  for (spec in c("(1 | Session)", "(1 | Participant:Session)")) {
    m1 <- fit_logged(as.formula(paste(y, "~", BASE_RHS, "+", spec)), d, REML = FALSE)
    an <- anova(m0$fit, m1$fit, refit = FALSE)
    lrt[[paste0(y, " ", spec)]] <- list(measure = y, added_term = spec, chisq = an$Chisq[2], df = an$Df[2],
                                        p = an$`Pr(>Chisq)`[2], logLik_base = as.numeric(logLik(m0$fit)),
                                        logLik_session = as.numeric(logLik(m1$fit)),
                                        session_variance = as.data.frame(VarCorr(m1$fit)) %>%
                                          filter(grepl("Session", grp)) %>% pull(vcov),
                                        diagnostics = m1$diagnostics)
  }

  # A4: participant-level SME on random-intercept-adjusted power
  d$adj <- adjusted_power(m$fit, d, y)
  per_p <- d %>% group_by(Participant) %>% summarise(
    MeanParticipantRecallRate = first(MeanParticipantRecallRate),
    n_recalled = sum(Recalled == 1), n_not_recalled = sum(Recalled == 0),
    t  = unname(t.test(adj[Recalled == 1], adj[Recalled == 0])$statistic),
    df = unname(t.test(adj[Recalled == 1], adj[Recalled == 0])$parameter),
    mean_diff = mean(adj[Recalled == 1]) - mean(adj[Recalled == 0]),
    sd_adjusted = sd(adj),
    n_events = n(), .groups = "drop") %>% mutate(measure = y)
  a4_rows[[y]] <- per_p

  # A5: across-event SD of adjusted power vs recall probability
  ct <- cor.test(per_p$sd_adjusted, per_p$MeanParticipantRecallRate, method = "pearson")
  a5[[y]] <- list(measure = y, n = nrow(per_p), r = unname(ct$estimate), df = unname(ct$parameter),
                  t = unname(ct$statistic), ci95_low = ct$conf.int[1], ci95_high = ct$conf.int[2],
                  ci_method = "Fisher z", p = ct$p.value)
  rm(m, m0); gc()

  cat("A3:", y, "\n")
  m3 <- fit_logged(as.formula(paste(y, "~ Recalled * MeanParticipantRecallRate +",
                                    "(1 + Recalled | Participant) + (1 | SerialPosition) + (1 | ListNumber)")),
                   d, REML = TRUE)
  a3[[y]] <- c(coef_stats(m3$fit, "Recalled:MeanParticipantRecallRate"),
               list(main_effect_recalled = coef_stats(m3$fit, "Recalled"),
                    main_effect_recall_rate = coef_stats(m3$fit, "MeanParticipantRecallRate"),
                    recall_rate_scale = "raw proportion (0-1), not centred",
                    n_events = nrow(d), diagnostics = m3$diagnostics))
  rm(m3, d); gc()
}
out$A2  <- add_fdr(a2, "A2_group_SME")
for (spec in c("(1 | Session)", "(1 | Participant:Session)")) {
  keys <- names(lrt)[sapply(lrt, function(x) x$added_term == spec)]
  lrt[keys] <- add_fdr(lrt[keys], paste0("A2_session_LRT ", spec))
}
out$A2_session_LRT <- lrt
a3 <- add_fdr(a3, "A3_SME_x_recall_rate")
for (eff in c("main_effect_recalled", "main_effect_recall_rate")) {
  q <- add_fdr(lapply(a3, `[[`, eff), paste0("A3_", eff))
  for (y in names(a3)) a3[[y]][[eff]] <- q[[y]]
}
out$A3  <- a3
out$A5  <- add_fdr(a5, "A5_variability_correlation")

# A4 quartiles
a4 <- bind_rows(a4_rows)
qmap <- a4 %>% distinct(Participant, MeanParticipantRecallRate) %>% arrange(MeanParticipantRecallRate, Participant) %>%
  mutate(Quartile = ntile(MeanParticipantRecallRate, 4))
a4 <- a4 %>% left_join(qmap %>% select(Participant, Quartile), by = "Participant")
write_csv(a4, file.path(results_dir, "a4_a5_participant_level.csv"))
quart <- a4 %>% group_by(measure, Quartile) %>% summarise(
  n = n(), mean_t = mean(t), sd_t = sd(t),
  ci95_low = mean(t) - qt(0.975, n() - 1) * sd(t) / sqrt(n()),
  ci95_high = mean(t) + qt(0.975, n() - 1) * sd(t) / sqrt(n()),
  recall_rate_min = min(MeanParticipantRecallRate), recall_rate_max = max(MeanParticipantRecallRate),
  .groups = "drop")
out$A4 <- lapply(split(quart, quart$measure), function(q) {
  fit_q <- lm(mean_t ~ Quartile, data = q)
  fit_p <- lm(t ~ Quartile, data = a4[a4$measure == q$measure[1], ])
  list(quartiles = q,
       best_fit_line = list(slope = unname(coef(fit_q)[2]), intercept = unname(coef(fit_q)[1]),
                            method = "OLS of the four quartile means of participant t on quartile index (1-4); this is the line drawn in Figure 3"),
       participant_level_slope = list(slope = unname(coef(fit_p)[2]), se = summary(fit_p)$coefficients[2, 2],
                                      method = "OLS of participant t on quartile index (1-4), all participants"))
})

# ---- Figure 2 grid: group-level model per ROI x frequency, then participant-level t ----
if (!skip_fig2) {
  cat("Reading", power_csv, "for Figure 2 ...\n")
  roi_re <- "^(LAI|RAI|LAS|RAS|LPS|RPS|LPI|RPI)_"
  df <- read_csv(power_csv, col_select = c(Subject, List_Number, Serial_Position, Recalled, matches(roi_re)),
                 col_types = cols(Subject = "c", Recalled = "l", .default = "d"), progress = FALSE) %>%
    transmute(Participant = sub("_ltpFR2$", "", Subject), ListNumber = List_Number + 1,
              SerialPosition = Serial_Position + 1, Recalled = as.numeric(Recalled), across(matches(roi_re))) %>%
    mutate(Session = NA) %>% prep()
  cols <- grep(roi_re, names(df), value = TRUE)
  cache_dir <- file.path(results_dir, "cache_fig2"); dir.create(cache_dir, showWarnings = FALSE)
  stamp <- power_stamp
  one_cell <- function(col) {
    f <- file.path(cache_dir, paste0(col, ".rds"))
    if (file.exists(f)) { r <- readRDS(f); if (identical(r$stamp, stamp)) return(r$row) }
    d <- df[!is.na(df[[col]]), c("Participant", "ListNumber", "SerialPosition", "Recalled", col)]
    m <- fit_logged(as.formula(paste0("`", col, "` ~ ", BASE_RHS)), d, REML = TRUE)
    cs <- coef_stats(m$fit, "Recalled")
    d$adj <- adjusted_power(m$fit, d, col)
    pp <- d %>% group_by(Participant) %>%
      summarise(diff = mean(adj[Recalled == 1]) - mean(adj[Recalled == 0]), .groups = "drop")
    tt <- t.test(pp$diff, mu = 0)
    row <- data.frame(column = col, roi = sub("_.*$", "", col), freq = as.numeric(sub("^[A-Z]+_", "", col)),
                      t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
                      mean_diff = mean(pp$diff), n_participants = nrow(pp),
                      model_beta = cs$beta, model_se = cs$se, model_F = cs$F, model_df_den = cs$df_den,
                      model_p = cs$p, singular = m$diagnostics$singular,
                      n_warnings = length(m$diagnostics$warnings))
    saveRDS(list(stamp = stamp, row = row), f)
    row
  }
  cells <- bind_rows(mclapply(cols, one_cell, mc.cores = n_cores, mc.preschedule = FALSE)) %>%
    mutate(p_fdr = p.adjust(p, "BH"), model_p_fdr = p.adjust(model_p, "BH"), fdr_family = paste0("figure2_cells (", n(), ")"))
  write_csv(cells %>% arrange(roi, freq), file.path(results_dir, "figure2_cells.csv"))
  out$figure2 <- list(n_cells = nrow(cells), t_min = min(cells$t), t_max = max(cells$t),
                      n_singular = sum(cells$singular), n_with_warnings = sum(cells$n_warnings > 0))
}

write_json(out, file.path(results_dir, "stats_r.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null", na = "null")
cat("Wrote", file.path(results_dir, "stats_r.json"), "\n")
