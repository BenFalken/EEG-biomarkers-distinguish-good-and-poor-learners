# ==============================================================================
# CONSOLIDATED ROI × FREQUENCY REGIONS — SME
# ==============================================================================

# ---- 1. Define the three consolidated regions ----
consolidated_regions <- list(
  Theta_LAI_RAI = list(rois = c("LAI", "RAI"), freq_range = c(3, 5)),
  Alpha_LPS_RPS = list(rois = c("LPS", "RPS"), freq_range = c(10, 12)),
  Gamma_LPS_RPS = list(rois = c("LPS", "RPS"), freq_range = c(40, 128))
)

# ---- 2. Helper: find which existing Band columns fall inside a region ----
get_matching_bands <- function(rois, freq_range, tol = 1e-6) {
  band_info <- data.frame(
    Band = BANDS,
    ROI  = sub("_[0-9.]+$", "", BANDS),
    Freq = as.numeric(sub("^[A-Z]+_", "", BANDS))
  )

  band_info %>%
    filter(
      ROI %in% rois,
      Freq >= (freq_range[1] - tol),
      Freq <= (freq_range[2] + tol)
    ) %>%
    pull(Band)
}

# ---- 3. Build consolidated power variables (row-wise mean across matched columns) ----
for (region_name in names(consolidated_regions)) {
  info <- consolidated_regions[[region_name]]
  matched_bands <- get_matching_bands(info$rois, info$freq_range)

  cat(sprintf("\n%s: averaging %d columns\n  %s\n",
              region_name, length(matched_bands), paste(matched_bands, collapse = ", ")))

  if (length(matched_bands) == 0) {
    warning(sprintf("No matching bands found for %s — check freq_range against FREQ_ORDER.", region_name))
    next
  }

  df[[region_name]] <- rowMeans(df[, matched_bands, drop = FALSE], na.rm = TRUE)
}

# ---- 4. Fit models + adjusted t-stats for each consolidated region ----
region_results_list   <- list()
region_adj_tstat_list <- list()

for (region_name in names(consolidated_regions)) {

  cat(sprintf("\nFitting consolidated region: %s\n", region_name))

  m_reml <- tryCatch(
    fit_base_model(df, region_name, REML = TRUE),
    error = function(e) {
      cat(sprintf("  ERROR fitting %s: %s\n", region_name, conditionMessage(e)))
      NULL
    }
  )

  if (!is.null(m_reml)) {
    region_results_list[[region_name]]   <- extract_grouplevel_stats(m_reml, region_name)
    region_adj_tstat_list[[region_name]] <- compute_adjusted_tstat(df, region_name, m_reml)
    rm(m_reml)
  } else {
    region_results_list[[region_name]] <- data.frame(
      Band = region_name, Estimate = NA, SE = NA, t = NA,
      F = NA, NumDF = NA, DenDF = NA, p = NA
    )
    region_adj_tstat_list[[region_name]] <- data.frame(
      Band = region_name, t_adj = NA, df_adj = NA,
      p_adj = NA, mean_diff = NA, SE_adj = NA, n_subjects = NA
    )
  }
}

# ---- 5. Format & display ----
region_results <- bind_rows(region_results_list) %>%
  mutate(
    Estimate = round(Estimate, 4),
    SE       = round(SE, 4),
    t        = round(t, 3),
    F        = round(F, 3),
    NumDF    = as.integer(NumDF),
    DenDF    = round(DenDF, 1),
    p_fmt    = case_when(p < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p))
  )

region_adj_tstat <- bind_rows(region_adj_tstat_list) %>%
  mutate(
    t_adj     = round(t_adj, 3),
    mean_diff = round(mean_diff, 4),
    SE_adj    = round(SE_adj, 4),
    p_fmt_adj = case_when(p_adj < 0.001 ~ "<0.001", TRUE ~ sprintf("%.3f", p_adj))
  )

cat("\n=== CONSOLIDATED REGION SME (model-based) ===\n")
print(region_results, row.names = FALSE)

cat("\n=== CONSOLIDATED REGION ADJUSTED T-STATISTICS ===\n")
print(region_adj_tstat, row.names = FALSE)

# ---- 6. Export ----
write_json(region_results %>% mutate(Band = as.character(Band), p = as.numeric(p)),
           "./R_output/sme_consolidated_results.json", pretty = TRUE)
write_json(region_adj_tstat,
           "./R_output/sme_consolidated_adj_tstat.json", pretty = TRUE)