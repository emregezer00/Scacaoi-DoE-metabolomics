# =============================================================================
# RSM screening of LC-MS features in both Box-Behnken designs
# (optimization: 7 culture factors; chemical induction: KNO3, Li2CO3, DMSO)
# Non-detects -> half of the feature minimum, log; features detected in at
# least half of the runs of one factor level; linear + squared terms per
# coded factor; Benjamini-Hochberg FDR per factor and term (q < 0.05).
# Input : data/processed/ (from script 00)
# Output: results/RSM_optimization/, results/RSM_induction/
# =============================================================================

# ---- 1. Settings ------------------------------------------------------------
base_dir  <- "."
out_root  <- file.path(base_dir, "results")
fdr_level <- 0.05

designs <- list(
  optimization = list(
    input = file.path(base_dir, "data/processed/optimization_design_with_features.csv"),
    coding = data.frame(
      factor = c("Temperature", "Seawater", "Glycerol", "Peptone", "CaCO3", "FeCl3", "MgCl2"),
      centre = c(30,            50,         1.5,        1.0,       0.10,    0.05,    0.05),
      step   = c(5,             50,         0.75,       0.5,       0.10,    0.05,    0.05)),
    other_cols   = c("Std", "Run", "Activity", "Extract_quantity", "Biomass",
                     "Desferrioxamine_E_manuel.1"),
    min_detected = 6,
    out_dir      = file.path(out_root, "RSM_optimization")
  ),
  induction = list(
    input = file.path(base_dir, "data/processed/induction_design_with_features.csv"),
    coding = data.frame(
      factor = c("KNO3", "Li2CO3", "DMSO"),
      centre = c(0.2,    0.02,     1),
      step   = c(0.2,    0.02,     1)),
    other_cols   = "Std",
    min_detected = 2,
    out_dir      = file.path(out_root, "RSM_induction")
  )
)

# ---- 2. Helper functions ----------------------------------------------------
half_min_log <- function(x) {
  x[x <= 0] <- min(x[x > 0]) / 2
  log(x)
}

fit_lin_sq <- function(y, design_data, factors) {
  sq  <- paste0("I(", factors, "^2)")
  d   <- cbind(y = y, design_data[, factors])
  fit <- lm(as.formula(paste("y ~", paste(c(factors, sq), collapse = " + "))), data = d)
  s   <- summary(fit)
  ct  <- coef(s)
  c(setNames(ct[factors, "Estimate"], paste0("coef_", factors)),
    setNames(ct[factors, "Pr(>|t|)"], paste0("p_",    factors)),
    setNames(ct[sq,      "Estimate"], paste0("coefsq_", factors)),
    setNames(ct[sq,      "Pr(>|t|)"], paste0("psq_",    factors)),
    R2 = s$r.squared, adj_R2 = s$adj.r.squared)
}

curvature_label <- function(b_lin, b_sq) {
  ifelse(b_sq < -abs(b_lin), "highest at middle level",
  ifelse(b_sq >  abs(b_lin), "lowest at middle level", "curved, monotonic"))
}

# ---- 3. Full analysis for one design ----------------------------------------
run_screening <- function(cfg, name) {
  cat("\n==========", name, "design ==========\n")
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  factors <- cfg$coding$factor

  dat <- read.csv(cfg$input, stringsAsFactors = FALSE, check.names = FALSE)
  features <- setdiff(names(dat), c(cfg$other_cols, factors))

  dat <- dat[complete.cases(dat[, features]), ]
  cat("Runs with LC-MS data:", nrow(dat), "\n")

  for (i in seq_len(nrow(cfg$coding))) {
    f <- cfg$coding$factor[i]
    dat[[f]] <- (as.numeric(dat[[f]]) - cfg$coding$centre[i]) / cfg$coding$step[i]
  }
  stopifnot(all(round(as.matrix(dat[, factors]), 6) %in% c(-1, 0, 1)))

  n_detected    <- colSums(dat[, features] > 0)
  features_kept <- features[n_detected >= cfg$min_detected]
  cat("Features:", length(features), "| detected in >=", cfg$min_detected,
      "runs:", length(features_kept), "\n")

  Y <- as.data.frame(lapply(dat[, features_kept], half_min_log), check.names = FALSE)
  res <- t(sapply(Y, fit_lin_sq, design_data = dat, factors = factors))
  res <- data.frame(feature = features_kept, n_detected = n_detected[features_kept],
                    res, check.names = FALSE, row.names = NULL)

  for (f in factors) {
    res[[paste0("q_", f)]]   <- p.adjust(res[[paste0("p_", f)]],   method = "BH")
    res[[paste0("qsq_", f)]] <- p.adjust(res[[paste0("psq_", f)]], method = "BH")
  }

  curv_table <- sapply(factors, function(f)
    ifelse(res[[paste0("qsq_", f)]] < fdr_level,
           curvature_label(res[[paste0("coef_", f)]], res[[paste0("coefsq_", f)]]), NA))
  curv_table <- matrix(curv_table, ncol = length(factors), dimnames = list(res$feature, factors))
  curv_table <- curv_table[rowSums(!is.na(curv_table)) > 0, , drop = FALSE]

  coef_table <- sapply(factors, function(f)
    ifelse(res[[paste0("q_", f)]] < fdr_level, res[[paste0("coef_", f)]], NA))
  coef_table <- matrix(coef_table, ncol = length(factors),
                       dimnames = list(res$feature, factors))
  coef_table <- coef_table[rowSums(!is.na(coef_table)) > 0, , drop = FALSE]

  n_curv <- function(lab) sapply(factors, function(f) sum(curv_table[, f] == lab, na.rm = TRUE))
  summary_tab <- data.frame(
    Factor                 = factors,
    Induced                = colSums(coef_table > 0, na.rm = TRUE),
    Suppressed             = colSums(coef_table < 0, na.rm = TRUE),
    Curved_highest_middle  = n_curv("highest at middle level"),
    Curved_lowest_middle   = n_curv("lowest at middle level"),
    Curved_monotonic       = n_curv("curved, monotonic"),
    row.names = NULL)
  print(summary_tab)
  n_any <- length(union(rownames(coef_table), rownames(curv_table)))
  cat("Features with >=1 significant linear or square term (FDR <", fdr_level, "):",
      n_any, "of", length(features_kept), "\n")

  write.csv(res,         file.path(cfg$out_dir, paste0("261206_LinSq_all_results_", name, ".csv")), row.names = FALSE)
  write.csv(coef_table,  file.path(cfg$out_dir, paste0("261206_LinSq_linear_coef_table_FDR_", name, ".csv")))
  write.csv(curv_table,  file.path(cfg$out_dir, paste0("261206_LinSq_curvature_table_FDR_", name, ".csv")))
  write.csv(summary_tab, file.path(cfg$out_dir, paste0("261206_LinSq_effects_summary_", name, ".csv")), row.names = FALSE)
  invisible(res)
}

# ---- 4. Run both designs ----------------------------------------------------
results <- Map(run_screening, designs, names(designs))
