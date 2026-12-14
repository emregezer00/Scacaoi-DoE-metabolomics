# =============================================================================
# Table S17: culture-factor effects on the isolated compounds (Fig. 3).
# Main peak per compound and ion: largest feature within 10 ppm (and within
# 0.1 min of the pure-compound RT, if known). Effects are read from the
# main RSM results; no new statistics.
# Input : data/quant_tables/, data/processed/, results/RSM_*/, results/Node_tables/
# Output: results/Isolated_compounds/
# =============================================================================

base_dir <- "."
rev_dir  <- file.path(base_dir, "results")
out_dir  <- file.path(rev_dir, "Isolated_compounds")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pos_file <- file.path(base_dir, "data/quant_tables/230420_S_cacaoi_POS_GNPS_quant.csv")
neg_file <- file.path(base_dir, "data/quant_tables/230420_S_cacaoi_NEG_GNPS_quant.csv")
opt_file <- file.path(base_dir, "data/processed/optimization_design_with_features.csv")
res_opt  <- file.path(rev_dir, "RSM_optimization/261206_LinSq_all_results_optimization.csv")
res_ind  <- file.path(rev_dir, "RSM_induction/261206_LinSq_all_results_induction.csv")
lab_opt  <- file.path(rev_dir, "Node_tables/261206_Supplementary_table_RSM_features_optimization.csv")
lab_ind  <- file.path(rev_dir, "Node_tables/261206_Supplementary_table_RSM_features_induction.csv")
ppm_tol  <- 10

# ---- 1. Isolated compounds (numbering as in manuscript Fig. 3) --------------
cmp <- read.csv(text = '
no,compound,mass,ion1,ion2,rt_target
1,"K-41A",946.5500,"[M+NH4]+","[M-H]-",
2,"C27-O-olivose K-41A",962.5450,"[M+NH4]+","[M-H]-",3.78
3,"C27-O-deglycosyl K-41A",818.4660,"[M+NH4]+","[M-H]-",
4,"C5-O-demethyl, C27-O-deglycosyl K-41A",804.4510,"[M+NH4]+","[M-H]-",
5,"C29-O-methyl K-41A",960.5660,"[M+NH4]+","[M-H]-",
6,"C5,6-di-O-demethyl K-41A",918.5190,"[M+NH4]+","[M-H]-",3.47
7,"C5-O-demethyl K-41A",932.5340,"[M+NH4]+","[M-H]-",
8,"C5-O-demethyl, C27-O-olivose K-41A",948.5290,"[M+NH4]+","[M-H]-",
9,"C15-demethoxy K-41A",916.5400,"[M+NH4]+","[M-H]-",
10,"Arenaric acid",800.4560,"[M+NH4]+","[M-H]-",3.75
11,"C29-O-methyl, C27-O-deglycosyl K-41A",832.4820,"[M+NH4]+","[M-H]-",
12,"C6-O-demethyl K-41B",1046.6000,"[M+NH4]+","[M-H]-",
13,"C6-O-demethyl K-41A",932.5340,"[M+NH4]+","[M-H]-",4.11
14,"6-Hydroxy-6-methyloctanoic acid",174.1260,"[M+NH4]+","[M-H]-",
15,"Desferrioxamine E",600.3480,"[M+H]+","[M-H]-",
16,"Cyclo(Trp-Thr)",287.1270,"[M+H]+","[M-H]-",not_found
', stringsAsFactors = FALSE, strip.white = TRUE, na.strings = "")

ion_def <- data.frame(ion = c("[M+NH4]+", "[M+H]+", "[M+Na]+", "[M-H]-"),
                      delta = c(18.03383, 1.00728, 22.98922, -1.00728),
                      prefix = c("positive", "positive", "positive", "negative"),
                      stringsAsFactors = FALSE)

# ---- 2. Data ----------------------------------------------------------------
q_pos <- read.csv(pos_file, check.names = FALSE)[, c("row ID", "row m/z", "row retention time")]
q_neg <- read.csv(neg_file, check.names = FALSE)[, c("row ID", "row m/z", "row retention time")]
opt   <- read.csv(opt_file, check.names = FALSE)
feat_cols <- grep("^(positive|negative)-", names(opt), value = TRUE)
opt_area  <- colSums(sapply(opt[, feat_cols], as.numeric), na.rm = TRUE)

ro <- read.csv(res_opt, check.names = FALSE); rownames(ro) <- ro$feature
ri <- read.csv(res_ind, check.names = FALSE); rownames(ri) <- ri$feature
lo <- read.csv(lab_opt, check.names = FALSE, encoding = "UTF-8"); rownames(lo) <- lo$feature
li <- read.csv(lab_ind, check.names = FALSE, encoding = "UTF-8"); rownames(li) <- li$feature

opt_factors <- c("Temperature", "Seawater", "Glycerol", "Peptone", "CaCO3", "FeCl3", "MgCl2")
ind_factors <- c("KNO3", "Li2CO3", "DMSO")

# ---- 3. Main peak per compound and ion --------------------------------------
pick_main <- function(mass, ion, rt_target = NA) {
  k   <- match(ion, ion_def$ion)
  q   <- if (ion_def$prefix[k] == "positive") q_pos else q_neg
  mz  <- mass + ion_def$delta[k]
  hit <- q[abs(q[["row m/z"]] - mz) / mz * 1e6 <= ppm_tol, ]
  if (nrow(hit) == 0) return(NULL)
  hit$feature <- paste0(ion_def$prefix[k], "-", hit[["row ID"]])
  hit$area    <- opt_area[hit$feature]
  hit <- hit[!is.na(hit$area) & hit$area > 0 & hit$feature %in% ro$feature, ]
  if (nrow(hit) == 0) return(NULL)
  hit <- hit[order(-hit$area), ]
  total <- sum(hit$area)
  if (!is.na(rt_target)) {
    hit <- hit[abs(hit[["row retention time"]] - rt_target) <= 0.1, ]
    if (nrow(hit) == 0) return(NULL)
  }
  other <- hit[abs(hit[["row retention time"]] - hit[["row retention time"]][1]) > 0.2, ]
  data.frame(feature = hit$feature[1], mz = round(hit[["row m/z"]][1], 4),
             rt = round(hit[["row retention time"]][1], 2),
             area_share = round(hit$area[1] / total, 2),
             largest_other_peak = if (nrow(other)) sprintf("%.2f min (%.0f%%)",
               other[["row retention time"]][1], 100 * other$area[1] / total) else "")
}

# ---- 4. Long table: one row per compound x ion x factor ---------------------
long <- list()
for (i in seq_len(nrow(cmp))) for (ion in c(cmp$ion1[i], cmp$ion2[i])) {
  if (cmp$rt_target[i] %in% "not_found") next
  m <- pick_main(cmp$mass[i], ion, suppressWarnings(as.numeric(cmp$rt_target[i])))
  if (is.null(m)) next
  for (f in c(opt_factors, ind_factors)) {
    is_opt <- f %in% opt_factors
    res <- if (is_opt) ro else ri; lab <- if (is_opt) lo else li
    if (!m$feature %in% res$feature) {
      long[[length(long) + 1]] <- data.frame(cmp[i, c("no", "compound")], ion = ion, m,
        design = ifelse(is_opt, "optimisation BBD", "induction BBD"), factor = f,
        n_detected = NA, R2 = NA, linear_coef = NA, linear_q = NA, square_coef = NA, square_q = NA,
        direction = "not modelled", curvature = "")
      next
    }
    r <- res[m$feature, ]
    long[[length(long) + 1]] <- data.frame(cmp[i, c("no", "compound")], ion = ion, m,
      design = ifelse(is_opt, "optimisation BBD", "induction BBD"), factor = f,
      n_detected = r$n_detected, R2 = round(r$R2, 2),
      linear_coef = signif(r[[paste0("coef_", f)]], 3), linear_q = signif(r[[paste0("q_", f)]], 3),
      square_coef = signif(r[[paste0("coefsq_", f)]], 3), square_q = signif(r[[paste0("qsq_", f)]], 3),
      direction = ifelse(is.na(lab[m$feature, paste0(f, "_direction")]), "", lab[m$feature, paste0(f, "_direction")]),
      curvature = ifelse(is.na(lab[m$feature, paste0(f, "_curvature")]), "", lab[m$feature, paste0(f, "_curvature")]))
  }
}
long <- do.call(rbind, long)
write.csv(long, file.path(out_dir, "261212_isolated_compounds_factor_effects_long.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# ---- 5. Compact table: symbols, both ion polarities combined ----------------
sym <- function(d) {
  s <- character(0)
  if (!is.na(d$linear_q) && d$linear_q < 0.05) s <- c(s, ifelse(d$linear_coef > 0, "\u2191", "\u2193"))
  s <- c(s, switch(d$curvature, "highest at middle level" = "\u2229",
                   "lowest at middle level" = "\u222A", "curved, monotonic" = "c", NULL))
  s
}
show_factors <- c("Temperature", "Seawater", "Glycerol", "Peptone", "FeCl3", "KNO3")
wide <- list()
for (i in seq_len(nrow(cmp))) {
  d <- long[long$no == cmp$no[i], ]
  row <- data.frame(no = cmp$no[i], compound = cmp$compound[i])
  for (j in 1:2) {
    ion <- c(cmp$ion1[i], cmp$ion2[i])[j]
    dk  <- d[d$ion == ion, ][1, ]
    row[[paste0("ion", j, "_mz_rt")]] <- if (identical(cmp$rt_target[i], "not_found")) "not found at the RT of the pure compound" else
      if (is.na(dk$feature)) paste(ion, "n.d.") else sprintf("%s %.4f, %.2f min", ion, dk$mz, dk$rt)
    row[[paste0("ion", j, "_feature")]] <- ifelse(is.na(dk$feature), "", dk$feature)
  }
  row$detected_runs_opt <- paste(unique(d$n_detected[d$design == "optimisation BBD"]), collapse = "/")
  row$detected_runs_ind <- paste(ifelse(is.na(x <- unique(d$n_detected[d$design == "induction BBD"])), "n.m.", x), collapse = "/")
  for (f in show_factors) {
    df <- d[d$factor == f & d$direction != "not modelled", ]
    if (nrow(d) == 0) { row[[f]] <- ""; next }
    if (nrow(df) == 0) { row[[f]] <- "n.m."; next }
    by_ion <- lapply(split(df, df$ion), sym)
    all_s  <- unique(unlist(by_ion))
    n_ions <- length(by_ion)
    cell <- sapply(all_s, function(s) {
      n_with <- sum(sapply(by_ion, function(v) s %in% v))
      if (n_ions > 1 && n_with < n_ions) paste0("(", s, ")") else s })
    row[[f]] <- if (length(cell)) paste(cell, collapse = " ") else "\u2013"
  }
  wide[[length(wide) + 1]] <- row
}
wide <- do.call(rbind, wide)
write.csv(wide, file.path(out_dir, "261212_isolated_compounds_factor_effects_table.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

null_check <- long[long$factor %in% c("CaCO3", "MgCl2", "Li2CO3", "DMSO") &
                   ((!is.na(long$linear_q) & long$linear_q < 0.05) |
                    (!is.na(long$square_q) & long$square_q < 0.05)), ]
print(null_check[, c("compound", "ion", "factor", "linear_q", "square_q", "curvature")])
print(wide)
