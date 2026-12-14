# =============================================================================
# Write the significant factor effects into the molecular-network node
# tables and build the supplementary RSM tables (Tables S18-S19).
# Input : results/RSM_*/, data/node_tables/
# Output: results/Node_tables/
# =============================================================================

base_dir <- "."
rev_dir  <- file.path(base_dir, "results")
out_dir  <- file.path(rev_dir, "Node_tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

node_files <- c(
  network_2025 = file.path(base_dir, "data/node_tables/251025_node_table.csv"))

# ---- 1. Read revised results ------------------------------------------------
read_tab <- function(design, what) {
  f <- file.path(rev_dir, paste0("RSM_", design),
                 paste0("261206_LinSq_", what, "_FDR_", design, ".csv"))
  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(x) <- x[[1]]; x[[1]] <- NULL
  x
}
lin  <- list(optimization = read_tab("optimization", "linear_coef_table"),
             induction    = read_tab("induction",    "linear_coef_table"))
curv <- list(optimization = read_tab("optimization", "curvature_table"),
             induction    = read_tab("induction",    "curvature_table"))

# ---- 2. Direction labels (same wording as the original node table) -------------
label_rules <- list(
  Temperature = c(col = "Preferred_Temperature",            pos = "\u226530\u00b0", neg = "\u226430\u00b0"),
  Seawater    = c(col = "Preferred_Water_Type",             pos = "Seawater",       neg = "Distilled Water"),
  Glycerol    = c(col = "Preferred_Glycerol_Concentration", pos = "\u22651.5%",     neg = "\u22641.5%"),
  Peptone     = c(col = "Preferred_Peptone_Concentration",  pos = "\u22651.0%",     neg = "\u22641.0%"),
  CaCO3       = c(col = "Effect_of_CaCO3",  pos = "induction", neg = "suppression"),
  FeCl3       = c(col = "Effect_of_FeCl3",  pos = "induction", neg = "suppression"),
  MgCl2       = c(col = "Effect_of_MgCl2",  pos = "induction", neg = "suppression"),
  KNO3        = c(col = "Effect_of_KNO3",   pos = "induction", neg = "suppression"),
  Li2CO3      = c(col = "Effect_of_Li2CO3", pos = "induction", neg = "suppression"),
  DMSO        = c(col = "Effect_of_DMSO",   pos = "induction", neg = "suppression"))

direction_label <- function(factor, ids) {
  tab  <- if (factor %in% names(lin$optimization)) lin$optimization else lin$induction
  b    <- tab[match(ids, rownames(tab)), factor]
  rule <- label_rules[[factor]]
  ifelse(is.na(b), NA, ifelse(b > 0, rule["pos"], rule["neg"]))
}

# ---- 3. Replace the effect columns in each node table -----------------------
for (nm in names(node_files)) {
  nodes  <- read.csv(node_files[nm], check.names = FALSE, stringsAsFactors = FALSE,
                     encoding = "UTF-8")
  id_col <- intersect(c("shared.name", "shared name"), names(nodes))[1]
  ids    <- nodes[[id_col]]

  old_counts <- sapply(label_rules, function(r) sum(!is.na(nodes[[r["col"]]]) &
                                                      !(nodes[[r["col"]]] %in% c("", "NA"))))
  for (f in names(label_rules)) nodes[[label_rules[[f]]["col"]]] <- direction_label(f, ids)
  new_counts <- sapply(label_rules, function(r) sum(!is.na(nodes[[r["col"]]])))

  cat("\n", nm, ": nodes with a label, old -> new\n")
  print(data.frame(column = sapply(label_rules, `[`, "col"), old = old_counts, new = new_counts),
        row.names = FALSE)
  write.csv(nodes, file.path(out_dir, paste0("261206_node_table_", nm, "_revised_effects.csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
}

# ---- 4. Supplementary table: every modelled feature -------------------------
annot <- read.csv(node_files["network_2025"], check.names = FALSE, stringsAsFactors = FALSE,
                  encoding = "UTF-8")
annot <- annot[, intersect(c("shared name", "Compound_Name", "precursor.mass", "RTMean",
                             "GNPS_QC_npclassifier_pathway",
                             "GNPS_QC_npclassifier_superclass", "GNPS_QC_npclassifier_class"),
                           names(annot))]
names(annot)[1] <- "feature"
annot <- annot[!duplicated(annot$feature), ]

for (design in c("optimization", "induction")) {
  res <- read.csv(file.path(rev_dir, paste0("RSM_", design),
                            paste0("261206_LinSq_all_results_", design, ".csv")), check.names = FALSE)
  factors <- names(lin[[design]])
  supp <- res[, c("feature", "n_detected", "R2")]
  for (f in factors) {
    supp[[paste0(f, "_linear_coef")]] <- res[[paste0("coef_", f)]]
    supp[[paste0(f, "_linear_q")]]    <- res[[paste0("q_", f)]]
    supp[[paste0(f, "_direction")]]   <- direction_label(f, res$feature)
    supp[[paste0(f, "_square_q")]]    <- res[[paste0("qsq_", f)]]
    supp[[paste0(f, "_curvature")]]   <- curv[[design]][match(res$feature, rownames(curv[[design]])), f]
  }
  supp <- merge(annot, supp, by = "feature", all.y = TRUE)
  write.csv(supp, file.path(out_dir, paste0("261206_Supplementary_table_RSM_features_", design, ".csv")),
            row.names = FALSE, na = "", fileEncoding = "UTF-8")
  cat("Supplementary table", design, ":", nrow(supp), "features\n")
}
