# =============================================================================
# Factor-effect labels for every modelled feature, for import into the
# Cytoscape session of Fig. 5 (key column: shared name).
# Input : results/Node_tables/
# Output: results/Network/261208_network_labels_all_features_for_cytoscape.csv
# =============================================================================

# ---- Settings ---------------------------------------------------------------
base <- "."
rev_dir <- file.path(base, "results")
out_dir <- file.path(rev_dir, "Network")
dir.create(out_dir, showWarnings = FALSE)

# ---- Data -------------------------------------------------------------------
read <- function(f) read.csv(file.path(rev_dir, "Node_tables", f), check.names = FALSE,
                             stringsAsFactors = FALSE, encoding = "UTF-8", na.strings = c("", "NA"))
opt <- read("261206_Supplementary_table_RSM_features_optimization.csv")
ind <- read("261206_Supplementary_table_RSM_features_induction.csv")

# ---- Direction labels per feature -------------------------------------------
map <- c(Temperature = "Preferred_Temperature", Seawater = "Preferred_Water_Type",
         Glycerol = "Preferred_Glycerol_Concentration", Peptone = "Preferred_Peptone_Concentration",
         CaCO3 = "Effect_of_CaCO3", FeCl3 = "Effect_of_FeCl3", MgCl2 = "Effect_of_MgCl2",
         KNO3 = "Effect_of_KNO3", Li2CO3 = "Effect_of_Li2CO3", DMSO = "Effect_of_DMSO")

ids <- sort(union(opt$feature, ind$feature))
out <- data.frame(`shared name` = ids, check.names = FALSE, stringsAsFactors = FALSE)
for (f in names(map)) {
  src <- if (f %in% c("KNO3", "Li2CO3", "DMSO")) ind else opt
  out[[map[[f]]]] <- src[[paste0(f, "_direction")]][match(ids, src$feature)]
}

# ---- Check against the node table -------------------------------------------
nodes <- read("261206_node_table_network_2025_revised_effects.csv")
common <- intersect(nodes$`shared name`, ids)
for (col in map) {
  a <- nodes[[col]][match(common, nodes$`shared name`)]
  b <- out[[col]][match(common, out$`shared name`)]
  stopifnot(identical(is.na(a), is.na(b)), all(a == b, na.rm = TRUE))
}

# ---- Save -------------------------------------------------------------------
write.csv(out, file.path(out_dir, "261208_network_labels_all_features_for_cytoscape.csv"),
          row.names = FALSE, fileEncoding = "UTF-8", na = "")
cat("Features:", nrow(out), " with any label:", sum(rowSums(!is.na(out[, -1])) > 0),
    " checked against node table:", length(common), "\n")
