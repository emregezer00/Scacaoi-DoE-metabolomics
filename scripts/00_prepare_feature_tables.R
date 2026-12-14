# =============================================================================
# Build the analysis tables from the MZmine feature tables (GNPS FBMN export).
# Positive- and negative-mode features are merged (IDs "positive-<row ID>",
# "negative-<row ID>", as in the molecular network), joined to the design
# matrices, and features never detected in a design are removed. The node
# table of the molecular network is joined to the peak areas of the
# optimization extracts (input of the volcano analysis).
# Input : data/quant_tables/, data/design/, data/node_tables/251025_node_table.csv
# Output: data/processed/
# =============================================================================

out_dir <- "data/processed"
dir.create(out_dir, showWarnings = FALSE)

# ---- Feature tables -----------------------------------------------------------
read_quant <- function(mode) {
  tag <- if (mode == "positive") "POS" else "NEG"
  q <- read.csv(sprintf("data/quant_tables/230420_S_cacaoi_%s_GNPS_quant.csv", tag),
                stringsAsFactors = FALSE)
  q$row.ID <- paste0(mode, "-", q$row.ID)
  names(q) <- sub(paste0("^X[0-9]{8}_LFX_EG_", tag, "_"), "", names(q))
  names(q) <- sub(".mzML.Peak.area$", "", names(q))
  q
}
pos <- read_quant("positive")
neg <- read_quant("negative")
info_cols <- names(pos)[1:13]

run_cols <- function(prefix) {
  cols <- grep(paste0("^", prefix, "\\.[0-9]+$"), names(pos), value = TRUE)
  cols[order(as.numeric(sub(".*\\.", "", cols)))]
}
merged <- function(prefix, cols = "row.ID") {
  runs <- run_cols(prefix)
  rbind(pos[, c(cols, runs)], neg[, c(cols, runs)])
}

# ---- Design matrices with feature areas ----------------------------------------
join_design <- function(design, areas) {
  m <- t(as.matrix(areas[, -1])); colnames(m) <- areas$row.ID
  m <- data.frame(Std = tolower(rownames(m)), m, check.names = FALSE)
  design$Std <- tolower(design$Std)
  x <- merge(design, m, by = "Std", all.x = TRUE, sort = FALSE)
  x <- x[match(design$Std, x$Std), ]
  detected <- sapply(x[, areas$row.ID], function(v) any(v != 0, na.rm = TRUE))
  x[, c(names(design), areas$row.ID[detected])]
}

opt_design <- read.csv("data/design/BB_optimization_design.csv", check.names = FALSE)
ind_design <- read.csv("data/design/BB_induction_design.csv", check.names = FALSE)
opt <- join_design(opt_design, merged("Opt"))
ind <- join_design(ind_design, merged("B"))
cat("Optimization:", nrow(opt), "runs,", ncol(opt) - ncol(opt_design), "features\n")
cat("Induction   :", nrow(ind), "runs,", ncol(ind) - ncol(ind_design), "features\n")
write.csv(opt, file.path(out_dir, "optimization_design_with_features.csv"), row.names = FALSE)
write.csv(ind, file.path(out_dir, "induction_design_with_features.csv"), row.names = FALSE)

# ---- Node table with peak areas of the optimization extracts ------------------
node <- read.csv("data/node_tables/251025_node_table.csv", check.names = FALSE, stringsAsFactors = FALSE)
areas <- merged("Opt", info_cols)
names(areas)[1] <- "shared name"
names(node)  <- tolower(names(node))
names(areas) <- tolower(names(areas))
node$compound_name[node$compound_name == "C5,6-di-O-demethyl  K41-A"] <- "C5,6-di-O-demethyl K41-A"
nodes_areas <- merge(node, areas, by = "shared name")
names(nodes_areas) <- make.names(names(nodes_areas), unique = TRUE)
write.csv(nodes_areas, file.path(out_dir, "node_table_with_optimization_areas.csv"), row.names = FALSE)
cat("Node table:", nrow(nodes_areas), "nodes with peak areas\n")
