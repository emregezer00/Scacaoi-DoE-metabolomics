# =============================================================================
# Volcano analysis: most active vs least active extracts (RPMI 8226 growth
# inhibition). One value per compound: dominant polarity, anchor feature
# (target compounds: largest feature within 0.1 min of the pure-compound RT;
# others: largest feature), summed with split pieces of the same ion
# (|dm/z| <= 0.01, |dRT| <= 0.15 min). Half-minimum imputation, log2, limma,
# BH; significant if |log2FC| >= 1 and q < 0.05.
# Groups: the 8 most active and the 8 least active extracts with LC-MS data.
# Input : data/processed/node_table_with_optimization_areas.csv,
#         data/activity/261211_activity_and_factors_from_dxpx.csv
# Output: results/Volcano/
# =============================================================================

suppressMessages({library(tidyverse); library(limma)})

data <- read.csv("data/processed/node_table_with_optimization_areas.csv", check.names = FALSE, stringsAsFactors = FALSE)
act  <- read.csv("data/activity/261211_activity_and_factors_from_dxpx.csv", stringsAsFactors = FALSE)

# ---- Compound names ---------------------------------------------------------
data$compound_name <- data$compound_name %>%
  gsub("(?i)^\\s*Spectral\\s+Match\\s+to\\s+", "", ., perl = TRUE) %>%
  gsub("^\\s*Massbank(EU)?:[A-Z]+\\d+\\s*", "", ., perl = TRUE) %>%
  gsub("(?i)\\s*from\\s+NIST14\\s*$", "", ., perl = TRUE) %>%
  gsub("\\s*CollisionEnergy:\\d+\\s*$", "", ., perl = TRUE) %>% trimws()
syn <- c("Linoleic acid|(9Z,12Z)-octadeca-9,12-dienoic acid" = "Linoleic acid",
         "NCGC00381071-01!1,12-dihydroxy-1,6,12,17,23,28-hexazacyclotritriacontane-2,5,13,16,24,27-hexone" = "Dehydroxynocardamine",
         "13-Keto-9Z,11E-octadecadienoic acid" = "13-KODE")
for (o in names(syn)) data$compound_name[data$compound_name == o] <- syn[o]
data$is_suspect <- grepl("^suspect", data$compound_name, ignore.case = TRUE)
data$RT  <- as.numeric(data$row.retention.time)
data$mz  <- as.numeric(data$row.m.z)
data$pol <- tolower(data$ionization_mode)

# ---- Groups -----------------------------------------------------------------
ms_cols <- grep("^opt\\.\\d+$", names(data), value = TRUE)
act$r1n <- suppressWarnings(as.numeric(act$r1))
act <- act %>% filter(paste0("opt.", opt) %in% ms_cols, !is.na(r1n))
n_group  <- 8
active   <- paste0("opt.", act$opt[order(-act$r1n)][1:n_group])
inactive <- paste0("opt.", act$opt[order(act$r1n)][1:n_group])
samples <- c(inactive, active)
cat("Active:", active, "\nInactive:", inactive, "\n")

# ---- One value per compound -------------------------------------------------
target_rts <- c("K41-A" = 5.24, "C5,6-di-O-demethyl K41-A" = 3.47,
  "C5-O-demethyl, C27-O-olivose K41-A" = 2.67, "C5-O-demethyl, C27-O-deglycoside K41-A" = 1.75,
  "C5-O-demethyl K41-A" = 4.05, "C29-O-methyl, C27-O-deglycoside K41-A" = 4.0,
  "C29-O-methyl K41-A" = 6.2, "C27-O-olivose K41-A" = 3.78, "C27-O-deglycosyl K41-A" = 3.0,
  "C15-demethoxy K41-A" = 5.12, "Arenaric acid" = 3.76,
  "6-hydroxy-6-methyloctanoic acid" = 0.39, "C6-O-demethyl K41-B" = 5.1)
data$tot_all <- rowSums(data[, ms_cols], na.rm = TRUE)

collapse_one <- function(g) {
  pol_tot <- tapply(g$tot_all, g$pol, sum)
  dom <- names(which.max(pol_tot)); gp <- g[g$pol == dom, ]
  nm <- g$compound_name[1]
  if (nm %in% names(target_rts)) {
    cand <- gp[abs(gp$RT - target_rts[nm]) <= 0.1, ]
    if (nrow(cand) == 0) cand <- gp[which.min(abs(gp$RT - target_rts[nm])), ]
  } else cand <- gp
  a <- cand[which.max(cand$tot_all), ]
  keep <- gp[abs(gp$mz - a$mz) <= 0.01 & abs(gp$RT - a$RT) <= 0.15, ]
  tibble(compound_name = nm, is_suspect = any(g$is_suspect), polarity = dom,
         anchor = a$shared.name, anchor_RT = round(a$RT, 3), anchor_mz = round(a$mz, 4),
         n_pieces = nrow(keep), pieces = paste(keep$shared.name, collapse = ";"),
         share_of_compound_area = round(sum(keep$tot_all) / sum(g$tot_all), 3),
         !!!as.list(colSums(keep[, samples, drop = FALSE], na.rm = TRUE)))
}
coll <- data %>% group_split(compound_name) %>% map_dfr(collapse_one)

# ---- limma ------------------------------------------------------------------
mat <- as.matrix(coll[, samples]); rownames(mat) <- coll$compound_name
mat[mat <= 0] <- NA
testable <- rowSums(!is.na(mat)) > 0
mat <- mat[testable, ]; coll <- coll[testable, ]
for (i in seq_len(nrow(mat))) mat[i, is.na(mat[i, ])] <- min(mat[i, ], na.rm = TRUE) / 2
mlog <- log2(mat)
grp <- factor(c(rep("Inactive", length(inactive)), rep("Active", length(active))),
              levels = c("Inactive", "Active"))
fit <- eBayes(contrasts.fit(lmFit(mlog, model.matrix(~ 0 + grp)), c(-1, 1)))
res <- topTable(fit, number = Inf, adjust.method = "BH", sort.by = "none") %>%
  as_tibble() %>% mutate(compound_name = rownames(mlog))
raw <- as.matrix(coll[, samples]) > 0
vol <- coll %>% select(-all_of(samples)) %>%
  mutate(n_detected_active = rowSums(raw[, active]), n_detected_inactive = rowSums(raw[, inactive])) %>%
  left_join(res %>% select(compound_name, log2FC = logFC, AveExpr, P.Value, adj.P.Val), by = "compound_name") %>%
  mutate(Regulation = case_when(log2FC >=  1 & adj.P.Val < 0.05 ~ "Up in active",
                                log2FC <= -1 & adj.P.Val < 0.05 ~ "Down in active",
                                TRUE ~ "Not significant"),
         only_one_group = n_detected_active == 0 | n_detected_inactive == 0,
         Reg_label = paste0(case_when(Regulation == "Up in active" ~ "Up-regulated",
                                      Regulation == "Down in active" ~ "Down-regulated",
                                      TRUE ~ "Not significant"),
                            ifelse(is_suspect, " (MSI level 3)", " (MSI level 1-2)"))) %>%
  arrange(adj.P.Val)

out <- "results/Volcano/"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(vol, paste0(out, "261211_volcano_8v8_results.csv"), row.names = FALSE)
cat("Compounds tested:", nrow(vol), "\n"); print(table(vol$Regulation, vol$is_suspect))
cat("Significant compounds absent in one group:", sum(vol$Regulation != "Not significant" & vol$only_one_group), "\n")

