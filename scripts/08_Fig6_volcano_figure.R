# =============================================================================
# Fig. 6: volcano plot of the strict 8 vs 8 comparison.
# Input : results/Volcano/261211_volcano_8v8_results.csv
# Output: figures/261214_volcano_8v8_figure.png/.pdf, results/Volcano/
# =============================================================================

suppressMessages({library(tidyverse); library(ggrepel)})

# ---- Settings ---------------------------------------------------------------
dir <- "results/Volcano/"
dir.create("figures", showWarnings = FALSE)
out <- "figures/261214_volcano_8v8_figure"
font <- if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans"
v <- read.csv(paste0(dir, "261211_volcano_8v8_results.csv"), stringsAsFactors = FALSE)

# ---- Labels -----------------------------------------------------------------
short <- c(
  "betaine" = "Betaine", "K41-A" = "K-41A",
  "C5-O-demethyl, C27-O-olivose K41-A" = "C5-O-demethyl, C27-O-olivose K-41A",
  "C5-O-demethyl K41-A" = "C5-O-demethyl K-41A", "C15-demethoxy K41-A" = "C15-demethoxy K-41A",
  "C5,6-di-O-demethyl K41-A" = "C5,6-di-O-demethyl K-41A", "C27-O-olivose K41-A" = "C27-O-olivose K-41A",
  "C6-O-demethyl K41-B" = "C6-O-demethyl K-41B",
  "C5-O-demethyl, C27-O-deglycoside K41-A" = "C5-O-demethyl, C27-O-deglycosyl K-41A",
  "(9Z,12R)-12-Hydroxyoctadec-9-enoic acid|Ricinoleic acid|(Z,12R)-12-hydroxyoctadec-9-enoic acid" = "Ricinoleic acid",
  "9-Oxo-10E,12Z-octadecadienoic acid" = "9-KODE", "10-HYDROXYDECANOATE" = "10-Hydroxydecanoic acid",
  "\"1-(2,4-dihydroxy-5-methylphenyl)-2-(4-methylphenoxy)ethan-1-one CollisionEnergy:102040\"" =
    "1-(2,4-Dihydroxy-5-methylphenyl)-2-(4-methylphenoxy)ethanone",
  "Denatonium|N-Benzyl-2-[(2,6-dimethylphenyl)amino]-N,N-diethyl-2-oxoethanaminium" = "Denatonium*",
  "Tri-isobutyl phosphate|Triisobutyl phosphate|tris(2-methylpropyl) phosphate" = "Triisobutyl phosphate*",
  "Dioctyl sulfosuccinate" = "Dioctyl sulfosuccinate*",
  "NCGC00180673-03!1,12,23-trihydroxy-1,6,12,17,23,28-hexazacyclotritriacontane-2,5,13,16,24,27-hexone [IIN-based on: CCMSLIB00000846839]" =
    "Desferrioxamine E [M+Na]+",
  "epsilon-Decalactone|7-butyloxepan-2-one" = "epsilon-Decalactone")
v <- v %>% mutate(
  label = ifelse(compound_name %in% names(short), short[compound_name], compound_name),
  detection = ifelse(pmin(n_detected_active, n_detected_inactive) < 4,
                     "Detected in < 50% of one group", "Detected in >= 50% of both groups"),
  Reg = factor(Reg_label, levels = c("Up-regulated (MSI level 1-2)", "Up-regulated (MSI level 3)",
                                     "Down-regulated (MSI level 1-2)", "Down-regulated (MSI level 3)",
                                     "Not significant (MSI level 1-2)", "Not significant (MSI level 3)"),
               labels = c("Higher (MSI level 1–2)", "Higher (MSI level 3)",
                          "Lower (MSI level 1–2)", "Lower (MSI level 3)",
                          "Not significant (MSI level 1–2)", "Not significant (MSI level 3)")))
no_label <- c("Denatonium*", "Triisobutyl phosphate*", "Dioctyl sulfosuccinate*",
              "1-(2,4-Dihydroxy-5-methylphenyl)-2-(4-methylphenoxy)ethanone", "Ricinoleic acid",
              "12-Hydroxyoctadecanoic acid", "Elaidic acid", "10-Hydroxydecanoic acid",
              "epsilon-Decalactone", "Desferrioxamine E [M+Na]+")
lab <- v %>% filter(!is_suspect, Regulation != "Not significant", !label %in% no_label)
cols <- setNames(c("#d7191c", "#f4a6a6", "#2b5fd9", "#a9b9f0", "grey55", "grey82"), levels(v$Reg))
lab <- lab %>% mutate(nx = case_when(label %in% c("Ornithine-C18:0", "9-KODE", "K-41A",
                                                   "C5,6-di-O-demethyl K-41A") ~ -0.6,
                                     label %in% c("C5-O-demethyl, C27-O-deglycosyl K-41A") ~ -0.3,
                                     label %in% c("C27-O-olivose K-41A", "C6-O-demethyl K-41B",
                                                  "Arenaric acid", "13-KODE") ~ 0.6,
                                     TRUE ~ 0),
                      ny = case_when(label %in% c("Desferrioxamine E", "Dehydroxynocardamine") ~ -0.3,
                                     label == "C5-O-demethyl, C27-O-deglycosyl K-41A" ~ -0.35,
                                     TRUE ~ 0))
lab_all <- v %>% left_join(lab %>% select(compound_name, nx, ny), by = "compound_name") %>%
  mutate(lab_txt = ifelse(compound_name %in% lab$compound_name, label, ""),
         nx = coalesce(nx, 0), ny = coalesce(ny, 0))

# ---- Plot -------------------------------------------------------------------
p <- ggplot(v %>% arrange(desc(Reg)), aes(log2FC, -log10(adj.P.Val))) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4, colour = "grey30") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4, colour = "grey30") +
  geom_point(aes(colour = Reg), size = 2.4, alpha = 0.85) +
  scale_colour_manual(values = cols, drop = FALSE) +
  scale_x_continuous(labels = function(x) sub("-", "\u2212", x)) +
  geom_text_repel(data = lab_all, aes(label = lab_txt, colour = Reg), size = 3.6, family = font,
                  nudge_x = lab_all$nx, nudge_y = lab_all$ny, max.overlaps = Inf,
                  min.segment.length = 0, box.padding = 0.4, point.padding = 0.3, force = 3,
                  force_pull = 0.6, point.size = 2.4, max.iter = 20000,
                  segment.colour = "grey45", segment.size = 0.3, seed = 1, show.legend = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 3.2, alpha = 1))) +
  labs(x = expression(log[2]*" fold change (active/inactive)"),
       y = expression("\u2212"*log[10]*"(adjusted "*italic(p)*")"),
       colour = "Abundance in active extracts") +
  theme_bw(base_size = 15, base_family = font) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 13, colour = "black"),
        legend.text = element_text(size = 13), legend.title = element_text(size = 14),
        legend.key.height = unit(1.4, "lines"))

# ---- Save -------------------------------------------------------------------
ggsave(paste0(out, ".png"), p, width = 12, height = 7, dpi = 600)
ggsave(paste0(out, ".pdf"), p, width = 12, height = 7, device = cairo_pdf)
v$labelled <- v$label %in% lab$label & !v$is_suspect & v$Regulation != "Not significant"
v$label_removed_reason <- ifelse(!v$is_suspect & v$Regulation != "Not significant" & !v$labelled,
                                 "implausible as S. cacaoi metabolite / duplicate ion (label only)", "")
write.csv(v %>% select(-Reg), paste0(dir, "261214_volcano_8v8_all_compounds_with_label_status.csv"), row.names = FALSE)
write.csv(lab %>% select(label, compound_name, log2FC, adj.P.Val, n_detected_active, n_detected_inactive, detection, anchor, anchor_RT, polarity),
          paste0(dir, "261214_volcano_8v8_labelled_compounds.csv"), row.names = FALSE)
