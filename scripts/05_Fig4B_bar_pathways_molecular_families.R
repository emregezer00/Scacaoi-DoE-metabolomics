# =============================================================================
# Fig. 4B: molecular families induced or suppressed by each culture factor,
# stacked by NPClassifier pathway. A family is altered if at least one of
# its features is significant; its direction is the sign of the sum of its
# feature labels (ties count 0.5 in each direction).
# Input : results/Node_tables/261206_node_table_network_2025_revised_effects.csv
# Output: figures/ (PNG, values CSV)
# =============================================================================

# ---- Settings ---------------------------------------------------------------
dir.create("figures", showWarnings = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

# ---- Data -------------------------------------------------------------------
merged_node_table <- read.csv("results/Node_tables/261206_node_table_network_2025_revised_effects.csv", encoding = "UTF-8")

merged_node_table$GNPS_QC_npclassifier_pathway[merged_node_table$GNPS_QC_npclassifier_pathway == ""] <- NA
merged_node_table$GNPS_QC_npclassifier_pathway <- sub("\\|.*", "", merged_node_table$GNPS_QC_npclassifier_pathway)
merged_node_table <- merged_node_table[!duplicated(merged_node_table$shared.name), ]
merged_node_table$Family <- ifelse(is.na(merged_node_table$componentindex) | merged_node_table$componentindex == -1,
                                   paste0("single_", merged_node_table$shared.name),
                                   paste0("family_", merged_node_table$componentindex))

color_palette <- c(
  "Fatty acids" = "#6a3d9a",
  "Polyketides" = "#1f78b4",
  "Amino acids and Peptides" = "#ffed6f",
  "Carbohydrates" = "#33a02c",
  "Shikimates and Phenylpropanoids" = "#fb9a99",
  "Alkaloids" = "#e31a1c",
  "Terpenoids" = "#e39c42"
)

effect_factors <- c(
  "Preferred_Temperature",
  "Preferred_Glycerol_Concentration",
  "Preferred_Peptone_Concentration",
  "Preferred_Water_Type",
  "Effect_of_CaCO3",
  "Effect_of_FeCl3",
  "Effect_of_MgCl2",
  "Effect_of_KNO3",
  "Effect_of_Li2CO3",
  "Effect_of_DMSO"
)

# ---- Altered families per factor and pathway --------------------------------
no_pathway <- "No pathway prediction"
node_effects <- data.frame()
for (effect_factor in effect_factors) {
  rows <- merged_node_table %>%
    filter(
      !is.na(.data[[effect_factor]])
    ) %>%
    transmute(
      Factor  = effect_factor,
      Effect  = as.character(.data[[effect_factor]]),
      Pathway = coalesce(GNPS_QC_npclassifier_pathway, no_pathway),
      Family  = Family
    )
  node_effects <- bind_rows(node_effects, rows)
}

node_effects <- node_effects %>%
  mutate(Effect = case_when(
    Factor == "Preferred_Temperature" & str_detect(Effect, "≥30°") ~ "Induction",
    Factor == "Preferred_Temperature" & str_detect(Effect, "≤30°") ~ "Suppression",
    Factor == "Preferred_Glycerol_Concentration" & str_detect(Effect, "≥1.5%") ~ "Induction",
    Factor == "Preferred_Glycerol_Concentration" & str_detect(Effect, "≤1.5%") ~ "Suppression",
    Factor == "Preferred_Peptone_Concentration" & str_detect(Effect, "≥1.0%") ~ "Induction",
    Factor == "Preferred_Peptone_Concentration" & str_detect(Effect, "≤1.0%") ~ "Suppression",
    Factor == "Preferred_Water_Type" & Effect == "Seawater" ~ "Induction",
    Factor == "Preferred_Water_Type" & Effect == "Distilled Water" ~ "Suppression",
    grepl("Induction", Effect, ignore.case = TRUE) ~ "Induction",
    grepl("Suppression", Effect, ignore.case = TRUE) ~ "Suppression",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(Effect))

node_effects <- node_effects %>%
  group_by(Factor, Family) %>%
  filter(!(Pathway == no_pathway & any(Pathway != no_pathway))) %>%
  ungroup()

family_effects <- node_effects %>%
  group_by(Factor, Pathway, Family) %>%
  summarise(direction  = sign(sum(ifelse(Effect == "Induction", 1, -1))),
            n_features = n(), .groups = "drop")
cat("Families with features in both directions (counted 0.5 each way):", sum(family_effects$direction == 0), "\n")

all_counts <- family_effects %>%
  group_by(Factor, Pathway) %>%
  summarise(Induction   = sum(direction > 0) + sum(direction == 0) / 2,
            Suppression = sum(direction < 0) + sum(direction == 0) / 2,
            .groups = "drop") %>%
  pivot_longer(c(Induction, Suppression), names_to = "Effect", values_to = "Count") %>%
  filter(Count > 0)

feature_counts <- node_effects %>% count(Factor, Pathway, Effect, name = "Features")
write.csv(full_join(feature_counts, all_counts %>% rename(Families = Count),
                    by = c("Factor", "Pathway", "Effect")) %>%
            mutate(across(c(Features, Families), ~ coalesce(as.numeric(.x), 0))) %>%
            arrange(Factor, Effect, Pathway),
          "figures/261214_bar_graphs_pathway_GNPS_classifier_molecular_families_values.csv",
          row.names = FALSE)

print(all_counts %>% group_by(Factor, Effect) %>%
        summarise(all_families = sum(Count), with_pathway = sum(Count[Pathway != no_pathway]), .groups = "drop"))
all_counts <- all_counts %>% filter(Pathway != no_pathway)

all_counts <- all_counts %>%
  mutate(Count_signed = ifelse(Effect == "Induction", Count, -Count))

# ---- Plot -------------------------------------------------------------------
factor_labels <- c(
  "Preferred_Temperature" = "High Temperature",
  "Preferred_Glycerol_Concentration" = "High Glycerol Concentration",
  "Preferred_Peptone_Concentration" = "High Peptone Concentration",
  "Preferred_Water_Type" = "Seawater",
  "Effect_of_CaCO3" = "CaCO3",
  "Effect_of_FeCl3" = "FeCl3",
  "Effect_of_MgCl2" = "MgCl2",
  "Effect_of_KNO3" = "KNO3",
  "Effect_of_Li2CO3" = "Li2CO3",
  "Effect_of_DMSO" = "DMSO"
)

factor_levels <- c(
  "High Temperature",
  "Seawater",
  "High Glycerol Concentration",
  "High Peptone Concentration",
  "CaCO3",
  "FeCl3",
  "MgCl2",
  "KNO3",
  "Li2CO3",
  "DMSO"
)

all_counts <- all_counts %>%
  mutate(Factor = factor(factor_labels[Factor], levels = factor_levels))

bar_totals <- all_counts %>% group_by(Factor, Effect) %>% summarise(total = sum(Count), .groups = "drop")
print(bar_totals)
y_max <- max(bar_totals$total) * 1.08

pathway_levels <- c(no_pathway, sort(setdiff(unique(all_counts$Pathway), no_pathway)))
all_counts$Pathway <- factor(all_counts$Pathway, levels = pathway_levels)
color_palette <- c(color_palette, setNames("grey78", no_pathway))
pathway_breaks <- setdiff(pathway_levels, no_pathway)

p <- ggplot(all_counts, aes(x = Factor, y = Count_signed, fill = Pathway)) +
  geom_bar(stat = "identity", width = 0.5) +
  geom_hline(yintercept = 0, color = "black", size = 0.5) +
  annotate("text", x = 0.45, y =  y_max, label = "Induced",    hjust = 0, vjust = 1, size = 4.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 0.45, y = -y_max, label = "Suppressed", hjust = 0, vjust = 0, size = 4.5, fontface = "italic", colour = "grey30") +
  labs(
    x = "",
    y = "Number of altered molecular families",
    fill = "Pathways"
  ) +
  scale_fill_manual(values = color_palette,
                    breaks = pathway_breaks) +
  scale_x_discrete(
    labels = c(
      "CaCO3" = expression(CaCO[3]),
      "FeCl3" = expression(FeCl[3]),
      "MgCl2" = expression(MgCl[2]),
      "KNO3" = expression(KNO[3]),
      "Li2CO3" = expression(Li[2]*CO[3]),
      "DMSO" = "DMSO",
      "High Temperature" = "High temperature",
      "High Glycerol Concentration" = "High glycerol conc.",
      "High Peptone Concentration" = "High peptone conc.",
      "Seawater" = "Seawater"
    ),
    drop = TRUE
  ) +
  scale_y_continuous(
    limits = c(-y_max, y_max)
  ) +
  guides(
    fill = guide_legend(order = 1)
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey93", size = 0.05),
    axis.line.x = element_blank(),
    axis.line.y = element_line(color = "black", size = 0.5),
    axis.ticks.x = element_line(color = "black", size = 0.5),
    axis.ticks.y = element_line(color = "black", size = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(size = 14, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )

print(p)

ggsave(
  filename = "figures/261214_bar_graphs_pathway_GNPS_classifier_molecular_families.png",
  plot = p,
  width = 8.5,
  height = 6,
  dpi = 600
)
