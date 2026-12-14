# =============================================================================
# Fig. 4C: one pie per superclass x factor. Pie = molecular families tested
# in that factor's design (size, log scale), split into induced, suppressed
# and not significant.
# Input : results/Node_tables/ (node table and supplementary RSM tables)
# Output: figures/ (PNG, values CSV)
# =============================================================================

# ---- Settings ---------------------------------------------------------------
grid_colour <- "grey60"
pathway_alpha <- 0.6
not_sig_colour <- "#DDE1E6"
dir.create("figures", showWarnings = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(grid)

# ---- Data -------------------------------------------------------------------
merged_node_table <- read.csv("results/Node_tables/261206_node_table_network_2025_revised_effects.csv", encoding = "UTF-8")

merged_node_table$GNPS_QC_npclassifier_superclass[merged_node_table$GNPS_QC_npclassifier_superclass == ""] <- NA
merged_node_table$GNPS_QC_npclassifier_pathway[merged_node_table$GNPS_QC_npclassifier_pathway == ""] <- NA

df <- merged_node_table[!duplicated(merged_node_table$shared.name), ]
df$Family <- ifelse(is.na(df$componentindex) | df$componentindex == -1,
                    paste0("single_", df$shared.name), paste0("family_", df$componentindex))

df$GNPS_QC_npclassifier_superclass <- ifelse(
  df$GNPS_QC_npclassifier_superclass == "Fatty Acids and Conjugates|Saccharides",
  "Saccharides",
  sub("\\|.*", "", df$GNPS_QC_npclassifier_superclass)
)

df$GNPS_QC_npclassifier_pathway <- sub("\\|.*", "", df$GNPS_QC_npclassifier_pathway)

df <- df %>%
  filter(!is.na(GNPS_QC_npclassifier_superclass) & !is.na(GNPS_QC_npclassifier_pathway))

tested_opt <- read.csv("results/Node_tables/261206_Supplementary_table_RSM_features_optimization.csv",
                       encoding = "UTF-8")$feature
tested_ind <- read.csv("results/Node_tables/261206_Supplementary_table_RSM_features_induction.csv",
                       encoding = "UTF-8")$feature

df <- df %>%
  mutate(Compound_ID = row_number())

# ---- Affected and tested families per superclass and factor -----------------
effect_columns <- c("Effect_of_CaCO3", "Effect_of_FeCl3", "Effect_of_MgCl2",
                    "Effect_of_KNO3", "Effect_of_Li2CO3", "Effect_of_DMSO")

preferred_columns <- c("Preferred_Temperature", "Preferred_Water_Type",
                       "Preferred_Glycerol_Concentration", "Preferred_Peptone_Concentration")

all_factors <- c(effect_columns, preferred_columns)

df[all_factors] <- df[all_factors] %>% mutate_all(~tolower(trimws(.)))

effect_mapping <- c("induction" = 1, "suppression" = -1, "neutral" = 0)

temperature_mapping <- c("≤30°" = -1, "≥30°" = 1)
water_type_mapping <- c("distilled water" = -1, "seawater" = 1)
glycerol_mapping <- c("≤1.5%" = -1, "≥1.5%" = 1)
peptone_mapping <- c("≤1.0%" = -1, "≥1.0%" = 1)

df_effects <- df %>%
  select(Compound_ID, GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway, all_of(effect_columns)) %>%
  mutate(across(all_of(effect_columns), ~ as.numeric(effect_mapping[.]))) 

df_preferred <- df %>%
  select(Compound_ID, GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway, all_of(preferred_columns)) %>%
  mutate(
    Preferred_Temperature = as.numeric(temperature_mapping[Preferred_Temperature]),
    Preferred_Water_Type = as.numeric(water_type_mapping[Preferred_Water_Type]),
    Preferred_Glycerol_Concentration = as.numeric(glycerol_mapping[Preferred_Glycerol_Concentration]),
    Preferred_Peptone_Concentration = as.numeric(peptone_mapping[Preferred_Peptone_Concentration])
  )

df_combined <- df_effects %>%
  inner_join(df_preferred, by = c("Compound_ID", "GNPS_QC_npclassifier_superclass", "GNPS_QC_npclassifier_pathway"))

df_long <- df_combined %>%
  pivot_longer(
    cols = -c(Compound_ID, GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway),
    names_to = "Factor",
    values_to = "Value"
  ) %>%
  filter(!is.na(Value))

df_family <- df_long %>%
  left_join(df %>% select(Compound_ID, Family), by = "Compound_ID") %>%
  group_by(GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway, Factor, Family) %>%
  summarise(FamilyDirection = sign(sum(Value)), n_features = n(), .groups = "drop")

df_summary <- df_family %>%
  group_by(GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway, Factor) %>%
  summarise(n_families   = n(),
            n_features   = sum(n_features),
            families_up   = sum(FamilyDirection > 0),
            families_down = sum(FamilyDirection < 0),
            families_mixed = sum(FamilyDirection == 0),
            .groups = "drop") %>%
  mutate(share_up   = families_up / n_families,
         share_down = families_down / n_families,
         EffectType = case_when(
           share_up   >= 2/3 ~ "Induction",
           share_down >= 2/3 ~ "Suppression",
           TRUE ~ "Mixed"))

induction_factors <- c("Effect_of_KNO3", "Effect_of_Li2CO3", "Effect_of_DMSO")
shown_factors <- unique(df_summary$Factor)
tested_families <- function(ids) {
  df %>%
    filter(shared.name %in% ids) %>%
    group_by(GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_pathway) %>%
    summarise(n_tested_families = n_distinct(Family), n_tested_features = n(), .groups = "drop")
}
df_tested <- bind_rows(lapply(shown_factors, function(f) {
  tf <- tested_families(if (f %in% induction_factors) tested_ind else tested_opt)
  tf$Factor <- f
  tf
}))
df_summary <- full_join(df_tested, df_summary,
                        by = c("GNPS_QC_npclassifier_superclass", "GNPS_QC_npclassifier_pathway", "Factor")) %>%
  mutate(n_families = coalesce(n_families, 0L),
         n_features = coalesce(n_features, 0L))
stopifnot(!any(is.na(df_summary$n_tested_families)),
          all(df_summary$n_families <= df_summary$n_tested_families))

write.csv(df_summary, "figures/261207_bubble_chart_superclasses_molecular_families_tested_vs_affected_values.csv",
          row.names = FALSE)

opt_superclasses <- unique(df_summary$GNPS_QC_npclassifier_superclass[!(df_summary$Factor %in% induction_factors)])
dropped <- setdiff(unique(df_summary$GNPS_QC_npclassifier_superclass), opt_superclasses)
print(df_summary %>% filter(GNPS_QC_npclassifier_superclass %in% dropped) %>%
        select(GNPS_QC_npclassifier_superclass, Factor, n_tested_families, families_up, families_down))
df_summary <- df_summary %>% filter(GNPS_QC_npclassifier_superclass %in% opt_superclasses)

# ---- Factor labels, colours and layout --------------------------------------
factor_labels <- c(
  "Effect_of_CaCO3" = "CaCO[3]",
  "Effect_of_FeCl3" = "FeCl[3]",
  "Effect_of_MgCl2" = "MgCl[2]",
  "Effect_of_KNO3" = "KNO[3]",
  "Effect_of_Li2CO3" = "Li[2]*CO[3]",
  "Effect_of_DMSO" = "DMSO",
  "Preferred_Temperature" = '"High temperature"',
  "Preferred_Water_Type" = "Seawater",
  "Preferred_Glycerol_Concentration" = '"High glycerol conc."',
  "Preferred_Peptone_Concentration" = '"High peptone conc."'
)

factor_order <- c(
  "Preferred_Temperature",
  "Preferred_Water_Type",
  "Preferred_Glycerol_Concentration",
  "Preferred_Peptone_Concentration",
  "Effect_of_CaCO3",
  "Effect_of_FeCl3",
  "Effect_of_MgCl2",
  "Effect_of_KNO3",
  "Effect_of_Li2CO3",
  "Effect_of_DMSO"
)

df_summary$Factor <- factor(df_summary$Factor, levels = factor_order)

color_palette <- c(
  "Fatty acids" = "#6a3d9a",
  "Polyketides" = "#1f78b4",
  "Amino acids and Peptides" = "#ffed6f",
  "Carbohydrates" = "#33a02c",
  "Shikimates and Phenylpropanoids" = "#fb9a99",
  "Alkaloids" = "#e31a1c",
  "Terpenoids" = "#e39c42"
)

unique_pathways <- unique(df_summary$GNPS_QC_npclassifier_pathway)
missing_pathways <- setdiff(unique_pathways, names(color_palette))

if(length(missing_pathways) > 0){
  additional_colors <- setNames(rep("#808080", length(missing_pathways)), missing_pathways)
  color_palette <- c(color_palette, additional_colors)
}

superclass_order <- df_summary %>%
  select(GNPS_QC_npclassifier_pathway, GNPS_QC_npclassifier_superclass) %>%
  arrange(GNPS_QC_npclassifier_pathway, GNPS_QC_npclassifier_superclass) %>%
  distinct(GNPS_QC_npclassifier_superclass, .keep_all = TRUE)

df_summary$GNPS_QC_npclassifier_superclass <- factor(
  df_summary$GNPS_QC_npclassifier_superclass,
  levels = superclass_order$GNPS_QC_npclassifier_superclass
)

y_gap      <- 1.2
sc_levels  <- levels(df_summary$GNPS_QC_npclassifier_superclass)
f_levels   <- levels(droplevels(df_summary$Factor))
df_summary$Factor <- factor(df_summary$Factor, levels = f_levels)
df_summary$x <- as.integer(df_summary$GNPS_QC_npclassifier_superclass)
df_summary$y <- as.integer(df_summary$Factor) * y_gap
df_summary$n_not_significant <- df_summary$n_tested_families - df_summary$n_families
df_summary$families_up    <- coalesce(df_summary$families_up, 0L)
df_summary$families_down  <- coalesce(df_summary$families_down, 0L)
df_summary$families_mixed <- coalesce(df_summary$families_mixed, 0L)
stopifnot(all(df_summary$families_up + df_summary$families_down + df_summary$families_mixed +
                df_summary$n_not_significant == df_summary$n_tested_families))
df_summary$plot_up   <- df_summary$families_up   + df_summary$families_mixed / 2
df_summary$plot_down <- df_summary$families_down + df_summary$families_mixed / 2

# ---- Pies -------------------------------------------------------------------
r_range  <- c(0.25, 0.35)
size_lim <- range(df_summary$n_tested_families)
radius_of <- function(n) {
  s  <- sqrt(log1p(n))
  lo <- sqrt(log1p(size_lim[1])); hi <- sqrt(log1p(size_lim[2]))
  r_range[1] + (s - lo) / (hi - lo) * diff(r_range)
}
df_summary$radius <- radius_of(df_summary$n_tested_families)

slice_levels <- c("Induced", "Suppressed", "Not significant")
slice_colors <- c("Induced" = "#d7191c", "Suppressed" = "#1f4fd1", "Not significant" = not_sig_colour)

make_slices <- function(d) {
  out <- list()
  for (i in seq_len(nrow(d))) {
    counts <- c(d$plot_up[i], d$plot_down[i], d$n_not_significant[i])
    total  <- sum(counts)
    a0 <- 0
    for (j in seq_along(counts)) {
      if (counts[j] == 0) next
      frac <- counts[j] / total
      a1 <- a0 + frac * 2 * pi
      th <- seq(a0, a1, length.out = max(3, ceiling(frac * 150)))
      px <- d$x[i] + d$radius[i] * sin(th)
      py <- d$y[i] + d$radius[i] * cos(th)
      if (frac < 1) { px <- c(d$x[i], px); py <- c(d$y[i], py) }
      out[[length(out) + 1]] <- data.frame(id = paste(i, j, sep = "_"), x = px, y = py,
                                           Slice = slice_levels[j])
      a0 <- a1
    }
  }
  res <- do.call(rbind, out)
  res$Slice <- factor(res$Slice, levels = slice_levels)
  res
}
make_circles <- function(x, y, r, n = 150) {
  do.call(rbind, lapply(seq_along(x), function(i) {
    th <- seq(0, 2 * pi, length.out = n)
    data.frame(id = i, x = x[i] + r[i] * sin(th), y = y[i] + r[i] * cos(th))
  }))
}
slices  <- make_slices(df_summary)
outline <- make_circles(df_summary$x, df_summary$y, df_summary$radius)

y_top <- (length(f_levels) + 0.5) * y_gap
strip_gap <- 0.1; strip_h <- 0.3
y_max <- y_top + strip_gap + strip_h

bands <- superclass_order %>%
  mutate(x = match(GNPS_QC_npclassifier_superclass, sc_levels)) %>%
  group_by(GNPS_QC_npclassifier_pathway) %>%
  summarise(xmin = min(x) - 0.5, xmax = max(x) + 0.5, .groups = "drop") %>%
  mutate(ymin = 0.5 * y_gap, ymax = y_top,
         fill = color_palette[GNPS_QC_npclassifier_pathway])

x_scale <- scale_x_continuous(breaks = seq_along(sc_levels), labels = sc_levels,
                              limits = c(0.5, length(sc_levels) + 0.5), expand = c(0, 0))
axis_text_pt  <- 17
axis_title_pt <- 19
legend_pt     <- 17
base_theme <- theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = axis_text_pt),
    axis.text.y = element_text(size = axis_text_pt),
    axis.title.x = element_text(size = axis_title_pt),
    axis.title.y = element_text(size = axis_title_pt),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.15, "cm")
  )

# ---- Chart ------------------------------------------------------------------
bubble_plot <- ggplot() +
  geom_rect(data = bands, aes(xmin = xmin + 0.04, xmax = xmax - 0.04, ymin = y_top + strip_gap, ymax = y_max),
            fill = bands$fill, alpha = pathway_alpha) +
  geom_segment(data = data.frame(y = seq_along(f_levels) * y_gap),
               aes(x = 0.5, xend = length(sc_levels) + 0.5, y = y, yend = y),
               color = grid_colour, linewidth = 0.08) +
  geom_segment(data = data.frame(x = seq_along(sc_levels)),
               aes(x = x, xend = x, y = 0.5 * y_gap, yend = y_top),
               color = grid_colour, linewidth = 0.08) +
  geom_polygon(data = slices, aes(x = x, y = y, group = id, fill = Slice), color = NA) +
  geom_polygon(data = outline, aes(x = x, y = y, group = id), fill = NA, color = "grey25", linewidth = 0.2) +
  scale_fill_manual(values = slice_colors, drop = FALSE, guide = "none") +
  x_scale +
  scale_y_continuous(breaks = seq_along(f_levels) * y_gap,
                     labels = parse(text = factor_labels[f_levels]),
                     limits = c(0.5 * y_gap, y_max), expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  labs(x = "Superclasses", y = "Factors") +
  base_theme +
  theme(plot.margin = margin(4, 10, 10, 10))

# ---- Legend strip -----------------------------------------------------------
out_file <- "figures/261214_bubble_chart_superclasses_molecular_families_pies_final_strip.png"
dev_fun  <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else png
fig_w    <- 18.5
x_range  <- length(sc_levels)
needed_height <- function(p, x_range, y_range) {
  g <- ggplotGrob(p)
  fixed_w <- sum(grid::convertWidth(g$widths[grid::unitType(g$widths) != "null"], "in", valueOnly = TRUE))
  fixed_h <- sum(grid::convertHeight(g$heights[grid::unitType(g$heights) != "null"], "in", valueOnly = TRUE))
  list(fixed_w = fixed_w, height = fixed_h + (fig_w - fixed_w) * y_range / x_range)
}
txt <- legend_pt / .pt
dev_fun(tempfile(fileext = ".png"), width = fig_w, height = 10, units = "in", res = 300)
unit_in <- (fig_w - needed_height(bubble_plot, x_range, 1)$fixed_w) / x_range
text_w <- function(s) max(sapply(s, function(z) grid::convertWidth(grid::grobWidth(
  grid::textGrob(z, gp = grid::gpar(fontsize = legend_pt))), "in", valueOnly = TRUE))) / unit_in
legend_titles <- c(effect = "Effect on molecular families",
                   size   = "Molecular families analysed",
                   path   = "Pathway")
pw <- sort(names(color_palette)[names(color_palette) %in% bands$GNPS_QC_npclassifier_pathway])
pw_col <- rep(1:2, c(4, length(pw) - 4))
key_n  <- c(1, 10, 100)
key_r  <- radius_of(key_n)
key_lab_w <- sapply(as.character(key_n), text_w)
w_title <- sapply(legend_titles, text_w)
w_slice <- text_w(slice_levels)
w_pw    <- tapply(pw, pw_col, text_w)
dev.off()

sq       <- 0.2
gap_txt  <- 0.2
gap_col  <- 0.8
row_step <- 0.62
leg_h    <- 3.3
title_y  <- leg_h - 0.35
row_y    <- title_y - 0.8 - (0:3) * row_step

w_col  <- 2 * sq + gap_txt + w_pw
w_path <- max(w_col[1] + gap_col + w_col[2], w_title["path"])
key_x  <- numeric(3); cursor <- 0
for (k in seq_along(key_n)) {
  key_x[k] <- cursor + key_r[k]
  cursor   <- key_x[k] + key_r[k] + 0.12 + key_lab_w[k] + 0.6
}
w_size <- max(w_title["size"], cursor - 0.6)
w_eff  <- max(w_title["effect"], 2 * sq + gap_txt + w_slice)
x_left <- 0.6; x_right <- x_range + 0.4
gap_block <- (x_right - x_left - (w_path + w_size + w_eff)) / 2
if (gap_block < 0.5) stop("Legend text too wide for the chart: reduce legend_pt or fig_w")
b3_x <- x_left
b2_x <- b3_x + w_path + gap_block
b1_x <- b2_x + w_size + gap_block

b1 <- data.frame(label = slice_levels, x = b1_x + sq, y = row_y[1:3])
key_x  <- b2_x + key_x
key_y  <- rep(row_y[2], 3)
key_df <- make_circles(key_x, key_y, key_r)
b3 <- data.frame(label = pw,
                 x = b3_x + sq + ifelse(pw_col == 1, 0, w_col[1] + gap_col),
                 y = row_y[ave(seq_along(pw), pw_col, FUN = seq_along)],
                 fill = color_palette[pw])

legend_plot <- ggplot() +
  annotate("text", x = c(b1_x, b2_x), y = title_y, hjust = 0, size = txt,
           label = legend_titles[c("effect", "size")]) +
  geom_rect(data = b1, aes(xmin = x - sq, xmax = x + sq, ymin = y - sq, ymax = y + sq, fill = label),
            color = "grey25", linewidth = 0.2) +
  geom_text(data = b1, aes(x = x + sq + gap_txt, y = y, label = label), hjust = 0, size = txt) +
  scale_fill_manual(values = slice_colors, guide = "none") +
  geom_polygon(data = key_df, aes(x = x, y = y, group = id), fill = not_sig_colour, color = "grey25", linewidth = 0.2) +
  annotate("text", x = key_x + key_r + 0.12, y = key_y, label = key_n, hjust = 0, size = txt) +
  annotate("text", x = b3_x, y = title_y, hjust = 0, size = txt, label = legend_titles["path"]) +
  annotate("rect", xmin = b3$x - sq, xmax = b3$x + sq, ymin = b3$y - sq, ymax = b3$y + sq,
           fill = b3$fill, alpha = pathway_alpha, color = NA) +
  annotate("text", x = b3$x + sq + gap_txt, y = b3$y, label = b3$label, hjust = 0, size = txt) +
  x_scale +
  scale_y_continuous(breaks = seq(0.3, leg_h - 0.3, length.out = length(f_levels)),
                     labels = parse(text = factor_labels[f_levels]),
                     limits = c(0, leg_h), expand = c(0, 0)) +
  coord_fixed(ratio = 1, clip = "off") +
  labs(x = NULL, y = "Factors") +
  base_theme +
  theme(axis.text.y = element_text(size = axis_text_pt, colour = "white"),
        axis.title.y = element_text(size = axis_title_pt, colour = "white"),
        axis.ticks.y = element_line(colour = "white"),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(10, 10, 0, 10))

# ---- Save -------------------------------------------------------------------
print(bubble_plot)

dev_fun(tempfile(fileext = ".png"), width = fig_w, height = 10, units = "in", res = 300)
sz_chart  <- needed_height(bubble_plot, x_range, y_max - 0.5 * y_gap)
sz_legend <- needed_height(legend_plot, x_range, leg_h)
dev.off()
stopifnot(abs(sz_chart$fixed_w - sz_legend$fixed_w) < 0.01)
chart_h  <- sz_chart$height + 0.02
legend_h <- sz_legend$height + 0.02

dev_fun(out_file, width = fig_w, height = chart_h + legend_h, units = "in", res = 300, bg = "white")
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = grid::unit(c(legend_h, chart_h), "in"))))
print(legend_plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(bubble_plot, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
