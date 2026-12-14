# =============================================================================
# Fig. 4A: sunburst chart of NPClassifier pathways, superclasses and
# classes, counted as molecular families (GNPS componentindex; a singleton
# is its own family). Small groups are merged into "Other".
# Input : results/Node_tables/261206_node_table_network_2025_revised_effects.csv
# Output: figures/ (PNG, values CSV, interactive HTML)
# =============================================================================

# ---- Settings ---------------------------------------------------------------
library(dplyr)
library(tidyr)

min_families       <- 2
label_size         <- 26
label_min_size     <- 12
label_min_size_html <- label_min_size
font_family        <- "Arial"
center_class       <- "Polyether ionophores"
out_dir  <- "figures"
out_name <- "261214_sunburst_chart_GNPS_classes_families"

# ---- Data -------------------------------------------------------------------
merged_node_table <- read.csv("results/Node_tables/261206_node_table_network_2025_revised_effects.csv",
                              encoding = "UTF-8")
merged_node_table <- merged_node_table[!duplicated(merged_node_table$shared.name), ]
merged_node_table$Family <- ifelse(is.na(merged_node_table$componentindex) | merged_node_table$componentindex == -1,
                                   paste0("single_", merged_node_table$shared.name),
                                   paste0("family_", merged_node_table$componentindex))

df_hierarchy <- merged_node_table %>%
  select(
    Family,
    GNPS_QC_npclassifier_pathway,
    GNPS_QC_npclassifier_superclass,
    GNPS_QC_npclassifier_class
  ) %>%
  filter(
    !is.na(GNPS_QC_npclassifier_pathway) & GNPS_QC_npclassifier_pathway != "",
    !is.na(GNPS_QC_npclassifier_superclass) & GNPS_QC_npclassifier_superclass != "",
    !is.na(GNPS_QC_npclassifier_class) & GNPS_QC_npclassifier_class != ""
  ) %>%
  mutate(across(starts_with("GNPS_QC_npclassifier"), trimws))

# ---- Clean labels -----------------------------------------------------------
fix_double_utf8 <- function(x) {
  bad <- grepl("[\u00c2\u00c3\u00ce]", x)
  y <- x
  y[bad] <- iconv(x[bad], from = "UTF-8", to = "latin1")
  Encoding(y) <- "UTF-8"
  ifelse(is.na(y), x, y)
}
df_hierarchy <- df_hierarchy %>% mutate(across(starts_with("GNPS_QC_npclassifier"), fix_double_utf8))

single <- with(df_hierarchy, !grepl("\\|", GNPS_QC_npclassifier_pathway) &
                             !grepl("\\|", GNPS_QC_npclassifier_superclass) &
                             !grepl("\\|", GNPS_QC_npclassifier_class))
most_common <- function(v) names(sort(table(v), decreasing = TRUE))[1]
superclass_parent <- with(df_hierarchy[single, ], tapply(GNPS_QC_npclassifier_pathway, GNPS_QC_npclassifier_superclass, most_common))
class_parent      <- with(df_hierarchy[single, ], tapply(GNPS_QC_npclassifier_superclass, GNPS_QC_npclassifier_class, most_common))
is_parent <- function(map, child, parent) !is.na(map[child]) & map[child] == parent

choose_labels <- function(pathway, superclass, class) {
  pw <- strsplit(pathway, "\\|")[[1]][1]
  sc_options <- strsplit(superclass, "\\|")[[1]]
  cl_options <- strsplit(class, "\\|")[[1]]
  pairs <- expand.grid(cl = cl_options, sc = sc_options, stringsAsFactors = FALSE)[, c("sc", "cl")]
  fit_both <- is_parent(superclass_parent, pairs$sc, pw) & is_parent(class_parent, pairs$cl, pairs$sc)
  fit_sc   <- is_parent(superclass_parent, pairs$sc, pw)
  k <- if (any(fit_both)) which(fit_both)[1] else if (any(fit_sc)) which(fit_sc)[1] else 1
  c(pw, pairs$sc[k], pairs$cl[k])
}
labels_chosen <- t(mapply(choose_labels, df_hierarchy$GNPS_QC_npclassifier_pathway,
                          df_hierarchy$GNPS_QC_npclassifier_superclass, df_hierarchy$GNPS_QC_npclassifier_class,
                          USE.NAMES = FALSE))
cat("Nodes with several labels at some level:", sum(!single), "of", nrow(df_hierarchy), "\n")
df_hierarchy$GNPS_QC_npclassifier_pathway    <- labels_chosen[, 1]
df_hierarchy$GNPS_QC_npclassifier_superclass <- labels_chosen[, 2]
df_hierarchy$GNPS_QC_npclassifier_class      <- labels_chosen[, 3]

# ---- Hierarchy and counts ---------------------------------------------------
color_palette <- c(
  "Fatty acids" = "#6a3d9a",
  "Polyketides" = "#1f78b4",
  "Amino acids and Peptides" = "#ffed6f",
  "Carbohydrates" = "#33a02c",
  "Shikimates and Phenylpropanoids" = "#fb9a99",
  "Alkaloids" = "#e31a1c",
  "Terpenoids" = "#e39c42"
)

merge_small <- function(df, level, within) {
  size <- df %>%
    group_by(across(all_of(c(within, level)))) %>%
    summarise(n_families = n_distinct(Family), .groups = "drop") %>%
    group_by(across(all_of(within))) %>%
    mutate(to_other = n_families < min_families & sum(n_families < min_families) >= 2 &
                      any(n_families >= min_families)) %>%
    ungroup() %>%
    select(-n_families)
  df %>% left_join(size, by = c(within, level))
}
df_hierarchy$orig_superclass <- df_hierarchy$GNPS_QC_npclassifier_superclass
df_hierarchy$orig_class      <- df_hierarchy$GNPS_QC_npclassifier_class
df_hierarchy <- merge_small(df_hierarchy, "GNPS_QC_npclassifier_superclass", "GNPS_QC_npclassifier_pathway") %>%
  mutate(GNPS_QC_npclassifier_superclass = ifelse(to_other, "Other", GNPS_QC_npclassifier_superclass),
         GNPS_QC_npclassifier_class      = ifelse(to_other, "Other", GNPS_QC_npclassifier_class)) %>%
  select(-to_other)
df_hierarchy <- merge_small(df_hierarchy, "GNPS_QC_npclassifier_class",
                            c("GNPS_QC_npclassifier_pathway", "GNPS_QC_npclassifier_superclass")) %>%
  mutate(GNPS_QC_npclassifier_class = ifelse(to_other, "Other", GNPS_QC_npclassifier_class)) %>%
  select(-to_other)

df_sunburst <- df_hierarchy %>%
  group_by(
    GNPS_QC_npclassifier_pathway,
    GNPS_QC_npclassifier_superclass,
    GNPS_QC_npclassifier_class
  ) %>%
  summarise(Size = n_distinct(Family), Features = n(), .groups = "drop")

cat("Features:", sum(df_sunburst$Features), "| molecular families (counted per class):", sum(df_sunburst$Size),
    "| classes shown:", nrow(df_sunburst), "\n")

df_sunburst <- df_sunburst %>%
  mutate(
    id = paste0(
      GNPS_QC_npclassifier_pathway, "-",
      GNPS_QC_npclassifier_superclass, "-",
      GNPS_QC_npclassifier_class
    ),
    parent_id = paste0(
      GNPS_QC_npclassifier_pathway, "-",
      GNPS_QC_npclassifier_superclass
    ),
    pathway_id = GNPS_QC_npclassifier_pathway
  )

root_node <- data.frame(
  ids = "Streptomyces cacaoi",
  labels = "<i>Streptomyces<br>cacaoi</i>",
  parents = "",
  values = sum(df_sunburst$Size),
  color = NA
)

plotly_data <- df_sunburst %>%
  select(
    ids = id,
    labels = GNPS_QC_npclassifier_class,
    parents = parent_id,
    values = Size,
    pathway = GNPS_QC_npclassifier_pathway
  )

superclass_nodes <- df_sunburst %>%
  group_by(
    ids = paste0(GNPS_QC_npclassifier_pathway, "-", GNPS_QC_npclassifier_superclass),
    labels = GNPS_QC_npclassifier_superclass,
    parents = pathway_id,
    pathway = GNPS_QC_npclassifier_pathway
  ) %>%
  summarise(values = sum(Size), .groups = 'drop')

pathway_nodes <- df_sunburst %>%
  group_by(
    ids = pathway_id,
    labels = GNPS_QC_npclassifier_pathway,
    parents = "Streptomyces cacaoi"
  ) %>%
  summarise(values = sum(Size), .groups = 'drop') %>%
  mutate(pathway = labels)

sunburst_data <- bind_rows(
  root_node,
  pathway_nodes,
  superclass_nodes,
  plotly_data
)

sunburst_data <- sunburst_data %>%
  mutate(color = color_palette[as.character(pathway)])

sunburst_data$color[is.na(sunburst_data$color)] <- "lightgrey"

# ---- Segment colours, labels and hover text ---------------------------------
superclass_tint <- 0.15
is_superclass <- sunburst_data$ids %in% superclass_nodes$ids
sunburst_data$color[is_superclass] <- sapply(sunburst_data$color[is_superclass], function(col) {
  v <- grDevices::col2rgb(col)[, 1]
  grDevices::rgb(t(round(v + (255 - v) * superclass_tint)), maxColorValue = 255)
})

sunburst_data$text_template <- ifelse(grepl("-Other-Other$", sunburst_data$ids), "", "%{label}")

wrap_two_lines <- function(s) {
  w <- strsplit(s, " ")[[1]]
  if (length(w) < 2) return(s)
  longest <- sapply(seq_len(length(w) - 1), function(i)
    max(nchar(paste(w[1:i], collapse = " ")), nchar(paste(w[(i + 1):length(w)], collapse = " "))))
  i <- which.min(longest)
  paste0(paste(w[1:i], collapse = " "), "<br>", paste(w[(i + 1):length(w)], collapse = " "))
}
sunburst_data$text_template_wrapped <- ifelse(sunburst_data$text_template == "" | sunburst_data$parents == "",
                                              sunburst_data$text_template,
                                              sapply(sunburst_data$labels, wrap_two_lines))

info <- bind_rows(
  data.frame(ids = "Streptomyces cacaoi", path = "", members = "", features = nrow(df_hierarchy)),
  df_hierarchy %>%
    group_by(p = GNPS_QC_npclassifier_pathway) %>%
    summarise(features = n(), .groups = "drop") %>%
    transmute(ids = p, path = "", members = "", features),
  df_hierarchy %>%
    group_by(p = GNPS_QC_npclassifier_pathway, s = GNPS_QC_npclassifier_superclass) %>%
    summarise(features = n(), members = paste(sort(unique(orig_superclass)), collapse = ", "), .groups = "drop") %>%
    transmute(ids = paste0(p, "-", s), path = p, members = ifelse(s == "Other", members, ""), features),
  df_hierarchy %>%
    group_by(p = GNPS_QC_npclassifier_pathway, s = GNPS_QC_npclassifier_superclass, c = GNPS_QC_npclassifier_class) %>%
    summarise(features = n(), members = paste(sort(unique(orig_class)), collapse = ", "), .groups = "drop") %>%
    transmute(ids = paste0(p, "-", s, "-", c), path = paste(p, s, sep = " > "),
              members = ifelse(c == "Other", members, ""), features)
)
sunburst_data <- sunburst_data %>% left_join(info, by = "ids")
total_units <- sunburst_data$values[sunburst_data$parents == ""]
sunburst_data$hover <- with(sunburst_data, paste0(
  "<b>", labels, "</b>",
  ifelse(path == "", "", paste0("<br>", path)),
  ifelse(members == "", "", paste0("<br>Includes: ", sapply(members, function(m) paste(strwrap(m, 60), collapse = "<br>")))),
  "<br>Molecular families: ", values, " (", sprintf("%.1f", 100 * values / total_units), "%)",
  "<br>Features: ", features))
root <- sunburst_data$parents == ""
sunburst_data$hover[root] <- paste0(
  "<b><i>Streptomyces cacaoi</i></b>",
  "<br>Molecular families with an NPClassifier pathway,<br>superclass and class: ", n_distinct(df_hierarchy$Family),
  "<br>Features: ", nrow(df_hierarchy))

# ---- Segment order and rotation ---------------------------------------------
sunburst_data <- sunburst_data %>% arrange(desc(values))
center_row   <- which(sunburst_data$labels == center_class & sunburst_data$ids != sunburst_data$parents)[1]
center_super <- sunburst_data$parents[center_row]
center_path  <- sunburst_data$parents[sunburst_data$ids == center_super]
siblings     <- sunburst_data %>% filter(parents == center_path, ids != center_super)
before <- character(0); after <- character(0)
for (i in seq_len(nrow(siblings))) {
  if (sum(siblings$values[siblings$ids %in% after]) <= sum(siblings$values[siblings$ids %in% before])) {
    after <- c(after, siblings$ids[i])
  } else {
    before <- c(before, siblings$ids[i])
  }
}
rows <- which(sunburst_data$parents == center_path)
sunburst_data[rows, ] <- sunburst_data[match(c(before, center_super, after), sunburst_data$ids), ]
stopifnot(sunburst_data$ids[sunburst_data$parents == "Streptomyces cacaoi"][1] == center_path,
          sunburst_data$labels[sunburst_data$parents == center_super][1] == center_class)
total        <- sunburst_data$values[sunburst_data$parents == ""]
offset       <- sum(sunburst_data$values[sunburst_data$ids %in% before]) + sunburst_data$values[center_row] / 2
rotation_deg <- 90 - 360 * offset / total
cat("Rotation:", round(rotation_deg, 1), "degrees\n")

dir.create(out_dir, showWarnings = FALSE)
write.csv(sunburst_data %>% select(-hover, -text_template, -text_template_wrapped), file.path(out_dir, paste0(out_name, "_values.csv")),
          row.names = FALSE)

# ---- Plot -------------------------------------------------------------------
if (!require(plotly)) install.packages("plotly")
library(plotly)
if (!require(webshot2)) install.packages("webshot2")
if (!require(htmlwidgets)) install.packages("htmlwidgets")
library(webshot2)
library(htmlwidgets)

label_font <- list(size = label_size, family = font_family)
sunburst_plot <- plot_ly(
  sunburst_data,
  ids = ~ids,
  labels = ~labels,
  parents = ~parents,
  values = ~values,
  type = 'sunburst',
  branchvalues = 'total',
  marker = list(colors = sunburst_data$color),
  maxdepth = -1,
  sort = FALSE,
  rotation = rotation_deg,
  insidetextfont = label_font,
  outsidetextfont = label_font,
  texttemplate = sunburst_data$text_template,
  hovertext = sunburst_data$hover,
  hoverinfo = "text"
) %>%
  layout(
    title = list(
            font = list(size = 16)
    ),
    font = list(family = font_family),
    hoverlabel = list(font = list(size = 16, family = font_family))
  )

hide_small_labels <- function(p, min_px) {
  htmlwidgets::onRender(p, sprintf("
    function(el, x, data) {
      var textSize = function(t) {
        var m = /scale\\(([^)]+)\\)/.exec(t.getAttribute('transform') || '');
        return parseFloat(t.style.fontSize) * (m ? parseFloat(m[1]) : 1);
      };
      var sizes = function() {
        var s = {};
        el.querySelectorAll('g.slice').forEach(function(g) {
          var t = g.querySelector('text.slicetext');
          var d = g.__data__;
          if (t && d && d.data && d.data.data) s[d.data.data.id] = textSize(t);
        });
        return s;
      };
      var hideSmall = function() {
        el.querySelectorAll('text.slicetext').forEach(function(t) {
          t.style.visibility = textSize(t) < %s ? 'hidden' : 'visible';
        });
      };
      var ids = el.data[0].ids, one = el.data[0].texttemplate.slice(), two = data.wrapped;
      var s1 = sizes();
      Plotly.restyle(el, {texttemplate: [two]}).then(function() {
        var s2 = sizes();
        var best = ids.map(function(id, i) { return (s2[id] || 0) > (s1[id] || 0) + 0.5 ? two[i] : one[i]; });
        return Plotly.restyle(el, {texttemplate: [best]});
      }).then(function() {
        hideSmall();
        el.on('plotly_afterplot', hideSmall);
        el.on('plotly_animated', hideSmall);
      });
    }", min_px), data = list(wrapped = sunburst_data$text_template_wrapped))
}
static_plot <- hide_small_labels(sunburst_plot, label_min_size)

static_plot

static_html <- tempfile(fileext = ".html")
saveWidget(static_plot, static_html, selfcontained = FALSE)
webshot(static_html, file = file.path(out_dir, paste0(out_name, ".png")),
        vwidth = 1200, vheight = 1200, delay = 2, zoom = 3)

interactive_plot <- sunburst_plot %>%
  layout(title = list(text = "Hover over a segment for details. Click a segment to zoom in; click the centre to zoom out.",
                      font = list(size = 14, family = font_family))) %>%
  config(displaylogo = FALSE) %>%
  hide_small_labels(label_min_size_html)
saveWidget(interactive_plot, file.path(out_dir, paste0(out_name, "_interactive.html")),
           selfcontained = TRUE, title = "Streptomyces cacaoi: molecular families by NPClassifier class")
