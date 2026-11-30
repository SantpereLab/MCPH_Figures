# COMBINED FIGURE (PANELS A-E): POLYMORPHISM, BRAIN TRAITS, TOTALS AND CAAS DENSITY by Cristina Torredemer

# ------------------------------------------------------------------------------
# STEP 1. LOAD LIBRARIES AND CONFIGURE VECTOR FONTS
# ------------------------------------------------------------------------------

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ragg)
library(showtext)  # Vector font embedding for flawless PDF exports

# Enable showtext for strict typographic fidelity and vector metrics

showtext_auto()
showtext_opts(dpi = 600)
update_geom_defaults("text", list(family = "sans"))

# ------------------------------------------------------------------------------
# STEP 2. LOAD POLYMORPHISM DATASET AND DERIVE MASTER GENE ORDER (33 GENES)
# ------------------------------------------------------------------------------

# Reference list of the 33 target genes (used as tie-breaker for identical/NA values)

base_gene_order <- c(
  "CDK5RAP2", "AKNA", "KNL1", "MCPH1", "CENPJ", "CEP152", "KIF14", "ANKLE2",
  "STIL", "CENPE", "NCAPD3", "ASPM", "RRP7A", "WDR62", "CEP135",
  "NCAPH", "NCAPD2", "SASS6", "ZNF335", "MFSD2A", "LMNB2", "NUP37", "PHC1",
  "LMNB1", "WDFY3", "PDCD6IP", "CIT", "CDK6", "COPB2", "CDK4",
  "BUB1", "TRAPPC14", "SNRPE"
)

poly_path <- "../../../Data/Figure_4/polymorphic_positions.xlsx"
df_poly <- read_excel(poly_path, na = c("", "NA", "N/A", "-")) %>%
  filter(!is.na(Gene)) %>%
  rename(
    n_poly   = `Polymorphic positions all species`,
    poly_kb  = `Polymorphism all species/size (kb)`,
    Ratio_aa = `Polymorphism all species/alignment size (%)`
  ) %>%
  mutate(
    Gene     = trimws(gsub("\\s+", "", Gene)),
    Ratio_aa = suppressWarnings(as.numeric(Ratio_aa)),
    n_poly   = suppressWarnings(as.numeric(n_poly)),
    poly_kb  = suppressWarnings(as.numeric(poly_kb)),
    # Derive alignment size in kb directly from polymorphism counts and kb rate
    size_kb  = ifelse(!is.na(n_poly) & !is.na(poly_kb) & poly_kb > 0, n_poly / poly_kb, NA_real_)
  ) %>%
  filter(Gene %in% base_gene_order) %>%
  right_join(data.frame(Gene = base_gene_order, stringsAsFactors = FALSE), by = "Gene") %>%
  # Sort descending by Ratio_aa and n_poly; NAs placed at the end
  arrange(desc(Ratio_aa), desc(n_poly))

# Master gene order aligned to Panel A 

gene_order <- df_poly$Gene

df_poly <- df_poly %>%
  mutate(Gene = factor(Gene, levels = gene_order))

# ------------------------------------------------------------------------------
# STEP 3. LOAD EMPIRICAL P-VALUES FROM FINAL_TABLE.XLSX AND MAP ASTERISKS
# ------------------------------------------------------------------------------

table_path <- "../../../Data/Figure_3/Figure_generation/final_table.xlsx"
df_pvals <- read_excel(table_path) %>%
  filter(!is.na(GeneName)) %>%
  mutate(
    Gene_Clean = trimws(gsub("[*†]", "", GeneName)),
    p2 = suppressWarnings(as.numeric(CAAS_Pvalue_empirical_p2_Permutation)),
    Stars = case_when(
      is.na(p2) ~ "",
      p2 < 0.001 ~ "***",
      p2 < 0.01  ~ "**",
      p2 < 0.05  ~ "*",
      TRUE       ~ ""
    )
  )

# Dynamic X-axis gene labels with asterisks before the gene name

gene_stars_map <- setNames(df_pvals$Stars, df_pvals$Gene_Clean)
gene_labels <- setNames(
  paste0(ifelse(is.na(gene_stars_map[gene_order]), "", gene_stars_map[gene_order]), gene_order),
  gene_order
)

# ------------------------------------------------------------------------------
# STEP 4. COMPUTE BRAIN TRAITS, TOTALS AND CAAS DENSITY DIRECTLY FROM RAW DATA
# ------------------------------------------------------------------------------

excel_path <- "../../../Data/Figure_4/Caas_MCPHgenes.xlsx"
sheets <- excel_sheets(excel_path)

brain_traits_full <- c(
  "Amygdala relative size", "Diencephalon relative size", "Hippocampus relative size",
  "Hypothalamus relative size", "Mesencephalon relative size", "Main olfactory bulb relative size",
  "Piriform lobe relative size", "Schizocortex relative size", "Septum relative size",
  "Striatum relative size", "Striatum including nucleus accumbens relative size",
  "Thalamus relative size", "Hypoglossal brainstem nuclei relative size"
)

brain_traits_short <- c(
  "Amygdala", "Diencephalon", "Hippocampus", "Hypothalamus", "Mesencephalon",
  "Main olfactory bulb", "Piriform lobe", "Schizocortex", "Septum",
  "Striatum", "Striatum (inc. NAc)", "Thalamus", "Hypoglossal brainstem"
)

# Count CAAS occurrences directly from the main table (independent of right-hand summary columns)

data_list <- list()
for (s in sheets) {
  if (s %in% gene_order) {
    df_sheet <- read_excel(excel_path, sheet = s, na = c("", "NA")) %>%
      filter(!is.na(`Gene Symbol`)) %>%
      mutate(`Gene Symbol` = trimws(`Gene Symbol`)) %>%
      # Filter strictly to the target tab gene (excludes infiltrated rows such as ZNF341 in ZNF335)
      filter(`Gene Symbol` == s, `Trait full name` %in% brain_traits_full) %>%
      count(`Trait full name`, name = "Counts") %>%
      rename(`Brain traits` = `Trait full name`) %>%
      mutate(Gene = s)
    
    data_list[[s]] <- df_sheet
  }
}

df_long <- bind_rows(data_list)
na_genes <- c("TRAPPC14", "SNRPE", "BUB1")

# Panel C dataset: 13 Brain traits

df_grid_brain <- expand.grid(
  `Brain traits` = brain_traits_full,
  Gene = gene_order,
  stringsAsFactors = FALSE
) %>%
  left_join(df_long, by = c("Brain traits", "Gene")) %>%
  mutate(
    Counts = case_when(
      Gene %in% na_genes ~ NA_real_,
      is.na(Counts) ~ 0,
      TRUE ~ as.numeric(Counts)
    ),
    Gene = factor(Gene, levels = gene_order),
    Trait_Label = factor(`Brain traits`, levels = rev(brain_traits_full), labels = rev(brain_traits_short)),
    Font_Face = ifelse(!is.na(Counts) & Counts >= 100, "bold", "plain"),
    Is_White_Text = (!is.na(Counts) & Counts >= 100)
  )

# Panel D dataset: Total CAAS counts (slate-blue gradient & white bold text >= 400)

df_totals <- df_grid_brain %>%
  group_by(Gene) %>%
  summarise(Value = if (all(is.na(Counts))) NA_real_ else sum(Counts, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    Gene = factor(Gene, levels = gene_order),
    Metric = factor("Total CAAS"),
    Label_Text = case_when(
      is.na(Value) ~ "NA",
      TRUE ~ sprintf("%.0f", Value)
    ),
    Font_Face = ifelse(!is.na(Value) & Value >= 400, "bold", "plain"),
    Is_White_Text = (!is.na(Value) & Value >= 400),
    Text_Size = ifelse(is.na(Value), 1.2, 1.8)
  )

# Panel E dataset: CAAS/size (kb) computed directly from Total CAAS / alignment size (kb)

df_density <- df_totals %>%
  select(Gene, Total_CAAS = Value) %>%
  left_join(
    df_poly %>% mutate(Gene = as.character(Gene)) %>% select(Gene, size_kb),
    by = "Gene"
  ) %>%
  mutate(
    Value = ifelse(!is.na(Total_CAAS) & !is.na(size_kb) & size_kb > 0, Total_CAAS / size_kb, NA_real_),
    Gene = factor(Gene, levels = gene_order),
    Metric = factor("CAAS/size (kb)"),
    Label_Text = case_when(
      is.na(Value) ~ "NA",
      Value == 0 ~ "0",
      round(Value, 1) < 10 ~ sprintf("%.1f", Value),
      TRUE ~ sprintf("%.0f", Value)
    ),
    Font_Face = ifelse(!is.na(Value) & Value >= 100, "bold", "plain"),
    Is_White_Text = (!is.na(Value) & Value >= 100),
    Text_Size = ifelse(is.na(Value), 1.2, 1.8)
  )

# ------------------------------------------------------------------------------
# STEP 5. UNIFIED PUBLICATION THEME AND PANEL GENERATION (A TO E)
# ------------------------------------------------------------------------------

theme_bar <- function() {
  theme_bw(base_size = 7, base_family = "sans") +
    theme(
      plot.title         = element_text(size = 10.5, face = "bold", color = "#374151", hjust = -0.06, vjust = 1),
      axis.text.y        = element_text(size = 6, color = "#374151"),
      axis.title.y       = element_blank(),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      axis.title.x       = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      panel.grid.major.y = element_line(color = "#f3f4f6", linewidth = 0.2),
      panel.grid.minor.y = element_blank(),
      panel.border       = element_rect(color = "#d1d5db", linewidth = 0.3, fill = NA),
      axis.ticks.y       = element_line(color = "#9ca3af", linewidth = 0.2),
      axis.ticks.length  = unit(1.0, "pt"),
      legend.position    = "none",
      plot.margin        = margin(t = 3, r = 6, b = 2, l = 12, unit = "pt")
    )
}

theme_tile <- function() {
  theme_minimal(base_size = 7, base_family = "sans") +
    theme(
      axis.title   = element_blank(),
      axis.ticks   = element_blank(),
      panel.grid   = element_blank(),
      plot.margin  = margin(t = 3, r = 6, b = 1, l = 12, unit = "pt")
    )
}

# Panel A: Polymorphic sites / aa (%) ~ Dusty aqua (colorblind-safe)

p_a <- ggplot(df_poly, aes(x = Gene, y = Ratio_aa)) +
  geom_col(fill = "#84B5C0", color = "#497A85", linewidth = 0.2, width = 0.65) +
  geom_hline(yintercept = 0, color = "#d1d5db", linewidth = 0.3) +
  geom_text(
    data     = filter(df_poly, is.na(Ratio_aa)),
    aes(y = 0, label = "NA"),
    angle    = 90,
    hjust    = -0.2,
    vjust    = 0.5,
    size     = 1.4,
    color    = "#374151",
    fontface = "italic"
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Polymorphic\nsites / aa (%)",
      x = unit(-26, "pt"),
      y = unit(0.5, "npc"),
      rot = 90,
      gp = grid::gpar(fontsize = 6.5, fontfamily = "sans", col = "#374151", lineheight = 0.9)
    )
  ) +
  scale_x_discrete(limits = gene_order, expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = c(0, 40, 80), expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(clip = "off") +
  labs(title = "a", y = NULL) +
  theme_bar()

# Panel B: Total count of polymorphic sites ~ Dusty peach (colorblind-safe)

p_b <- ggplot(df_poly, aes(x = Gene, y = n_poly)) +
  geom_col(fill = "#E0AB8C", color = "#9A674A", linewidth = 0.2, width = 0.65) +
  geom_hline(yintercept = 0, color = "#d1d5db", linewidth = 0.3) +
  geom_text(
    data     = filter(df_poly, is.na(n_poly)),
    aes(y = 0, label = "NA"),
    angle    = 90,
    hjust    = -0.2,
    vjust    = 0.5,
    size     = 1.4,
    color    = "#374151",
    fontface = "italic"
  ) +
  annotation_custom(
    grob = grid::textGrob(
      label = "Polymorphic\nsites (n)",
      x = unit(-26, "pt"),
      y = unit(0.5, "npc"),
      rot = 90,
      gp = grid::gpar(fontsize = 6.5, fontfamily = "sans", col = "#374151", lineheight = 0.9)
    )
  ) +
  scale_x_discrete(limits = gene_order, expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = c(0, 800, 1600), expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(clip = "off") +
  labs(title = "b", y = NULL) +
  theme_bar()

# Panel C: 13 Brain traits (lilac gradient)

p_c <- ggplot(df_grid_brain, aes(x = Gene, y = Trait_Label)) +
  geom_tile(fill = "#ffffff", color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_grid_brain, is.na(Counts)), fill = "#f3f4f6", color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_grid_brain, Counts > 0), aes(fill = Counts), color = "#e5e7eb", linewidth = 0.25) +
  geom_text(
    data = filter(df_grid_brain, Counts > 0),
    aes(label = Counts, color = Is_White_Text, fontface = Font_Face),
    size = 1.8
  ) +
  scale_color_manual(values = c("FALSE" = "#374151", "TRUE" = "#ffffff"), guide = "none") +
  scale_fill_gradientn(
    colors = c("#f4f0f8", "#d8ceeb", "#b5a3d7", "#8c72b8", "#614493", "#3d2268"),
    name = "CAAS count",
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(8, "pt"),
      barheight = unit(45, "pt")
    )
  ) +
  scale_x_discrete(limits = gene_order, expand = expansion(add = 0.6)) +
  labs(title = "c", y = "Brain traits (relative size)") +
  theme_tile() +
  theme(
    plot.title   = element_text(size = 10.5, face = "bold", color = "#374151", hjust = -0.06, vjust = 1),
    axis.title.y = element_text(size = 7, color = "#374151", face = "plain", margin = margin(r = 4, unit = "pt")),
    axis.text.y  = element_text(size = 6.5, color = "#374151", face = "plain"),
    axis.text.x  = element_blank(),
    legend.title = element_text(size = 5.5, color = "#374151", face = "bold", hjust = 0.5, margin = margin(b = 3, unit = "pt")),
    legend.text  = element_text(size = 5, color = "#374151")
  )

# Panel D: Total CAAS counts (muted slate-blue gradient, white for 0, soft grey for NA)

p_d <- ggplot(df_totals, aes(x = Gene, y = Metric)) +
  geom_tile(fill = "#ffffff", color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_totals, !is.na(Value) & Value > 0), aes(fill = Value), color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_totals, is.na(Value)), fill = "#f3f4f6", color = "#e5e7eb", linewidth = 0.25) +
  geom_text(
    aes(label = Label_Text, color = Is_White_Text, fontface = Font_Face, size = I(Text_Size))
  ) +
  scale_color_manual(values = c("FALSE" = "#374151", "TRUE" = "#ffffff"), guide = "none") +
  scale_fill_gradientn(
    colors = c("#f1f5f9", "#cbd5e1", "#94a3b8", "#64748b", "#334155", "#1e293b"),
    breaks = c(200, 500, 800),
    name = "Total CAAS",
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(8, "pt"),
      barheight = unit(22, "pt")
    )
  ) +
  scale_x_discrete(limits = gene_order, expand = expansion(add = 0.6)) +
  labs(title = "d") +
  theme_tile() +
  theme(
    plot.title   = element_text(size = 10.5, face = "bold", color = "#374151", hjust = -0.06, vjust = 1),
    axis.text.y  = element_text(size = 6.5, color = "#374151", face = "plain"),
    axis.text.x  = element_blank(),
    legend.title = element_text(size = 5.5, color = "#374151", face = "bold", hjust = 0.5, margin = margin(b = 2, unit = "pt")),
    legend.text  = element_text(size = 5, color = "#374151")
  )

# Panel E: CAAS/size (kb) density (pink/burgundy gradient)

p_e <- ggplot(df_density, aes(x = Gene, y = Metric)) +
  geom_tile(fill = "#ffffff", color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_density, is.na(Value)), fill = "#f3f4f6", color = "#e5e7eb", linewidth = 0.25) +
  geom_tile(data = filter(df_density, !is.na(Value) & Value > 0), aes(fill = Value), color = "#e5e7eb", linewidth = 0.25) +
  geom_text(
    aes(label = Label_Text, color = Is_White_Text, fontface = Font_Face, size = I(Text_Size))
  ) +
  scale_color_manual(values = c("FALSE" = "#374151", "TRUE" = "#ffffff"), guide = "none") +
  scale_fill_gradientn(
    colors = c("#fcf0f3", "#f4c2cb", "#db8a9a", "#b85c70", "#7a293a"),
    breaks = c(50, 100, 150),
    name = "CAAS/size (kb)",
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(8, "pt"),
      barheight = unit(22, "pt")
    )
  ) +
  scale_x_discrete(limits = gene_order, labels = gene_labels, expand = expansion(add = 0.6)) +
  labs(x = "Gene", title = "e") +
  theme_tile() +
  theme(
    plot.title   = element_text(size = 10.5, face = "bold", color = "#374151", hjust = -0.06, vjust = 1),
    axis.text.y  = element_text(size = 6.5, color = "#374151", face = "plain"),
    axis.text.x  = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "italic", size = 6.5, color = "#374151"),
    axis.title.x = element_text(size = 7, color = "#374151", face = "plain", margin = margin(t = 4, unit = "pt")),
    legend.title = element_text(size = 5.5, color = "#374151", face = "bold", hjust = 0.5, margin = margin(b = 2, unit = "pt")),
    legend.text  = element_text(size = 5, color = "#374151")
  )

# ------------------------------------------------------------------------------
# STEP 6. PANEL COMBINATION AND HIGH-RESOLUTION EXPORT (600 DPI)
# ------------------------------------------------------------------------------

combined_figure <- p_a / p_b / p_c / p_d / p_e + 
  plot_layout(heights = c(3.4, 3.4, 13, 1.3, 1.3))

print(combined_figure)

ggsave("../../../Figures/Figure_4/Figure_4.pdf", plot = combined_figure, width = 180, height = 172, units = "mm", device = cairo_pdf)
ggsave("../../../Figures/Figure_4/Figure_4.png", plot = combined_figure, width = 180, height = 172, units = "mm", dpi = 600, device = agg_png)
