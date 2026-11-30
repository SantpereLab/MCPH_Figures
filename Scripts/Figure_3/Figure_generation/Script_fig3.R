# FIGURE 3: SCATTERPLOT (PANEL A) AND VIOLIN PLOT (PANEL B) by Cristina Torredemer 

# ------------------------------------------------------------------------------
# STEP 1. LOAD LIBRARIES AND CONFIGURE VECTOR FONTS
# ------------------------------------------------------------------------------

# Data wrangling and spatial geometry

library(readxl)
library(dplyr)

# Core visualization and label placement

library(ggplot2)
library(ggrepel)
library(ggExtra)   # Required for marginal density distributions (Panel A)
library(patchwork) # Elegant panel assembly (Panel A + Panel B)

# High-fidelity rendering and typography

library(ragg)      # High-definition raster rendering engine
library(showtext)  # Vector font embedding for flawless PDF exports

# Enable showtext for strict typographic fidelity and vector metrics

showtext_auto()
showtext_opts(dpi = 600)
update_geom_defaults("text", list(family = "sans"))

# Custom 5-pointed star geom matching standard geom_point() fill and border stroke

GeomStar <- ggproto(
  "GeomStar", Geom,
  required_aes = c("x", "y"),
  default_aes = aes(
    size   = 1.9,
    fill   = "#937BBA",
    colour = "#5C4182",
    stroke = 0.3,
    alpha  = 0.95
  ),
  draw_panel = function(data, panel_params, coord) {
    coords <- coord$transform(data, panel_params)
    n <- nrow(coords)
    if (n == 0) return(grid::nullGrob())
    
    angles <- pi / 2 + (0:9) * (2 * pi / 10)
    radii_mult <- rep(c(1, 0.42), 5)
    
    x_list <- vector("list", n)
    y_list <- vector("list", n)
    
    for (i in seq_len(n)) {
      r_mm <- coords$size[i] * 0.45
      dx <- r_mm * radii_mult * cos(angles)
      dy <- r_mm * radii_mult * sin(angles)
      x_list[[i]] <- grid::unit(rep(coords$x[i], 10), "native") + grid::unit(dx, "mm")
      y_list[[i]] <- grid::unit(rep(coords$y[i], 10), "native") + grid::unit(dy, "mm")
    }
    
    grid::polygonGrob(
      x  = Reduce(grid::unit.c, x_list),
      y  = Reduce(grid::unit.c, y_list),
      id = rep(seq_len(n), each = 10),
      gp = grid::gpar(
        fill = ggplot2::alpha(coords$fill, coords$alpha),
        col  = ggplot2::alpha(coords$colour, coords$alpha),
        lwd  = coords$stroke * .stroke / 2
      )
    )
  }
)

geom_star_point <- function(mapping = NULL, data = NULL, stat = "identity",
                            position = "identity", na.rm = FALSE, show.legend = NA,
                            inherit.aes = TRUE, ...) {
  layer(
    geom = GeomStar, mapping = mapping, data = data, stat = stat,
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, ...)
  )
}

# ------------------------------------------------------------------------------
# STEP 2. LOAD AND CLEAN MAIN DATASET
# ------------------------------------------------------------------------------

# Load the unified dataset containing evolutionary metrics and p-values (final_table.xlsx).

df_raw <- read_excel("../../../Data/Figure_3/Figure_generation/final_table.xlsx", na = c("", "NA", "N/A", "#N/A", "NaN"))

df_clean <- df_raw %>%
  filter(!is.na(GeneName)) %>%
  rename(
    Gene         = GeneName,
    pN_pS        = `pN/pS`,
    DN_DS        = `DN/DS`,
    Alpha        = Alphas,
    perce_pN_pS  = perce_pNpS,
    perce_DN_DS  = perce_DNDS,
    perce_Alpha  = perce_Alphas
  ) %>%
  mutate(
    # String cleaning: Remove trailing spaces, significance asterisks, and dagger symbols (†)
    Gene        = trimws(gsub("[\\*†]+", "", gsub("\\s+", "", Gene))),
    # Enforce numeric typing for all evolutionary metrics
    pN_pS       = as.numeric(pN_pS),
    DN_DS       = as.numeric(DN_DS),
    Alpha       = as.numeric(Alpha),
    perce_pN_pS = as.numeric(perce_pN_pS),
    perce_DN_DS = as.numeric(perce_DN_DS),
    perce_Alpha = as.numeric(perce_Alpha)
  )

# Set seed for reproducible jittering and label placement (ggrepel)

set.seed(42)

# ------------------------------------------------------------------------------
# STEP 3. PUBLICATION-READY VISUAL THEMES 
# ------------------------------------------------------------------------------

theme_scatter <- function() {
  theme_bw(base_size = 7, base_family = "sans") +
    theme(
      axis.text          = element_text(size = 5.5, color = "#374151", face = "plain"),
      axis.title.x       = element_text(size = 6.2, color = "#374151", face = "plain", margin = margin(t = 5, unit = "pt")),
      axis.title.y       = element_text(size = 6.2, color = "#374151", face = "plain", margin = margin(r = 5, unit = "pt")),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.grid.major   = element_line(color = "#EFEAEF", linewidth = 0.2),
      panel.grid.minor   = element_blank(),
      panel.border       = element_rect(color = "#d1d5db", linewidth = 0.3, fill = NA),
      axis.ticks         = element_line(color = "#9ca3af", linewidth = 0.2),
      axis.ticks.length  = unit(1.2, "pt"),
      legend.position    = "none",
      plot.margin        = margin(t = 2, r = 2, b = 2, l = 2, unit = "pt")
    )
}

theme_violin <- function() {
  theme_bw(base_size = 7, base_family = "sans") +
    theme(
      axis.text.y        = element_text(size = 5.8, color = "#374151", face = "plain"),
      axis.title.y       = element_text(size = 6.8, color = "#374151", face = "plain", margin = margin(r = 5, unit = "pt")),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      axis.title.x       = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_line(color = "#EFEAEF", linewidth = 0.2),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.border       = element_rect(color = "#d1d5db", linewidth = 0.3, fill = NA),
      axis.ticks.y       = element_line(color = "#9ca3af", linewidth = 0.2),
      axis.ticks.length  = unit(1.2, "pt"),
      legend.position    = "none",
      plot.margin        = margin(t = 18, r = 6, b = 2, l = 6, unit = "pt")
    )
}

# ------------------------------------------------------------------------------
# PANEL A: SCATTERPLOT (dN/dS vs pN/pS) WITH MARGINAL DENSITIES
# ------------------------------------------------------------------------------

# Genome-wide top 10% dN/dS cut-off (90th percentile from Enard et al., 2016)

dnds_cutoff <- 2.67

df_scatter <- df_clean %>%
  filter(!is.na(pN_pS) & !is.na(DN_DS)) %>%
  mutate(
    BUSTED_p_value = as.numeric(BUSTED_p_value),
    Human          = as.numeric(Human),
    
    # Slight visual separation for identical coordinates:
    # (0.6667, 1.0000): NCAPD2 & RRP7A
    # (0.0000, 0.0000): CDK6, NUP37, SNRPE & TRAPPC14
    
    DN_DS_plot = case_when(
      Gene == "NCAPD2"   ~ DN_DS - 0.03,
      Gene == "RRP7A"    ~ DN_DS + 0.03,
      Gene == "CDK6"     ~ DN_DS - 0.03,
      Gene == "NUP37"    ~ DN_DS + 0.03,
      Gene == "SNRPE"    ~ DN_DS - 0.03,
      Gene == "TRAPPC14" ~ DN_DS + 0.03,
      TRUE               ~ DN_DS
    ),
    pN_pS_plot = case_when(
      Gene == "CDK6"     ~ pN_pS - 0.025,
      Gene == "NUP37"    ~ pN_pS - 0.025,
      Gene == "SNRPE"    ~ pN_pS + 0.025,
      Gene == "TRAPPC14" ~ pN_pS + 0.025,
      TRUE               ~ pN_pS
    ),
    
    # Three selection criteria for highlighting points
    
    is_dnds_top10  = !is.na(DN_DS) & DN_DS > dnds_cutoff,
    is_busted_sig  = !is.na(BUSTED_p_value) & BUSTED_p_value < 0.05,
    is_bsrel_human = !is.na(Human) & Human > 0 & Human < 0.05,
    is_highlighted = is_dnds_top10 | is_busted_sig | is_bsrel_human,
    
    # Gene labels without asterisks; uniform italic typography across all genes
    
    Gene_label  = Gene,
    label_face  = "italic",
    label_color = if_else(is_highlighted, "#374151", "#4B5563"),
    
    # Numeric shape codes for circles (21) and diamond (23); 5-pointed stars plotted via geom_star_point()
    
    point_shape_num = if_else(is_bsrel_human, 23, 21),
    
    # Consistent fill and border outline across circles, diamond, and 5-pointed stars
    
    pt_fill = case_when(
      Gene == "WDR62" ~ "#4A1D88",
      is_highlighted  ~ "#937BBA",
      TRUE            ~ "#D8CEEB"
    ),
    pt_color = case_when(
      Gene == "WDR62" ~ "#2E1059",
      is_highlighted  ~ "#5C4182",
      TRUE            ~ "#8A71B5"
    ),
    pt_size = case_when(
      Gene == "WDR62" ~ 2.2,
      is_dnds_top10   ~ 1.9,
      is_highlighted  ~ 1.4,
      TRUE            ~ 1.25
    ),
    
    nudge_x = case_when(
      Gene == "CENPJ"    ~  0.00,
      Gene == "CEP152"   ~  0.00,
      Gene == "COPB2"    ~  0.00,
      Gene == "STIL"     ~  0.00,
      Gene == "CDK5RAP2" ~ -0.28,
      Gene == "NCAPD2"   ~  0.00,
      Gene == "RRP7A"    ~  0.30,
      Gene == "WDFY3"    ~  0.30,
      Gene == "MFSD2A"   ~  0.00,
      Gene == "ZNF335"   ~  0.15,  
      Gene == "AKNA"     ~  0.30,
      Gene == "ANKLE2"   ~  0.00,
      Gene == "WDR62"    ~  0.00,
      Gene == "LMNB1"    ~  0.30,  
      Gene == "LMNB2"    ~  0.30,  
      Gene == "MCPH1"    ~  0.00,
      Gene == "NCAPH"    ~  0.00,
      Gene == "KNL1"     ~  0.00,
      Gene == "ASPM"     ~  0.30,
      Gene == "SASS6"    ~  0.00,
      Gene == "CEP135"   ~  0.00,
      Gene == "KIF14"    ~  0.00,
      Gene == "BUB1"     ~  0.00,
      Gene == "CENPE"    ~  0.00,
      Gene == "TRAPPC14" ~  0.18,
      Gene == "NCAPD3"   ~ -0.35,
      Gene == "CIT"      ~  0.17,
      Gene == "CDK4"     ~ -0.10,
      Gene == "PHC1"     ~  0.16,
      TRUE               ~  0.10
    ),
    nudge_y = case_when(
      Gene == "CENPJ"    ~  0.12,
      Gene == "CEP152"   ~  0.15,
      Gene == "COPB2"    ~  0.12,
      Gene == "STIL"     ~ -0.15,
      Gene == "CDK5RAP2" ~  0.12,
      Gene == "NCAPD2"   ~  0.12,
      Gene == "RRP7A"    ~  0.00,
      Gene == "WDFY3"    ~  0.00,
      Gene == "MFSD2A"   ~ -0.12,
      Gene == "ZNF335"   ~ -0.11,  
      Gene == "AKNA"     ~  0.00,
      Gene == "ANKLE2"   ~ -0.15,
      Gene == "WDR62"    ~ -0.15,
      Gene == "LMNB1"    ~  0.00,  
      Gene == "LMNB2"    ~  0.00,
      Gene == "MCPH1"    ~  0.12,
      Gene == "NCAPH"    ~  0.12,
      Gene == "KNL1"     ~  0.12,
      Gene == "ASPM"     ~  0.00,
      Gene == "SASS6"    ~  0.12,
      Gene == "CEP135"   ~  0.12,
      Gene == "KIF14"    ~  0.12,
      Gene == "BUB1"     ~  0.12,
      Gene == "CENPE"    ~  0.12,
      Gene == "TRAPPC14" ~  0.00,
      Gene == "NCAPD3"   ~  0.00, 
      Gene == "CIT"      ~  0.00, 
      Gene == "PHC1"     ~  0.00,
      Gene == "CDK4"     ~ -0.12,
      Gene == "CDK6"     ~  0.00,
      Gene == "NUP37"    ~  0.00,
      Gene == "SNRPE"    ~  0.00, 
      Gene == "PDCD6IP"  ~  0.10,
      TRUE               ~  0.10
    )
  )

df_scatter_bg <- filter(df_scatter, !is_highlighted)
df_scatter_hl <- filter(df_scatter, is_highlighted)

p_scatter <- ggplot(df_scatter, aes(x = DN_DS_plot, y = pN_pS_plot)) +
  geom_abline(intercept = 0, slope = 1, linetype = "solid", color = "#d1d5db", linewidth = 0.3) +
  
  # Layer 1: Background points (none of the 3 criteria met — soft lilac circles with border)
  
  geom_point(
    data   = df_scatter_bg,
    aes(fill = pt_fill, color = pt_color, size = pt_size),
    shape  = 21,
    stroke = 0.3,
    alpha  = 0.90
  ) +
  
  # Layer 2: Highlighted circles & diamond (BUSTED p < 0.05 and BSREL Human p < 0.05)
  
  geom_point(
    data   = filter(df_scatter_hl, !is_dnds_top10),
    aes(shape = point_shape_num, fill = pt_fill, color = pt_color, size = pt_size),
    stroke = 0.3,
    alpha  = 0.95
  ) +
  
  # Layer 3: Top 10% dN/dS 5-pointed stars with matching border outline
  
  geom_star_point(
    data   = filter(df_scatter_hl, is_dnds_top10),
    aes(fill = pt_fill, colour = pt_color, size = pt_size),
    stroke = 0.3,
    alpha  = 0.95
  ) +
  
  scale_shape_identity() +
  
  # Layer 4: Direct labels for ALL genes (uniform italic, preserved nudge positions)
  
  geom_text_repel(
    data          = df_scatter,
    aes(label = Gene_label, fontface = label_face, color = label_color),
    nudge_x       = df_scatter$nudge_x,
    nudge_y       = df_scatter$nudge_y,
    size          = 1.6,
    bg.color      = "white",
    bg.r          = 0.10,
    segment.color = NA,
    box.padding   = 0.02,
    point.padding = 0.02,
    max.overlaps  = Inf
  ) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_size_identity() +
  scale_x_continuous(limits = c(-0.2, 4.25), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.15, 3.55), expand = c(0, 0)) +
  labs(x = "dN/dS (Divergence)", y = "pN/pS (Polymorphism)") +
  theme_scatter()

# Append marginal density plots

p_scatter_marginal <- ggMarginal(
  p_scatter,
  type      = "density",
  margins   = "both",
  size      = 8,
  fill      = "#E6DCF0",
  color     = "#8A71B5",
  linewidth = 0.3,
  alpha     = 0.4
)

p_a_wrapped <- wrap_elements(p_scatter_marginal)

# ------------------------------------------------------------------------------
# PANEL B: ADAPTATION RATE (ALPHA) VIOLIN PLOT
# ------------------------------------------------------------------------------

df_c <- filter(df_clean, !is.na(Alpha)) %>%
  mutate(x_dummy = 0)

df_c_hl <- df_c %>%
  arrange(desc(Alpha)) %>%
  mutate(
    Gene_label = gsub("[\\*†]+", "", Gene),
    rank_idx   = row_number(),
    side       = if_else(rank_idx %% 2 == 1, "right", "left")
  )

spread_y_positions <- function(y_vals, min_gap = 0.28) {
  if (length(y_vals) <= 1) return(y_vals)
  y_out <- y_vals
  for (i in 2:length(y_out)) {
    if ((y_out[i - 1] - y_out[i]) < min_gap) {
      y_out[i] <- y_out[i - 1] - min_gap
    }
  }
  return(y_out)
}

df_c_right <- df_c_hl %>%
  filter(side == "right") %>%
  mutate(y_text = spread_y_positions(Alpha, min_gap = 0.28))

df_c_left <- df_c_hl %>%
  filter(side == "left") %>%
  mutate(y_text = spread_y_positions(Alpha, min_gap = 0.28))

df_c_annot <- bind_rows(df_c_right, df_c_left) %>%
  mutate(
    x_pt        = 0.0,
    y_pt        = Alpha,
    x_seg_start = if_else(side == "right", 0.012, -0.012),
    y_seg_start = y_pt,
    x_seg_end   = if_else(side == "right", 0.07, -0.07),
    y_seg_end   = y_text,
    x_text      = if_else(side == "right", 0.08, -0.08),
    hjust       = if_else(side == "right", 0, 1)
  )

df_c_bg <- filter(df_c_annot, Alpha < 0)

df_c_fg <- filter(df_c_annot, Alpha >= 0) %>%
  mutate(
    pt_fill  = if_else(Gene == "WDR62", "#4A1D88", "#937BBA"),
    pt_color = if_else(Gene == "WDR62", "#2E1059", "#5C4182"),
    pt_size  = if_else(Gene == "WDR62", 1.55, 1.3)
  )

p_b <- ggplot(df_c, aes(x = x_dummy, y = Alpha)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#d1d5db", linewidth = 0.3) +
  geom_violin(fill = "#f4f0f9", color = "#d8cded", linewidth = 0.35, width = 0.45, alpha = 0.85) +
  
  # Background Alpha < 0 genes (visible soft lilac with crisp border)
  
  geom_segment(
    data = df_c_bg,
    aes(x = x_seg_start, y = y_seg_start, xend = x_seg_end, yend = y_seg_end),
    color = "#A996C7", linewidth = 0.2, alpha = 0.55
  ) +
  geom_point(
    data = df_c_bg,
    aes(x = x_pt, y = y_pt),
    shape = 21, fill = "#D8CEEB", color = "#8A71B5", stroke = 0.3, size = 1.2, alpha = 0.90
  ) +
  geom_text(
    data = df_c_bg,
    aes(x = x_text, y = y_text, label = Gene_label, hjust = hjust),
    fontface = "italic", size = 2.0, color = "#4B5563"
  ) +
  
  # Highlighted Alpha >= 0 genes (vivid dark lilac, with WDR62 in deep purple)
  
  geom_segment(
    data = df_c_fg,
    aes(x = x_seg_start, y = y_seg_start, xend = x_seg_end, yend = y_seg_end),
    color = "#8A71B5", linewidth = 0.2, alpha = 0.60
  ) +
  geom_point(
    data   = df_c_fg,
    aes(x = x_pt, y = y_pt, fill = pt_fill, color = pt_color, size = pt_size),
    shape  = 21,
    stroke = 0.3,
    alpha  = 0.95
  ) +
  geom_text(
    data = df_c_fg,
    aes(x = x_text, y = y_text, label = Gene_label, hjust = hjust),
    fontface = "italic", size = 2.0, color = "#374151"
  ) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_size_identity() +
  labs(y = "Adaptation rate (α)") +
  theme_violin()

# ------------------------------------------------------------------------------
# STEP 4. PANEL COMBINATION AND EXPORT
# ------------------------------------------------------------------------------

p_combined <- (p_a_wrapped + p_b) + 
  plot_layout(widths = c(1.3, 0.7)) + 
  plot_annotation(tag_levels = 'a') & 
  theme(
    plot.tag          = element_text(face = "bold", size = 8.5, color = "#374151"),
    plot.tag.position = c(0.04, 0.99),
    plot.margin       = margin(t = 6, r = 6, b = 6, l = 4, unit = "pt")
  )

# Vector PDF using Cairo device 
ggsave("../../../Figures/Figure_3/Figure_3.pdf", plot = p_combined, width = 140, height = 80, units = "mm", device = cairo_pdf)
# High-res raster PNG using ragg device 
ggsave("../../../Figures/Figure_3/Figure_3.png", plot = p_combined, width = 140, height = 80, units = "mm", dpi = 600, device = agg_png)
