# =============================================================================
# 01_AlphaDiversity.R
# Alpha diversity analysis — Dung beetles seasonality study
# Metrics: species richness, Shannon, Simpson, Pielou's J
# Inference: iNEXT Hill diversity profiles (q0, q1, q2)
# Note: significance of season effect on richness and abundance
#       is tested in 03_GLM.R
# =============================================================================

library(tidyverse)
library(readxl)
library(vegan)
library(iNEXT)
library(ggpubr)

# Several packages (e.g. MASS, attached by multcomp when GLMM.R was run first in the same
# R session) mask dplyr::select; this keeps the dplyr version.
select <- dplyr::select

# =============================================================================
# FIGURE SETTINGS (edit here)
# =============================================================================

# Size of each figure, in mm (journal column widths: 84 single, 129 medium, 174 double)
figS1_width     <- 129;  figS1_height     <- 90     # Fig. S1   Hill numbers
curves_width    <- 129;  curves_height    <- 150    # rarefaction and coverage curves
boxplots_width  <- 174;  boxplots_height  <- 130    # alpha-diversity boxplots

# Text: family and sizes in points, as they print at final size
font_family <- "Arial"     # any font installed on your computer
text_pt     <- 8           # tick labels, legend
title_pt    <- 9           # axis titles

# Colours and marks
season_colors <- c(Rainy = "steelblue4", Dry = "cyan3")
box_alpha     <- 0.7       # transparency of the boxes
point_size    <- 0.9       # site points in the boxplots
point_alpha   <- 0.5
line_mm       <- 0.35      # width of axis and box lines
curve_line_mm <- 0.5       # rarefaction curves: line width
curve_point   <- 1.8       # rarefaction curves: symbol size

# Output: one PNG and one SVG per figure
fig_dir <- "figures"
png_dpi <- 300

# --- Style and helper functions ---------------------------------------------

if (!font_family %in% systemfonts::system_fonts()$family) {
  warning("Font '", font_family, "' is not installed; using the default sans font.", call. = FALSE)
  font_family <- "sans"
}

theme_beetles <- theme_classic(base_family = font_family, base_size = text_pt) +
  theme(
    text             = element_text(family = font_family, colour = "black"),
    axis.text        = element_text(colour = "black", size = text_pt),
    axis.title       = element_text(colour = "black", size = title_pt, face = "bold"),
    axis.title.y     = element_text(margin = margin(r = 4)),
    axis.title.x     = element_text(margin = margin(t = 4)),
    axis.line        = element_line(colour = "black", linewidth = line_mm),
    axis.ticks       = element_line(colour = "black", linewidth = line_mm),
    panel.grid.major = element_line(colour = "gray95", linewidth = 0.25, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    legend.position  = "none",
    legend.text      = element_text(size = text_pt),
    legend.title     = element_text(size = title_pt, face = "bold")
  )

# Save a figure as PNG and SVG in fig_dir, at the given size (mm)
save_fig <- function(plot, name, width, height) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = png_dpi, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), plot, width = width, height = height,
         units = "mm", bg = "white", device = svglite::svglite)
}

# ggiNEXT draws thick lines and large symbols meant for big figures; this
# scales them down for a figure printed at journal size
# (curve_line_mm and curve_point above).
shrink_inext <- function(p, line = curve_line_mm, point = curve_point) {
  for (i in seq_along(p$layers)) {
    g <- class(p$layers[[i]]$geom)[1]
    new <- switch(g, GeomLine = line, GeomPoint = point, NULL)
    if (is.null(new)) next
    for (nm in c("size", "linewidth")) {
      if (!is.null(p$layers[[i]]$aes_params[[nm]])) p$layers[[i]]$aes_params[[nm]] <- new
    }
  }
  p
}


# -----------------------------------------------------------------------------
# 1. Data
# -----------------------------------------------------------------------------

raw <- read_excel("DataIAvH.xlsx") |>
  mutate(season = factor(season, levels = c("Rainy", "Dry"))) |>
  # Balanced paired design: keep only the sites sampled in both seasons
  filter(n_distinct(season) == 2, .by = site)

cat("Sites analysed:", n_distinct(raw$site),
    "| site-season combinations:", nrow(distinct(raw, site, season)), "\n")

# Abundance vectors per season for iNEXT
# Named numeric vector of species abundances, zeros excluded
abund_list <- raw |>
  group_by(season, species) |>
  summarise(n = sum(total), .groups = "drop") |>
  pivot_wider(names_from = season, values_from = n, values_fill = 0) |>
  select(Rainy, Dry) |>
  as.list() |>
  lapply(function(x) x[x > 0])

# Site x species matrix for vegan-based metrics per site
comm_wide <- raw |>
  group_by(season, site, species) |>
  summarise(n = sum(total), .groups = "drop") |>
  pivot_wider(names_from = species, values_from = n, values_fill = 0) |>
  arrange(season, site)

sp_mat <- comm_wide |> select(-season, -site) |> as.data.frame()

# -----------------------------------------------------------------------------
# 2. Site-level alpha diversity metrics
# -----------------------------------------------------------------------------

alpha_df <- comm_wide |>
  select(season, site) |>
  mutate(
    richness  = specnumber(sp_mat),
    abundance = rowSums(sp_mat),
    shannon   = diversity(sp_mat, index = "shannon"),
    simpson   = diversity(sp_mat, index = "simpson"),
    pielou    = shannon / log(richness)
  )

# Summary statistics per season
alpha_summary <- alpha_df |>
  group_by(season) |>
  summarise(
    across(richness:pielou,
           list(mean   = \(x) round(mean(x,   na.rm = TRUE), 2),
                sd     = \(x) round(sd(x,     na.rm = TRUE), 2),
                median = \(x) round(median(x, na.rm = TRUE), 2)),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  )

print(alpha_summary)

# -----------------------------------------------------------------------------
# 4. iNEXT — Hill diversity profiles (q0, q1, q2)
# Inference: non-overlapping 95% CIs indicate significant difference
# -----------------------------------------------------------------------------

inext_out <- iNEXT(abund_list, datatype = "abundance")

# Extract asymptotic estimates for profile plot
asy_est <- inext_out$AsyEst |>
  as_tibble() |>
  filter(Diversity %in% c("Species richness", "Shannon diversity", "Simpson diversity")) |>
  mutate(
    q = recode(Diversity,
               "Species richness"  = "q0",
               "Shannon diversity" = "q1",
               "Simpson diversity" = "q2"),
    q_num = recode(q, q0 = 1L, q1 = 2L, q2 = 3L)
  )|>
  mutate(Assemblage = factor(Assemblage, levels = c("Rainy", "Dry")))

# Hill diversity profile plot
plot_hill <- ggplot(asy_est,
                    aes(x = q, y = Estimator,
                        fill = Assemblage,
                        ymin = LCL, ymax = UCL)) +
  geom_col(position = position_dodge(width = 0.6),
           width = 0.5, alpha = 0.85) +
  geom_errorbar(position = position_dodge(width = 0.6),
                width = 0.2, linewidth = 0.35) +
  scale_fill_manual(values = season_colors,
                    labels = c("Rainy", "Dry")) +
  labs(x = "Diversity order (q)",
       y = "Effective number of species",
       fill = "Season") +
  theme_beetles +
  theme(legend.position = "top")

# -----------------------------------------------------------------------------
# 5. iNEXT — rarefaction / extrapolation curves (q0)
# -----------------------------------------------------------------------------

q0_out <- iNEXT(abund_list, q = 0, datatype = "abundance", endpoint = 30000)

# Species accumulation curve
plot_curves <- ggiNEXT(q0_out, type = 1) +
  scale_color_manual(values = season_colors) +
  scale_fill_manual(values = season_colors) +
  guides(color = guide_legend(title = NULL),
         fill  = guide_legend(title = NULL)) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(y = "Species richness (q0)", x = "Number of individuals") +
  theme_beetles +
  theme(legend.position = "top")

# Sample coverage curve
plot_coverage <- ggiNEXT(q0_out, type = 2) +
  scale_color_manual(values = season_colors) +
  scale_fill_manual(values = season_colors) +
  guides(color = guide_legend(title = NULL),
         fill  = guide_legend(title = NULL)) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(x = "Number of individuals", y = "Sample coverage") +
  theme_beetles +
  theme(legend.position = "none")

# smaller lines and symbols for journal-size figures
plot_curves   <- shrink_inext(plot_curves)
plot_coverage <- shrink_inext(plot_coverage)

combined_rar <- ggarrange(plot_curves, plot_coverage,
                          ncol = 1, nrow = 2,
                          align = "v",
                          common.legend = TRUE, legend = "top")

# -----------------------------------------------------------------------------
# 6. Boxplots — site-level alpha metrics by season
# Visual summary only; statistical inference is in 03_GLM.R
# -----------------------------------------------------------------------------

make_boxplot <- function(data, yvar, ylab, ylims, breaks) {
  ggplot(data, aes(x = season, y = .data[[yvar]], fill = season)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, alpha = box_alpha,
                 linewidth = line_mm * 0.9) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
               size = point_size, alpha = point_alpha, colour = "gray30", shape = 16) +
    scale_fill_manual(values = season_colors) +
    scale_y_continuous(ylab, breaks = breaks, limits = ylims) +
    theme_beetles +
    theme(legend.position = "none",
          axis.title.x    = element_blank())
}

p_rich  <- make_boxplot(alpha_df, "richness",  "Species richness",
                        ylims = c(0, 25),   breaks = seq(0, 25, 5))
p_abund <- make_boxplot(alpha_df, "abundance", "Number of individuals",
                        ylims = c(0, 1100), breaks = seq(0, 1000, 250))
p_shan  <- make_boxplot(alpha_df, "shannon",   "Shannon diversity (H')",
                        ylims = c(0, 3.2),  breaks = seq(0, 3, 1))
p_piel  <- make_boxplot(alpha_df, "pielou",    "Pielou's evenness (J')",
                        ylims = c(0, 1.05), breaks = seq(0, 1, 0.25))

panel_alpha <- ggarrange(p_abund, p_rich, p_shan, p_piel,
                         ncol = 2, nrow = 2,
                         align = "hv",
                         common.legend = TRUE, legend = "none")

# -----------------------------------------------------------------------------
# 7. Export
# -----------------------------------------------------------------------------

save_fig(plot_hill,    "FigS1_hill",        width = figS1_width,    height = figS1_height)
save_fig(combined_rar, "diversityCurves",   width = curves_width,   height = curves_height)
save_fig(panel_alpha,  "diversityBoxplots", width = boxplots_width, height = boxplots_height)