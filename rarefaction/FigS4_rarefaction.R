# =============================================================================
# FigS4_rarefaction.R
# Online Resource 1, Fig. S4: species richness at equal numbers of individuals.
#   (a) Individual-based rarefaction curves of the pooled assemblage of each
#       season, with 95% confidence bands.
#   (b) Paired difference (rainy minus dry) in rarefied richness at the smaller
#       abundance of each of the 39 sites sampled in both seasons.
#
# Input: DataIAvH.xlsx (one row per site x season x species, column "total")
# =============================================================================

library(tidyverse)
library(readxl)
library(vegan)
library(patchwork)

# =============================================================================
# SETTINGS (edit here)
# =============================================================================

# Data
data_file <- "DataIAvH.xlsx"

# Size of the figure, in mm (journal column widths: 84 single, 129 medium, 174 double)
figS4_width <- 174;  figS4_height <- 80

# Text: family and sizes in points, as they print at final size
font_family <- "Arial"     # any font installed on your computer
text_pt     <- 8           # tick labels
title_pt    <- 9           # axis titles
tag_pt      <- 12          # panel letters (a, b)
label_pt    <- 7.5         # text inside the panels

# Colours and marks
season_colors <- c(Rainy = "steelblue4", Dry = "cyan3")
curve_line_mm <- 0.6       # width of the rarefaction curves
band_alpha    <- 0.22      # transparency of the 95% bands
bar_width     <- 0.55      # width of the bars in panel b (0-1)
line_mm       <- 0.35      # width of axis lines
x_limits      <- c(10, 2e4)    # panel a: individuals (log scale)
y_limits      <- c(0, 40)      # panel a: species
legend_xy     <- c(0.80, 0.22) # panel a: legend position (0-1, inside the plot)

# Output: one PNG and one SVG per figure
fig_dir <- "figures"
png_dpi <- 300

# --- Style and helper functions ---------------------------------------------

if (!font_family %in% systemfonts::system_fonts()$family) {
  warning("Font '", font_family, "' is not installed; using the default sans font.", call. = FALSE)
  font_family <- "sans"
}

pt_to_mm <- function(pt) pt / ggplot2::.pt      # ggplot text sizes are in mm

theme_beetles <- theme_classic(base_family = font_family, base_size = text_pt) +
  theme(
    text             = element_text(family = font_family, colour = "black"),
    axis.text        = element_text(colour = "black", size = text_pt),
    axis.title       = element_text(colour = "black", size = title_pt, face = "bold"),
    axis.line        = element_line(colour = "black", linewidth = line_mm),
    axis.ticks       = element_line(colour = "black", linewidth = line_mm),
    panel.grid.major.y = element_line(colour = "gray90", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    legend.title     = element_blank(),
    legend.text      = element_text(size = text_pt),
    legend.background = element_blank(),
    legend.key.size  = unit(4, "mm"),
    plot.tag         = element_text(size = tag_pt, face = "bold"),
    plot.tag.position = "topleft"
  )

# legend inside the plot (works in ggplot2 < 3.5 and >= 3.5)
legend_inside <- function(xy) {
  if (utils::packageVersion("ggplot2") >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = xy)
  else
    theme(legend.position = xy)
}

save_fig <- function(plot, name, width, height) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = png_dpi, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), plot, width = width, height = height,
         units = "mm", bg = "white", device = svglite::svglite)
}

# --- 1. Data: site x season x species matrix (78 rows) ------------------------

d <- read_excel(data_file) |>
  mutate(season = factor(season, levels = c("Dry", "Rainy")))

agg <- d |> group_by(site, season, species) |> summarise(total = sum(total), .groups = "drop")
mat <- xtabs(total ~ interaction(site, season, sep = "|") + species, agg) |> as.matrix()
rn  <- rownames(mat)
meta <- tibble(row = rn,
               site   = sub("\\|.*", "", rn),
               season = factor(sub(".*\\|", "", rn), levels = c("Dry", "Rainy")))

cat("Sites:", n_distinct(meta$site), " site-season rows:", nrow(mat),
    " individuals:", sum(mat), " species:", ncol(mat), "\n")

# --- 2. (a) Pooled rarefaction curves ------------------------------------------

pool <- rbind(Dry   = colSums(mat[meta$season == "Dry", ]),
              Rainy = colSums(mat[meta$season == "Rainy", ]))

curves <- map_dfr(rownames(pool), \(s) {
  x    <- pool[s, ]
  n    <- sum(x)
  grid <- unique(round(c(seq(10, 200, 10), seq(250, 2000, 50), seq(2200, n, length.out = 40), n)))
  r    <- rarefy(x, grid, se = TRUE)
  tibble(season = s, n = grid, S = r[1, ], se = r[2, ])   # row 1 = S, row 2 = se
}) |>
  mutate(season = factor(season, levels = c("Rainy", "Dry")),
         lo = S - 1.96 * se, hi = S + 1.96 * se)

nmin <- min(rowSums(pool))
cat("\nPooled richness at the smaller total abundance (n =", nmin, "):\n")
print(rarefy(pool, nmin, se = TRUE))
for (n in c(500, 1000, 2000, 5000, nmin))
  cat("n =", n, " dry:", round(rarefy(pool["Dry", ], n), 1),
      " rainy:", round(rarefy(pool["Rainy", ], n), 1), "\n")

# --- 3. (b) Paired rarefaction within sites -----------------------------------
# For each site, both seasons are rarefied to the smaller of its two abundances.

paired <- map_dfr(unique(meta$site), \(s) {
  xd <- mat[paste0(s, "|Dry"), ];  xr <- mat[paste0(s, "|Rainy"), ]
  n  <- min(sum(xd), sum(xr))
  tibble(site = s, n_common = n, Nd = sum(xd), Nr = sum(xr),
         # vegan warns when most counts are singletons (small samples); harmless here
         rar_d = suppressWarnings(rarefy(xd, n)), rar_r = suppressWarnings(rarefy(xr, n)))
}) |>
  mutate(diff = rar_r - rar_d) |>
  arrange(diff) |>
  mutate(order = row_number(),
         higher = if_else(diff > 0, "Rainy", "Dry"))

mean_diff <- mean(paired$diff)
cat("\nPaired rarefaction at the smaller N of each site (", nrow(paired), "sites )\n")
cat("Mean rarefied richness: dry", round(mean(paired$rar_d), 2),
    " rainy", round(mean(paired$rar_r), 2), " mean diff", round(mean_diff, 2), "\n")
cat("Sites with higher / equal / lower richness in the rainy season:",
    sum(paired$diff > 0), sum(paired$diff == 0), sum(paired$diff < 0), "\n")
print(t.test(paired$rar_r, paired$rar_d, paired = TRUE))

# Tables behind the figure
dir.create("results", showWarnings = FALSE)
write_csv(curves, "results/rarefaction_pooled.csv")
write_csv(paired, "results/rarefaction_paired.csv")

# --- 4. Figure ------------------------------------------------------------------

pa <- ggplot(curves, aes(n, S, colour = season, fill = season)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = band_alpha, colour = NA) +
  geom_line(linewidth = curve_line_mm) +
  scale_colour_manual(values = season_colors, breaks = c("Rainy", "Dry")) +
  scale_fill_manual(values = season_colors, breaks = c("Rainy", "Dry")) +
  scale_x_log10(limits = x_limits, expand = expansion(mult = 0),
                breaks = 10^(1:4), labels = scales::label_math(10^.x, format = log10)) +
  scale_y_continuous(limits = y_limits, expand = expansion(mult = c(0, 0.02))) +
  annotation_logticks(sides = "b", short = unit(0.8, "mm"), mid = unit(1.2, "mm"),
                      long = unit(1.8, "mm"), size = 0.25) +
  labs(x = "Individuals (log scale)", y = "Species (pooled over sites)") +
  theme_beetles + legend_inside(legend_xy)

pb <- ggplot(paired, aes(order, diff, fill = higher)) +
  geom_col(width = bar_width) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = mean_diff, linetype = "dashed", colour = "black", linewidth = 0.4) +
  annotate("text", x = 1, y = mean_diff, hjust = 0, vjust = -0.6, family = font_family,
           size = pt_to_mm(label_pt),
           label = sprintf("mean %+.2f species", mean_diff)) +
  scale_fill_manual(values = season_colors, guide = "none") +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.8)) +
  scale_y_continuous(breaks = scales::breaks_width(2)) +
  labs(x = "39 paired sites (ordered)",
       y = "Rainy - dry richness at equal n") +
  theme_beetles

figS4 <- (pb | pa) + plot_annotation(tag_levels = "a")

save_fig(figS4, "FigS4_rarefaction", width = figS4_width, height = figS4_height)
