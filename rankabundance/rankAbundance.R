# =============================================================================
# RankAbundance.R
# =============================================================================

library(tidyverse)
library(readxl)
library(vegan)
library(tcltk)
library(BiodiversityR) 
library(ggrepel)
library(ggpubr)

# Several packages (e.g. MASS, attached by multcomp when GLMM.R was run first in the same
# R session) mask dplyr::select; this keeps the dplyr version.
select <- dplyr::select

# =============================================================================
# FIGURE SETTINGS (edit here)
# =============================================================================

# Size of the figure, in mm (journal column widths: 84 single, 129 medium, 174 double)
figS2_width <- 174;  figS2_height <- 95     # Fig. S2   rank-abundance curves

# Text: family and sizes in points, as they print at final size
font_family <- "Arial"     # any font installed on your computer
text_pt     <- 8           # tick labels
title_pt    <- 9           # axis titles and panel names (Rainy season / Dry season)
label_pt    <- 7           # species names next to the points

# Colours and marks
season_colors <- c(Rainy = "steelblue4", Dry = "cyan3")
ra_line_mm    <- 0.5       # width of the rank-abundance lines
ra_point_size <- 1.6       # symbols
rad_show  <- "best"   # theoretical curves: "best" = lowest AIC in each season, "all" = the five models
theory_mm <- 0.5      # width of the theoretical curves
n_label <- 5   # number of species named next to the curves (most abundant first)
box_alpha     <- 0.7       # transparency of the boxes (evenness boxplot)
point_size    <- 0.9       # site points (evenness boxplot)
point_alpha   <- 0.5
line_mm       <- 0.35      # width of axis and box lines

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
    axis.title.y     = element_text(margin = margin(r = 4)),
    axis.title.x     = element_text(margin = margin(t = 4)),
    axis.line        = element_line(colour = "black", linewidth = line_mm),
    axis.ticks       = element_line(colour = "black", linewidth = line_mm),
    panel.grid.major = element_line(colour = "gray95", linewidth = 0.25, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    legend.position  = "none",
    strip.text       = element_text(size = title_pt, face = "bold"),
    strip.background = element_blank()
  )

# Save a figure as PNG and SVG in fig_dir, at the given size (mm)
save_fig <- function(plot, name, width, height) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = png_dpi, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), plot, width = width, height = height,
         units = "mm", bg = "white", device = svglite::svglite)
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

# Site x species matrix aggregated by season (one row per season)
comm_season <- raw |>
  group_by(season, species) |>
  summarise(n = sum(total), .groups = "drop") |>
  pivot_wider(names_from = species, values_from = n, values_fill = 0) |>
  arrange(season)

sp_mat_season <- comm_season |>
  select(-season) |>
  as.data.frame()

rownames(sp_mat_season) <- as.character(comm_season$season)

# Site x species matrix (for Pielou per site)
comm_wide <- raw |>
  group_by(season, site, species) |>
  summarise(n = sum(total), .groups = "drop") |>
  pivot_wider(names_from = species, values_from = n, values_fill = 0) |>
  arrange(season, site)

sp_mat <- comm_wide |> select(-season, -site) |> as.data.frame()

# -----------------------------------------------------------------------------
# 3. Rank-abundance with BiodiversityR
# rankabundance() returns: rank, abundance, proportion, plower, pupper
# -----------------------------------------------------------------------------

ra_dry <- rankabundance(sp_mat_season, y = comm_season,
                        factor = "season", level = "Dry") |>
  as.data.frame() |>
  rownames_to_column("species") |>
  mutate(season = "Dry", rank = as.numeric(rank))

ra_Rainy <- rankabundance(sp_mat_season, y = comm_season,
                        factor = "season", level = "Rainy") |>
  as.data.frame() |>
  rownames_to_column("species") |>
  mutate(season = "Rainy", rank = as.numeric(rank))

ra_all <- bind_rows(ra_dry, ra_Rainy) |>
  mutate(season = factor(season, levels = c("Dry", "Rainy")))

# Top 15 per season for species labels
ra_top15 <- ra_all |>
  group_by(season) |>
  slice_min(rank, n = 10) |>
  ungroup()|>
  mutate(season = factor(season, levels = c("Rainy", "Dry")))

# -----------------------------------------------------------------------------
# 4. Fit theoretical rank-abundance models (vegan::radfit)
# Models compared: Null, Preemption, Log-Normal, Zipf, Mandelbrot
# Best model selected by AIC
# -----------------------------------------------------------------------------

cat("\n--- Rank-abundance model fitting ---\n")

rad_dry <- radfit(sp_mat_season["Dry", ])
rad_Rainy <- radfit(sp_mat_season["Rainy", ])

cat("\nDry season:\n")
print(rad_dry)

cat("\nRainy season:\n")
print(rad_Rainy)

# Extract best model per season
best_dry <- names(which.min(AIC(rad_dry)))
best_Rainy <- names(which.min(AIC(rad_Rainy)))

cat(sprintf("\nBest model — Dry: %s | Rainy: %s\n", best_dry, best_Rainy))

# Fitted curves of the models, as proportional abundance (%), the same scale
# as the observed curves
rad_to_df <- function(fit, ssn, total) {
  fv <- fitted(fit)                               # one column per model, one row per rank
  as_tibble(fv) |>
    mutate(rank = seq_len(nrow(fv))) |>
    pivot_longer(-rank, names_to = "model", values_to = "fitted") |>
    mutate(season = ssn, proportion = 100 * fitted / total)
}

rad_curves <- bind_rows(
  rad_to_df(rad_dry,   "Dry",   sum(sp_mat_season["Dry", ])),
  rad_to_df(rad_Rainy, "Rainy", sum(sp_mat_season["Rainy", ]))
) |>
  mutate(season = factor(season, levels = c("Rainy", "Dry")))

best_models <- tibble(season = factor(c("Rainy", "Dry"), levels = c("Rainy", "Dry")),
                      model  = c(best_Rainy, best_dry))

# Curves to draw: the best model of each season, or all five (rad_show)
rad_plot <- if (rad_show == "best") {
  semi_join(rad_curves, best_models, by = c("season", "model"))
} else rad_curves

# -----------------------------------------------------------------------------
# 5. Rank-abundance plot with the theoretical curves
# -----------------------------------------------------------------------------

ra_obs <- ra_all |> mutate(season = factor(season, levels = c("Rainy", "Dry")))

plot_ra <- ggplot(ra_obs,
                  aes(x = rank, y = proportion,
                      color = season, shape = season)) +
  # theoretical curves (behind the observed ones)
  geom_line(data = rad_plot,
            aes(x = rank, y = proportion, linetype = model, group = model),
            inherit.aes = FALSE, colour = "black", linewidth = theory_mm) +
  scale_linetype_manual(name = "Model",
                        values = c(Null = "dotted", Preemption = "dashed",
                                   Lognormal = "longdash", Zipf = "dotdash",
                                   Mandelbrot = "twodash")) +
  # name of the best model in each panel
  (if (rad_show == "best")
    geom_text(data = best_models, aes(label = paste("Best fit:", model)),
              x = Inf, y = Inf, inherit.aes = FALSE, hjust = 1.05, vjust = 1.8,
              size = pt_to_mm(text_pt), family = font_family)) +
  geom_line(linewidth = ra_line_mm) +
  geom_point(size = ra_point_size) +
  # names of the most abundant species, placed to the right of their points
  ggrepel::geom_text_repel(
    data = filter(ra_obs, rank <= n_label), aes(label = species),
    size = pt_to_mm(label_pt), family = font_family, fontface = "italic",
    color = "black", hjust = 0, nudge_x = 1.5, direction = "y",
    min.segment.length = 0, segment.size = 0.25, segment.color = "gray50",
    box.padding = 0.15, seed = 1
  ) +
  scale_color_manual(values = season_colors,
                     labels = c("Rainy season", "Dry season")) +
  scale_shape_manual(values = c(Rainy = 17, Dry = 16),
                     labels = c("Rainy season", "Dry season")) +
  scale_x_continuous("Species rank", breaks = c(1, 10, 20, 30),
                     expand = expansion(mult = c(0.03, 0.08))) +
  scale_y_log10("Proportional abundance (%)",
                breaks = c(0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50),
                labels = scales::label_number(drop0trailing = TRUE),
                expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap(~ season,
             labeller = labeller(season = c(Rainy = "Rainy season",
                                            Dry = "Dry season"))) +
  labs(color = "Season", shape = "Season") +
  guides(color = "none", shape = "none") +
  theme_beetles +
  theme(
    strip.text       = element_text(size = title_pt, face = "bold"),
    strip.background = element_blank(),
    # the legend of the models is only needed when all five are drawn
    legend.position  = if (rad_show == "all") "bottom" else "none"
  )

# -----------------------------------------------------------------------------
# 6. Pielou's evenness per site x season
# -----------------------------------------------------------------------------

pielou_df <- comm_wide |>
  select(season, site) |>
  mutate(
    shannon  = diversity(sp_mat, index = "shannon"),
    richness = specnumber(sp_mat),
    pielou   = shannon / log(richness)
  )

pielou_summary <- pielou_df |>
  group_by(season) |>
  summarise(
    mean_J   = round(mean(pielou,   na.rm = TRUE), 3),
    sd_J     = round(sd(pielou,     na.rm = TRUE), 3),
    median_J = round(median(pielou, na.rm = TRUE), 3),
    .groups  = "drop"
  )

cat("\n--- Pielou's evenness (J') per season ---\n")
print(pielou_summary)

# Pielou's evenness of the pooled assemblage of each season (H' / ln S on the season totals)
pielou_pooled <- tibble(
  season   = rownames(sp_mat_season),
  shannon  = diversity(sp_mat_season, index = "shannon"),
  richness = specnumber(sp_mat_season),
  pielou   = shannon / log(richness)
)

cat("\n--- Pielou's evenness (J') of the pooled assemblage ---\n")
print(pielou_pooled)

plot_pielou <- ggplot(pielou_df,
                      aes(x = season, y = pielou, fill = season)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = box_alpha,
               linewidth = line_mm * 0.9) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             size = point_size, alpha = point_alpha, colour = "gray30", shape = 16) +
  scale_fill_manual(values = season_colors) +
  scale_y_continuous(NULL,
                     breaks = seq(0, 1, 0.25),
                     limits = c(0, 1.1)) +
  theme_beetles +
  theme(axis.title.x = element_blank(),
        legend.position = "none")

# -----------------------------------------------------------------------------
# 7. Export
# -----------------------------------------------------------------------------

save_fig(plot_ra, "FigS2_rankAbundance", width = figS2_width, height = figS2_height)

# Save radfit model comparison to Excel
wb <- openxlsx::createWorkbook()

# Model AIC comparison
aic_dry <- as.data.frame(AIC(rad_dry)) |>
  rownames_to_column("model") |>
  mutate(season = "Dry", .before = 1)

aic_Rainy <- as.data.frame(AIC(rad_Rainy)) |>
  rownames_to_column("model") |>
  mutate(season = "Rainy", .before = 1)

aic_tbl <- bind_rows(aic_dry, aic_Rainy) |>
  rename(AIC = 3) |>
  # The rainy-season AIC values sit in their own column (AIC(rad_Rainy)), so the best model
  # is flagged on whichever of the two columns holds the value
  mutate(best = coalesce(AIC, .data[["AIC(rad_Rainy)"]]) ==
                min(coalesce(AIC, .data[["AIC(rad_Rainy)"]])), .by = season)

openxlsx::addWorksheet(wb, "RadfitAIC")
openxlsx::writeDataTable(wb, "RadfitAIC", aic_tbl,
                         tableStyle = "TableStyleMedium9")
openxlsx::setColWidths(wb, "RadfitAIC",
                       cols = 1:ncol(aic_tbl), widths = "auto")

openxlsx::addWorksheet(wb, "Pielou")
openxlsx::writeDataTable(wb, "Pielou", pielou_summary,
                         tableStyle = "TableStyleMedium9")

dir.create("results", showWarnings = FALSE)
openxlsx::saveWorkbook(wb, "results/rankAbundanceResults.xlsx", overwrite = TRUE)