# =============================================================================
# 04_GLM_Seasonal_Analysis.R
# Dung beetle seasonality
# =============================================================================

library(tidyverse)
library(readxl)
library(glmmTMB)
library(emmeans)
library(multcomp)
library(DHARMa)
library(patchwork)
library(openxlsx)

# =============================================================================
# FIGURE SETTINGS (edit here)
# Everything that controls the look of the figures of this script is in this
# block and in the helper functions below it.
# =============================================================================

# Size of each figure, in mm (journal column widths: 84 single, 129 medium, 174 double)
fig2_width <- 174;  fig2_height <- 85     # Fig. 2   whole community
fig4_width <- 174;  fig4_height <- 120    # Fig. 4   feeding guilds
fig5_width <- 174;  fig5_height <- 120    # Fig. 5   body size
figS_width <- 174;  figS_height <- 120    # Fig. S   functional groups (2 x 2 panels)

# Text: family and sizes in points, as they print at final size
font_family <- "Arial"     # any font installed on your computer
text_pt     <- 8           # tick labels
title_pt    <- 9           # axis titles
tag_pt      <- 12          # panel letters (a, b, c ...)
letter_pt   <- 9           # significance letters above the boxes

# Colours and marks
season_colors <- c(Rainy = "steelblue4", Dry = "cyan3")
box_alpha     <- 0.7       # transparency of the boxes
point_size    <- 0.9       # site points
point_alpha   <- 0.5
line_mm       <- 0.35      # width of axis and box lines

# Write the group name (Tunneler, Dweller ...) above each panel of Figs. 4 and 5?
show_group_titles <- FALSE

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
    strip.text       = element_text(size = text_pt + 1, face = "bold"),
    strip.background = element_blank(),
    plot.tag         = element_text(size = tag_pt, face = "bold"),
    plot.tag.position = "topleft",
    plot.title       = element_text(size = text_pt + 1, face = "bold", hjust = 0.5)
  )

# Save a figure as PNG and SVG in fig_dir, at the given size (mm)
save_fig <- function(plot, name, width, height) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = png_dpi, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), plot, width = width, height = height,
         units = "mm", bg = "white", device = svglite::svglite)
}

# Text-only plot used as a shared axis title (angle = 90 for the y axis)
lab_plot <- function(label, angle = 0) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = label, angle = angle,
             fontface = "bold", size = pt_to_mm(title_pt), family = font_family) +
    theme_void()
}

# One boxplot panel: boxes + site points + significance letters.
#   d   : data frame with columns season and y (one row per site)
#   cld : data frame with columns season and .group (letters from emmeans/cld)
box_panel <- function(d, cld, tag = NULL, ylab = NULL, title = NULL) {
  yr   <- diff(range(d$y, na.rm = TRUE))
  lett <- d |>
    dplyr::group_by(season) |>
    dplyr::summarise(y_pos = max(y, na.rm = TRUE) + 0.03 * yr, .groups = "drop") |>
    dplyr::left_join(cld, by = "season") |>
    dplyr::mutate(.group = trimws(.group))
  
  ggplot(d, aes(x = season, y = y, fill = season)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, alpha = box_alpha,
                 linewidth = line_mm * 0.9) +
    # height = 0: counts are integers, so points are only spread sideways
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
               size = point_size, alpha = point_alpha, colour = "gray30", shape = 16) +
    geom_text(data = lett, aes(x = season, y = y_pos, label = .group),
              inherit.aes = FALSE, size = pt_to_mm(letter_pt), family = font_family,
              vjust = 0) +
    scale_fill_manual(values = season_colors) +
    scale_y_continuous(labels = scales::label_comma(),
                       expand = expansion(mult = c(0.03, 0.16))) +
    expand_limits(y = 0) +
    labs(tag = tag, title = title, x = NULL, y = ylab) +
    theme_beetles
}

# Panels in ncol columns with a shared y-axis title on the left
panel_block <- function(plots, ylab, ncol = length(plots)) {
  wrap_plots(lab_plot(ylab, angle = 90), wrap_plots(plots, ncol = ncol),
             widths = c(0.04, 1))
}

# Grid of panels: one row per response, panels aligned across rows, one
# y-axis title per row on the left and a shared "Season" title below.
#   top, bottom : lists of ggplots (same length) built with box_panel()
grid_figure <- function(top, bottom, ylab_top, ylab_bottom, xlab = "Season") {
  body  <- wrap_plots(c(top, bottom), ncol = length(top))
  ylabs <- lab_plot(ylab_top, angle = 90) / lab_plot(ylab_bottom, angle = 90)
  (wrap_plots(ylabs, body, widths = c(0.04, 1)) / lab_plot(xlab)) +
    plot_layout(heights = c(1, 0.05))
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

# --- LEVEL 1: whole-community site × season table ---
l1_data <- raw |>
  group_by(season, site) |>
  summarise(
    abundance = sum(total),
    richness  = n_distinct(species),
    .groups   = "drop"
  )

# --- LEVEL 2: guild long table ---
guild_levels <- c("Tunneler", "Dweller", "Roller")

l2_data <- raw |>
  mutate(guild = recode(FeedingStrategy,
                        C = "Tunneler", M = "Dweller", R = "Roller")) |>
  group_by(season, site, guild) |>
  summarise(
    abundance_g = sum(total),
    richness_g  = n_distinct(species),
    .groups     = "drop"
  ) |>
  complete(season, site, guild = guild_levels,
           fill = list(abundance_g = 0, richness_g = 0)) |>
  mutate(guild = factor(guild, levels = guild_levels))

# --- LEVEL 3: body size long table ---
bs_levels <- c("Small", "Medium", "Large")

l3_data <- raw |>
  mutate(BodySize = recode(BodySize, S = "Small", M = "Medium", L = "Large")) |>
  group_by(season, site, BodySize) |>
  summarise(
    abundance_b = sum(total),
    richness_b  = n_distinct(species),
    .groups     = "drop"
  ) |>
  complete(season, site, BodySize = bs_levels,
           fill = list(abundance_b = 0, richness_b = 0)) |>
  mutate(BodySize = factor(BodySize, levels = bs_levels))

# --- SUPPLEMENTARY: functional groups abundance (CS, CL, RS, RM) ---
fg_groups <- c("CS", "CL", "RS", "RM")

supp_data <- raw |>
  group_by(season, site, FunctGroup) |>
  summarise(abundance_fg = sum(total), .groups = "drop") |>
  filter(FunctGroup %in% fg_groups) |>
  complete(season, site, FunctGroup = fg_groups,
           fill = list(abundance_fg = 0)) |>
  mutate(FunctGroup = factor(FunctGroup, levels = fg_groups))

# -----------------------------------------------------------------------------
# 3. Helper functions
# -----------------------------------------------------------------------------

pearson_disp <- function(model) {
  res <- residuals(model, type = "pearson")
  round(sum(res^2) / df.residual(model), 3)
}

check_dispersion <- function(model, sim = NULL, n_sim = 500) {
  if (is.null(sim))
    sim <- simulateResiduals(model, n = n_sim, quiet = TRUE)
  dt      <- testDispersion(sim, plot = FALSE)
  ratio   <- pearson_disp(model)
  verdict <- dplyr::case_when(
    dt$p.value < 0.05 & ratio < 1 ~ "underdispersed — consider Poisson",
    dt$p.value < 0.05 & ratio > 1 ~ "overdispersed — consider nbinom1 or ZI",
    ratio < 0.5                   ~ "ratio < 0.5 — mild underdispersion, monitor",
    ratio > 2.0                   ~ "ratio > 2.0 — mild overdispersion, monitor",
    TRUE                          ~ "acceptable"
  )
  list(ratio = ratio, dharma_stat = round(dt$statistic, 4),
       dharma_pval = round(dt$p.value, 4), verdict = verdict)
}

# run_model():
#   Full pipeline for one response variable:
#     ZI check → interaction test (if group_var) → dispersion → emmeans + CLD
#   group_var: NULL for Level 1, else "guild" / "BodySize" / "FunctGroup"
run_model <- function(data, response, group_var = NULL,
                      family_fn, label, n_sim = 500) {
  
  cat(sprintf("\n========== %s ==========\n\n", label))
  fam_name   <- ifelse(identical(family_fn, poisson), "Poisson", "NegBin2")
  base_preds <- if (is.null(group_var)) "season"
  else paste("season *", group_var)
  
  fit_mod <- function(predictors, zi = FALSE) {
    f  <- as.formula(sprintf("%s ~ %s + (1|site)", response, predictors))
    zf <- if (zi) ~1 else ~0
    tryCatch(
      glmmTMB(f, family = family_fn, ziformula = zf, data = data),
      error = function(e) { cat("  Model failed:", conditionMessage(e), "\n"); NULL }
    )
  }
  
  # Step 1: fit and check ZI
  mod <- fit_mod(base_preds)
  if (is.null(mod)) stop(sprintf("[%s] Base model failed.", label))
  
  sim_tmp <- simulateResiduals(mod, n = n_sim, quiet = TRUE)
  zi_pval <- testZeroInflation(sim_tmp, plot = FALSE)$p.value
  zi_used <- zi_pval < 0.05
  
  if (zi_used) {
    cat(sprintf("  ZI detected (p = %.3f) — refitting with ziformula = ~1\n", zi_pval))
    mod2 <- fit_mod(base_preds, zi = TRUE)
    if (!is.null(mod2)) mod <- mod2 else zi_used <- FALSE
  }
  
  # Step 2: test interaction via drop1 (only if group_var present)
  keep_int <- FALSE
  d1_int   <- NULL
  d1_add   <- NULL
  
  if (!is.null(group_var)) {
    cat("  -- interaction test --\n")
    d1_int   <- drop1(mod, test = "Chisq")
    print(d1_int)
    int_term <- paste0("season:", group_var)
    int_pval <- d1_int[int_term, "Pr(>Chi)"]
    keep_int <- !is.na(int_pval) && int_pval < 0.10
    
    if (!keep_int) {
      cat(sprintf("  Interaction p = %.4f — simplifying to additive.\n",
                  ifelse(is.na(int_pval), NA, int_pval)))
      mod_a <- fit_mod(paste("season +", group_var), zi = zi_used)
      if (!is.null(mod_a)) {
        mod <- mod_a
        if (!zi_used) {
          sim2 <- simulateResiduals(mod, n = n_sim, quiet = TRUE)
          zi2  <- testZeroInflation(sim2, plot = FALSE)$p.value
          if (zi2 < 0.05) {
            cat(sprintf("  ZI in additive model (p = %.3f) — refitting.\n", zi2))
            mod_zi <- fit_mod(paste("season +", group_var), zi = TRUE)
            if (!is.null(mod_zi)) { mod <- mod_zi; zi_used <- TRUE }
          }
        }
        d1_add <- drop1(mod, test = "Chisq")
      } else {
        cat("  Additive failed — keeping interaction.\n")
        keep_int <- TRUE
      }
    } else {
      cat(sprintf("  Interaction p = %.4f — retained.\n", int_pval))
    }
  }
  
  final_preds <- if (is.null(group_var)) "season"
  else if (keep_int) paste("season *", group_var)
  else paste("season +", group_var)
  
  model_type <- sprintf("glmmTMB %s%s + (1|site) [%s]",
                        fam_name,
                        ifelse(zi_used, " ZI", ""),
                        ifelse(!is.null(group_var),
                               ifelse(keep_int, "interaction", "additive"),
                               "main effects"))
  
  cat(sprintf("\n  Final: %s\n", model_type))
  print(summary(mod))
  
  # Step 3: dispersion
  sim_fin  <- simulateResiduals(mod, n = n_sim, quiet = TRUE)
  disp_res <- check_dispersion(mod, sim = sim_fin)
  cat(sprintf("  Dispersion ratio: %.3f | DHARMa p: %.4f | %s\n",
              disp_res$ratio, disp_res$dharma_pval, disp_res$verdict))
  
  # Step 4: emmeans + CLD
  if (is.null(group_var)) {
    emm_s        <- emmeans(mod, ~ season, type = "response")
    emm_g        <- NULL
    cld_s        <- cld(emm_s, Letters = letters, adjust = "tukey") |>
      as.data.frame() |> mutate(.group = trimws(.group))
    cld_g        <- NULL
    pairs_season <- as.data.frame(pairs(emm_s, adjust = "tukey"))
    pairs_group  <- NULL
  } else {
    emm_s <- emmeans(mod, as.formula(paste("~ season |", group_var)),
                     type = "response")
    emm_g <- emmeans(mod, as.formula(paste("~", group_var, "| season")),
                     type = "response")
    cld_s <- cld(emm_s, Letters = letters, adjust = "tukey") |>
      as.data.frame() |> mutate(.group = trimws(.group))
    cld_g <- cld(emm_g, Letters = letters, adjust = "tukey") |>
      as.data.frame() |> mutate(.group = trimws(.group))
    pairs_season <- as.data.frame(pairs(emm_s, adjust = "tukey"))
    pairs_group  <- as.data.frame(pairs(emm_g, adjust = "tukey"))
  }
  
  list(model = mod, model_type = model_type, final_preds = final_preds,
       zi_used = zi_used, zi_pval = zi_pval,
       keep_int = keep_int, d1_int = d1_int, d1_add = d1_add,
       disp = disp_res, sim = sim_fin, group_var = group_var,
       emm_season = emm_s, emm_group = emm_g,
       cld_season = cld_s, cld_group = cld_g,
       pairs_season = pairs_season, pairs_group = pairs_group)
}

# -----------------------------------------------------------------------------
# 4. Fit all models
# -----------------------------------------------------------------------------

cat("\n\n============================================================")
cat("\n  LEVEL 1 — Whole community")
cat("\n============================================================\n")

res_l1_abund <- run_model(l1_data, "abundance", NULL, nbinom2, "L1a Abundance")
res_l1_rich  <- run_model(l1_data, "richness",  NULL, poisson, "L1b Richness")

cat("\n\n============================================================")
cat("\n  LEVEL 2 — Feeding guilds")
cat("\n============================================================\n")

res_l2_abund <- run_model(l2_data, "abundance_g", "guild", nbinom2, "L2a Guild abundance")
res_l2_rich  <- run_model(l2_data, "richness_g",  "guild", poisson, "L2b Guild richness")

cat("\n\n============================================================")
cat("\n  LEVEL 3 — Body size")
cat("\n============================================================\n")

res_l3_abund <- run_model(l3_data, "abundance_b", "BodySize", nbinom2, "L3a BodySize abundance")
res_l3_rich  <- run_model(l3_data, "richness_b",  "BodySize", poisson, "L3b BodySize richness")

cat("\n\n============================================================")
cat("\n  SUPPLEMENTARY — Functional groups (CS CL RS RM)")
cat("\n============================================================\n")

res_supp <- run_model(supp_data, "abundance_fg", "FunctGroup", nbinom2,
                      "S1 FunctGroup abundance")

# -----------------------------------------------------------------------------
# 5. DHARMa diagnostics — one PDF per model
# -----------------------------------------------------------------------------

cat("\n\n========== DHARMa diagnostics ==========\n\n")

save_dharma <- function(result, filename, data = NULL, group_var = NULL) {
  pdf(filename, width = 10, height = 5)
  plot(result$sim, main = result$model_type)
  testDispersion(result$sim)
  title(main = sprintf("Dispersion | ratio=%.3f | p=%.4f | %s",
                       result$disp$ratio, result$disp$dharma_pval,
                       result$disp$verdict), line = -1)
  if (!is.null(data) && !is.null(group_var)) {
    for (g in levels(data[[group_var]])) {
      sim_g <- recalculateResiduals(result$sim,
                                    sel = data[[group_var]] == g)
      plotResiduals(sim_g, data$season[data[[group_var]] == g],
                    main = paste("Residuals by season —", g))
    }
  }
  dev.off()
}

# -----------------------------------------------------------------------------
# 6. Figures
# Sizes, fonts and colours are set in FIGURE SETTINGS at the top of this
# script. Each figure is built from single panels (box_panel) and saved as
# PNG and SVG with save_fig().
# -----------------------------------------------------------------------------

cat("\n\n========== Saving figures ==========\n\n")

# One panel per group for a grouped response (returns a list of ggplots).
#   tags   : panel letters
#   titles : write the group name above each panel
group_panels <- function(data, yvar, group_var, result, tags,
                         titles = show_group_titles, labels = NULL) {
  lvls <- levels(data[[group_var]])
  cld  <- result$cld_season |>
    dplyr::rename(grp = !!group_var) |>
    dplyr::select(grp, season, .group)
  lapply(seq_along(lvls), function(i) {
    d  <- data |>
      dplyr::filter(.data[[group_var]] == lvls[i]) |>
      dplyr::transmute(season, y = .data[[yvar]])
    cl <- cld |> dplyr::filter(grp == lvls[i]) |> dplyr::select(season, .group)
    ttl <- if (titles) { if (is.null(labels)) lvls[i] else labels[[lvls[i]]] } else NULL
    box_panel(d, cl, tag = tags[i], title = ttl)
  })
}

# --- Fig. 2: whole community (abundance + richness) ---
p_abund <- box_panel(dplyr::transmute(l1_data, season, y = abundance),
                     res_l1_abund$cld_season, tag = "a", ylab = "Number of individuals")
p_rich  <- box_panel(dplyr::transmute(l1_data, season, y = richness),
                     res_l1_rich$cld_season,  tag = "b", ylab = "Species richness")

fig2 <- ((p_abund | p_rich) / lab_plot("Season")) + plot_layout(heights = c(1, 0.07))
save_fig(fig2, "Fig2_community", width = fig2_width, height = fig2_height)

# --- Fig. 4: feeding guilds (a-c abundance, d-f richness) ---
fig4 <- grid_figure(
  group_panels(l2_data, "abundance_g", "guild", res_l2_abund, tags = c("a", "b", "c")),
  group_panels(l2_data, "richness_g",  "guild", res_l2_rich,  tags = c("d", "e", "f")),
  ylab_top = "Number of individuals", ylab_bottom = "Species richness")
save_fig(fig4, "Fig4_guilds", width = fig4_width, height = fig4_height)

# --- Fig. 5: body size (a-c abundance, d-f richness) ---
fig5 <- grid_figure(
  group_panels(l3_data, "abundance_b", "BodySize", res_l3_abund, tags = c("a", "b", "c")),
  group_panels(l3_data, "richness_b",  "BodySize", res_l3_rich,  tags = c("d", "e", "f")),
  ylab_top = "Number of individuals", ylab_bottom = "Species richness")
save_fig(fig5, "Fig5_bodySize", width = fig5_width, height = fig5_height)

# --- Supplementary: functional groups (abundance), group names always shown ---
fg_labels <- c(CS = "Tunneler small", CL = "Tunneler large",
               RS = "Roller small",   RM = "Roller medium")

panels_supp <- group_panels(supp_data, "abundance_fg", "FunctGroup", res_supp,
                            tags = c("a", "b", "c", "d"),
                            titles = TRUE, labels = fg_labels)

# 2 x 2 panels, one shared y-axis title and one shared "Season" title
fig_supp <- (panel_block(panels_supp, ylab = "Number of individuals", ncol = 2) /
               lab_plot("Season")) + plot_layout(heights = c(1, 0.05))
save_fig(fig_supp, "FigS_functGroups", width = figS_width, height = figS_height)
cat("  All figures saved.\n")

# -----------------------------------------------------------------------------
# 7. Export results to Excel (5 tabs)
# -----------------------------------------------------------------------------

cat("\n\n========== Exporting results ==========\n\n")

# One entry per fitted model: result object, analysis, response
model_list <- list(
  list(res_l1_abund, "Whole assemblage",                    "Abundance"),
  list(res_l1_rich,  "Whole assemblage",                    "Richness"),
  list(res_l2_abund, "Food relocation strategy",            "Abundance"),
  list(res_l2_rich,  "Food relocation strategy",            "Richness"),
  list(res_l3_abund, "Body size",                           "Abundance"),
  list(res_l3_rich,  "Body size",                           "Richness"),
  list(res_supp,     "Functional groups (supplementary)",   "Abundance")
)

# Name the grouping column "group" in any emmeans / pairs table
# (whole-assemblage models have no groups: "All")
std_group <- function(df, result) {
  df <- as.data.frame(df)
  if (is.null(result$group_var)) df$group <- "All"
  else names(df)[names(df) == result$group_var] <- "group"
  df$group <- as.character(df$group)
  df
}

# --- Summary: one row per model ---
model_summary <- function(result, analysis, response) {
  gv  <- result$group_var
  d1i <- result$d1_int
  d1a <- result$d1_add
  int_row <- if (!is.null(d1i)) paste0("season:", gv) else NULL
  vc  <- as.numeric(VarCorr(result$model)$cond$site)
  
  data.frame(
    analysis              = analysis,
    response              = response,
    family                = family(result$model)$family,
    zero_inflation        = ifelse(result$zi_used, "yes", "no"),
    final_model           = paste(result$final_preds, "+ (1|site)"),
    interaction_retained  = if (is.null(gv)) NA else ifelse(result$keep_int, "yes", "no"),
    interaction_chisq     = if (is.null(d1i)) NA_real_ else d1i[int_row, "LRT"],
    interaction_df        = if (is.null(d1i)) NA_real_ else d1i[int_row, "Df"],
    p_interaction         = if (is.null(d1i)) NA_real_ else d1i[int_row, "Pr(>Chi)"],
    p_season_additive     = if (is.null(d1a)) NA_real_ else d1a["season", "Pr(>Chi)"],
    p_group_additive      = if (is.null(d1a)) NA_real_ else d1a[gv, "Pr(>Chi)"],
    dispersion_ratio      = result$disp$ratio,
    p_DHARMa_dispersion   = result$disp$dharma_pval,
    diagnostic            = result$disp$verdict,
    site_variance         = vc,
    site_sd               = sqrt(vc),
    n_obs                 = nobs(result$model)
  )
}

# --- Season effect: means per season, Rainy/Dry ratio, letters ---
season_effect <- function(result, analysis, response) {
  emm <- std_group(result$emm_season, result) |>
    rename_with(~ "mean", any_of(c("response", "rate"))) |>   # NB -> response, Poisson -> rate
    mutate(season = as.character(season))
  cld <- std_group(result$cld_season, result) |>
    transmute(group, season = as.character(season), letter = .group)
  ph  <- std_group(result$pairs_season, result)
  stopifnot(all(ph$contrast == "Rainy / Dry"))
  
  emm |>
    left_join(cld, by = c("group", "season")) |>
    pivot_wider(id_cols = group, names_from = season,
                values_from = c(mean, asymp.LCL, asymp.UCL, letter)) |>
    left_join(ph, by = "group") |>
    mutate(
      # Wald 95% CI of the ratio (delta-method SE on the log scale)
      ratio_LCL = ratio * exp(-1.96 * SE / ratio),
      ratio_UCL = ratio * exp( 1.96 * SE / ratio)
    ) |>
    transmute(
      analysis = analysis, response = response, group,
      season_term = if (is.null(result$group_var)) "main effect"
      else if (result$keep_int) "group-specific (interaction)"
      else "common to all groups (additive)",
      mean_Rainy = mean_Rainy, LCL_Rainy = asymp.LCL_Rainy, UCL_Rainy = asymp.UCL_Rainy,
      mean_Dry   = mean_Dry,   LCL_Dry   = asymp.LCL_Dry,   UCL_Dry   = asymp.UCL_Dry,
      ratio_Rainy_over_Dry = ratio, ratio_LCL, ratio_UCL,
      z = z.ratio, p = p.value,
      letter_Rainy, letter_Dry
    )
}

# --- Group effect: contrasts among groups within each season ---
group_effect <- function(result, analysis, response) {
  if (is.null(result$pairs_group)) return(NULL)
  as.data.frame(result$pairs_group) |>
    transmute(analysis = analysis, response = response,
              season = as.character(season), contrast = as.character(contrast),
              ratio, SE, z = z.ratio, p = p.value)   # Tukey-adjusted p
}

# --- Coefficients: fixed effects of the conditional model (log scale) ---
coef_table <- function(result, analysis, response) {
  as.data.frame(summary(result$model)$coefficients$cond) |>
    rownames_to_column("term") |>
    transmute(analysis = analysis, response = response, term,
              estimate = Estimate, SE = `Std. Error`,
              z = `z value`, p = `Pr(>|z|)`)
}

tab_summary <- map_dfr(model_list, \(m) model_summary(m[[1]], m[[2]], m[[3]]))
tab_season  <- map_dfr(model_list, \(m) season_effect(m[[1]], m[[2]], m[[3]]))
tab_group   <- map_dfr(model_list, \(m) group_effect(m[[1]],  m[[2]], m[[3]]))
tab_coef    <- map_dfr(model_list, \(m) coef_table(m[[1]],    m[[2]], m[[3]]))

# --- Data: site-level data of all models in one long table ---
tab_data <- bind_rows(
  l1_data |> transmute(analysis = "Whole assemblage", season, site,
                       group = "All", abundance, richness),
  l2_data |> transmute(analysis = "Food relocation strategy", season, site,
                       group = as.character(guild),
                       abundance = abundance_g, richness = richness_g),
  l3_data |> transmute(analysis = "Body size", season, site,
                       group = as.character(BodySize),
                       abundance = abundance_b, richness = richness_b),
  supp_data |> transmute(analysis = "Functional groups (supplementary)", season, site,
                         group = as.character(FunctGroup),
                         abundance = abundance_fg, richness = NA_real_)
) |> mutate(season = as.character(season))

# --- Write the workbook ---
header_style <- createStyle(textDecoration = "bold", fgFill = "#D9E2F3",
                            border = "bottom", wrapText = TRUE, valign = "center")
p_style      <- createStyle(numFmt = '[<0.001]"<0.001";0.000')   # p-values: <0.001 or 3 decimals

add_tab <- function(wb, name, df, digits = 3) {
  df  <- as.data.frame(df)
  num <- vapply(df, is.numeric, logical(1))
  pc  <- grepl("^p(_|$)", names(df))                 # p-value columns keep full precision
  df[num & !pc] <- lapply(df[num & !pc], round, digits)
  
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = header_style)
  if (any(pc)) addStyle(wb, name, p_style, rows = 2:(nrow(df) + 1),
                        cols = which(pc), gridExpand = TRUE, stack = TRUE)
  freezePane(wb, name, firstRow = TRUE)
  addFilter(wb, name, rows = 1, cols = seq_len(ncol(df)))
  setColWidths(wb, name, cols = seq_len(ncol(df)), widths = "auto")
}

wb <- createWorkbook()
add_tab(wb, "Summary",       tab_summary)
add_tab(wb, "Season_effect", tab_season)
add_tab(wb, "Group_effect",  tab_group)
add_tab(wb, "Coefficients",  tab_coef)
add_tab(wb, "Data",          tab_data)

dir.create("results", showWarnings = FALSE)
saveWorkbook(wb, "results/GLMSeasonalResults.xlsx", overwrite = TRUE)
cat("Saved results/GLMSeasonalResults.xlsx\n")