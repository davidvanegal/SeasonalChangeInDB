# =============================================================================
# FigS3_rainfall.R
# Online Resource 1, Fig. S3: daily precipitation (mean of the IDEAM stations)
# around the rainy-season and dry-season campaigns, with the rainfall
# accumulated in the 30 days before each campaign.
#
# Input: the daily IDEAM files "PTPM_CON_INTER@<station code>.data" (columns
# Fecha|Valor), one per station, in the folder given by ideam_dir.
# =============================================================================

library(tidyverse)
library(patchwork)
select <- dplyr::select    # in case MASS (loaded by multcomp in GLMM.R) is attached in the same session

# =============================================================================
# SETTINGS (edit here)
# =============================================================================

# Data
ideam_dir <- "PrecipitacionNacionalDiaria"    # folder with the PTPM_CON_INTER@*.data files

# Windows (yyyy-mm-dd). Panel a = rainy-season campaign, panel b = dry-season campaign
windows <- tribble(
  ~panel, ~window,    ~label,           ~start,       ~end,
  "a",    "before",   "30 days before", "2021-06-10", "2021-07-09",
  "a",    "campaign", "Rainy campaign", "2021-07-10", "2021-07-27",
  "b",    "before",   "30 days before", "2022-02-18", "2022-03-19",
  "b",    "campaign", "Dry campaign",   "2022-03-20", "2022-04-13",
  "b",    "after",    "After",          "2022-04-14", "2022-04-30"
) |> mutate(across(c(start, end), as.Date))
panel_end    <- as.Date(c(a = "2021-07-31", b = "2022-04-30"))   # last day shown in each panel
panel_season <- c(a = "Rainy", b = "Dry")

# Size of the figure, in mm (journal column widths: 84 single, 129 medium, 174 double)
figS3_width <- 174;  figS3_height <- 80

# Text: family and sizes in points, as they print at final size
font_family <- "Arial"     # any font installed on your computer
text_pt     <- 8           # tick labels
title_pt    <- 9           # axis titles
tag_pt      <- 12          # panel letters (a, b)
label_pt    <- 7.5         # text above the brackets

# Colours and marks
season_colors <- c(Rainy = "steelblue4", Dry = "cyan3")
bar_grey      <- "grey75"  # days outside the campaigns
y_max         <- 92        # top of the y axis (mm)
y_window      <- 80        # height of the brackets of the 30-day windows
y_campaign    <- 62        # height of the bracket of the campaign
tick_mm       <- 1.5       # length of the bracket ends (y units)
line_mm       <- 0.35      # width of axis lines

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
    legend.position  = "none",
    plot.tag         = element_text(size = tag_pt, face = "bold"),
    plot.tag.position = "topleft"
  )

save_fig <- function(plot, name, width, height) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = png_dpi, bg = "white", device = ragg::agg_png)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), plot, width = width, height = height,
         units = "mm", bg = "white", device = svglite::svglite)
}

# --- 1. Daily rainfall: mean of the stations ---------------------------------

files <- list.files(ideam_dir, pattern = "^PTPM_CON_INTER@.*\\.data$", full.names = TRUE)
stopifnot("No IDEAM files found: check ideam_dir" = length(files) > 0)

read_station <- function(f) {
  read_delim(f, delim = "|", col_types = cols(.default = "c"), progress = FALSE) |>
    transmute(date = as.Date(substr(Fecha, 1, 10)),
              mm   = suppressWarnings(as.numeric(Valor))) |>
    distinct(date, .keep_all = TRUE)
}

daily <- map_dfr(set_names(files, sub(".*@(.*)\\.data$", "\\1", files)),
                 read_station, .id = "station")

daily_mean <- daily |>
  group_by(date) |>
  summarise(mm = mean(mm, na.rm = TRUE), .groups = "drop")

# --- 2. Accumulated rainfall in each window ----------------------------------
# Total of each station in the window, then the mean of the stations

station_total <- function(a, b)
  daily |> filter(date >= a, date <= b) |>
  group_by(station) |> summarise(mm = sum(mm, na.rm = TRUE)) |> pull(mm)

win_stats <- windows |>
  mutate(days   = as.integer(end - start) + 1,
         mm     = map2_dbl(start, end, \(a, b) mean(station_total(a, b))),
         mm_day = mm / days,
         text   = sprintf("%s\n%.0f mm, %.1f mm/day", label, mm, mm_day))

print(win_stats |> select(panel, window, start, end, days, mm, mm_day))

# --- 3. Figure ----------------------------------------------------------------

bars <- map_dfr(names(panel_end), \(p) {
  w    <- filter(windows, panel == p)
  camp <- filter(w, window == "campaign")
  daily_mean |>
    filter(date >= min(w$start), date <= panel_end[[p]]) |>
    mutate(panel = p,
           fill  = if_else(date >= camp$start & date <= camp$end, panel_season[[p]], "Other"))
})

# Tick marks every two weeks, on Mondays
biweekly <- function(lim) {
  lim   <- as.Date(lim, origin = "1970-01-01")
  first <- lim[1] + (8 - as.integer(format(lim[1], "%u"))) %% 7
  seq(first, lim[2], by = "14 days")
}

rain_panel <- function(p) {
  w <- filter(win_stats, panel == p) |>
    mutate(is_camp = window == "campaign",
           y       = if_else(is_camp, y_campaign, y_window),
           colour  = if_else(is_camp, panel_season[[p]], "Other"),
           face    = if_else(is_camp, "bold", "plain"),
           x0      = start - 0.45,           # brackets cover whole days
           x1      = end   + 0.45,
           # label centred on the bracket; the last one is right-aligned so it is not cut at the edge
           lab_x   = if_else(window == "after", x1, x0 + (x1 - x0) / 2),
           lab_h   = if_else(window == "after", 1, 0.5))
  ggplot(filter(bars, panel == p), aes(date, mm)) +
    geom_col(aes(fill = fill), width = 0.85) +
    # brackets: line + two end ticks
    geom_segment(data = w, aes(x = x0, xend = x1, y = y, yend = y, colour = colour),
                 linewidth = 0.5, inherit.aes = FALSE) +
    geom_segment(data = w, aes(x = x0, xend = x0, y = y - tick_mm, yend = y + tick_mm, colour = colour),
                 linewidth = 0.5, inherit.aes = FALSE) +
    geom_segment(data = w, aes(x = x1, xend = x1, y = y - tick_mm, yend = y + tick_mm, colour = colour),
                 linewidth = 0.5, inherit.aes = FALSE) +
    geom_text(data = w, aes(x = lab_x, y = y + 3, label = text, fontface = face, hjust = lab_h),
              vjust = 0, lineheight = 0.95, size = pt_to_mm(label_pt),
              family = font_family, inherit.aes = FALSE) +
    scale_fill_manual(values = c(season_colors, Other = bar_grey)) +
    scale_colour_manual(values = c(season_colors, Other = "grey30")) +
    scale_x_date(breaks = biweekly, date_labels = "%d %b",
                 expand = expansion(add = 1)) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "Daily precipitation (mm),\nmean of five stations") +
    theme_beetles
}

pa <- rain_panel("a")
pb <- rain_panel("b") +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank())

# panel widths proportional to the number of days shown
days_shown <- map_int(names(panel_end), \(p)
  as.integer(panel_end[[p]] - min(windows$start[windows$panel == p])) + 1)

figS3 <- (pa | pb) +
  plot_layout(widths = days_shown) +
  plot_annotation(tag_levels = "a")

save_fig(figS3, "FigS3_rainfall", width = figS3_width, height = figS3_height)
