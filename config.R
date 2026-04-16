# Packages ----

suppressPackageStartupMessages({
  library(ggplot2)
  library(svglite)
  library(dplyr)
  library(readxl)
})

if (.Platform$OS.type == "windows") {
  windowsFonts(Arial = windowsFont("Arial"))
  tryCatch({
    suppressPackageStartupMessages(library(systemfonts))
    available <- systemfonts::system_fonts()
    if (!("Arial" %in% available$family)) {
      warning("[config] Arial not found. Falling back to 'sans'.")
      FONT_FAMILY <<- "sans"
    }
  }, error = function(e) NULL)
}

if (!dir.exists("output")) dir.create("output", recursive = TRUE)

# Font & sizes ----

FONT_FAMILY          <- "Arial"
TEXT_SIZE_AXIS_TITLE  <- 8
TEXT_SIZE_AXIS_TEXT   <- 7
TEXT_SIZE_LEGEND      <- 7
TEXT_SIZE_STRIP       <- 8
TEXT_SIZE_PANEL_LAB   <- 9
TEXT_SIZE_ANNOTATION  <- 7
LINE_WIDTH_THIN      <- 0.25
LINE_WIDTH_BASE      <- 0.4

mm_to_in <- function(mm) mm / 25.4

FIG_WIDTH_1COL <- mm_to_in(90)
FIG_WIDTH_2COL <- mm_to_in(180)

# Palette & group colours ----

COLORS_4GRP <- c(
  "Untreated"    = "#CC79A7",
  "Infection"    = "#D55E00",
  "eGFP"         = "#009E73",
  "eGFP-Fh3Tq"  = "#0072B2"
)

COLORS_3GRP <- COLORS_4GRP[c("Untreated", "eGFP", "eGFP-Fh3Tq")]

# Group labels ----

GRP4_LEVELS <- c("Untreated", "Infection", "eGFP", "eGFP-Fh3Tq")
GRP3_LEVELS <- c("Untreated", "eGFP", "eGFP-Fh3Tq")

# Raw-to-display mappings ----

MAP_GNUM_4GRP <- c(
  "1" = "Untreated",
  "2" = "Infection",
  "3" = "eGFP",
  "4" = "eGFP-Fh3Tq"
)

MAP_TTO_4GRP <- c(
  "Sano"      = "Untreated",
  "Inf"       = "Infection",
  "GFP"       = "eGFP",
  "GFP-Fh3Tq" = "eGFP-Fh3Tq"
)

MAP_GCITO_3GRP <- c(
  "G1" = "Untreated",
  "G2" = "eGFP",
  "G3" = "eGFP-Fh3Tq"
)

MAP_GCYTO_3GRP <- c(
  "G1" = "Untreated",
  "G2" = "eGFP",
  "G3" = "eGFP-Fh3Tq"
)

# Flow cytometry labels ----

TIMEPOINT_LABELS <- c(T0 = "24 h", T1 = "D42", Ts = "Spleen")

POP_BASOPHILS   <- "Basophils"
POP_EOSINOPHILS <- "Eosinophils"
POP_BCELL_TOTAL <- "B_cells"
POP_B2_MATURE   <- "B_cells_B2_cells"

# Theme ----

theme_JSM <- function(base_size = TEXT_SIZE_AXIS_TEXT,
                      base_family = FONT_FAMILY,
                      grid = FALSE) {

  th <- theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(
      text = element_text(family = base_family, color = "black", size = base_size),
      axis.title   = element_text(size = TEXT_SIZE_AXIS_TITLE, face = "plain", color = "black"),
      axis.title.x = element_text(margin = margin(t = 4, unit = "pt")),
      axis.title.y = element_text(margin = margin(r = 4, unit = "pt"), angle = 90),
      axis.text    = element_text(size = TEXT_SIZE_AXIS_TEXT, color = "black"),
      axis.line    = element_line(color = "black", linewidth = LINE_WIDTH_THIN),
      axis.ticks   = element_line(color = "black", linewidth = LINE_WIDTH_THIN),
      axis.ticks.length = unit(1.5, "pt"),
      panel.background  = element_blank(),
      panel.border      = element_blank(),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      legend.text       = element_text(size = TEXT_SIZE_LEGEND),
      legend.title      = element_text(size = TEXT_SIZE_LEGEND, face = "bold"),
      legend.key.size   = unit(3, "mm"),
      legend.key.width  = unit(4, "mm"),
      legend.key.height = unit(3, "mm"),
      legend.background     = element_blank(),
      legend.box.background = element_blank(),
      legend.margin   = margin(0, 0, 0, 0),
      legend.spacing  = unit(1, "mm"),
      strip.background = element_blank(),
      strip.text = element_text(size = TEXT_SIZE_STRIP, face = "bold",
                                color = "black", margin = margin(b = 3, unit = "pt")),
      plot.margin   = margin(5, 5, 5, 5, unit = "pt"),
      plot.title    = element_text(size = TEXT_SIZE_AXIS_TITLE, face = "bold",
                                   hjust = 0, margin = margin(b = 5, unit = "pt")),
      plot.subtitle = element_text(size = TEXT_SIZE_AXIS_TEXT, hjust = 0,
                                   margin = margin(b = 3, unit = "pt")),
      plot.tag = element_text(size = TEXT_SIZE_PANEL_LAB, face = "bold")
    )

  if (grid) {
    th <- th + theme(
      panel.grid.major = element_line(color = "grey90", linewidth = LINE_WIDTH_THIN * 0.5)
    )
  }
  th
}

# Save helpers ----

save_figure_svg <- function(plot, filename,
                            width = FIG_WIDTH_2COL, height = mm_to_in(90),
                            dpi = 300) {
  ggsave(filename = filename, plot = plot, device = svglite,
         width = width, height = height, dpi = dpi)
  message(paste0("[config] Saved: ", filename,
                 " (", round(width * 25.4), " x ", round(height * 25.4), " mm)"))
}

save_fig_1col <- function(plot, filename, height = mm_to_in(70), ...) {
  save_figure_svg(plot, filename, width = FIG_WIDTH_1COL, height = height, ...)
}

save_fig_2col <- function(plot, filename, height = mm_to_in(90), ...) {
  save_figure_svg(plot, filename, width = FIG_WIDTH_2COL, height = height, ...)
}

# Helpers ----

read_data <- function(file, ...) {
  first <- readLines(file, n = 1, warn = FALSE)
  sep <- if (grepl(";", first)) ";" else ","
  read.csv(file, sep = sep, ...)
}

remap_group <- function(x, mapping, levels = NULL) {
  out <- unname(mapping[as.character(x)])
  out[is.na(out)] <- as.character(x)[is.na(out)]
  if (is.null(levels)) levels <- unname(mapping)
  factor(out, levels = levels)
}

# Geom defaults ----

update_geom_defaults("point",    list(size = 1.5, color = "#0072B2"))
update_geom_defaults("line",     list(linewidth = LINE_WIDTH_BASE, color = "#0072B2"))
update_geom_defaults("col",      list(fill = "#0072B2", color = NA))
update_geom_defaults("bar",      list(fill = "#0072B2", color = NA))
update_geom_defaults("boxplot",  list(linewidth = LINE_WIDTH_THIN, outlier.size = 0.8, fill = "white"))
update_geom_defaults("errorbar", list(linewidth = LINE_WIDTH_THIN, width = 0.2))
update_geom_defaults("text",     list(size = TEXT_SIZE_ANNOTATION / .pt, family = FONT_FAMILY))
update_geom_defaults("label",    list(size = TEXT_SIZE_ANNOTATION / .pt, family = FONT_FAMILY))

theme_set(theme_JSM())

message("[config] Loaded.")
