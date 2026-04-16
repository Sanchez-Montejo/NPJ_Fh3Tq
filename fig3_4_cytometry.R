# Config ----

library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)

source("config.R")

PREF_PAIRS <- list(c("G1", "G2"), c("G2", "G3"), c("G1", "G3"))

# Helpers ----

normalize_labels <- function(lbls, lvls) {
  if (is.null(lbls)) return(NULL)
  if (!is.null(names(lbls)) && any(nzchar(names(lbls)))) {
    out <- as.character(lbls[lvls])
    out[is.na(out)] <- lvls[is.na(out)]
    names(out) <- lvls
    return(out)
  }
  if (length(lbls) == length(lvls)) {
    names(lbls) <- lvls
    return(as.character(lbls))
  }
  NULL
}

build_stat_df <- function(df_prepped, comparisons = PREF_PAIRS, alpha = 0.05) {
  empty <- tibble(
    Population = character(), Timepoint = character(),
    group1 = character(), group2 = character(),
    pair = character(), p = double(), p.adj = double(),
    p_label = character()
  )

  out <- df_prepped %>%
    filter(!is.na(Visibility)) %>%
    group_by(Population, Timepoint) %>%
    group_modify(~ {
      grps <- unique(as.character(.x$Group))
      comp <- keep(comparisons, ~ all(.x %in% grps))
      if (length(grps) < 2 || length(comp) == 0) return(tibble())
      tryCatch(
        pairwise_wilcox_test(.x, Visibility ~ Group,
                             p.adjust.method = "BH",
                             comparisons = comp),
        error = function(e) tibble()
      )
    }) %>%
    ungroup()

  if (!all(c("group1", "group2", "p", "p.adj") %in% names(out))) return(empty)

  res <- out %>%
    mutate(
      pair    = paste(group1, group2, sep = "__"),
      p_label = ifelse(is.na(p.adj), NA_character_, sprintf("p = %.3g", p.adj))
    ) %>%
    filter(!is.na(p.adj) & p.adj < alpha) %>%
    select(Population, Timepoint, group1, group2, pair, p, p.adj, p_label)

  if (nrow(res) == 0) return(empty)
  res
}

filtrar_outliers_IQR <- function(data, variable, k = 2.5,
                                 by = c("Population", "Timepoint", "Group")) {
  var <- enquo(variable)
  data %>%
    group_by(across(all_of(by))) %>%
    mutate(
      Q1 = quantile(!!var, 0.25, na.rm = TRUE),
      Q3 = quantile(!!var, 0.75, na.rm = TRUE),
      IQR = Q3 - Q1,
      lower = Q1 - k * IQR,
      upper = Q3 + k * IQR,
      outlier = (!!var < lower) | (!!var > upper)
    ) %>%
    ungroup()
}

plot_population <- function(df_pop, pop, stat_df = NULL,
                            show_ylab = TRUE, title_override = NULL,
                            bracket_height_low = 0.80,
                            bracket_height_high = 0.90) {

  grp_lvls <- c("G1", "G2", "G3")
  tp_lvls  <- c("T0", "T1", "Ts")
  grp_labs <- normalize_labels(MAP_GCITO_3GRP, grp_lvls)
  tp_labs  <- normalize_labels(TIMEPOINT_LABELS, tp_lvls)

  grp_colors_raw <- setNames(unname(COLORS_3GRP), c("G1", "G2", "G3"))

  dat <- df_pop %>%
    filter(Population == pop) %>%
    drop_na(Visibility) %>%
    mutate(
      Group     = factor(Group, levels = grp_lvls),
      Timepoint = factor(Timepoint, levels = tp_lvls)
    )
  if (nrow(dat) == 0) return(NULL)

  title_txt <- if (!is.null(title_override)) {
    title_override
  } else {
    str_replace_all(pop, "_", " ")
  }

  base_max <- max(dat$Visibility, na.rm = TRUE)
  if (!is.finite(base_max) || base_max <= 0) base_max <- 1
  upper <- base_max * 1.45

  label_x <- function(x) if (is.null(grp_labs)) x else grp_labs[x]

  pw_df <- NULL
  if (!is.null(stat_df)) {
    pw_df <- stat_df %>%
      filter(Population == pop,
             group1 %in% grp_lvls, group2 %in% grp_lvls,
             Timepoint %in% levels(dat$Timepoint)) %>%
      mutate(
        pair = paste(group1, group2, sep = "__"),
        y.position = case_when(
          pair %in% c("G1__G2", "G2__G3") ~ upper * bracket_height_low,
          pair == "G1__G3"                 ~ upper * bracket_height_high,
          TRUE                             ~ upper * bracket_height_low
        ),
        shx  = 0.12,
        xmin = as.numeric(factor(group1, levels = grp_lvls)) +
          if_else(pair %in% c("G1__G2", "G1__G3"), shx, 0),
        xmax = as.numeric(factor(group2, levels = grp_lvls)) -
          if_else(pair %in% c("G2__G3", "G1__G3"), shx, 0),
        Timepoint = factor(Timepoint, levels = tp_lvls)
      ) %>%
      select(Timepoint, group1, group2, xmin, xmax, y.position, p_label) %>%
      filter(!is.na(p_label))
  }

  p <- ggplot(dat, aes(x = Group, y = Visibility, fill = Group)) +
    geom_boxplot(width = 0.7, alpha = 0.65, outlier.shape = NA,
                 linewidth = LINE_WIDTH_THIN) +
    geom_jitter(width = 0.15, size = 1, alpha = 0.8, show.legend = FALSE) +
    facet_wrap(
      ~ Timepoint, nrow = 1, scales = "fixed",
      labeller = if (is.null(tp_labs)) label_value else as_labeller(tp_labs),
      strip.position = "bottom"
    ) +
    scale_fill_manual(values = grp_colors_raw, drop = FALSE) +
    scale_x_discrete(drop = FALSE, labels = label_x) +
    scale_y_continuous(limits = c(0, upper), expand = c(0, 0)) +
    labs(title = title_txt, x = NULL,
         y = if (show_ylab) "Frequency (%)" else NULL) +
    theme(
      legend.position = "none",
      strip.placement = "outside",
      plot.title      = element_text(hjust = 0.5),
      strip.text      = element_blank()
    ) +
    coord_cartesian(clip = "off") +
    stat_compare_means(
      aes(group = Group),
      method   = "kruskal.test",
      label    = "p.format",
      hide.ns  = TRUE,
      size     = TEXT_SIZE_ANNOTATION / .pt,
      label.y  = upper * 0.98
    )

  if (!is.null(pw_df) && nrow(pw_df) > 0) {
    p <- p + stat_pvalue_manual(
      data            = pw_df,
      label           = "p_label",
      xmin            = "xmin",
      xmax            = "xmax",
      y.position      = "y.position",
      tip.length      = 0.01,
      bracket.size    = LINE_WIDTH_THIN * 2,
      bracket.shorten = 0.1,
      size            = TEXT_SIZE_ANNOTATION / .pt,
      hide.ns         = FALSE,
      inherit.aes     = FALSE
    )
  }
  p
}

# Data ----

df_prepped <- read_data("data/fig3_4_cytometry.csv") %>%
  rename(
    Population = population,
    Group      = group,
    Timepoint  = timepoint,
    Tissue     = tissue,
    Cohort     = cohort,
    Mouse.ID   = mouse_id,
    Visibility = frequency_pct
  ) %>%
  mutate(
    Group      = factor(Group, levels = c("G1", "G2", "G3")),
    Timepoint  = factor(Timepoint, levels = c("T0", "T1", "Ts")),
    Visibility = as.numeric(Visibility)
  )

df_clean <- filtrar_outliers_IQR(df_prepped, Visibility, k = 2.5) %>%
  filter(!outlier)

make_panel <- function(pop, tp, show_ylab = TRUE, title = NULL) {
  temp <- df_clean %>% filter(Population == pop, Timepoint == tp)
  sdf  <- build_stat_df(temp)
  plot_population(temp, pop, stat_df = sdf,
                  show_ylab = show_ylab, title_override = title)
}

# Figure 3: Innate (24 h) ----

p_baso <- make_panel(POP_BASOPHILS,              "T0", title = "Basophils")
p_eosi <- make_panel(POP_EOSINOPHILS,            "T0", show_ylab = FALSE, title = "Eosinophils")
p_ncmo <- make_panel("Mo_ncMo_Ly6CNEG_CD43POS",  "T0", title = "ncMo Ly6C\u2013 CD43+")
p_neut <- make_panel("Mature_Neutrophils",        "T0", show_ylab = FALSE, title = "Neutrophils (mature)")

fig_innate <- (p_baso | p_eosi) /
  (p_ncmo | p_neut) &
  theme(plot.tag = element_text(size = TEXT_SIZE_PANEL_LAB, face = "bold"))

save_figure_svg(fig_innate, "output/fig3_cytometry_innate.svg",
                width = FIG_WIDTH_2COL, height = mm_to_in(120))

# Figure 4: Adaptive (D42) ----

p_bcell   <- make_panel(POP_BCELL_TOTAL,                   "T1", title = "B cells (total)")
p_b2mat   <- make_panel(POP_B2_MATURE,                     "T1", show_ylab = FALSE, title = "B2 cells (mature)")
p_th      <- make_panel("T_cells_CD4POS_CD8NEG_Th",        "T1", title = "T cells CD4+ Th")
p_themra  <- make_panel("T_cells_CD4POS_CD8NEG_Th_EMRA",   "T1", show_ylab = FALSE, title = "T cells CD4+ Th EMRA")
p_cd8     <- make_panel("T_cells_CD8POS_CD4NEG",           "T1", title = "T cells CD8+")
p_cd8emra <- make_panel("T_cells_CD4NEG_CD8POS_EMRA",      "T1", show_ylab = FALSE, title = "T cells CD8+ EMRA")

fig_adaptive <- (p_bcell | p_b2mat) /
  (p_th | p_themra) /
  (p_cd8 | p_cd8emra) &
  theme(plot.tag = element_text(size = TEXT_SIZE_PANEL_LAB, face = "bold"))

save_figure_svg(fig_adaptive, "output/fig4_cytometry_adaptive.svg",
                width = FIG_WIDTH_2COL, height = mm_to_in(170))

# Stats ----

pops_innate <- tibble(
  Population = c(POP_BASOPHILS, POP_EOSINOPHILS,
                 "Mo_ncMo_Ly6CNEG_CD43POS", "Mature_Neutrophils"),
  Timepoint  = "T0", Figure = "Innate"
)

pops_adaptive <- tibble(
  Population = c(POP_BCELL_TOTAL, POP_B2_MATURE,
                 "T_cells_CD4POS_CD8NEG_Th", "T_cells_CD4POS_CD8NEG_Th_EMRA",
                 "T_cells_CD8POS_CD4NEG", "T_cells_CD4NEG_CD8POS_EMRA"),
  Timepoint  = "T1", Figure = "Adaptive"
)

all_pops <- bind_rows(pops_innate, pops_adaptive)

descriptives <- all_pops %>%
  pmap_dfr(function(Population, Timepoint, Figure) {
    df_clean %>%
      filter(Population == !!Population, Timepoint == !!Timepoint) %>%
      group_by(Population, Timepoint, Group) %>%
      summarise(n = n(), mean = mean(Visibility, na.rm = TRUE),
                sd = sd(Visibility, na.rm = TRUE),
                median = median(Visibility, na.rm = TRUE),
                Q1 = quantile(Visibility, 0.25, na.rm = TRUE),
                Q3 = quantile(Visibility, 0.75, na.rm = TRUE),
                .groups = "drop") %>%
      mutate(Figure = Figure)
  })

kw_results <- all_pops %>%
  pmap_dfr(function(Population, Timepoint, Figure) {
    temp <- df_clean %>%
      filter(Population == !!Population, Timepoint == !!Timepoint,
             !is.na(Visibility))
    if (n_distinct(temp$Group) < 2) return(tibble())
    tryCatch({
      temp %>%
        kruskal_test(Visibility ~ Group) %>%
        mutate(Population = Population, Timepoint = Timepoint, Figure = Figure)
    }, error = function(e) tibble())
  }) %>%
  select(Figure, Population, Timepoint, n, statistic, df, p, method)

pw_results <- all_pops %>%
  pmap_dfr(function(Population, Timepoint, Figure) {
    temp <- df_clean %>%
      filter(Population == !!Population, Timepoint == !!Timepoint)
    build_stat_df(temp, alpha = 1) %>% mutate(Figure = Figure)
  }) %>%
  select(Figure, Population, Timepoint, group1, group2, p, p.adj, p_label)

outlier_summary <- filtrar_outliers_IQR(df_prepped, Visibility, k = 2.5) %>%
  filter(outlier) %>%
  inner_join(all_pops, by = c("Population", "Timepoint")) %>%
  group_by(Figure, Population, Timepoint, Group) %>%
  summarise(n_outliers = n(), .groups = "drop")

sink("output/stats_cytometry.txt")

cat("================================================================\n")
cat("OUTLIER REMOVAL: IQR method (k = 2.5)\n")
cat("================================================================\n")
if (nrow(outlier_summary) == 0) {
  cat("  None removed\n")
} else {
  print(as.data.frame(outlier_summary), row.names = FALSE)
}

cat("\n================================================================\n")
cat("DESCRIPTIVE STATISTICS\n")
cat("================================================================\n")
print(as.data.frame(descriptives), row.names = FALSE)

cat("\n================================================================\n")
cat("KRUSKAL-WALLIS TEST (omnibus)\n")
cat("================================================================\n")
print(as.data.frame(kw_results), row.names = FALSE)

cat("\n================================================================\n")
cat("PAIRWISE WILCOXON (BH-adjusted)\n")
cat("================================================================\n")
print(as.data.frame(pw_results), row.names = FALSE)

sink()
message("[Done] Figures: output/fig3_cytometry_innate.svg, output/fig4_cytometry_adaptive.svg")
message("[Done] Stats:   output/stats_cytometry.txt")
