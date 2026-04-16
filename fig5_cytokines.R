# Config ----

library(tidyverse)
library(patchwork)
library(rstatix)
library(grid)
library(gtable)
source("config.R")

STIM_LABELS <- c(
  Neg = "Unstimulated",
  Pos = "PMA+Iono",
  Pep = "Peptides"
)

CYTOKINE_POP_LABELS <- c(
  "CD4+_Th1"      = "Th1",
  "CD4+_Th2"      = "Th2",
  "CD4+_Th17"     = "Th17",
  "CD4+_Th22"     = "Th22",
  "CD8+_Tc1"      = "Tc1",
  "CD8+_Tc17"     = "Tc17",
  "B cells_IFNg+" = "IFN\u03b3+",
  "B cells_IL4+"  = "IL-4+"
)

# Data ----

dt <- read.csv("data/fig5_cytokines.csv", check.names = FALSE) %>%
  rename(
    Population = population,
    File       = file,
    Events     = events,
    `Partial_%` = partial_pct
  )

cytokine_cols <- names(dt)[5:ncol(dt)]
dt <- dt %>% mutate(across(all_of(cytokine_cols), as.numeric))

dt <- dt %>%
  mutate(
    pop_base = str_remove(Population, "_(PerCP|BUV496)$"),
    panel    = str_extract(Population, "(PerCP|BUV496)$")
  )

dt <- dt %>%
  mutate(
    sample_id        = str_extract(File, "cohort-\\d+"),
    conditions_block = str_extract(File, "(?<=cohort-\\d{2}_).*(?=_Unmixed)")
  )

parse_metadata <- function(block, panel) {
  b <- str_replace_all(block, "G(\\d)_R(\\d)", "G\\1R\\2")

  m <- str_match(b, "^(G\\dR\\d)_([A-Za-z]+)(\\d+)_(G\\dR\\d)_([A-Za-z]+)(\\d+)$")
  if (!is.na(m[1, 1])) {
    if (panel == "PerCP") {
      return(tibble(animal = m[1, 2], stim = m[1, 3], replicate = m[1, 4]))
    } else {
      return(tibble(animal = m[1, 5], stim = m[1, 6], replicate = m[1, 7]))
    }
  }

  m <- str_match(b, "^(G\\dR\\d)_([A-Za-z]+)(\\d+)_([A-Za-z]+)(\\d+)$")
  if (!is.na(m[1, 1])) {
    if (panel == "PerCP") {
      return(tibble(animal = m[1, 2], stim = m[1, 3], replicate = m[1, 4]))
    } else {
      return(tibble(animal = m[1, 2], stim = m[1, 5], replicate = m[1, 6]))
    }
  }

  tibble(animal = NA_character_, stim = NA_character_, replicate = NA_character_)
}

parsed <- dt %>%
  rowwise() %>%
  mutate(meta = list(parse_metadata(conditions_block, panel))) %>%
  unnest(meta) %>%
  ungroup() %>%
  mutate(
    stim  = str_to_title(stim),
    group = str_extract(animal, "G\\d"),
    rat   = str_extract(animal, "R\\d")
  )

parent_map <- tribble(
  ~pop_base,                    ~parent,
  "CD4+_Th1",                   "T cells_CD4+",
  "CD4+_Th2",                   "T cells_CD4+",
  "CD4+_Th17",                  "T cells_CD4+",
  "CD4+_Th1/17",                "T cells_CD4+",
  "CD4+_Th22",                  "T cells_CD4+",
  "CD4+_IFNg+ IL4+",            "T cells_CD4+",
  "CD8+_Tc1",                   "T cells_CD8+",
  "CD8+_Tc17",                  "T cells_CD8+",
  "CD8+_Tc1/17",                "T cells_CD8+",
  "B cells_IFNg+",              "B cells",
  "B cells_IL4+",               "B cells",
  "Tcells_CD4- CD8-_IFNg+",     "Tcells_CD4- CD8-"
)

df_parents <- parsed %>%
  filter(pop_base %in% unique(parent_map$parent)) %>%
  select(pop_base, File, panel, Events) %>%
  rename(parent = pop_base, parent_events = Events)

df_children <- parsed %>%
  inner_join(parent_map, by = "pop_base") %>%
  left_join(df_parents, by = c("parent", "File", "panel")) %>%
  mutate(
    pct_of_parent = (Events / parent_events) * 100,
    group_lab = remap_group(group, MAP_GCYTO_3GRP, GRP3_LEVELS),
    stim_lab  = factor(STIM_LABELS[stim],
                       levels = c("Unstimulated", "PMA+Iono", "Peptides"))
  )

df_avg <- df_children %>%
  group_by(pop_base, parent, animal, group, group_lab, rat, stim, stim_lab) %>%
  summarise(
    pct           = mean(pct_of_parent, na.rm = TRUE),
    parent_events = mean(parent_events, na.rm = TRUE),
    n_rep         = n(),
    .groups       = "drop"
  )

pops_ok <- names(CYTOKINE_POP_LABELS)

df_plot <- df_avg %>%
  filter(pop_base %in% pops_ok) %>%
  mutate(
    pop_label = factor(CYTOKINE_POP_LABELS[pop_base],
                       levels = unique(unname(CYTOKINE_POP_LABELS)))
  )

df_means <- df_plot %>%
  group_by(pop_base, pop_label, group_lab, stim_lab) %>%
  summarise(mean_pct = mean(pct), sd_pct = sd(pct), .groups = "drop")

# Compartments ----

cd4_bases <- c("CD4+_Th1", "CD4+_Th2", "CD4+_Th17", "CD4+_Th22")
cd8_bases <- c("CD8+_Tc1", "CD8+_Tc17")
b_bases   <- c("B cells_IFNg+", "B cells_IL4+")

df_plot_cd4  <- df_plot  %>% filter(pop_base %in% cd4_bases) %>% droplevels()
df_means_cd4 <- df_means %>% filter(pop_base %in% cd4_bases) %>% droplevels()

df_plot_cd8  <- df_plot  %>% filter(pop_base %in% cd8_bases) %>% droplevels()
df_means_cd8 <- df_means %>% filter(pop_base %in% cd8_bases) %>% droplevels()

df_plot_b    <- df_plot  %>% filter(pop_base %in% b_bases) %>% droplevels()
df_means_b   <- df_means %>% filter(pop_base %in% b_bases) %>% droplevels()

shared_bar_layers <- function(df_means_sub, df_plot_sub) {
  list(
    geom_col(data = df_means_sub,
             aes(x = group_lab, y = mean_pct, fill = group_lab),
             alpha = 0.5, width = 0.7),
    geom_errorbar(data = df_means_sub,
                  aes(x = group_lab,
                      y = mean_pct,
                      ymin = pmax(mean_pct - sd_pct, 0),
                      ymax = mean_pct + sd_pct),
                  width = 0.2, linewidth = LINE_WIDTH_THIN),
    geom_jitter(data = df_plot_sub,
                aes(x = group_lab, y = pct),
                width = 0.15, size = 1.2, shape = 21,
                fill = "white", stroke = 0.4)
  )
}

common_scales <- list(
  scale_fill_manual(values = COLORS_3GRP),
  labs(x = NULL, fill = "Group"),
  theme_JSM(),
  theme(
    legend.position    = "none",
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    strip.placement    = "outside",
    strip.text.y.left  = element_text(angle = 0, hjust = 1, size = TEXT_SIZE_STRIP),
    strip.text.x.bottom = element_text(size = TEXT_SIZE_STRIP, face = "plain",
                                        margin = margin(t = 2, unit = "pt")),
    panel.spacing.x    = unit(3, "pt"),
    panel.spacing.y    = unit(6, "pt"),
    plot.title          = element_text(
      hjust  = 0.5,
      face   = "bold",
      size   = TEXT_SIZE_PANEL_LAB,
      margin = margin(b = 4, t = 2, unit = "pt")
    )
  )
)

add_title_rule <- function(p) {
  g <- ggplotGrob(p)
  title_idx <- which(g$layout$name == "title")
  if (length(title_idx) == 0) return(g)
  row_pos <- g$layout$t[title_idx]
  rule <- segmentsGrob(
    x0 = unit(0.02, "npc"), x1 = unit(0.98, "npc"),
    y0 = unit(0.5, "npc"),  y1 = unit(0.5, "npc"),
    gp = gpar(col = "grey50", lwd = 0.5)
  )
  g <- gtable_add_rows(g, unit(3, "pt"), pos = row_pos)
  g <- gtable_add_grob(g, rule,
                        t = row_pos + 1, l = min(g$layout$l[title_idx]),
                        r = max(g$layout$r[title_idx]))
  g
}

# Panel A: CD4+ ----

p_cd4 <- ggplot() +
  shared_bar_layers(df_means_cd4, df_plot_cd4) +
  facet_grid(pop_label ~ stim_lab, scales = "free_y", switch = "both") +
  common_scales +
  labs(y = "Frequency of total CD4+(%)", tag = "a") +
  ggtitle("CD4+ T cells")

# Panel B: CD8+ ----

p_cd8 <- ggplot() +
  shared_bar_layers(df_means_cd8, df_plot_cd8) +
  facet_grid(pop_label ~ stim_lab, scales = "free_y", switch = "both") +
  common_scales +
  labs(y = "Frequency of total CD8+(%)", tag = "b") +
  ggtitle("CD8+ T cells")

# Panel C: B cells ----

p_b <- ggplot() +
  shared_bar_layers(df_means_b, df_plot_b) +
  facet_grid(pop_label ~ stim_lab, scales = "free_y", switch = "both") +
  common_scales +
  labs(y = "Frequency of total B cells(%)", tag = "c") +
  ggtitle("B cells")

# Assemble & save ----

p_legend_src <- ggplot(df_means_cd4,
                       aes(x = group_lab, y = mean_pct, fill = group_lab)) +
  geom_col() +
  scale_fill_manual(values = COLORS_3GRP, name = "Group") +
  theme_JSM() +
  theme(legend.position = "bottom",
        legend.text     = element_text(size = TEXT_SIZE_LEGEND),
        legend.title    = element_text(size = TEXT_SIZE_LEGEND, face = "bold"))

shared_legend <- cowplot::get_legend(p_legend_src)

g_cd4 <- add_title_rule(p_cd4)
g_cd8 <- add_title_rule(p_cd8)
g_b   <- add_title_rule(p_b)

layout <- "
AABB
AABB
AACC
AACC
"

p_assembled <- wrap_elements(g_cd4) + wrap_elements(g_cd8) + wrap_elements(g_b) +
  plot_layout(design = layout) +
  plot_annotation(
    theme = theme(plot.margin = margin(2, 2, 2, 2, "pt"))
  )

p_final <- p_assembled / wrap_elements(shared_legend) +
  plot_layout(heights = c(1, 0.04))

save_fig_2col(p_final, "output/fig5_cytokines.svg",
              height = mm_to_in(140))

message("[Done] Figure: output/fig5_cytokines.svg")

# Total cytokine response ----

compartment_map <- tribble(
  ~parent,              ~compartment_label,
  "T cells_CD4+",       "CD4+ total cytokine+",
  "T cells_CD8+",       "CD8+ total cytokine+",
  "B cells",            "B total cytokine+",
  "Tcells_CD4- CD8-",   "DN total cytokine+"
)

df_total <- parsed %>%
  inner_join(parent_map, by = "pop_base") %>%
  left_join(df_parents, by = c("parent", "File", "panel")) %>%
  group_by(parent, File, panel, animal, group, rat, stim, parent_events) %>%
  summarise(child_events_sum = sum(Events, na.rm = TRUE),
            n_pops = n(), .groups = "drop") %>%
  mutate(pct_total = (child_events_sum / parent_events) * 100) %>%
  left_join(compartment_map, by = "parent") %>%
  mutate(
    group_lab = remap_group(group, MAP_GCYTO_3GRP, GRP3_LEVELS),
    stim_lab  = factor(STIM_LABELS[stim],
                       levels = c("Unstimulated", "PMA+Iono", "Peptides")),
    compartment_label = factor(compartment_label,
                               levels = c("CD4+ total cytokine+",
                                          "CD8+ total cytokine+",
                                          "B total cytokine+",
                                          "DN total cytokine+"))
  )

df_total_avg <- df_total %>%
  group_by(compartment_label, parent, animal, group, group_lab, rat,
           stim, stim_lab) %>%
  summarise(pct = mean(pct_total, na.rm = TRUE), n_rep = n(),
            .groups = "drop")

safe_pairwise_wilcox <- function(df, value_col, group_col) {
  pw <- pairwise.wilcox.test(df[[value_col]], df[[group_col]],
                             p.adjust.method = "BH", exact = FALSE)
  combs <- which(!is.na(pw$p.value), arr.ind = TRUE)
  if (nrow(combs) == 0) return(tibble())
  tibble(
    group1 = colnames(pw$p.value)[combs[, 2]],
    group2 = rownames(pw$p.value)[combs[, 1]],
    p.adj  = pw$p.value[combs]
  )
}

# Stats ----

sink("output/stats_cytokines.txt")

cat("================================================================\n")
cat("Stats section: Vaccination induces a Th1 and Th17 skewed cytokine profile \n")
cat("================================================================\n")


cat("DESCRIPTIVE STATISTICS - ICS cytokine subpopulations\n")
desc_pop <- df_plot %>%
  group_by(pop_base, pop_label, stim_lab, group) %>%
  summarise(n = n(), mean = mean(pct), sd = sd(pct),
            median = median(pct), Q1 = quantile(pct, 0.25),
            Q3 = quantile(pct, 0.75), .groups = "drop") %>%
  rename(Population = pop_base, Cytokine = pop_label, Stimulation = stim_lab, Group = group)
print(as.data.frame(desc_pop), right = FALSE, row.names = FALSE)

cat("DESCRIPTIVE STATISTICS - Total cytokine response by compartment\n")
desc_total <- df_total_avg %>%
  group_by(compartment_label, stim_lab, group) %>%
  summarise(n = n(), mean = mean(pct), sd = sd(pct),
            median = median(pct), Q1 = quantile(pct, 0.25),
            Q3 = quantile(pct, 0.75), .groups = "drop") %>%
  rename(Population = compartment_label, Stimulation = stim_lab, Group = group)
print(as.data.frame(desc_total), right = FALSE, row.names = FALSE)

cat("KRUSKAL-WALLIS TEST (omnibus) - Subpopulations\n")
kw_pop <- df_plot %>%
  group_by(pop_base, stim_lab) %>%
  kruskal_test(pct ~ group) %>% ungroup() %>%
  select(Population = pop_base, Stimulation = stim_lab,
         n, statistic, df, p, method)
print(as.data.frame(kw_pop), right = FALSE, row.names = FALSE)

cat("KRUSKAL-WALLIS TEST (omnibus) - Total cytokine response\n")
kw_total <- df_total_avg %>%
  group_by(compartment_label, stim_lab) %>%
  kruskal_test(pct ~ group) %>% ungroup() %>%
  select(Population = compartment_label, Stimulation = stim_lab,
         n, statistic, df, p, method)
print(as.data.frame(kw_total), right = FALSE, row.names = FALSE)

cat("PAIRWISE WILCOXON (BH-adjusted) - Subpopulations\n")
wilcox_pop <- df_plot %>%
  group_by(pop_base, stim_lab) %>%
  group_modify(~ safe_pairwise_wilcox(.x, "pct", "group")) %>% ungroup() %>%
  mutate(p_label = ifelse(p.adj < 0.001, "p < 0.001",
                          paste0("p = ", sprintf("%.3f", p.adj)))) %>%
  rename(Population = pop_base, Stimulation = stim_lab)
print(as.data.frame(wilcox_pop), right = FALSE, row.names = FALSE)

cat("PAIRWISE WILCOXON (BH-adjusted) - Total cytokine response\n")
wilcox_total <- df_total_avg %>%
  group_by(compartment_label, stim_lab) %>%
  group_modify(~ safe_pairwise_wilcox(.x, "pct", "group")) %>% ungroup() %>%
  mutate(p_label = ifelse(p.adj < 0.001, "p < 0.001",
                          paste0("p = ", sprintf("%.3f", p.adj)))) %>%
  rename(Population = compartment_label, Stimulation = stim_lab)
print(as.data.frame(wilcox_total), right = FALSE, row.names = FALSE)

sink()
message("[Done] Stats:  output/stats_cytokines.txt")
