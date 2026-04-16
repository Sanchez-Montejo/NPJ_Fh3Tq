# Config ----

library(survival)
library(survminer)
library(stringr)
library(rstatix)
library(tidyr)
library(patchwork)

source("config.R")

# Panel A: Kaplan-Meier ----

df <- read_data("data/fig6_table2_survival_necropsy.csv") %>%
  rename(
    Tto   = treatment,
    Grupo = group_num,
    Raton = mouse_id,
    DPI   = dpi,
    Rec   = worms_recovered
  ) %>%
  mutate(
    Tto = trimws(as.character(Tto)),
    DPI = suppressWarnings(as.numeric(DPI))
  )

END_TIME <- max(df$DPI, na.rm = TRUE)

km_df <- df %>%
  transmute(
    group  = remap_group(Tto, MAP_TTO_4GRP, GRP4_LEVELS),
    raton  = Raton,
    time   = as.numeric(DPI),
    status = ifelse(DPI >= END_TIME, 0L, 1L)
  )

fit <- survfit(Surv(time, status) ~ group, data = km_df)
palette_km <- unname(COLORS_4GRP[GRP4_LEVELS])

lr_global   <- survdiff(Surv(time, status) ~ group, data = km_df)
lr_pairwise <- pairwise_survdiff(Surv(time, status) ~ group,
                                 data = km_df, p.adjust.method = "BH")

pw_matrix <- lr_pairwise$p.value
ref_col   <- "Infection"

pvals_vs_inf <- data.frame(group = character(), p.adj = numeric(),
                           stringsAsFactors = FALSE)
for (grp in GRP4_LEVELS) {
  if (grp == ref_col) next
  p <- NA_real_
  if (ref_col %in% rownames(pw_matrix) && grp %in% colnames(pw_matrix)) {
    p <- pw_matrix[ref_col, grp]
  }
  if (is.na(p) && grp %in% rownames(pw_matrix) && ref_col %in% colnames(pw_matrix)) {
    p <- pw_matrix[grp, ref_col]
  }
  pvals_vs_inf <- rbind(pvals_vs_inf,
                        data.frame(group = grp, p.adj = p,
                                   stringsAsFactors = FALSE))
}

format_pval <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001)  return("p < 0.001")
  if (p < 0.01)   return(sprintf("p = %.3f", p))
  if (p < 0.05)   return(sprintf("p = %.3f", p))
  return(sprintf("p = %.2f", p))
}

pvals_vs_inf$label <- sapply(pvals_vs_inf$p.adj, format_pval)

annot_positions <- data.frame(
  group = c("Untreated", "eGFP", "eGFP-Fh3Tq"),
  x     = c(28, 28, 28),
  y     = c(1.0, .34, 0.68),
  hjust = c(-0.05, -0.05, -0.05),
  vjust = c(-.1, 0, 0),
  stringsAsFactors = FALSE
)

annot_df <- merge(annot_positions, pvals_vs_inf, by = "group")
annot_df$color <- unname(COLORS_4GRP[annot_df$group])
annot_df$full_label <- paste0(annot_df$group, " vs Inf: ", annot_df$label)

g <- ggsurvplot(
  fit,
  data          = km_df,
  pval          = TRUE,
  pval.size     = TEXT_SIZE_ANNOTATION / .pt,
  conf.int      = FALSE,
  censor        = TRUE,
  censor.size   = 2,
  risk.table    = FALSE,
  xlab          = "Days post-infection (DPI)",
  ylab          = "Survival (%)",
  legend.title  = "",
  surv.scale    = "percent",
  xlim          = c(22, 33),
  break.time.by = 2,
  palette       = palette_km,
  legend.labs   = GRP4_LEVELS,
  size          = LINE_WIDTH_BASE,
  font.x        = c(TEXT_SIZE_AXIS_TITLE, "plain", "black"),
  font.y        = c(TEXT_SIZE_AXIS_TITLE, "plain", "black"),
  font.tickslab = c(TEXT_SIZE_AXIS_TEXT,  "plain", "black"),
  font.legend   = c(TEXT_SIZE_LEGEND,     "plain", "black"),
  ggtheme       = theme_JSM()
)

pA <- g$plot +
  theme(legend.position = "none") +
  geom_text(
    data    = annot_df,
    aes(x = x, y = y, label = full_label),
    color   = annot_df$color,
    size    = TEXT_SIZE_ANNOTATION / .pt,
    hjust   = annot_df$hjust,
    vjust   = annot_df$vjust,
    family  = FONT_FAMILY,
    inherit.aes = FALSE
  )

# Panel B: anti-FhES IgG ELISA ----

df_raw <- read_data("data/fig6_elisa_FhES.csv") %>%
  rename(Results = od_raw, Qualitative = sample_id)

df2 <- df_raw %>%
  mutate(
    Results     = as.numeric(Results) / 10000,
    Qualitative = as.character(Qualitative)
  ) %>%
  filter(!is.na(Results), !is.na(Qualitative)) %>%
  mutate(
    group_num = as.integer(str_match(Qualitative, "^G(\\d+)R")[, 2]),
    rep_num   = as.integer(str_match(Qualitative, "^G\\d+R(\\d+)$")[, 2]),
    Group     = remap_group(group_num, MAP_GNUM_4GRP, GRP4_LEVELS)
  ) %>%
  filter(!is.na(group_num), !is.na(rep_num))

df_sample <- df2 %>%
  group_by(Group, group_num, rep_num, Qualitative) %>%
  summarise(
    OD_mean = mean(Results, na.rm = TRUE),
    OD_sd   = sd(Results, na.rm = TRUE),
    n_tech  = sum(!is.na(Results)),
    CV_tech = ifelse(n_tech >= 2 & !is.na(OD_sd) & OD_mean != 0,
                     100 * OD_sd / OD_mean, NA_real_),
    .groups = "drop"
  ) %>%
  mutate(logOD = log10(OD_mean + 1e-3))

neg <- df_sample %>% filter(Group == "Untreated")
cutoff <- median(neg$OD_mean, na.rm = TRUE) +
  3 * mad(neg$OD_mean, constant = 1, na.rm = TRUE)

pB <- ggplot(df_sample, aes(x = Group, y = OD_mean, color = Group)) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = LINE_WIDTH_BASE, color = "black") +
  geom_hline(yintercept = cutoff, linetype = "dashed",
             linewidth = LINE_WIDTH_THIN, color = "grey40") +
  annotate("text", x = 0.6, y = cutoff,
           label = "Cutoff", vjust = -0.5,
           size = TEXT_SIZE_ANNOTATION / .pt,
           family = FONT_FAMILY, color = "grey40") +
  scale_color_manual(values = COLORS_4GRP) +
  labs(x = NULL, y = "mean OD (492 nm)") +
  theme_JSM() +
  theme(legend.position = "none")

df_sample <- df_sample %>%
  mutate(pos = OD_mean > cutoff)

df_inf <- df_sample %>%
  filter(Group != "Untreated") %>%
  mutate(Group = factor(Group, levels = GRP4_LEVELS[-1]))

kw_elisa <- df_inf %>% kruskal_test(OD_mean ~ Group)
pw_elisa <- df_inf %>% pairwise_wilcox_test(OD_mean ~ Group,
                                            p.adjust.method = "BH")

ref_inf_od <- df_inf %>%
  filter(Group == "Infection") %>%
  summarise(m = mean(OD_mean, na.rm = TRUE)) %>%
  pull(m)

fold_vs_inf <- df_inf %>%
  group_by(Group) %>%
  summarise(
    mean_OD     = mean(OD_mean, na.rm = TRUE),
    fold_vs_Inf = mean_OD / ref_inf_od,
    .groups = "drop"
  )

tab_pos <- df_inf %>%
  group_by(Group) %>%
  summarise(n = n(), pos = sum(pos, na.rm = TRUE),
            prop = pos / n, .groups = "drop")

mat <- df_inf %>%
  count(Group, pos) %>%
  pivot_wider(names_from = pos, values_from = n, values_fill = 0)
if (!("FALSE" %in% names(mat))) mat$`FALSE` <- 0
if (!("TRUE"  %in% names(mat))) mat$`TRUE`  <- 0
fisher_mat <- mat %>% select(`FALSE`, `TRUE`) %>% as.matrix()
rownames(fisher_mat) <- mat$Group
fisher_res <- fisher.test(t(fisher_mat))

# Assemble & save ----

g_for_legend <- g$plot +
  theme(
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.key.width = unit(6, "mm"),
    legend.spacing.x = unit(2, "mm")
  )

shared_legend <- cowplot::get_legend(g_for_legend)

combined <- (pA + pB) /
  wrap_elements(shared_legend) +
  plot_layout(heights = c(1, 0.07)) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(size = TEXT_SIZE_PANEL_LAB, family = FONT_FAMILY)
  )

save_fig_2col(combined, "output/fig6_survival_elisa.svg",
              height = mm_to_in(85))

message("[Done] Figure: output/fig6_survival_elisa.svg")

# Stats ----

sink("output/stats_fig6_survival_elisa.txt")

cat("################################################################\n")
cat("#  PANEL A - SURVIVAL                                          #\n")
cat("################################################################\n\n")

cat("================================================================\n")
cat("SURVIVAL: Log-rank global\n")
cat("================================================================\n")
print(lr_global)

cat("\n================================================================\n")
cat("SURVIVAL: Pairwise log-rank (BH-adjusted)\n")
cat("================================================================\n")
print(lr_pairwise)

cat("\n================================================================\n")
cat("P-values vs Infection (used in figure annotations)\n")
cat("================================================================\n")
print(pvals_vs_inf)

cat("\n\n################################################################\n")
cat("#  PANEL B - ELISA IgG                                         #\n")
cat("################################################################\n\n")

cat("================================================================\n")
cat("CUTOFF VALUE (from Untreated group)\n")
cat("================================================================\n")
cat(sprintf("  Median + 3MAD: %.5f\n", cutoff))

cat("\n================================================================\n")
cat("QC: Technical replicates with CV > 20%%\n")
cat("================================================================\n")
qc_flag <- df_sample %>% filter(!is.na(CV_tech) & CV_tech > 20) %>% arrange(desc(CV_tech))
if (nrow(qc_flag) > 0) print(qc_flag) else cat("  None\n")

cat("\n================================================================\n")
cat("INFECTED GROUPS: Kruskal-Wallis on OD_mean\n")
cat("================================================================\n")
print(kw_elisa)

cat("\n================================================================\n")
cat("INFECTED GROUPS: Pairwise Wilcoxon rank-sum (BH)\n")
cat("================================================================\n")
print(pw_elisa)

cat("\n================================================================\n")
cat("FOLD CHANGE vs Infection (OD scale)\n")
cat("================================================================\n")
print(fold_vs_inf)

cat("\n================================================================\n")
cat("SEROPOSITIVITY (median + 3MAD cutoff)\n")
cat("================================================================\n")
print(tab_pos)

cat("\n================================================================\n")
cat("SEROPOSITIVITY: Fisher exact test\n")
cat("================================================================\n")
print(fisher_res)

sink()

message("[Done] Stats: output/stats_fig6_survival_elisa.txt")