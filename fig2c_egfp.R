# Config ----

library(tidyverse)
library(patchwork)
library(rstatix)
library(ggpubr)

source("config.R")

OUTPUT_DIR <- "output"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

CONC_LABELS <- c(
  "C1" = "2.5 \u00b5g mRNA/well",
  "C2" = "5 \u00b5g mRNA/well"
)

COLORS_BAR <- c(
  "eGFP"        = "#009E73",
  "eGFP-Fh3Tq"  = "#0072B2"
)

# Data ----

df_metrics <- read_data("data/fig2c_egfp_metrics.csv")

GATE_CHANNEL   <- "B2-A"
MFI_CHANNEL    <- "B8-A"
threshold_gate <- 15663.64
threshold_mfi  <- 5553.43

# Plot ----

df_both <- df_metrics %>%
  dplyr::filter(group != "Neg") %>%
  mutate(
    group    = factor(group, levels = c("eGFP", "eGFP-Fh3Tq")),
    conc_lab = factor(conc, levels = c("C1", "C2"),
                      labels = c("2.5 \u00b5g", "5 \u00b5g"))
  )

egfp_means <- df_both %>%
  dplyr::filter(group == "eGFP") %>%
  group_by(conc) %>%
  summarise(ref_mfi = mean(mfi_median), .groups = "drop")

df_both <- df_both %>%
  left_join(egfp_means, by = "conc") %>%
  mutate(mfi_fc = mfi_median / ref_mfi)

df_sum_pct <- df_both %>%
  group_by(conc_lab, group) %>%
  summarise(mean = mean(pct_pos), sd = sd(pct_pos), .groups = "drop")

df_sum_fc <- df_both %>%
  group_by(conc_lab, group) %>%
  summarise(mean = mean(mfi_fc), sd = sd(mfi_fc), .groups = "drop")

stat_pct_c1 <- df_both %>% dplyr::filter(conc == "C1") %>%
  t_test(pct_pos ~ group) %>% add_significance("p")
stat_pct_c2 <- df_both %>% dplyr::filter(conc == "C2") %>%
  t_test(pct_pos ~ group) %>% add_significance("p")
stat_fc_c1  <- df_both %>% dplyr::filter(conc == "C1") %>%
  t_test(mfi_fc  ~ group) %>% add_significance("p")
stat_fc_c2  <- df_both %>% dplyr::filter(conc == "C2") %>%
  t_test(mfi_fc  ~ group) %>% add_significance("p")

dodge_w <- 0.7
offset  <- dodge_w / 4

# Panel A: % eGFP+ ----

p_pct <- ggplot() +
  geom_col(data = df_sum_pct,
           aes(x = conc_lab, y = mean, fill = group),
           position = position_dodge(width = dodge_w),
           alpha = 0.5, width = 0.6) +
  geom_errorbar(data = df_sum_pct,
                aes(x = conc_lab, y = mean, group = group,
                    ymin = pmax(mean - sd, 0), ymax = mean + sd),
                position = position_dodge(width = dodge_w),
                width = 0.15, linewidth = LINE_WIDTH_THIN) +
  geom_point(data = df_both,
             aes(x = conc_lab, y = pct_pos, group = group),
             position = position_jitterdodge(
               dodge.width = dodge_w, jitter.width = 0.05
             ),
             size = 1.2, shape = 21, fill = "white", stroke = 0.4) +
  geom_bracket(
    xmin = 1 - offset, xmax = 1 + offset,
    y.position = max(df_sum_pct$mean + df_sum_pct$sd) * 1.06,
    label = stat_pct_c1$p.signif,
    label.size = TEXT_SIZE_ANNOTATION / .pt,
    tip.length = 0.015, vjust = -0.2,
    bracket.size = LINE_WIDTH_THIN
  ) +
  geom_bracket(
    xmin = 2 - offset, xmax = 2 + offset,
    y.position = max(df_sum_pct$mean + df_sum_pct$sd) * 1.06,
    label = stat_pct_c2$p.signif,
    label.size = TEXT_SIZE_ANNOTATION / .pt,
    tip.length = 0.015, vjust = -0.2,
    bracket.size = LINE_WIDTH_THIN
  ) +
  scale_fill_manual(values = COLORS_BAR, name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, 115)) +
  labs(y = "eGFP+ cells (%)", x = "mRNA/well") +
  theme_JSM() +
  theme(legend.position = "bottom",
        legend.text     = element_text(size = TEXT_SIZE_LEGEND))

# Panel B: MFI fold change ----

p_fc <- ggplot() +
  geom_col(data = df_sum_fc,
           aes(x = conc_lab, y = mean, fill = group),
           position = position_dodge(width = dodge_w),
           alpha = 0.5, width = 0.6) +
  geom_errorbar(data = df_sum_fc,
                aes(x = conc_lab, y = mean, group = group,
                    ymin = pmax(mean - sd, 0), ymax = mean + sd),
                position = position_dodge(width = dodge_w),
                width = 0.15, linewidth = LINE_WIDTH_THIN) +
  geom_point(data = df_both,
             aes(x = conc_lab, y = mfi_fc, group = group),
             position = position_jitterdodge(
               dodge.width = dodge_w, jitter.width = 0.05
             ),
             size = 1.2, shape = 21, fill = "white", stroke = 0.4) +
  geom_bracket(
    xmin = 1 - offset, xmax = 1 + offset,
    y.position = max(df_sum_fc$mean + df_sum_fc$sd) * 1.08,
    label = stat_fc_c1$p.signif,
    label.size = TEXT_SIZE_ANNOTATION / .pt,
    tip.length = 0.015, vjust = -0.2,
    bracket.size = LINE_WIDTH_THIN
  ) +
  geom_bracket(
    xmin = 2 - offset, xmax = 2 + offset,
    y.position = max(df_sum_fc$mean + df_sum_fc$sd) * 1.08,
    label = stat_fc_c2$p.signif,
    label.size = TEXT_SIZE_ANNOTATION / .pt,
    tip.length = 0.015, vjust = -0.2,
    bracket.size = LINE_WIDTH_THIN
  ) +
  scale_fill_manual(values = COLORS_BAR, name = NULL) +
  scale_y_continuous(breaks = seq(0, 1.6, 0.2)) +
  coord_cartesian(ylim = c(0, max(df_sum_fc$mean + df_sum_fc$sd) * 1.35)) +
  labs(y = "Relative MFI\n(fold vs eGFP)", x = "mRNA/well") +
  theme_JSM() +
  theme(legend.position = "bottom",
        legend.text     = element_text(size = TEXT_SIZE_LEGEND))

# Assemble & save ----

p_panel_c <- p_pct + p_fc +
  plot_layout(nrow = 1, widths = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom")

save_figure_svg(p_panel_c,
                file.path(OUTPUT_DIR, "fig2c_egfp_panel.svg"),
                width = FIG_WIDTH_1COL, height = mm_to_in(60))

message("[Done] Figure: output/fig2c_egfp_panel.svg")

# Stats ----

df_c1 <- df_metrics %>%
  dplyr::filter(conc == "C1", group != "Neg") %>%
  mutate(group = factor(group, levels = c("eGFP", "eGFP-Fh3Tq")))
egfp_mean_c1 <- df_c1 %>% dplyr::filter(group == "eGFP") %>%
  pull(mfi_median) %>% mean()
df_c1 <- df_c1 %>% mutate(mfi_fc = mfi_median / egfp_mean_c1)

df_c2 <- df_metrics %>%
  dplyr::filter(conc == "C2", group != "Neg") %>%
  mutate(group = factor(group, levels = c("eGFP", "eGFP-Fh3Tq")))
egfp_mean_c2 <- df_c2 %>% dplyr::filter(group == "eGFP") %>%
  pull(mfi_median) %>% mean()
df_c2 <- df_c2 %>% mutate(mfi_fc = mfi_median / egfp_mean_c2)

stat_pct_c1_single <- df_c1 %>% t_test(pct_pos ~ group) %>% add_significance("p")
stat_fc_c1_single  <- df_c1 %>% t_test(mfi_fc  ~ group) %>% add_significance("p")
stat_pct_c2_single <- df_c2 %>% t_test(pct_pos ~ group) %>% add_significance("p")
stat_fc_c2_single  <- df_c2 %>% t_test(mfi_fc  ~ group) %>% add_significance("p")

sink(file.path(OUTPUT_DIR, "stats_fig2c_egfp.txt"))

cat("================================================================\n")
cat("eGFP EXPRESSION - Cytek Aurora - HEK-293T TRANSFECTION\n")
cat(paste("Gate channel:", GATE_CHANNEL, "| MFI channel:", MFI_CHANNEL, "\n"))
cat(paste("Threshold (p99.9 Neg on", GATE_CHANNEL, "):",
          round(threshold_gate, 1), "\n"))
cat("================================================================\n\n")

for (cc in c("C1", "C2")) {
  cat(sprintf("--- DESCRIPTIVE STATISTICS - %s ---\n\n", CONC_LABELS[cc]))
  desc <- df_metrics %>%
    dplyr::filter(conc == cc, group != "Neg") %>%
    group_by(group) %>%
    summarise(n = n(),
              pct_mean = mean(pct_pos), pct_sd = sd(pct_pos),
              mfi_mean = mean(mfi_median), mfi_sd = sd(mfi_median),
              .groups = "drop")
  print(as.data.frame(desc), right = FALSE, row.names = FALSE)
  cat("\n")
}

cat("--- t-test: % eGFP+ - 2.5 ug mRNA/well ---\n\n")
print(as.data.frame(stat_pct_c1_single %>%
  select(group1, group2, statistic, df, p, p.signif)),
  right = FALSE, row.names = FALSE)
cat("\n--- t-test: MFI fold change - 2.5 ug mRNA/well ---\n\n")
print(as.data.frame(stat_fc_c1_single %>%
  select(group1, group2, statistic, df, p, p.signif)),
  right = FALSE, row.names = FALSE)
cat("\n--- t-test: % eGFP+ - 5 ug mRNA/well ---\n\n")
print(as.data.frame(stat_pct_c2_single %>%
  select(group1, group2, statistic, df, p, p.signif)),
  right = FALSE, row.names = FALSE)
cat("\n--- t-test: MFI fold change - 5 ug mRNA/well ---\n\n")
print(as.data.frame(stat_fc_c2_single %>%
  select(group1, group2, statistic, df, p, p.signif)),
  right = FALSE, row.names = FALSE)

cat("\n\n================================================================\n")
cat("NOTES\n")
cat("================================================================\n")
cat(paste("- MFI measured on", MFI_CHANNEL,
          "to avoid saturation of", GATE_CHANNEL, "\n"))
cat(paste("- % eGFP+ determined by", GATE_CHANNEL,
          "threshold (p99.9 of untransfected)\n"))
cat("- MFI = median fluorescence of eGFP+ cells\n")
cat("- Fold change normalised to mean eGFP MFI per concentration\n")
cat("- Gating: FSC/SSC (p1-p99) > singlets (FSC-H/FSC-A +/- 3 MAD)\n")

sink()
message("[Done] Stats: output/stats_fig2c_egfp.txt")
