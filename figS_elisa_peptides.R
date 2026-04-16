# Config ----

library(stringr)
library(rstatix)
library(tidyr)

source("config.R")

# Data ----

df <- read_data("data/figS_elisa_peptides.csv") %>%
  mutate(
    od = as.numeric(od_raw) / 10000,
    group_code = str_extract(sample_id, "^G\\d+"),
    mouse_num  = as.integer(str_match(sample_id, "R(\\d+)")[, 2]),
    time_num   = as.integer(str_match(sample_id, "T(\\d+)$")[, 2]),
    Group      = remap_group(group_code, MAP_GCITO_3GRP, GRP3_LEVELS)
  ) %>%
  filter(!is.na(od), !is.na(group_code), !is.na(mouse_num), !is.na(time_num))

df_d42 <- df %>% filter(time_num == 2)

df_sample <- df_d42 %>%
  group_by(Group, group_code, mouse_num, sample_id) %>%
  summarise(
    OD_mean = mean(od, na.rm = TRUE),
    OD_sd   = sd(od, na.rm = TRUE),
    n_tech  = sum(!is.na(od)),
    CV_tech = ifelse(n_tech >= 2 & !is.na(OD_sd) & OD_mean != 0,
                     100 * OD_sd / OD_mean, NA_real_),
    .groups = "drop"
  )

neg <- df_sample %>% filter(Group == "Untreated")
cutoff_med3mad <- median(neg$OD_mean, na.rm = TRUE) +
  3 * mad(neg$OD_mean, constant = 1, na.rm = TRUE)

df_sample <- df_sample %>%
  mutate(
    pos_med3mad = OD_mean > cutoff_med3mad
  )

kw_res         <- df_sample %>% kruskal_test(OD_mean ~ Group)
posthoc_wilcox <- df_sample %>% pairwise_wilcox_test(OD_mean ~ Group,
                                                     p.adjust.method = "BH")

tab_pos <- df_sample %>%
  group_by(Group) %>%
  summarise(n = n(), pos = sum(pos_med3mad, na.rm = TRUE),
            prop = pos / n, .groups = "drop")

# Plot ----

p_peps <- ggplot(df_sample, aes(x = Group, y = OD_mean, color = Group)) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5,
               linewidth = LINE_WIDTH_BASE, color = "black") +
  scale_color_manual(values = COLORS_3GRP) +
  labs(x = NULL, y = "mean OD (492 nm)") +
  theme(legend.position = "none")

save_fig_1col(p_peps, "output/figS_elisa_peptides_D42.svg", height = mm_to_in(75))

# Stats ----

sink("output/stats_figS_elisa_peptides_D42.txt")

cat("================================================================\n")
cat("ELISA anti-peptide - D42 post-vaccination\n")
cat("================================================================\n")

cat("\n================================================================\n")
cat("CUTOFF VALUES (from Untreated group)\n")
cat("================================================================\n")
cat(sprintf("  Median + 3MAD: %.5f\n", cutoff_med3mad))

cat("\n================================================================\n")
cat("QC: Technical replicates with CV > 20%%\n")
cat("================================================================\n")
qc_flag <- df_sample %>% filter(!is.na(CV_tech) & CV_tech > 20) %>% arrange(desc(CV_tech))
if (nrow(qc_flag) > 0) print(qc_flag) else cat("  None\n")

cat("\n================================================================\n")
cat("SUMMARY: OD_mean per group\n")
cat("================================================================\n")
df_sample %>%
  group_by(Group) %>%
  summarise(
    n      = n(),
    median = median(OD_mean, na.rm = TRUE),
    mean   = mean(OD_mean, na.rm = TRUE),
    sd     = sd(OD_mean, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print()

cat("\n================================================================\n")
cat("Kruskal-Wallis on OD_mean\n")
cat("================================================================\n")
print(kw_res)

cat("\n================================================================\n")
cat("Pairwise Wilcoxon rank-sum (BH)\n")
cat("================================================================\n")
print(posthoc_wilcox)

cat("\n================================================================\n")
cat("SEROPOSITIVITY (median + 3MAD cutoff)\n")
cat("================================================================\n")
print(tab_pos)

sink()
message("[Done] Figure: output/figS_elisa_peptides_D42.svg")
message("[Done] Stats:  output/stats_figS_elisa_peptides_D42.txt")
