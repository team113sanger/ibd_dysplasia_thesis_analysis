# TMB adjusted for detection sensitivity.
#
# A sample with low tumour content or low depth misses mutations, so its TMB is
# underestimated. Sensitivity is the chance of calling a mutation at the
# sample's median VAF: depth ~ Poisson(median coverage), alt reads ~
# Binomial(depth, VAF), called if alt reads >= 3 (no call in the MAF has fewer).
# The two together make alt reads ~ Poisson(median coverage x VAF), so the
# chance is exact rather than simulated. Adjusted TMB = TMB / sensitivity.
#
# Median VAF comes from called mutations only, so at low purity it is biased
# upward and the adjustment is a lower bound.
#
# Inputs
#   data/variants/mutations_per_Mb.tsv
#   data/variants/7100_3235-filtered_mutations_matched_allTum_keep.maf  the
#     mutations TMB counts
#   data/qc/7100-coverage.txt  % of bases at >= 11, 21, ... 151x
#   metadata/metadata.tsv      the 72 analysed samples
#
# Outputs
#   results/tables/tmb_sensitivity.tsv
#   plots/tmb/tmb_sensitivity.pdf, .png  exploratory

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

min_alt_reads <- 3

metadata <- read_tsv("metadata/metadata.tsv", show_col_types = FALSE) |>
  select(sample = sanger_dna_id, patient = patient_id, group, precursor_or_follow_up)

tmb <- read_tsv("data/variants/mutations_per_Mb.tsv", col_names = c("sample", "tmb"),
                show_col_types = FALSE)

vaf <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keep.maf",
                show_col_types = FALSE) |>
  group_by(sample = Tumor_Sample_Barcode) |>
  summarise(n_mutations = n(), median_vaf = median(VAF_tum), .groups = "drop")

# Median depth: where the % of bases at >= x falls through 50, interpolated
# between the 10x steps
coverage <- read_tsv("data/qc/7100-coverage.txt", show_col_types = FALSE) |>
  filter(sample %in% metadata$sample) |>
  select(sample, mean_cov = mean, ends_with("+")) |>
  pivot_longer(ends_with("+"), names_to = "depth", values_to = "pct") |>
  mutate(depth = as.numeric(sub("\\+", "", depth))) |>
  group_by(sample, mean_cov) |>
  summarise(median_cov = approx(pct, depth, xout = 50, ties = mean)$y, .groups = "drop")

sens <- metadata |>
  left_join(tmb, by = "sample") |>
  left_join(vaf, by = "sample") |>
  left_join(coverage, by = "sample") |>
  mutate(sensitivity  = ppois(min_alt_reads - 1, median_cov * median_vaf, lower.tail = FALSE),
         tmb_adjusted = tmb / sensitivity)
stopifnot(nrow(sens) == 72, !anyNA(sens$sensitivity))

write_tsv(sens, "results/tables/tmb_sensitivity.tsv")

cat("Sensitivity:\n"); print(summary(sens$sensitivity))
cat("\nLowest sensitivity:\n")
print(as.data.frame(sens |> arrange(sensitivity) |> head(10) |>
  select(sample, group, precursor_or_follow_up, median_vaf, median_cov, sensitivity, tmb,
         tmb_adjusted)), row.names = FALSE)

# ── Fig 1a test, raw and adjusted ─────────────────────────────────────────────

# As Fig 1a: PD62027 (MSI) excluded, one value per patient per timepoint
fig1a <- sens |>
  filter(patient != "PD62027") |>
  pivot_longer(c(tmb, tmb_adjusted), names_to = "measure", values_to = "value") |>
  group_by(measure, patient, group, precursor_or_follow_up) |>
  summarise(value = mean(value), .groups = "drop")

fig1a_p <- fig1a |>
  group_by(measure, precursor_or_follow_up) |>
  summarise(p = wilcox.test(value ~ group)$p.value, .groups = "drop") |>
  mutate(label = paste("p =", signif(p, 2)))
cat("\nNP vs P, Wilcoxon (Fig 1a):\n"); print(as.data.frame(fig1a_p), row.names = FALSE)

# Sensitivity by group: if it does not differ, it cannot explain the TMB difference
sens_p <- sens |>
  group_by(precursor_or_follow_up) |>
  summarise(p = wilcox.test(sensitivity ~ group)$p.value,
            vaf_p = wilcox.test(median_vaf ~ group)$p.value, .groups = "drop")
cat("\nSensitivity and median VAF, NP vs P:\n"); print(as.data.frame(sens_p), row.names = FALSE)

# ── Exploratory plots ─────────────────────────────────────────────────────────

group_colours <- c("Progressor" = "chocolate", "Non-progressor" = "darkseagreen")
tp_levels <- c("Precursor", "Follow up")
theme_s <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())

# Sensitivity against median VAF, with the curve at the cohort's median depth
curve <- tibble(median_vaf = seq(0.02, 0.5, 0.005)) |>
  mutate(sensitivity = ppois(min_alt_reads - 1, median(sens$median_cov) * median_vaf,
                             lower.tail = FALSE))
p_curve <- ggplot(sens, aes(median_vaf, sensitivity)) +
  geom_line(data = curve, colour = "grey60") +
  geom_point(aes(colour = group), size = 1.5) +
  scale_colour_manual(values = group_colours) +
  labs(x = "Median VAF", y = "Sensitivity",
       title = sprintf("Curve at median depth %.0fx", median(sens$median_cov))) +
  theme_s + theme(legend.position = "bottom", legend.title = element_blank())

p_change <- ggplot(sens, aes(tmb, tmb_adjusted, colour = group)) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_point(size = 1.5) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = group_colours) +
  labs(x = "TMB (mut/Mb)", y = "Adjusted TMB (mut/Mb)") +
  theme_s + theme(legend.position = "none")

p_box <- ggplot(mutate(fig1a, precursor_or_follow_up = factor(precursor_or_follow_up, tp_levels),
                       measure = factor(measure, c("tmb", "tmb_adjusted"), c("TMB", "Adjusted TMB"))),
                aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, height = 0, size = 0.8) +
  geom_text(data = mutate(fig1a_p, precursor_or_follow_up = factor(precursor_or_follow_up, tp_levels),
                          measure = factor(measure, c("tmb", "tmb_adjusted"), c("TMB", "Adjusted TMB"))),
            aes(x = 1.5, y = 40, label = label), inherit.aes = FALSE, size = 3) +
  facet_grid(measure ~ precursor_or_follow_up) +
  scale_y_log10() +
  scale_fill_manual(values = group_colours) +
  labs(x = NULL, y = "mut/Mb") +
  theme_s + theme(legend.position = "none")

out <- (p_curve | p_change) / p_box + plot_layout(heights = c(1, 1.4))
ggsave("plots/tmb/tmb_sensitivity.pdf", out, width = 7, height = 8)
ggsave("plots/tmb/tmb_sensitivity.png", out, width = 7, height = 8, dpi = 200)
