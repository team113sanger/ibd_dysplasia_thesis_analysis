library(readr)
library(dplyr)
library(tidyverse)

# Read in data
tmb <- read_tsv("data/variants/mutations_per_Mb.tsv", col_names = c("sanger_dna_id", "tmb"))
samples <- read_tsv("metadata/sample_lists/all_one_ppat.list") |>
    pull(sanger_dna_id)
meta <- read_tsv("metadata/final_metadata_qc_pass.tsv") |>
    filter(sanger_dna_id %in% samples)

# Prep data
# Join TMB values onto the clinical metadata
plot_df <- meta |>
  inner_join(tmb, by = "sanger_dna_id") |>
  mutate(
    precursor_or_follow_up = factor(
      precursor_or_follow_up,
      levels = c("Precursor", "Follow up")
    )
  )

# Plot line plot
p <- plot_df |>
  ggplot(aes(x = precursor_or_follow_up, y = tmb, group = patient_id, colour = group)) +
  geom_line(alpha = 0.5) +
  geom_point(size = 2) +
  facet_wrap(~ group) +
  scale_colour_manual(values = c("Progressor" = "chocolate", "Non-progressor" = "darkseagreen")) +
  labs(
    x = NULL,
    y = "TMB(mut/Mb)",
    colour = "Group"
  ) +
  theme_classic()

p

ggsave("plots/tmb/tmb_changes.png", p, width = 6, height = 4, dpi = 300)