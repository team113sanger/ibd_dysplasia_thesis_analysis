library(readr)
library(dplyr)

tmb <- read_tsv("data/variants/mutations_per_Mb.tsv", col_names = c("sample", "tmb")) |>
  left_join(read_tsv("metadata/final_metadata_qc_pass.tsv"), by = c("sample" = "sanger_dna_id")) |>
  filter(sample %in% (read_tsv("metadata/sample_lists/all_one_ppat.list") |> pull(sanger_dna_id)))

# Median TMB and range by dysplasia grade and progression group
median_tmb <- tmb |>
  filter(
    (grade_of_dysplasia == "Low grade" & group %in% c("Non-progressor", "Progressor")) |
    (grade_of_dysplasia %in% c("High grade", "Adenocarcinoma") & group == "Progressor")
  ) |>
  group_by(grade_of_dysplasia, group) |>
  summarise(
    n = n(),
    median_tmb = signif(median(tmb, na.rm = TRUE), 3),
    min_tmb = signif(min(tmb, na.rm = TRUE), 3),
    max_tmb = signif(max(tmb, na.rm = TRUE), 3),
    .groups = "drop"
  )

# Print results
median_tmb

median_tmb <- median_tmb |>
  mutate(range_tmb = paste0(min_tmb, "–", max_tmb))

median_tmb$range_tmb
