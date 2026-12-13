library(readr)
library(dplyr)

metadata <- read_tsv("metadata/final_metadata_qc_pass.tsv")

# One lesion per patient per timepoint (extra lesions flagged in 01.prepare_metadata.R)
# Matches ibd_manuscript_figures/metadata/sample_lists/sample_pairs.list
sample_pairs <- metadata |>
  filter(one_per_patient == "Yes") |>
  group_by(patient_id) |>
  filter(all(c("Precursor", "Follow up") %in% precursor_or_follow_up)) |>
  ungroup()

write_tsv(sample_pairs, "metadata/sample_pairs.tsv")

n_prog_pre <- sample_pairs |>
  filter(group == "Non-progressor",
        precursor_or_follow_up == "Precursor") |>
        pull(sanger_dna_id)
write_lines(n_prog_pre, "metadata/sample_pairs/n_prog_pre.tsv")


n_prog_fol <- sample_pairs |>
  filter(group == "Non-progressor",
        precursor_or_follow_up == "Follow up") |>
        pull(sanger_dna_id)
write_lines(n_prog_fol, "metadata/sample_pairs/n_prog_fol.tsv")

prog_pre <- sample_pairs |>
  filter(group == "Progressor",
        precursor_or_follow_up == "Precursor") |>
        pull(sanger_dna_id)
write_lines(prog_pre, "metadata/sample_pairs/prog_pre.tsv")


prog_fol <- sample_pairs |>
  filter(group == "Progressor",
        precursor_or_follow_up == "Follow up") |>
        pull(sanger_dna_id)
write_lines(prog_fol, "metadata/sample_pairs/prog_fol.tsv")
