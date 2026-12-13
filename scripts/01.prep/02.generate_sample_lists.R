library(readr)
library(dplyr)

# Read in metadata
meta <- read_tsv("metadata/final_metadata_qc_pass.tsv")

outdir <- "metadata/sample_lists"

get_samples <- function(metadata_df, filter_variable, filter_value,
                        filter_variable2 = NULL, filter_value2 = NULL) {
  filtered_df <- metadata_df |>
    filter({{ filter_variable }} == filter_value)

  if (!is.null(filter_value2)) {
    filtered_df <- filtered_df |>
      filter({{ filter_variable2 }} == filter_value2)
  }

  sample_list <- filtered_df |>
    select(sanger_dna_id, study_id, one_per_patient)

  return(sample_list)
}

# Write out the full sample list and the one sample per patient (ppat) subset
write_sample_lists <- function(sample_list, prefix) {
  write_tsv(
    sample_list |> select(sanger_dna_id, study_id),
    file.path(outdir, paste0(prefix, "_samples.tsv"))
  )

  write_tsv(
    sample_list |>
      filter(one_per_patient == "Yes") |>
      select(sanger_dna_id, study_id),
    file.path(outdir, paste0(prefix, "_samples_ppat.tsv"))
  )

  return(invisible(sample_list))
}

#### Sample lists by group ####
## Progressors ##
# All
progressors <- get_samples(meta, group, "Progressor") |>
  write_sample_lists("progressor")

# Precursors
progressor_precursors <- get_samples(
  meta, group, "Progressor",
  precursor_or_follow_up, "Precursor"
) |>
  write_sample_lists("progressor_precursor")

# Follow ups
progressor_follow_ups <- get_samples(
  meta, group, "Progressor",
  precursor_or_follow_up, "Follow up"
) |>
  write_sample_lists("progressor_follow_up")

## Non-progressors ##
# All
non_progressors <- get_samples(meta, group, "Non-progressor") |>
  write_sample_lists("non_progressor")

# Precursors
non_progressor_precursors <- get_samples(
  meta, group, "Non-progressor",
  precursor_or_follow_up, "Precursor"
) |>
  write_sample_lists("non_progressor_precursor")

# Follow ups
non_progressor_follow_ups <- get_samples(
  meta, group, "Non-progressor",
  precursor_or_follow_up, "Follow up"
) |>
  write_sample_lists("non_progressor_follow_up")

#### Sample lists by grade ####
low_grade <- get_samples(meta, grade_of_dysplasia, "Low grade") |>
  write_sample_lists("low_grade")

high_grade <- get_samples(meta, grade_of_dysplasia, "High grade") |>
  write_sample_lists("high_grade")

adenocarcinoma <- get_samples(meta, grade_of_dysplasia, "Adenocarcinoma") |>
  write_sample_lists("adenocarcinoma")

#### All samples, one per patient ####
all_ppat <- rbind(non_progressors, progressors) |>
  filter(one_per_patient == "Yes") |>
  select(sanger_dna_id, study_id)
write_tsv(all_ppat, file.path(outdir, "all_one_ppat.list"))

#### All patients, one sample per patient ####
# For analyses that assume independent samples (e.g. DISCOVER mutual
# exclusivity / co-occurrence). From the one-per-patient-per-timepoint set,
# keep the most advanced lesion per patient: the follow-up if there is one,
# otherwise the only sample (then highest grade, then sample ID as tie-breaks).
# Independent lesions from the same patient (patient_id suffix "x") count as
# the same patient.
grade_rank <- c("Low grade" = 1, "High grade" = 2, "Adenocarcinoma" = 3)

all_one_per_patient <- meta |>
  filter(one_per_patient == "Yes") |>
  mutate(patient = sub("x$", "", patient_id)) |>
  arrange(patient,
          desc(precursor_or_follow_up == "Follow up"),
          desc(grade_rank[grade_of_dysplasia]),
          sanger_dna_id) |>
  distinct(patient, .keep_all = TRUE) |>
  select(sanger_dna_id, study_id)
write_tsv(all_one_per_patient, file.path(outdir, "all_one_per_patient.list"))