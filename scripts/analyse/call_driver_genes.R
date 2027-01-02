# Driver genes: dNdScv and OncodriveFML combined, per group and timepoint.
#
# A gene is a driver in a cohort if either
#   D  dNdScv global q (qglobal_cv) < 0.1, or
#   F  OncodriveFML q < 0.1 AND >= 3 mutated samples in that cohort (OncodriveFML
#      SAMPLES) AND COSMIC CGC v99 = Yes (OncoKB cancerGeneList.tsv).
# OncodriveFML alone calls many genes mutated in only two samples, most of them
# unlikely drivers; the sample floor and CGC requirement remove these.
#
# Cohorts: non-progressor / progressor x precursor / follow-up, one lesion per
# patient per timepoint (metadata.tsv, 72 samples).
#
# Inputs
#   data/variants/dndscv/dndscv_genes_<cohort>.tsv
#   data/variants/oncodrivefml/<cohort>_oncodrivefml.tsv.gz
#   data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf
#   metadata/metadata.tsv, metadata/rescources/cancerGeneList.tsv
#
# Outputs
#   results/tables/driver_genes.tsv  one row per gene x cohort, for the genes
#     called in at least one cohort. Copied to ibd_manuscript_figures/data/variants/,
#     where create_driver_table.R renders it as a supplementary table and the
#     figure scripts take their gene set from it.

library(readr)
library(dplyr)
library(tidyr)
library(purrr)

q_cut <- 0.1
min_fml_samples <- 3

cohorts <- tribble(
  ~cohort,        ~dndscv,        ~fml,                        ~group,           ~timepoint,
  "NP precursor", "non_prog_pre", "non_progressor_precursors", "Non-progressor", "Precursor",
  "NP follow-up", "non_prog_fol", "non_progressor_followup",   "Non-progressor", "Follow up",
  "P precursor",  "prog_pre",     "progressor_precursors",     "Progressor",     "Precursor",
  "P follow-up",  "prog_fol",     "progressor_followup",       "Progressor",     "Follow up"
)

cgc <- read_tsv("metadata/rescources/cancerGeneList.tsv", show_col_types = FALSE) |>
  filter(`COSMIC CGC (v99)` == "Yes") |>
  pull(`Hugo Symbol`)

# ── Tool results ──────────────────────────────────────────────────────────────

dndscv <- pmap(cohorts, function(cohort, dndscv, ...) {
  read_tsv(file.path("data/variants/dndscv", paste0("dndscv_genes_", dndscv, ".tsv")),
           show_col_types = FALSE) |>
    transmute(gene = gene_name, cohort, dndscv_q = qglobal_cv)
}) |> bind_rows()

fml <- pmap(cohorts, function(cohort, fml, ...) {
  read_tsv(file.path("data/variants/oncodrivefml", paste0(fml, "_oncodrivefml.tsv.gz")),
           show_col_types = FALSE) |>
    transmute(gene = sub("^[^-]+-", "", SYMBOL), cohort, fml_q = Q_VALUE, fml_samples = SAMPLES)
}) |> bind_rows()

# ── Mutated samples per cohort ────────────────────────────────────────────────

metadata <- read_tsv("metadata/metadata.tsv", show_col_types = FALSE) |>
  select(sample = sanger_dna_id, group, timepoint = precursor_or_follow_up) |>
  inner_join(select(cohorts, cohort, group, timepoint), by = c("group", "timepoint"))
stopifnot(nrow(metadata) == 72)

cohort_n <- count(metadata, cohort, name = "n_samples")

# The MAF holds every sequenced tumour; the join keeps the 72
mutated <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf",
                    show_col_types = FALSE) |>
  distinct(sample = Tumor_Sample_Barcode, gene = Hugo_Symbol) |>
  inner_join(metadata, by = "sample") |>
  count(gene, cohort, name = "n_mutated")

# ── Combine ───────────────────────────────────────────────────────────────────

combined <- full_join(dndscv, fml, by = c("gene", "cohort")) |>
  mutate(cgc        = gene %in% cgc,
         q_fml_raw  = coalesce(fml_q < q_cut, FALSE),
         sig_dndscv = coalesce(dndscv_q < q_cut, FALSE),
         # OncodriveFML counts only with the sample floor and CGC membership
         sig_fml    = q_fml_raw & coalesce(fml_samples >= min_fml_samples, FALSE) & cgc,
         driver     = sig_dndscv | sig_fml) |>
  group_by(gene) |>
  filter(any(sig_dndscv | q_fml_raw)) |>
  ungroup() |>
  left_join(mutated, by = c("gene", "cohort")) |>
  left_join(cohort_n, by = "cohort") |>
  mutate(n_mutated = coalesce(n_mutated, 0L),
         cohort    = factor(cohort, levels = cohorts$cohort)) |>
  arrange(gene, cohort)

# Gene order: cohorts called in, then dNdScv support, then mutated samples
shortlist_genes <- combined |>
  group_by(gene) |>
  summarise(any_dndscv = any(sig_dndscv), n_cohorts = sum(driver),
            total_mut = sum(n_mutated), .groups = "drop") |>
  filter(n_cohorts > 0) |>
  arrange(desc(n_cohorts), desc(any_dndscv), desc(total_mut))

shortlist <- combined |>
  filter(gene %in% shortlist_genes$gene) |>
  mutate(gene = factor(gene, levels = shortlist_genes$gene)) |>
  arrange(gene, cohort)

cat(n_distinct(shortlist$gene), "driver genes,", nrow(shortlist), "gene x cohort rows\n")
print(as.data.frame(count(filter(shortlist, driver), cohort, name = "drivers")), row.names = FALSE)

write_tsv(shortlist, "results/tables/driver_genes.tsv")
