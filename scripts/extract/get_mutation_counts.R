library(readr)
library(dplyr)
library(tidyr)

# ── Read in data ──────────────────────────────────────────────────────────────

samples <- read_tsv("metadata/sample_lists/all_one_ppat.list") |> pull(sanger_dna_id)
meta <- read_tsv("metadata/final_metadata_qc_pass.tsv") |>
  select(sanger_dna_id, group, precursor_or_follow_up, grade_of_dysplasia) |>
  filter(sanger_dna_id %in% samples) |>
  mutate(group_status = paste(group, precursor_or_follow_up, sep = "_"))

maf   <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keep.maf")
mafPA <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf") |>
  left_join(meta, by = c(Tumor_Sample_Barcode = "sanger_dna_id"))

length(samples)
table(meta$grade_of_dysplasia)
table(meta$group_status)

# ── Total counts ──────────────────────────────────────────────────────────────

maf_split   <- maf   |> filter(Tumor_Sample_Barcode %in% samples)
mafPA_split <- mafPA |> filter(Tumor_Sample_Barcode %in% samples)

nrow(maf_split)
nrow(mafPA_split)

# ── Most frequently mutated genes (number of samples, all genes) ──────────────

top_genes_overall <- mafPA_split |>
  distinct(Tumor_Sample_Barcode, Hugo_Symbol) |>
  count(Hugo_Symbol, name = "n_samples", sort = TRUE)

head(top_genes_overall, 15)

# ── Gene counts by group_status (APC, KRAS, TP53, RNF43) ────────────────────

candidate_genes <- c("APC", "KRAS", "TP53", "RNF43")

all_gene_counts <- mafPA_split |>
  filter(Hugo_Symbol %in% candidate_genes) |>
  count(group_status, Hugo_Symbol) |>
  arrange(Hugo_Symbol, group_status)

all_gene_counts

distinct_gene_counts <- mafPA_split |>
  filter(Hugo_Symbol %in% candidate_genes) |>
  distinct(Tumor_Sample_Barcode, Hugo_Symbol, group_status) |>
  count(group_status, Hugo_Symbol) |>
  arrange(Hugo_Symbol, group_status)

distinct_gene_counts

# ── Gene counts by group_status (other genes named in the text) ──────────────

other_genes <- c("RBM10", "FAT4", "SMAD4", "LRP1B", "FBXW7", "KMT2D", "PIK3CA")

other_gene_counts <- mafPA_split |>
  filter(Hugo_Symbol %in% other_genes) |>
  distinct(Tumor_Sample_Barcode, Hugo_Symbol, group_status) |>
  count(group_status, Hugo_Symbol) |>
  arrange(Hugo_Symbol, group_status)

other_gene_counts

# Denominators for turning the above into percentages
n_per_group_status <- meta |> count(group_status)
n_per_group_status

# ── Gene counts by grade (APC, KRAS, TP53) ───────────────────────────────────
# Excludes non-progressor follow-up samples (all LGD), so the LGD count is not
# inflated by repeat non-progressor lesions.

mafPA_grade <- mafPA_split |>
  filter(!(precursor_or_follow_up == "Follow up" & group == "Non-progressor"))

n_per_grade <- meta |>
  filter(!(precursor_or_follow_up == "Follow up" & group == "Non-progressor")) |>
  count(grade_of_dysplasia)
n_per_grade

all_gene_counts_grade <- mafPA_grade |>
  filter(Hugo_Symbol %in% c("APC", "KRAS", "TP53")) |>
  count(grade_of_dysplasia, Hugo_Symbol) |>
  arrange(Hugo_Symbol, grade_of_dysplasia)

all_gene_counts_grade

distinct_gene_counts_grade <- mafPA_grade |>
  filter(Hugo_Symbol %in% c("APC", "KRAS", "TP53")) |>
  distinct(Tumor_Sample_Barcode, Hugo_Symbol, grade_of_dysplasia) |>
  count(grade_of_dysplasia, Hugo_Symbol) |>
  arrange(Hugo_Symbol, grade_of_dysplasia)

distinct_gene_counts_grade

# ── TP53: Fisher's exact test, Progressor vs Non-progressor per timepoint ────

tp53_fisher <- function(timepoint) {
  n_total <- meta |>
    filter(precursor_or_follow_up == timepoint) |>
    count(group, name = "n_total")

  n_mutated <- mafPA_split |>
    filter(Hugo_Symbol == "TP53", precursor_or_follow_up == timepoint) |>
    distinct(Tumor_Sample_Barcode, group) |>
    count(group, name = "n_mutated")

  tbl <- n_total |>
    left_join(n_mutated, by = "group") |>
    mutate(n_mutated = replace_na(n_mutated, 0))

  fisher_input <- matrix(
    c(tbl$n_mutated[tbl$group == "Progressor"],
      tbl$n_total[tbl$group == "Progressor"] - tbl$n_mutated[tbl$group == "Progressor"],
      tbl$n_mutated[tbl$group == "Non-progressor"],
      tbl$n_total[tbl$group == "Non-progressor"] - tbl$n_mutated[tbl$group == "Non-progressor"]),
    nrow = 2
  )

  list(counts = tbl, p_value = fisher.test(fisher_input)$p.value)
}

tp53_precursor <- tp53_fisher("Precursor")
tp53_followup  <- tp53_fisher("Follow up")

tp53_precursor$counts
tp53_precursor$p_value

tp53_followup$counts
tp53_followup$p_value
