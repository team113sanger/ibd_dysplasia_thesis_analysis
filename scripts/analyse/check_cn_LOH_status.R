# Per sample and gene: mutation count and ASCAT copy-number status.
#
# Autosomal genes only. Males are hemizygous for chrX, so a minor copy number
# of 0 there is the constitutive state and not LOH.
#
# oncokb_role marks which genes the two-hit reading applies to: LOH at an
# oncogene is allelic imbalance, not a second hit.
#
# Inputs
#   data/copy_number/cn_LOH_check.tsv  output of
#     scripts/GISTIC_ASSESS/check_ASCAT_CN_status_qc.pl in the 3235 project:
#     one row per sample, gene and overlapping ASCAT segment. cn is the
#     segment's neutral/loss/gain call, renamed to cn-LOH/LOH-del/LOH-amp where
#     the minor copy number is 0.
#   data/copy_number/genes_to_check.tsv  the gene list and GRCh38 spans given
#     to that script, from the Ensembl 113 GFF3.
#   metadata/metadata.tsv  sample metadata (patient_id without the x suffix)
#   metadata/rescources/cancerGeneList.tsv  OncoKB, for oncokb_role
#   data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf
#
# Output
#   results/tables/cn_LOH_status.tsv            all 17 genes, for work here
#   results/tables/cn_LOH_status_figures.tsv    the 14 without the OncoKB
#     oncogenes, copied verbatim into ibd_manuscript_figures/data/copy_number/
#     as cn_LOH_status.tsv. Cut here rather than on copy, so the figures repo
#     never has to remember to apply it.

library(readr)
library(dplyr)

samples <- read_tsv("metadata/sample_lists/all_one_ppat.list", show_col_types = FALSE) |>
  pull(sanger_dna_id)

# metadata.tsv, not final_metadata_qc_pass.tsv: the latter keeps the "x" lesion
# suffix on patient_id for second independent lesions, which joins to nothing
meta <- read_tsv("metadata/metadata.tsv", show_col_types = FALSE) |>
  select(sample = sanger_dna_id, study_id, patient_id, group, precursor_or_follow_up)

gene_spans <- read_tsv("data/copy_number/genes_to_check.tsv", show_col_types = FALSE,
                       col_names = c("chr", "gene_start", "gene_end", "gene"))
stopifnot(!gene_spans$chr %in% c("X", "Y"))

onco_kb <- read_tsv("metadata/rescources/cancerGeneList.tsv", show_col_types = FALSE) |>
  transmute(gene = `Hugo Symbol`,
            oncokb_role = case_when(
              `Is Oncogene` == "Yes" & `Is Tumor Suppressor Gene` == "Yes" ~ "Oncogene/TSG",
              `Is Oncogene` == "Yes"                                       ~ "Oncogene",
              `Is Tumor Suppressor Gene` == "Yes"                          ~ "TSG",
              TRUE                                                         ~ "Neither"))

cn_raw <- read_tsv("data/copy_number/cn_LOH_check.tsv", show_col_types = FALSE) |>
  rename(nMajor = a, nMinor = b) |>
  filter(sample %in% samples)

# A segment breakpoint inside a gene gives two rows with different calls
# (overlap == "part"). Keep the most severe. Total copy number 0 is a
# homozygous deletion and outranks the LOH calls.
cn_severity <- c("Homozygous deletion", "LOH-del", "cn-LOH", "LOH-amp",
                 "loss", "gain", "neutral")

cn <- cn_raw |>
  mutate(cn_status = if_else(nMajor == 0 & nMinor == 0, "Homozygous deletion", cn),
         cn_status = factor(cn_status, levels = cn_severity)) |>
  group_by(sample, gene) |>
  slice_min(as.integer(cn_status), n = 1, with_ties = FALSE) |>
  ungroup() |>
  mutate(cn_status = as.character(cn_status),
         loh = cn_status %in% c("Homozygous deletion", "LOH-del", "cn-LOH", "LOH-amp"))

# Distinct variants, so two callers reporting one site do not count twice.
mutations <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf",
                      show_col_types = FALSE) |>
  filter(Tumor_Sample_Barcode %in% samples, Hugo_Symbol %in% unique(cn_raw$gene)) |>
  distinct(sample = Tumor_Sample_Barcode, gene = Hugo_Symbol,
           Chromosome, Start_Position, Tumor_Seq_Allele2) |>
  count(sample, gene, name = "n_mutations")

gene_status <- meta |>
  filter(sample %in% samples) |>
  cross_join(select(gene_spans, gene, chr, gene_start, gene_end)) |>
  left_join(onco_kb, by = "gene") |>
  left_join(mutations, by = c("sample", "gene")) |>
  left_join(select(cn, sample, gene, cn_status, loh, nMajor, nMinor, ploidy,
                   overlap, difficult_frac),
            by = c("sample", "gene")) |>
  mutate(n_mutations = coalesce(n_mutations, 0L)) |>
  arrange(sample, gene) |>
  select(sample, study_id, patient_id, group, precursor_or_follow_up,
         gene, oncokb_role, chr, gene_start, gene_end, n_mutations, cn_status, loh,
         nMajor, nMinor, ploidy, overlap, difficult_frac)

write_tsv(gene_status, "results/tables/cn_LOH_status.tsv")

# LOH at a gain-of-function gene is allelic imbalance, not a second hit
for_figures <- filter(gene_status, oncokb_role != "Oncogene")
stopifnot(setequal(setdiff(gene_status$gene, for_figures$gene),
                   c("KRAS", "PIK3CA", "GNAS")),
          !any(grepl("x$", for_figures$patient_id)))
write_tsv(for_figures, "results/tables/cn_LOH_status_figures.tsv")

cat("samples:", n_distinct(gene_status$sample),
    " genes:", n_distinct(gene_status$gene),
    " rows:", nrow(gene_status), "\n")
cat("no CN data:", sum(is.na(gene_status$cn_status)), "rows\n")
print(count(gene_status, cn_status))
