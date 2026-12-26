# Per sample and gene: mutation count and ASCAT copy-number status, for the
# genes in GENE_CHECK/genes_to_check_19genes.tsv.
#
# Inputs
#   data/copy_number/cn_LOH_check_19genes.tsv  output of
#     scripts/GISTIC_ASSESS/check_ASCAT_CN_status_qc.pl in the 3235 project:
#     one row per sample, gene and overlapping ASCAT segment. cn is the
#     segment's neutral/loss/gain call, renamed to cn-LOH/LOH-del/LOH-amp where
#     the minor copy number is 0.
#   data/copy_number/gene_spans_19genes.tsv  the gene list and GRCh38 spans
#     given to that script, from the Ensembl 113 GFF3.
#   data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf
#
# Output
#   results/tables/gene_alteration_status.tsv

library(readr)
library(dplyr)

samples <- read_tsv("metadata/sample_lists/all_one_ppat.list", show_col_types = FALSE) |>
  pull(sanger_dna_id)

meta <- read_tsv("metadata/final_metadata_qc_pass.tsv", show_col_types = FALSE) |>
  select(sample = sanger_dna_id, study_id, patient_id, group, precursor_or_follow_up, sex)

gene_spans <- read_tsv("data/copy_number/gene_spans_19genes.tsv", show_col_types = FALSE,
                       col_names = c("chr", "gene_start", "gene_end", "gene"))

cn_raw <- read_tsv("data/copy_number/cn_LOH_check_19genes.tsv", show_col_types = FALSE) |>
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
  left_join(mutations, by = c("sample", "gene")) |>
  left_join(select(cn, sample, gene, cn_status, loh, nMajor, nMinor, ploidy,
                   overlap, difficult_frac),
            by = c("sample", "gene")) |>
  mutate(n_mutations = coalesce(n_mutations, 0L),
         # Males carry one X, so nMinor == 0 there is the normal state and the
         # perl's LOH rename is spurious. Only a total loss is a real event.
         loh = if_else(chr == "X" & sex == "Male" & cn_status != "Homozygous deletion",
                       NA, loh)) |>
  arrange(sample, gene) |>
  select(sample, study_id, patient_id, group, precursor_or_follow_up, sex,
         gene, chr, gene_start, gene_end, n_mutations, cn_status, loh,
         nMajor, nMinor, ploidy, overlap, difficult_frac)

write_tsv(gene_status, "results/tables/gene_alteration_status.tsv")

cat("samples:", n_distinct(gene_status$sample),
    " genes:", n_distinct(gene_status$gene),
    " rows:", nrow(gene_status), "\n")
cat("no CN data:", sum(is.na(gene_status$cn_status)), "rows\n")
print(count(gene_status, cn_status))
