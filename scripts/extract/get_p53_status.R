library(readr)
library(dplyr)

maf <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keepPA.maf")

# Restrict to the one-lesion-per-patient (ppat) samples used for all analyses
metadata <- read_tsv("metadata/final_metadata_qc_pass.tsv") |>
  filter(one_per_patient == "Yes")

tp53_maf <- maf |>
  filter(
    Hugo_Symbol == "TP53",
    Tumor_Sample_Barcode %in% metadata$sanger_dna_id
  )

p53_muts <- tp53_maf |>
  select(Tumor_Sample_Barcode, Main_consequence_VEP, Variant_Type, HGVSp_Short, VAF_tum) |>
  left_join(metadata |> select(sanger_dna_id, group, precursor_or_follow_up, grade_of_dysplasia), by = c("Tumor_Sample_Barcode" = "sanger_dna_id"))

write_tsv(p53_muts, "results/p53_mutations/p53_status.tsv")


maf_new <- tp53_maf |>
  select(
    Sample_ID = Tumor_Sample_Barcode, Chromosome, Start_Position, End_Position, HGVSp_Short,
    Reference_Allele, Variant_Allele = Tumor_Seq_Allele2, Hugo_Symbol
  ) |>
  arrange(Start_Position)

write_tsv(maf_new, "results/p53_mutations/p53_muts.txt")

# Progressor samples with no TP53 mutation (per sample)
no_p53_progressors <- metadata |>
  filter(
    group == "Progressor",
    !sanger_dna_id %in% tp53_maf$Tumor_Sample_Barcode
  ) |>
  select(sanger_dna_id, study_id, precursor_or_follow_up, grade_of_dysplasia)

write_tsv(no_p53_progressors, "results/p53_mutations/no_p53_progressors.tsv")
