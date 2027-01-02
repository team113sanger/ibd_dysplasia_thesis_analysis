# Are a patient's precursor and follow-up lesions clonally related?
#
# A pair is called related if it shares more mutations than any comparison
# between samples from different patients (the precursor of one against the
# follow-up of another). Pairs where either sample has fewer than 10 mutations
# are not assessable: too few mutations to show sharing either way.
#
# Pairs: one precursor and one follow-up lesion per patient, the patients with
# both timepoints in metadata.tsv. Mutations are matched on
# chromosome:position:ref:alt.
#
# Run after: call_driver_genes.R (results/tables/driver_genes.tsv), for the
# driver genes each pair shares.
#
# Inputs
#   data/variants/7100_3235-filtered_mutations_matched_allTum_keep.maf
#   metadata/metadata.tsv
#   results/tables/driver_genes.tsv
#
# Outputs
#   results/tables/clonal_relatedness.tsv  one row per pair: shared counts, the
#     related call and the shared drivers
#   results/tables/unrelated_sharing.tsv   the null: mutations shared by the
#     precursor of one patient and the follow-up of another
# Both are copied to ibd_manuscript_figures/data/variants/, where the clonality,
# paired and TP53 figures and the progressor table read them.

library(readr)
library(dplyr)
library(tidyr)

min_mutations <- 10   # per sample, below which a pair is not assessable

# ── Inputs ────────────────────────────────────────────────────────────────────

metadata <- read_tsv("metadata/metadata.tsv", show_col_types = FALSE)
stopifnot(nrow(metadata) == 72)

pairs <- metadata |>
  group_by(patient_id) |>
  filter(n_distinct(precursor_or_follow_up) == 2) |>
  ungroup() |>
  transmute(sanger_dna_id, group = recode(group, "Non-progressor" = "NP", "Progressor" = "P"),
            timepoint = precursor_or_follow_up, lesion = patient_id)
stopifnot(all(count(pairs, lesion)$n == 2))

drivers <- read_tsv("results/tables/driver_genes.tsv", show_col_types = FALSE) |>
  distinct(gene) |> pull(gene)

protein_altering <- c("Missense_Mutation", "Nonsense_Mutation", "Splice_Site", "Frame_Shift_Del",
                      "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation",
                      "Translation_Start_Site")

# The MAF holds every sequenced tumour; the joins below keep the paired samples
mutations <- read_tsv("data/variants/7100_3235-filtered_mutations_matched_allTum_keep.maf",
                      comment = "#", show_col_types = FALSE,
                      col_select = c(Tumor_Sample_Barcode, Hugo_Symbol, Chromosome, Start_Position,
                                     Reference_Allele, Tumor_Seq_Allele2, Variant_Classification)) |>
  filter(Tumor_Sample_Barcode %in% metadata$sanger_dna_id) |>
  transmute(sanger_dna_id = Tumor_Sample_Barcode, gene = Hugo_Symbol, Variant_Classification,
            key = paste(Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2, sep = ":")) |>
  distinct(sanger_dna_id, key, .keep_all = TRUE)

# ── Sharing within pairs ──────────────────────────────────────────────────────

pair_mut <- mutations |>
  inner_join(pairs, by = "sanger_dna_id") |>
  group_by(lesion, group, key, gene, Variant_Classification) |>
  summarise(where = case_when(n_distinct(timepoint) == 2 ~ "Shared",
                              first(timepoint) == "Precursor" ~ "Precursor only",
                              TRUE ~ "Follow-up only"),
            .groups = "drop")

sample_counts <- pair_mut |>
  group_by(lesion) |>
  summarise(n_precursor = sum(where != "Follow-up only"),
            n_follow_up = sum(where != "Precursor only"), .groups = "drop")

sharing <- pair_mut |>
  count(lesion, group, where) |>
  complete(nesting(lesion, group), where = c("Precursor only", "Shared", "Follow-up only"),
           fill = list(n = 0)) |>
  group_by(lesion) |>
  mutate(total = sum(n), prop = n / total, n_shared = n[where == "Shared"],
         frac_shared = n_shared / total) |>
  ungroup()

shared_drivers <- pair_mut |>
  filter(where == "Shared", gene %in% drivers, Variant_Classification %in% protein_altering) |>
  distinct(lesion, gene) |>
  mutate(gene = factor(gene, levels = drivers)) |>
  arrange(lesion, gene) |>
  group_by(lesion) |>
  summarise(driver_label = paste(gene, collapse = ", "), .groups = "drop")

# ── Unrelated comparisons (null) ──────────────────────────────────────────────

keys <- split(mutations$key, mutations$sanger_dna_id)
pre  <- filter(pairs, timepoint == "Precursor")
fol  <- filter(pairs, timepoint == "Follow up")
null_shared <- expand_grid(a = pre$sanger_dna_id, b = fol$sanger_dna_id) |>
  filter(pre$lesion[match(a, pre$sanger_dna_id)] != fol$lesion[match(b, fol$sanger_dna_id)]) |>
  mutate(n_shared = mapply(\(x, y) length(intersect(keys[[x]], keys[[y]])), a, b)) |>
  arrange(a, b)   # fixed order: the figure's beeswarm packs points in row order
null_max <- max(null_shared$n_shared)
cat("Unrelated comparisons:", nrow(null_shared), " max shared:", null_max, "\n")

pair_summary <- sharing |>
  distinct(lesion, group, total, n_shared, frac_shared) |>
  left_join(sample_counts, by = "lesion") |>
  mutate(assessable = pmin(n_precursor, n_follow_up) >= min_mutations,
         related    = if_else(assessable, n_shared > null_max, NA)) |>
  left_join(shared_drivers, by = "lesion")

related_tab <- table(pair_summary$group, pair_summary$related)
print(related_tab)
cat("Related, NP vs P (Fisher, assessable pairs):",
    signif(fisher.test(related_tab)$p.value, 2), "\n")

write_tsv(pair_summary, "results/tables/clonal_relatedness.tsv")
write_tsv(null_shared, "results/tables/unrelated_sharing.tsv")
