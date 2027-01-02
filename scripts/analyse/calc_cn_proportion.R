# Genome altered (CN burden) per sample: gain + loss segment length / total
# segment length, autosomes only.
#
# Same calculation as calc_cn_proportion.R in the 3235 project
# (7100_3235_IBD-associated_dysplasia/scripts/ASCAT/; also this repo's
# scripts/calc_cn_proportion.R, removed in 64def81), which used all chromosomes. chrX is left out to match the other CN measures (LOH, WGD,
# the CN bin matrix), which are autosomal.
#
# Input
#   data/copy_number/segments/all_segments.tsv  ASCAT segments; CN column =
#     gain / loss / neutral call per segment
#
# Output
#   data/copy_number/proportions/all_cn_props.tsv  Sample, gain_loss, neutral,
#     proportion

library(readr)
library(dplyr)

segments <- read_tsv("data/copy_number/segments/all_segments.tsv",
                     col_types = cols(chr = "c"), show_col_types = FALSE)

cn_props <- segments |>
  filter(chr %in% as.character(1:22)) |>
  group_by(Sample) |>
  summarise(gain_loss  = sum(Size[CN != "neutral"]),
            neutral    = sum(Size[CN == "neutral"]),
            proportion = gain_loss / (gain_loss + neutral),
            .groups = "drop")

write_tsv(cn_props, "data/copy_number/proportions/all_cn_props.tsv")
