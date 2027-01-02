# Build a 100 kb bin x sample copy-number matrix for the one-per-patient-per-timepoint samples
# States: 0 = no change, 1 = gain, 2 = loss, 3 = cn-LOH
# Output: results/copy_number/cnv_all_calls.txt (read by plot/copy_number/cn_heatmap_all.R, compare_tg.R and the manuscript Fig 3/5 scripts)

library(readr)
library(dplyr)
library(tibble)

# load in chromosome sizes
chrom_sizes <- read.table("metadata/rescources/GRCh38_chrom_sizes.csv", header = 0, stringsAsFactors = F, sep = ",")
chrom_sizes[, 3] <- cumsum(as.numeric(chrom_sizes[, 2]))
chrom_sizes$V1 <- gsub("^chr", "", chrom_sizes$V1)

samples <- read_tsv("metadata/sample_lists/all_one_ppat.list") |>
  pull(sanger_dna_id)

# Load in CN segments
segments <- read_tsv("data/copy_number/segments/all_segments.tsv")

loh_segments <- read_tsv("data/copy_number/segments/all_cn-loh_segments.tsv") |>
  mutate(CN = "cn-LOH")

# Create a sample list (vector) of unique sample IDs
sample_list <- intersect(samples, unique(segments$Sample))

segments <- segments |>
  rows_update(loh_segments, by = c("Sample", "chr", "startpos", "endpos")) |>
  filter(Sample %in% sample_list)

# Prep
bin_size <- 100000

# A bin belongs to the segment covering its midpoint. Bin k spans
# ((k-1)*bin_size, k*bin_size], midpoint (k-0.5)*bin_size. Segments tile the
# genome, so each bin gets exactly one segment and adjacent segments never
# overlap; taking every bin a segment touches would give each boundary to two
# segments, and the later state would overwrite the earlier.
#
# A segment that covers no bin midpoint gets no bin: 499 of the 3,085
# non-neutral autosomal segments, median 18 kb, 0.44% of the genome. Sub-bin
# events are not representable at this resolution, and inflating them to a
# whole bin is worse. No segment-size filter is applied beyond that.
bins_of <- function(start, end) {
  lo <- ceiling(start / bin_size + 0.5)
  hi <- floor(end / bin_size + 0.5)
  if (hi < lo) integer(0) else lo:hi
}

cnv_calls <- array(data = 0, dim = c((chrom_sizes[24, 3] / bin_size) + 1, length(sample_list)))
colnames(cnv_calls) <- unique(sample_list)

segments$startcumpos <- segments$startpos
segments$endcumpos <- segments$endpos

# Call segments
for (i in 1:nrow(segments)) {
  if (segments$chr[i] != "1") {
    segments$startcumpos[i] <- segments$startpos[i] + chrom_sizes$V3[which(chrom_sizes$V1 == segments$chr[i]) - 1]
    segments$endcumpos[i] <- segments$endpos[i] + chrom_sizes$V3[which(chrom_sizes$V1 == segments$chr[i]) - 1]
  }
}

for (i in 1:length(sample_list)) {
  # Initialize vectors for gains and losses
  gain_temp <- vector()
  loss_temp <- vector()
  loh_temp <- vector()

  # Filter the segments for the current sample
  sample_segments <- segments[segments$Sample == sample_list[i], ]

  # Loop through each row of the filtered sample segments
  for (j in 1:nrow(sample_segments)) {
    # Check the CN status for the current segment
    if (sample_segments$CN[j] == "gain") {
      # Add bins for gain
      gain_temp <- c(gain_temp, bins_of(sample_segments$startcumpos[j], sample_segments$endcumpos[j]))
    } else if (sample_segments$CN[j] == "loss") {
      # Add bins for loss
      loss_temp <- c(loss_temp, bins_of(sample_segments$startcumpos[j], sample_segments$endcumpos[j]))
    } else if (sample_segments$CN[j] == "cn-LOH") {
      loh_temp <- c(loh_temp, bins_of(sample_segments$startcumpos[j], sample_segments$endcumpos[j]))
    }
  }

  # Update the cnv_calls matrix for the current sample
  cnv_calls[unique(gain_temp), sample_list[i]] <- 1
  cnv_calls[unique(loss_temp), sample_list[i]] <- 2
  cnv_calls[unique(loh_temp), sample_list[i]] <- 3
}

cnv_calls_1 <- cnv_calls[1:28751, ]

# Write out cnv
cnv_calls_1_df <- as.data.frame(cnv_calls_1) |>
  rownames_to_column("bin")

write_tsv(cnv_calls_1_df, "results/copy_number/cnv_all_calls.txt")
