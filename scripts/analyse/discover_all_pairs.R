# DISCOVER p and q for every pair tested, not only the significant ones.
#
# The DISCOVER logs list only pairs with q < 0.2 (see parse_discover_results.R).
# This re-runs the same tests on the matrices those runs saved, with the same
# settings as run_discover_multi.R, and keeps every pair.
#
# Only the min3 runs: min3 is the threshold the figures use, and the min2 runs
# fail to fit (discover_runs.tsv, qc_pass).
#
# progressors_one_per_patient (the progressors in one_per_patient: their
# follow-up, or the precursor where a patient has only one sample) has its own
# DISCOVER run; its matrix is checked here against the one_per_patient matrix
# with the non-progressor columns removed. The progressors_per_patient run
# pools each patient's samples, which counts mutations from two lesions as
# co-occurring in one.
#
# Run with R 4.4.0 and the discover package (0.9.4) from the user library:
#   /software/isg/languages/R/4.4.0/exec/bin/Rscript --vanilla \
#     scripts/analyse/discover_all_pairs.R
#
# Inputs
#   analysis/discover/release_v3/<cohort>/<cohort>_discover_min3.matrix
#     in the 3235 project, path set by DISCOVER_DIR
#   results/tables/discover_interactions.tsv  to check the re-run against
#   metadata/metadata.tsv                     group, for progressors_one_per_patient
#
# Outputs
#   results/tables/discover_all_pairs.tsv  one row per cohort x test x pair

.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
suppressMessages({
  library(discover)
  library(readr)
  library(dplyr)
  library(purrr)
})

DISCOVER_DIR <- file.path(
  "/lustre/scratch125/casm/teams/team113/projects/ibd_dysplasia",
  "7100_3235_IBD-associated_dysplasia/analysis/discover/release_v3")
MIN_SAMPLES <- 3

cohorts <- list.dirs(DISCOVER_DIR, full.names = FALSE, recursive = FALSE)

read_matrix <- function(cohort) {
  path <- file.path(DISCOVER_DIR, cohort,
                    sprintf("%s_discover_min%d.matrix", cohort, MIN_SAMPLES))
  as.matrix(read.table(path, header = TRUE, sep = "\t", row.names = 1,
                       check.names = FALSE))
}

all_pairs <- function(m, cohort) {
  # Background from the full matrix, tests on genes in >= MIN_SAMPLES samples
  events <- discover.matrix(m)
  subs <- rowSums(m) >= MIN_SAMPLES
  tests <- c(less = "Mutual exclusivity", greater = "Co-occurrence")
  map_dfr(names(tests), function(alt) {
    test <- tests[[alt]]
    res <- pairwise.discover.test(events[subs, ], alternative = alt, fdr.method = "DBH")
    # Read the gene x gene p and q matrices directly: as.data.frame() keeps only
    # q < q.threshold, so it drops pairs with q = 1. Each pair is filled in one
    # triangle only.
    idx <- which(!is.na(res$p.values), arr.ind = TRUE)
    g   <- rownames(res$p.values)
    stopifnot(identical(g, rownames(res$q.values)),
              nrow(idx) == choose(sum(subs), 2))
    # Pairs are unordered; sort the names as discover_interactions.tsv does
    tibble(test = test, g1 = g[idx[, 1]], g2 = g[idx[, 2]],
           p_value = res$p.values[idx], q_value = res$q.values[idx]) |>
      transmute(test, gene1 = pmin(g1, g2), gene2 = pmax(g1, g2), p_value, q_value)
  }) |>
    mutate(cohort = cohort, min_samples = MIN_SAMPLES, n_samples = ncol(m), .before = 1)
}

matrices <- setNames(map(cohorts, read_matrix), cohorts)

# The progressors_one_per_patient run must be the one_per_patient matrix with
# the non-progressor columns removed (genes no progressor carries dropped),
# and its follow-ups the progressors_follow_ups samples with the same mutations
metadata <- read_tsv("metadata/metadata.tsv", show_col_types = FALSE)
opp <- matrices$one_per_patient
prog <- metadata$sanger_dna_id[metadata$group == "Progressor"]
m_p <- opp[, colnames(opp) %in% prog, drop = FALSE]
m_p <- m_p[rowSums(m_p) > 0, , drop = FALSE]
run_p <- matrices$progressors_one_per_patient
fu <- matrices$progressors_follow_ups
shared <- intersect(colnames(m_p), colnames(fu))
stopifnot(ncol(m_p) == 20, setequal(shared, colnames(fu)),
          identical(fu[rownames(fu)[rowSums(fu) > 0], shared],
                    m_p[rownames(fu)[rowSums(fu) > 0], shared]),
          identical(run_p[sort(rownames(run_p)), sort(colnames(run_p))],
                    m_p[sort(rownames(m_p)), sort(colnames(m_p))]))

pairs <- imap_dfr(matrices, all_pairs) |>
  arrange(cohort, test, q_value)

# The re-run must reproduce every significant min3 pair the logs listed
logged <- read_tsv("results/tables/discover_interactions.tsv", show_col_types = FALSE) |>
  filter(min_samples == MIN_SAMPLES)
check <- left_join(logged, pairs, by = c("cohort", "min_samples", "test", "gene1", "gene2"),
                   suffix = c("_log", "_rerun"))
stopifnot(!anyNA(check$q_value_rerun),
          all(abs(check$q_value_log - check$q_value_rerun) / check$q_value_log < 1e-3))
cat("Reproduced", nrow(check), "logged min3 pairs\n")

print(as.data.frame(count(pairs, cohort, test, n_samples, name = "n_pairs")), row.names = FALSE)

write_tsv(pairs, "results/tables/discover_all_pairs.tsv")
