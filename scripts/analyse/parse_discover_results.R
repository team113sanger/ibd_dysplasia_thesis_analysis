# DISCOVER pairwise mutual exclusivity and co-occurrence results, as a table.
#
# DISCOVER writes a plain-text log per cohort per gene-frequency threshold, not
# a parseable result file; this reads the significant pairs and the per-run
# summary out of those logs.
#
# min_samples is the gene-frequency threshold the run used (genes mutated in
# that many samples or more). The min2 runs include genes mutated twice, which
# on this cohort size leaves hundreds of genes and breaks the fit: see
# qc_pass below.
#
# Inputs
#   analysis/discover/release_v3/<cohort>/7100_discover_<cohort>_min<N>.txt
#     in the 3235 project, path set by DISCOVER_DIR
#
# Outputs
#   results/tables/discover_calls.tsv         the findings: significant pairs from
#     the runs that fitted, one row per cohort x test x pair, with the thresholds
#     the call holds at
#   results/tables/discover_interactions.tsv  every pair the logs list, the broken
#     min2 run included (qc_pass marks it)
#   results/tables/discover_runs.tsv          one row per cohort x threshold

library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(tibble)

DISCOVER_DIR <- file.path(
  "/lustre/scratch125/casm/teams/team113/projects/ibd_dysplasia",
  "7100_3235_IBD-associated_dysplasia/analysis/discover/release_v3")

logs <- list.files(DISCOVER_DIR, pattern = "^7100_discover_.*_min[0-9]+\\.txt$",
                   full.names = TRUE, recursive = TRUE)
stopifnot(length(logs) > 0)

# One section per test; each ends at the next "#####" heading or end of file
section <- function(lines, heading) {
  starts <- grep("^#####", lines)
  i <- grep(heading, lines, fixed = TRUE)
  if (length(i) == 0) return(character(0))
  after <- starts[starts > i[1]]
  lines[seq(i[1], if (length(after)) after[1] - 1 else length(lines))]
}

# "number of significant pairs at a maximum FDR of 0.2 : 1" -> 1
scrape_num <- function(lines, label) {
  hit <- grep(label, lines, fixed = TRUE, value = TRUE)
  if (length(hit) == 0) return(NA_real_)
  as.numeric(str_trim(str_extract(hit[1], "[-0-9.e+]+\\s*$")))
}

# The pair table is printed by print.data.frame: a row index, then
# gene1 gene2 p.value q.value. "<0 rows>" means nothing was significant.
scrape_pairs <- function(lines) {
  rows <- str_match(lines, "^\\s*[0-9]+\\s+([A-Za-z0-9._-]+)\\s+([A-Za-z0-9._-]+)\\s+([0-9.e+-]+)\\s+([0-9.e+-]+)\\s*$")
  rows <- rows[!is.na(rows[, 1]), , drop = FALSE]
  if (nrow(rows) == 0) return(tibble(gene1 = character(), gene2 = character(),
                                     p_value = numeric(), q_value = numeric()))
  tibble(gene1 = rows[, 2], gene2 = rows[, 3],
         p_value = as.numeric(rows[, 4]), q_value = as.numeric(rows[, 5]))
}

parse_log <- function(path) {
  lines <- read_lines(path)
  # basename -> cohort name and the run's gene-frequency threshold
  name  <- str_match(basename(path), "^7100_discover_(.*)_min([0-9]+)\\.txt$")
  me  <- section(lines, "MUTUAL EXCLUSIVITY")
  co  <- section(lines, "CO-OCCURRENCE")
  # the line reads: [1] "Genes: 42"  -- take the count, not the print index
  n_genes <- as.numeric(str_extract(grep("Genes:", lines, value = TRUE)[1],
                                    "(?<=Genes: )[0-9]+"))

  runs <- tibble(
    cohort = name[, 2], min_samples = as.integer(name[, 3]), n_genes = n_genes,
    test = c("Mutual exclusivity", "Co-occurrence"),
    n_pairs_tested = c(scrape_num(me, "number of pairs tested"),
                       scrape_num(co, "number of pairs tested")),
    prop_null = c(scrape_num(me, "proportion of true null hypotheses"),
                  scrape_num(co, "proportion of true null hypotheses")),
    n_significant = c(scrape_num(me, "number of significant pairs"),
                      scrape_num(co, "number of significant pairs")))

  pairs <- bind_rows(
    mutate(scrape_pairs(me), test = "Mutual exclusivity"),
    mutate(scrape_pairs(co), test = "Co-occurrence")) |>
    mutate(cohort = name[, 2], min_samples = as.integer(name[, 3]), .before = 1)

  list(runs = runs, pairs = pairs)
}

parsed <- map(logs, parse_log)
runs   <- bind_rows(map(parsed, "runs"))
pairs  <- bind_rows(map(parsed, "pairs"))

# A run that calls a fifth of its pairs significant while estimating that every
# null hypothesis is true has not fitted. Only the min2 runs do this.
runs <- runs |>
  mutate(qc_pass = !(prop_null >= 1 & n_significant > 0))

# n_significant is the count the log states; n_listed is how many rows it then
# prints. They differ in two runs: min2 co-occurrence, where print.data.frame
# stops at max.print, and one_per_patient min4, where the log states 2 and
# prints 1. Both counts are kept rather than one being trusted over the other.
runs <- runs |>
  left_join(count(pairs, cohort, min_samples, test, name = "n_listed"),
            by = c("cohort", "min_samples", "test")) |>
  mutate(n_listed = coalesce(n_listed, 0L),
         listing_complete = n_listed == n_significant)

cat("Runs parsed:", nrow(runs), " failing QC:", sum(!runs$qc_pass),
    " with an incomplete listing:", sum(!runs$listing_complete), "\n")
cat("\nRuns that did not fit (a fifth of pairs significant, yet every null true):\n")
print(as.data.frame(filter(runs, !qc_pass)), row.names = FALSE)
cat("\nRuns listing fewer pairs than they counted:\n")
print(as.data.frame(filter(runs, !listing_complete)), row.names = FALSE)

# Each row of DISCOVER's table is one unordered pair; order the names so the
# same pair reads the same way in every cohort.
pairs <- pairs |>
  mutate(a = pmin(gene1, gene2), b = pmax(gene1, gene2)) |>
  select(cohort, min_samples, test, gene1 = a, gene2 = b, p_value, q_value) |>
  left_join(select(runs, cohort, min_samples, test, qc_pass),
            by = c("cohort", "min_samples", "test")) |>
  # highest threshold first: the min2 runs are 25,000 of the rows and one of
  # them did not fit
  arrange(desc(min_samples), test, cohort, q_value)

cat("\nSignificant pairs in runs that passed QC:\n")
print(as.data.frame(filter(pairs, qc_pass)), row.names = FALSE)

# The findings on their own: DISCOVER's calls, from the runs that fitted. One
# row per pair. p and q are at min_samples 3, the threshold the figures use;
# called_at gives the thresholds the call holds at, and the q at each is in
# discover_interactions.tsv.
calls <- pairs |>
  filter(qc_pass) |>
  group_by(cohort, test, gene1, gene2) |>
  summarise(called_at = paste(range(min_samples), collapse = "-"),
            p_value   = unique(p_value),
            q_value   = q_value[min_samples == 3],
            .groups = "drop") |>
  arrange(q_value)
stopifnot(nrow(calls) > 0, !anyNA(calls$q_value))

cat("\nCalls:\n"); print(as.data.frame(calls), row.names = FALSE)

write_tsv(runs, "results/tables/discover_runs.tsv")
write_tsv(pairs, "results/tables/discover_interactions.tsv")
write_tsv(calls, "results/tables/discover_calls.tsv")
