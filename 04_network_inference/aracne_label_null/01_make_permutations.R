#!/usr/bin/env Rscript
############################################################
# 01_make_permutations.R -- clade-label permutations for the full networks.
#
# Question: is the difference between the A7 network (65 patients) and the
# A9 network (202 patients) produced by the HPV clade, or would any split of
# the same 267 patients into groups of 65 and 202 give a difference as large?
#
# Each permutation relabels the 267 patients into pseudo-A7 (65) and
# pseudo-A9 (202). Labels are shuffled WITHIN strata of FIGO stage group x
# histological group (the two variables of 02_cohort_data/03_fisher_clinical_vs_clade.R),
# so every pseudo-A7 has exactly the stage and histology make-up of the real
# A7 group (and pseudo-A9 that of real A9). Stage/histology therefore cannot
# explain any observed-vs-permuted difference.
#
# Output (in $OUT): combined_A7_A9.tsv, membership/perm_###.tsv,
#                   permutation_balance.tsv, jobs.tsv
############################################################
suppressPackageStartupMessages({ library(data.table) })
REPO <- "/scratch/home/jruiz/CESC_Network"
OUT  <- "/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full"
NPERM <- 100L

A7 <- fread(file.path(REPO, "03_preprocessing/2_7_Full_counts_A7_annot.tsv"))
A9 <- fread(file.path(REPO, "03_preprocessing/2_8_Full_counts_A9_annot.tsv"))
stopifnot(identical(A7$Gene, A9$Gene), ncol(A7) == 66, ncol(A9) == 203)
X <- cbind(A7, A9[, -1]); fwrite(X, file.path(OUT, "combined_A7_A9.tsv"), sep = "\t")
samples <- names(X)[-1]; clade <- rep(c("A7", "A9"), c(65, 202))

meta <- as.data.table(readRDS(file.path(REPO, "02_cohort_data/1_Output_rds/2_2_CESC_TCGA_GTEx_metadata_clade.rds")))
meta <- meta[match(samples, sampleID)]
stopifnot(!anyNA(meta$sampleID), all(sub("_clade", "", meta$HPV_clade) == clade))
stratum <- paste(meta$Stage_group, meta$histological_group, sep = " | ")

seen <- character(0); b <- 0L; tries <- 0L; mem <- list()
while (b < NPERM) {
  tries <- tries + 1L; set.seed(20000L + tries)
  pseudo <- clade
  for (s in unique(stratum)) { i <- which(stratum == s); pseudo[i] <- clade[i][sample.int(length(i))] }
  key <- paste(pseudo, collapse = "")
  if (key %in% seen || all(pseudo == clade)) next
  seen <- c(seen, key); b <- b + 1L
  mem[[b]] <- data.table(perm = b, seed = 20000L + tries, sample = samples, real = clade, pseudo = pseudo,
                         stage = meta$Stage_group, histology = meta$histological_group)
  fwrite(mem[[b]][, .(sample, real, pseudo)], file.path(OUT, sprintf("membership/perm_%03d.tsv", b)), sep = "\t")
}
M <- rbindlist(mem)

# balance check: composition of every pseudo group equals the real group by construction
bal <- rbind(
  M[, .N, by = .(perm, group = pseudo, level = stage)][, var := "stage"],
  M[, .N, by = .(perm, group = pseudo, level = histology)][, var := "histology"],
  M[, .N, by = .(perm, group = pseudo, level = real)][, var := "real clade"])
fwrite(bal, file.path(OUT, "permutation_balance.tsv"), sep = "\t")
cat("pseudo-A7 composition (identical in all permutations for stage/histology):\n")
print(dcast(bal[group == "A7", .(N = paste(range(N), collapse = "-")), by = .(var, level)], var + level ~ ., value.var = "N"))

# jobs: pseudo-A9 (slow, n = 202) first, then pseudo-A7 -- longest jobs first
jobs <- rbind(
  M[, .(side = "A9", n = sum(pseudo == "A9"), cols = paste(c(1, which(pseudo == "A9") + 1), collapse = ",")), by = perm],
  M[, .(side = "A7", n = sum(pseudo == "A7"), cols = paste(c(1, which(pseudo == "A7") + 1), collapse = ",")), by = perm])
# which() runs over all 267 rows of each perm (sample order of combined_A7_A9.tsv); +1 skips the Gene column
jobs[, job := sprintf("p%03d_%s", perm, side)]
fwrite(jobs[, .(job, side, n, cols)], file.path(OUT, "jobs.tsv"), sep = "\t", col.names = FALSE)
cat("jobs:", nrow(jobs), "\n")
