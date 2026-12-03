#!/usr/bin/env Rscript
############################################################
# 16_geneset_features.R
#
# Network features of the clade-specific malignant signature genes
# (09_functional_similarity_degs/results/12_A7_specific_signature.tsv, 130 genes;
#  12_A9_specific_signature.tsv, 217 genes; and their union, 347 genes).
#
# Two questions per feature and gene set:
#   1. Does the feature differ between the real A7 and real A9 networks?
#      (test inside the real pair)
#   2. Is that difference specific to clade? The same statistic is computed on
#      every pseudo pair (65 vs 202 patients shuffled within FIGO stage x
#      histology, identical ARACNe recipe) and the real value is placed in that
#      null distribution.
#
# Per-gene features (value in the A7 network vs value in the A9 network, same gene):
#   degree, strength (sum of MI), betweenness (exact), harmonic closeness,
#   eigenvector, PageRank, local clustering, coreness,
#   within_set_degree      neighbours that belong to the same gene set,
#   distance_to_set        mean shortest path to the other genes of the set,
#   module_comembership    fraction of the other set genes in the gene's Louvain module.
#   Level 1: paired Wilcoxon signed-rank test over the set genes; the pair
#   statistic is its standardised z (positive = higher in A9). A gene absent from
#   a network has value 0 (distance_to_set: excluded).
# Set-level features:
#   neighbour_jaccard      per gene, Jaccard of its neighbours in A7 vs A9.
#                          Level 1: set genes vs every other gene (rank-sum z;
#                          negative = the set is rewired more than the rest).
#   set_module_ARI         agreement of the Louvain modules of the set genes
#                          between A7 and A9. Level 1: 1,000 random gene sets of
#                          the same size (genes present in both networks).
#   enriched_modules       Louvain modules enriched in the set (hypergeometric,
#                          BH q <= 0.05), per network; statistic = A9 - A7.
#                          Descriptive at level 1.
# Level 2: two-sided empirical P = (1 + #{|null - mean| >= |obs - mean|}) / (B + 1).
# BH correction across all feature x set tests, per network version and level.
#
# Matched (main, as 05_topology) and full networks. Parallel over pairs:
# run with  taskset -c 50-72  (ARACNe holds 0-49; node limit 75 processors).
# NCORES env var sets the number of workers (default 22).
############################################################
suppressPackageStartupMessages({ library(data.table); library(igraph); library(parallel) })

W     <- "/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full"
OUT   <- file.path(W, "results", "geneset"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SIGD  <- path.expand("~/CESC_Network/09_functional_similarity_degs/results")
OB    <- "real_samerule"
NC    <- as.integer(Sys.getenv("NCORES", "22"))
log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

GENES <- fread(file.path(W, "all_genes.txt"), header = FALSE)[[1]]
s7 <- intersect(fread(file.path(SIGD, "12_A7_specific_signature.tsv"))$gene, GENES)
s9 <- intersect(fread(file.path(SIGD, "12_A9_specific_signature.tsv"))$gene, GENES)
SETS <- list(A7_specific = s7, A9_specific = s9, combined_specific = union(s7, s9))
log_msg("gene sets: %s", paste(sprintf("%s %d", names(SETS), lengths(SETS)), collapse = ", "))

## ---- helpers, identical to 08_pair_metrics.R ----
read_el <- function(f) fread(f, sep = "\t", header = TRUE, select = 1:3, col.names = c("a", "b", "mi"))
mk_graph <- function(d) { d <- as.data.frame(d)[, 1:2]
  simplify(graph_from_data_frame(d, directed = FALSE, vertices = data.frame(name = sort(unique(c(d[[1]], d[[2]])))))) }
graph_topk   <- function(d, k) mk_graph(d[seq_len(k)])
giant_of     <- function(g) { cm <- components(g); induced_subgraph(g, which(cm$membership == which.max(cm$csize))) }
giant_nedges <- function(g) ecount(giant_of(g))
match_pair <- function(e7, e9) {
  el <- list(A7 = e7, A9 = e9); ne <- sapply(el, nrow)
  small <- names(which.min(ne)); large <- names(which.max(ne))
  g_small <- giant_of(graph_topk(el[[small]], nrow(el[[small]])))
  N <- ecount(g_small); k <- N
  repeat { e <- giant_nedges(graph_topk(el[[large]], k)); if (e >= N) break; k <- k + (N - e) }
  while (k > N && giant_nedges(graph_topk(el[[large]], k - 1)) >= N) k <- k - 1
  setNames(list(g_small, giant_of(graph_topk(el[[large]], k))), c(small, large))
}
ari <- function(x, y) {
  tab <- table(x, y); n <- sum(tab); if (n < 2) return(NA_real_)
  sij <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  expct <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  if (mx == expct) return(1); (sij - expct) / (mx - expct)
}
ekey <- function(a, b) paste(pmin(a, b), pmax(a, b))

## paired Wilcoxon signed-rank, normal approximation with tie correction; z > 0 = higher in A9
signed_rank_z <- function(x7, x9) {
  ok <- is.finite(x7) & is.finite(x9); d <- x9[ok] - x7[ok]; d <- d[d != 0]; n <- length(d)
  if (n < 5) return(NA_real_)
  r <- rank(abs(d)); tt <- table(r)
  v <- n * (n + 1) * (2 * n + 1) / 24 - sum(tt^3 - tt) / 48
  (sum(r[d > 0]) - n * (n + 1) / 4) / sqrt(v)
}
## rank-sum z, x vs y; z < 0 = x lower
rank_sum_z <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]; n1 <- length(x); n2 <- length(y)
  r <- rank(c(x, y)); tt <- table(r); N <- n1 + n2
  v <- n1 * n2 / 12 * ((N + 1) - sum(tt^3 - tt) / (N * (N - 1)))
  (sum(r[seq_len(n1)]) - n1 * (N + 1) / 2) / sqrt(v)
}

## ---- per-network node features (only what the gene sets need) ----
ALLSET <- unique(unlist(SETS))
net_features <- function(g, e) {
  nm <- V(g)$name; n <- vcount(g)
  k  <- { m <- as_edgelist(g); ekey(m[, 1], m[, 2]) }
  ke <- ekey(e$a, e$b); mi <- e$mi[match(k, ke)]
  set.seed(1); mem <- setNames(membership(cluster_louvain(g)), nm)
  sp <- intersect(ALLSET, nm)
  D  <- distances(g, v = sp)                         # set genes to every node
  Dh <- D; Dh[Dh == 0] <- NA
  list(
    names = nm,
    node = data.table(gene = nm,
      degree      = degree(g),
      strength    = strength(g, weights = mi),
      betweenness = betweenness(g, directed = FALSE),
      eigenvector = eigen_centrality(g)$vector,
      pagerank    = page_rank(g)$vector,
      clustering  = transitivity(g, "local", isolates = "zero"),
      coreness    = coreness(g)),
    harmonic = setNames(rowSums(1 / Dh, na.rm = TRUE) / (n - 1), sp),
    D = D, mem = mem,
    nbr = setNames(lapply(adjacent_vertices(g, V(g)), function(v) names(v)), nm))
}

## per-gene values for one set in one network (absent gene = 0; distance = NA)
gene_values <- function(F, S) {
  x <- F$node[match(S, gene)]; x[, gene := S]
  num <- setdiff(names(x), "gene"); for (j in num) set(x, which(is.na(x[[j]])), j, 0)
  x[, harmonic := { h <- F$harmonic[S]; h[is.na(h)] <- 0; h }]
  pres <- S[S %in% F$names]
  x[, within_set_degree := vapply(S, function(s) if (s %in% F$names) sum(F$nbr[[s]] %in% S) else 0, numeric(1))]
  x[, distance_to_set := vapply(S, function(s) {
    if (!s %in% pres) return(NA_real_); d <- F$D[s, setdiff(pres, s)]; d <- d[is.finite(d)]
    if (length(d)) mean(d) else NA_real_ }, numeric(1))]
  x[, module_comembership := vapply(S, function(s) {
    if (!s %in% pres || length(pres) < 2) return(0); mean(F$mem[setdiff(pres, s)] == F$mem[[s]]) }, numeric(1))]
  x
}

enriched_modules <- function(F, S) {
  pres <- intersect(S, F$names); N <- length(F$names); K <- length(pres)
  tab <- table(F$mem); hit <- table(factor(F$mem[pres], levels = names(tab)))
  p <- phyper(as.numeric(hit) - 1, K, N - K, as.numeric(tab), lower.tail = FALSE)
  sum(p.adjust(p, "BH") <= 0.05)
}

PAIRED <- c("degree", "strength", "betweenness", "harmonic", "eigenvector", "pagerank", "clustering",
            "coreness", "within_set_degree", "distance_to_set", "module_comembership")

pair_task <- function(id, ver) {
  f <- if (id == OB) file.path(W, "results", c("real_A7_samerule.txt", "real_A9_samerule.txt")) else
    file.path(W, "networks", paste0(id, c("_A7.txt", "_A9.txt")))
  e7 <- read_el(f[1]); e9 <- read_el(f[2])
  G  <- if (ver == "matched") match_pair(e7, e9) else list(A7 = mk_graph(e7), A9 = mk_graph(e9))
  F7 <- net_features(G$A7, e7); F9 <- net_features(G$A9, e9)
  both <- intersect(F7$names, F9$names)
  ## neighbour Jaccard for every gene present in either network
  allg <- union(F7$names, F9$names)
  nj <- vapply(allg, function(s) { a <- F7$nbr[[s]]; b <- F9$nbr[[s]]
    u <- length(union(a, b)); if (u == 0) NA_real_ else length(intersect(a, b)) / u }, numeric(1))
  rows <- list(); pg <- list()
  for (sn in names(SETS)) {
    S <- SETS[[sn]]; v7 <- gene_values(F7, S); v9 <- gene_values(F9, S)
    for (m in PAIRED) rows[[length(rows) + 1]] <- data.table(set = sn, feature = m, kind = "paired",
      median_A7 = median(v7[[m]], na.rm = TRUE), median_A9 = median(v9[[m]], na.rm = TRUE),
      mean_A7 = mean(v7[[m]], na.rm = TRUE), mean_A9 = mean(v9[[m]], na.rm = TRUE),
      stat = signed_rank_z(v7[[m]], v9[[m]]), p_level1 = NA_real_)
    ## neighbour conservation: set vs rest
    ins <- intersect(S, allg)
    z <- rank_sum_z(nj[ins], nj[setdiff(allg, S)])
    rows[[length(rows) + 1]] <- data.table(set = sn, feature = "neighbour_jaccard", kind = "set_vs_rest",
      median_A7 = median(nj[ins], na.rm = TRUE), median_A9 = median(nj[setdiff(allg, S)], na.rm = TRUE),
      mean_A7 = mean(nj[ins], na.rm = TRUE), mean_A9 = mean(nj[setdiff(allg, S)], na.rm = TRUE),
      stat = z, p_level1 = 2 * pnorm(-abs(z)))
    ## module agreement of the set genes, vs random gene sets of the same size (real pair only)
    sb <- intersect(S, both); a_obs <- ari(F7$mem[sb], F9$mem[sb]); p1 <- NA_real_
    if (id == OB) { set.seed(42)
      rnd <- replicate(1000, { r <- sample(both, length(sb)); ari(F7$mem[r], F9$mem[r]) })
      p1 <- (1 + sum(rnd <= a_obs)) / 1001 }
    rows[[length(rows) + 1]] <- data.table(set = sn, feature = "set_module_ARI", kind = "set_vs_random",
      median_A7 = NA_real_, median_A9 = NA_real_, mean_A7 = NA_real_, mean_A9 = NA_real_, stat = a_obs, p_level1 = p1)
    n7 <- enriched_modules(F7, S); n9 <- enriched_modules(F9, S)
    rows[[length(rows) + 1]] <- data.table(set = sn, feature = "enriched_modules", kind = "descriptive",
      median_A7 = n7, median_A9 = n9, mean_A7 = n7, mean_A9 = n9, stat = n9 - n7, p_level1 = NA_real_)
    if (id == OB) pg[[sn]] <- cbind(set = sn, merge(v7, v9, by = "gene", suffixes = c("_A7", "_A9"), sort = FALSE))
  }
  r <- cbind(pair = id, version = ver, rbindlist(rows))
  r[kind == "paired", p_level1 := 2 * pnorm(-abs(stat))]
  fwrite(r, file.path(OUT, sprintf("%s_%s.tsv", id, ver)), sep = "\t")
  if (id == OB) {
    P <- rbindlist(pg); P[, neighbour_jaccard := nj[gene]]
    fwrite(cbind(version = ver, P), file.path(OUT, sprintf("real_pergene_%s.tsv", ver)), sep = "\t")
  }
  sprintf("%s %s", id, ver)
}

## ---- run every finished pair not yet cached ----
ids <- c(OB, sprintf("p%03d", 1:100))
todo <- CJ(id = ids, ver = c("matched", "full"), sorted = FALSE)
todo <- todo[!file.exists(file.path(OUT, sprintf("%s_%s.tsv", id, ver)))]
todo <- todo[id == OB | (file.exists(file.path(W, "networks", paste0(id, "_A7.txt"))) &
                         file.exists(file.path(W, "networks", paste0(id, "_A9.txt"))))]
setorder(todo, -ver)   # matched first
if (Sys.getenv("TEST_ONLY") != "1" && nrow(todo)) {
  log_msg("%d tareas en %d procesos", nrow(todo), NC)
  done <- mclapply(seq_len(nrow(todo)), function(i) {
    t0 <- Sys.time(); x <- tryCatch(pair_task(todo$id[i], todo$ver[i]), error = function(e) paste("ERROR", todo$id[i], todo$ver[i], conditionMessage(e)))
    sprintf("%s (%.0f s)", x, as.numeric(difftime(Sys.time(), t0, units = "secs"))) },
    mc.cores = NC, mc.preschedule = FALSE)
  for (x in done) log_msg("%s", x)
}

## ---- test: level 1 (real pair) and level 2 (real vs pseudo pairs) ----
A <- rbindlist(lapply(list.files(OUT, "^(real_samerule|p[0-9]{3})_(matched|full)\\.tsv$", full.names = TRUE), fread))
res <- A[, {
  o <- .SD[pair == OB]; nul <- stat[pair != OB & is.finite(stat)]; B <- length(nul)
  if (!nrow(o) || B < 2) NULL else {
    mu <- mean(nul); s <- sd(nul)
    .(kind = o$kind, median_A7 = o$median_A7, median_A9 = o$median_A9, mean_A7 = o$mean_A7, mean_A9 = o$mean_A9,
      stat_real = o$stat, p_level1 = o$p_level1,
      null_mean = mu, null_sd = s, null_min = min(nul), null_max = max(nul), B = B,
      z_vs_null = if (s > 0) (o$stat - mu) / s else NA_real_,
      p_level2 = (1 + sum(abs(nul - mu) >= abs(o$stat - mu) - 1e-12)) / (B + 1), p_floor = 1 / (B + 1))
  }
}, by = .(version, set, feature)]
res[, q_level1 := p.adjust(p_level1, "BH"), by = version]
res[, q_level2 := p.adjust(p_level2, "BH"), by = version]
res[, changes_A7_vs_A9 := fifelse(is.na(p_level1), "n/a (descriptive)",
                         fifelse(q_level1 <= 0.05, "yes", fifelse(p_level1 <= 0.05, "nominal only", "no")))]
res[, clade_specific := fifelse(q_level2 <= 0.05, "yes", fifelse(p_level2 <= 0.05, "nominal only", "no"))]
res[, direction := fifelse(kind == "paired", fifelse(stat_real > 0, "higher in A9", "higher in A7"),
                   fifelse(kind == "set_vs_rest", fifelse(stat_real < 0, "set rewired more than other genes", "set rewired less than other genes"),
                   fifelse(kind == "descriptive", sprintf("A7 %d vs A9 %d modules", as.integer(median_A7), as.integer(median_A9)), "")))]
setorder(res, version, set, p_level2)
fwrite(res, file.path(W, "results", "geneset_feature_test.tsv"), sep = "\t")
log_msg("B = %s", paste(unique(res[, paste(version, B)]), collapse = ", "))
print(res[version == "matched", .(set, feature, A7 = signif(median_A7, 3), A9 = signif(median_A9, 3),
  stat = round(stat_real, 2), p1 = signif(p_level1, 2), q1 = signif(q_level1, 2), null = round(null_mean, 2),
  p2 = round(p_level2, 3), q2 = round(q_level2, 3), changes_A7_vs_A9, clade_specific)], nrows = 200)
