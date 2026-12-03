#!/usr/bin/env Rscript
############################################################
# 08_pair_metrics.R
#
# Patient-label permutation test for the A7-vs-A9 ARACNe networks.
#
# Observed: the real pair (A7 network, 65 patients; A9 network, 202 patients).
# Null: pseudo pairs. 267 patients relabelled at random into 65 + 202 within
# Stage x histology strata (01_make_permutations.R), and each side rebuilt with
# the identical ARACNe-AP recipe (100 bootstraps, p 1E-8, DPI, consolidate,
# MI sort, dedup).
#
# Every pair, real or pseudo, gets the same treatment as 05_topology:
#   edge matching = giant component of the smaller network gives N; the larger
#   one adds top-MI edges until its giant component holds N edges
#   (01_match_edge_counts.R).
# Then the four metrics of the bootstrap panel (correlation_networks/04):
#   Jaccard  edge overlap                                   (similarity)
#   Spearman degree sequence over the fixed 15,282 genes,
#            zeros included                                 (similarity)
#   ARI      Louvain partitions on the shared nodes, mean of
#            10 runs, nodes in alphabetical order           (similarity)
#   ARI_infomap  same with Infomap (map equation), mean of 3 runs (similarity)
# Per network it also reports modularity Q and number of modules for both methods.
#   Spearman_sig  degree Spearman restricted to the A7 + A9 malignant signature genes
#            (union of 09_functional_similarity_degs/results/12_A{7,9}_malignant_signature.tsv,
#            578 genes), zeros included; also each signature alone   (similarity)
#   KS D     between the two degree vectors, same universe  (distance)
# They are also computed on the full, unmatched networks as a sensitivity check.
#
# One-sided empirical p, in the direction of "more different than chance":
#   similarity: p = (1 + #{null <= obs}) / (B + 1)
#   distance:   p = (1 + #{null >= obs}) / (B + 1)
# z = (obs - mean(null)) / sd(null).
#
# The real pair is tested twice: the original pipeline files ("real") and the
# same files rebuilt with the exact sort/dedup steps of the pseudo networks
# ("real_samerule", see 09_fix_sort.sh). Run 09_fix_sort.sh before this script.
#
# Only pairs whose two networks are both finished are used, so it can run while
# the networks are still being built. Single process: the node limit is 75
# processors and ARACNe already holds 70.
############################################################
suppressPackageStartupMessages({ library(data.table); library(igraph) })

W    <- "/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full"
REAL <- path.expand("~/CESC_Network/04_network_inference")
OUT  <- file.path(W, "results"); dir.create(OUT, showWarnings = FALSE)
log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

NLOUV <- 10L
NINFO <- 3L   # Infomap ~17 s per network on one core, so 3 runs instead of 10
GENES <- fread(file.path(W, "all_genes.txt"), header = FALSE)[[1]]
NG <- length(GENES)

## malignant signatures (DEGs A7 vs A9 that are also tumour vs normal)
SIGD  <- path.expand("~/CESC_Network/09_functional_similarity_degs/results")
SIG7  <- unique(fread(file.path(SIGD, "12_A7_malignant_signature.tsv"))$gene)
SIG9  <- unique(fread(file.path(SIGD, "12_A9_malignant_signature.tsv"))$gene)
SIGU  <- intersect(union(SIG7, SIG9), GENES); SIG7 <- intersect(SIG7, GENES); SIG9 <- intersect(SIG9, GENES)

read_el <- function(f) fread(f, sep = "\t", header = TRUE, select = 1:3, col.names = c("a", "b", "mi"))

## vertices in alphabetical order, so Louvain does not depend on the edge order of the file
mk_graph     <- function(d) { d <- as.data.frame(d)[, 1:2]
  simplify(graph_from_data_frame(d, directed = FALSE, vertices = data.frame(name = sort(unique(c(d[[1]], d[[2]])))))) }
graph_topk   <- function(d, k) mk_graph(d[seq_len(k)])
giant_of     <- function(g) { cm <- components(g); induced_subgraph(g, which(cm$membership == which.max(cm$csize))) }
giant_nedges <- function(g) ecount(giant_of(g))

## same algorithm as 05_topology/01_match_edge_counts.R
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
  tab <- table(x, y); n <- sum(tab)
  sij <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  expct <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  if (mx == expct) return(1); (sij - expct) / (mx - expct)
}

metrics <- function(g7, g9) {
  ek <- function(g) { m <- as_edgelist(g); paste(pmin(m[, 1], m[, 2]), pmax(m[, 1], m[, 2])) }
  k7 <- ek(g7); k9 <- ek(g9)
  deg <- function(g) { d <- setNames(integer(NG), GENES); dd <- degree(g); d[names(dd)] <- dd; d }
  d7 <- deg(g7); d9 <- deg(g9)
  ## Louvain is stochastic: ARI = mean over NLOUV runs (same seed for both networks in each run)
  cm <- intersect(V(g7)$name, V(g9)$name)
  arv <- vapply(seq_len(NLOUV), function(s) {
    set.seed(s); m7 <- membership(cluster_louvain(g7)); names(m7) <- V(g7)$name
    set.seed(s); m9 <- membership(cluster_louvain(g9)); names(m9) <- V(g9)$name
    ari(m7[cm], m9[cm]) }, numeric(1))
  data.table(nodes_A7 = vcount(g7), nodes_A9 = vcount(g9), edges_A7 = ecount(g7), edges_A9 = ecount(g9),
             Jaccard  = length(intersect(k7, k9)) / length(union(k7, k9)),
             Spearman = cor(d7, d9, method = "spearman"),
             ARI      = mean(arv), ARI_sd = sd(arv),
             KS       = unname(suppressWarnings(ks.test(d7, d9)$statistic)))
}

## Infomap (map equation) partitions + per-network modularity, kept in a second cache so the
## Louvain/edge/degree metrics already computed are not redone.
## ARI_infomap = mean over NINFO runs (same seed for both networks); modularity Q and number of
## modules are reported for both methods from the seed-1 run.
infomap_metrics <- function(g7, g9) {
  cm <- intersect(V(g7)$name, V(g9)$name)
  runs <- lapply(seq_len(NINFO), function(s) {
    set.seed(s); c7 <- cluster_infomap(g7, nb.trials = 1)
    set.seed(s); c9 <- cluster_infomap(g9, nb.trials = 1)
    m7 <- membership(c7); names(m7) <- V(g7)$name; m9 <- membership(c9); names(m9) <- V(g9)$name
    list(ari = ari(m7[cm], m9[cm]), c7 = c7, c9 = c9) })
  arv <- sapply(runs, `[[`, "ari")
  set.seed(1); l7 <- cluster_louvain(g7); set.seed(1); l9 <- cluster_louvain(g9)
  i7 <- runs[[1]]$c7; i9 <- runs[[1]]$c9
  data.table(ARI_infomap = mean(arv), ARI_infomap_sd = sd(arv),
             Q_louvain_A7 = modularity(l7), Q_louvain_A9 = modularity(l9),
             nmod_louvain_A7 = length(sizes(l7)), nmod_louvain_A9 = length(sizes(l9)),
             Q_infomap_A7 = modularity(g7, membership(i7)), Q_infomap_A9 = modularity(g9, membership(i9)),
             nmod_infomap_A7 = length(sizes(i7)), nmod_infomap_A9 = length(sizes(i9)))
}

## degree Spearman on the signature genes only (degree 0 if the gene is not in the network)
sig_metrics <- function(g7, g9) {
  deg <- function(g, s) { d <- setNames(integer(length(s)), s); dd <- degree(g); k <- intersect(names(dd), s); d[k] <- dd[k]; d }
  sp <- function(s) cor(deg(g7, s), deg(g9, s), method = "spearman")
  data.table(Spearman_sig = sp(SIGU), Spearman_sigA7 = sp(SIG7), Spearman_sigA9 = sp(SIG9), n_sig = length(SIGU))
}

pair_graphs <- function(f7, f9) {
  e7 <- read_el(f7); e9 <- read_el(f9)
  list(matched = match_pair(e7, e9), full = list(A7 = mk_graph(e7), A9 = mk_graph(e9)))
}

## ---- pairs: real + every finished pseudo pair (cached) ----
cache_f <- file.path(OUT, "pair_metrics.tsv")
info_f  <- file.path(OUT, "pair_infomap.tsv")
sig_f   <- file.path(OUT, "pair_signature.tsv")
done  <- if (file.exists(cache_f)) fread(cache_f)$pair else character()
donei <- if (file.exists(info_f))  fread(info_f)$pair  else character()
dones <- if (file.exists(sig_f))   fread(sig_f)$pair   else character()
for (id in c("real", "real_samerule", sprintf("p%03d", 1:100))) {
  need_m <- !id %in% done; need_i <- !id %in% donei; need_s <- !id %in% dones
  if (!need_m && !need_i && !need_s) next
  if (id == "real") {
    f7 <- file.path(REAL, "A7", "network_A7_AP_sort_unique.txt")
    f9 <- file.path(REAL, "A9", "network_A9_AP_sort_unique.txt")
  } else if (id == "real_samerule") {   # same sort/dedup steps as the pseudo networks (09_fix_sort.sh)
    f7 <- file.path(OUT, "real_A7_samerule.txt"); f9 <- file.path(OUT, "real_A9_samerule.txt")
  } else {
    f7 <- file.path(W, "networks", paste0(id, "_A7.txt")); f9 <- file.path(W, "networks", paste0(id, "_A9.txt"))
    if (!file.exists(f7) || !file.exists(f9)) next
  }
  t0 <- Sys.time(); G <- pair_graphs(f7, f9)
  if (need_m) {
    r <- rbind(cbind(pair = id, version = "matched", metrics(G$matched$A7, G$matched$A9)),
               cbind(pair = id, version = "full",    metrics(G$full$A7, G$full$A9)))
    fwrite(r, cache_f, sep = "\t", append = file.exists(cache_f))
  }
  if (need_i) {
    r <- rbind(cbind(pair = id, version = "matched", infomap_metrics(G$matched$A7, G$matched$A9)),
               cbind(pair = id, version = "full",    infomap_metrics(G$full$A7, G$full$A9)))
    fwrite(r, info_f, sep = "\t", append = file.exists(info_f))
  }
  if (need_s) {
    r <- rbind(cbind(pair = id, version = "matched", sig_metrics(G$matched$A7, G$matched$A9)),
               cbind(pair = id, version = "full",    sig_metrics(G$full$A7, G$full$A9)))
    fwrite(r, sig_f, sep = "\t", append = file.exists(sig_f))
  }
  log_msg("%s listo (%.0f s)", id, as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

## ---- test ----
D <- merge(fread(cache_f), fread(info_f), by = c("pair", "version"), all.x = TRUE)
D <- merge(D, fread(sig_f), by = c("pair", "version"), all.x = TRUE)
fwrite(D, file.path(OUT, "pair_metrics_all.tsv"), sep = "\t")   # complete per-pair topology table
D <- D[!is.na(ARI_infomap) & !is.na(Spearman_sig)]                                     # test only on pairs with every metric
if (D[!pair %like% "^real", uniqueN(pair)] < 2) { log_msg("menos de 2 pares falsos listos; sin prueba todavía"); quit(save = "no") }
dirn <- c(Jaccard = "sim", Spearman = "sim", ARI = "sim", ARI_infomap = "sim", KS = "dist",
          Spearman_sig = "sim", Spearman_sigA7 = "sim", Spearman_sigA9 = "sim")
res <- rbindlist(lapply(c("real", "real_samerule"), function(ob) rbindlist(lapply(c("matched", "full"), function(v) rbindlist(lapply(names(dirn), function(m) {
  obs <- D[pair == ob & version == v][[m]]
  nul <- D[!pair %like% "^real" & version == v][[m]]
  B <- length(nul)
  p <- if (dirn[[m]] == "sim") (1 + sum(nul <= obs)) / (B + 1) else (1 + sum(nul >= obs)) / (B + 1)
  data.table(observed_pair = ob, version = v, metric = m, direction = ifelse(dirn[[m]] == "sim", "lower = more different", "higher = more different"),
             observed = obs, null_mean = mean(nul), null_sd = sd(nul), null_min = min(nul), null_max = max(nul),
             B = B, z = (obs - mean(nul)) / sd(nul), p_empirical = p, p_floor = 1 / (B + 1))
}))))))
fwrite(res, file.path(OUT, "label_null_test.tsv"), sep = "\t")
print(res, digits = 4)
