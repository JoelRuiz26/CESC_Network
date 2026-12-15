#!/usr/bin/env Rscript
############################################################
# 18_modules_hallmark_pairs.R
#
# The module + Hallmark analysis of the real networks (06_modules), repeated
# unchanged on every pseudo pair of the patient-label permutation null.
# Nothing is tested here: it only builds and stores the same objects for every
# pair, so they can be explored and validated afterwards.
#
# Per pair (real, real_samerule, p001..p100), exactly as for the real networks:
#   05_topology/01_match_edge_counts.R  matched networks (giant component, equal
#        edge count); graphs built with graph_from_data_frame on the MI-sorted
#        edge list, so the vertex order is the one of the real pipeline
#   06_modules/01_louvain_modules.R     set.seed(123); cluster_louvain(A7);
#        cluster_louvain(A9) (one RNG stream, A7 first); keep modules >= 10
#        genes; name M1, M2, ... by decreasing size
#   06_modules/02_hallmark_enrichment.R clusterProfiler::enricher per module
#        (>= 5 genes), MSigDB H, universe 2_1_Universe_annotation_table.rds,
#        pvalueCutoff 0.05, qvalueCutoff 0.20, BH
#   06_modules/03_figure_3_modules_hallmark.R
#        J_gene = Jaccard of module gene sets, full A7 x A9 matrix (modules
#                 entered largest first);
#        kept   = modules with >= 1 enriched Hallmark (KEEP_TEXT_PAIRS = FALSE);
#        J_term = Jaccard of the enriched Hallmark sets, over the kept modules.
#
# Output per pair: results/modules_hallmark/<pair>/
#   modules_A7.tsv, modules_A9.tsv     gene, Community, Community_Name, Community_size
#   Hallmark7.tsv, Hallmark9.tsv       enricher rows, same columns as 5_2_3_Hallmark{7,9}_louv_max.tsv
#   J_gene_full.tsv                    full A7 x A9 gene Jaccard matrix (rows A7)
#   pairs_kept.tsv                     long table over kept x kept: A7, A9, J_gene, J_term
# and results/modules_hallmark_summary.tsv, one row per pair (descriptive counts).
# real (original files) is checked against the published 06_modules results.
############################################################
suppressPackageStartupMessages({ library(data.table); library(igraph); library(parallel)
  library(clusterProfiler); library(msigdbr) })

W    <- "/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full"
REAL <- path.expand("~/CESC_Network/04_network_inference")
OUT  <- file.path(W, "results", "modules_hallmark"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
P_CUT <- 0.05; Q_CUT <- 0.20; J_SHOW <- 0.1
NCORES <- as.integer(Sys.getenv("NCORES", "10"))
log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

t2g_f <- file.path(W, "results", "modprog_hallmark_t2g.tsv")        # MSigDB H saved once (2026.1)
if (!file.exists(t2g_f)) fwrite(unique(as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))[, .(gs_name, gene_symbol)]), t2g_f, sep = "\t")
T2G  <- as.data.frame(fread(t2g_f))
UNIV <- unique(readRDS(path.expand("~/CESC_Network/03_preprocessing/2_1_Universe_annotation_table.rds"))$hgnc_symbol)

## ---- 05_topology/01_match_edge_counts.R ----
read_el <- function(f) read.delim(f, header = TRUE, stringsAsFactors = FALSE)
graph_topk   <- function(d, k) igraph::simplify(igraph::graph_from_data_frame(d[seq_len(k), 1:2], directed = FALSE))
giant_of     <- function(g) { cm <- igraph::components(g); igraph::induced_subgraph(g, which(cm$membership == which.max(cm$csize))) }
giant_nedges <- function(g) igraph::ecount(giant_of(g))
match_pair <- function(el) {
  n_edges <- sapply(el, nrow); small <- names(which.min(n_edges)); large <- names(which.max(n_edges))
  g_small <- giant_of(graph_topk(el[[small]], nrow(el[[small]]))); N <- igraph::ecount(g_small); k <- N
  repeat { e <- giant_nedges(graph_topk(el[[large]], k)); if (e >= N) break; k <- k + (N - e) }
  while (k > N && giant_nedges(graph_topk(el[[large]], k - 1)) >= N) k <- k - 1
  setNames(list(g_small, giant_of(graph_topk(el[[large]], k))), c(small, large))
}
files_of <- function(id) {
  if (id == "real") c(A7 = file.path(REAL, "A7", "network_A7_AP_sort_unique.txt"), A9 = file.path(REAL, "A9", "network_A9_AP_sort_unique.txt"))
  else if (id == "real_samerule") c(A7 = file.path(W, "results", "real_A7_samerule.txt"), A9 = file.path(W, "results", "real_A9_samerule.txt"))
  else c(A7 = file.path(W, "networks", paste0(id, "_A7.txt")), A9 = file.path(W, "networks", paste0(id, "_A9.txt")))
}

## ---- 06_modules/01_louvain_modules.R (module table of one network) ----
modules_of <- function(g, l) {
  m <- data.table(gene = igraph::V(g)$name, Community = as.integer(igraph::membership(l)))
  m[, Community_size := .N, by = Community]; m <- m[Community_size >= 10]
  rk <- names(sort(table(m$Community), decreasing = TRUE))
  m[, Community_Name := paste0("M", match(as.character(Community), rk))][, .(gene, Community, Community_Name, Community_size)]
}

## ---- 06_modules/02_hallmark_enrichment.R ----
ora_of <- function(m, label) {
  rbindlist(lapply(sort(unique(m$Community)), function(cm) {
    genes <- m[Community == cm, gene]; if (length(genes) < 5) return(NULL)
    eg <- tryCatch(enricher(gene = genes, universe = UNIV, TERM2GENE = T2G,
                            pvalueCutoff = P_CUT, qvalueCutoff = Q_CUT, pAdjustMethod = "BH"), error = function(e) NULL)
    if (is.null(eg)) return(NULL); r <- as.data.table(as.data.frame(eg)); if (!nrow(r)) return(NULL)
    r <- r[order(p.adjust, -Count)]
    r[, `:=`(Community = cm, Community_Name = m[Community == cm, Community_Name][1],
             Community_size = length(genes), Network = label)]
  }), fill = TRUE)
}

jac <- function(a, b) { u <- length(union(a, b)); if (!u) NA_real_ else length(intersect(a, b)) / u }

run_pair <- function(id) {
  f <- files_of(id); if (!all(file.exists(f))) return(NULL)
  d <- file.path(OUT, id); dir.create(d, showWarnings = FALSE)
  if (!file.exists(file.path(d, "pairs_kept.tsv"))) {
    G <- match_pair(list(A7 = read_el(f[["A7"]]), A9 = read_el(f[["A9"]])))
    set.seed(123); l7 <- igraph::cluster_louvain(G$A7); l9 <- igraph::cluster_louvain(G$A9)   # one stream, A7 first
    m7 <- modules_of(G$A7, l7); m9 <- modules_of(G$A9, l9)
    h7 <- ora_of(m7, "A7"); h9 <- ora_of(m9, "A9")
    fwrite(m7, file.path(d, "modules_A7.tsv"), sep = "\t"); fwrite(m9, file.path(d, "modules_A9.tsv"), sep = "\t")
    fwrite(h7, file.path(d, "Hallmark7.tsv"), sep = "\t");  fwrite(h9, file.path(d, "Hallmark9.tsv"), sep = "\t")
    ## 03_figure_3: full gene Jaccard matrix, modules largest first
    s7 <- split(m7$gene, m7$Community_Name); s9 <- split(m9$gene, m9$Community_Name)
    s7 <- s7[order(lengths(s7), decreasing = TRUE)]; s9 <- s9[order(lengths(s9), decreasing = TRUE)]
    J <- outer(seq_along(s7), seq_along(s9), Vectorize(function(i, j) jac(s7[[i]], s9[[j]])))
    dimnames(J) <- list(names(s7), names(s9))
    fwrite(as.data.table(J, keep.rownames = "A7"), file.path(d, "J_gene_full.tsv"), sep = "\t")
    ## kept = modules with >= 1 enriched Hallmark; term Jaccard over kept x kept
    t7 <- if (nrow(h7)) split(h7$ID, h7$Community_Name) else list(); t9 <- if (nrow(h9)) split(h9$ID, h9$Community_Name) else list()
    k7 <- intersect(names(s7), names(t7)); k9 <- intersect(names(s9), names(t9))
    pk <- CJ(A7 = k7, A9 = k9, sorted = FALSE)
    if (nrow(pk)) pk[, `:=`(J_gene = J[cbind(A7, A9)], J_term = mapply(function(a, b) jac(t7[[a]], t9[[b]]), A7, A9))]
    else pk <- data.table(A7 = character(), A9 = character(), J_gene = numeric(), J_term = numeric())
    fwrite(pk, file.path(d, "pairs_kept.tsv"), sep = "\t")
  }
  ## descriptive summary, read back from disk
  m7 <- fread(file.path(d, "modules_A7.tsv")); m9 <- fread(file.path(d, "modules_A9.tsv"))
  h7 <- fread(file.path(d, "Hallmark7.tsv")); h9 <- fread(file.path(d, "Hallmark9.tsv"))
  J  <- as.matrix(fread(file.path(d, "J_gene_full.tsv")), rownames = "A7"); pk <- fread(file.path(d, "pairs_kept.tsv"))
  hs7 <- if (nrow(h7)) unique(h7$ID) else character(); hs9 <- if (nrow(h9)) unique(h9$ID) else character()
  data.table(pair = id, n_mod_A7 = uniqueN(m7$Community), n_mod_A9 = uniqueN(m9$Community),
             n_cells_full = length(J), n_cells_full_Jgene_gt0.1 = sum(J > J_SHOW),
             n_kept_A7 = uniqueN(pk$A7), n_kept_A9 = uniqueN(pk$A9), n_cells_kept = nrow(pk),
             n_cells_kept_Jgene_gt0.1 = sum(pk$J_gene > J_SHOW), n_cells_kept_Jterm_gt0.1 = sum(pk$J_term > J_SHOW, na.rm = TRUE),
             n_hallmark_A7 = length(hs7), n_hallmark_A9 = length(hs9), n_hallmark_shared = length(intersect(hs7, hs9)),
             spearman_Jgene_Jterm = if (nrow(pk) > 2) suppressWarnings(cor(pk$J_gene, pk$J_term, method = "spearman", use = "complete.obs")) else NA_real_)
}

ids <- c("real", "real_samerule", sprintf("p%03d", 1:100))
t0 <- Sys.time()
S <- rbindlist(mclapply(ids, function(id) { r <- run_pair(id); log_msg("%s listo", id); r }, mc.cores = NCORES, mc.preschedule = FALSE))
log_msg("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
fwrite(S, file.path(W, "results", "modules_hallmark_summary.tsv"), sep = "\t")

## ---- check: real (original files) against the published 06_modules results ----
pub7 <- readRDS(path.expand("~/CESC_Network/06_modules/results/5_1_1_Louvain_A7_graph_max.rds"))
pub9 <- readRDS(path.expand("~/CESC_Network/06_modules/results/5_1_1_Louvain_A9_graph_max.rds"))
r7 <- fread(file.path(OUT, "real", "modules_A7.tsv")); r9 <- fread(file.path(OUT, "real", "modules_A9.tsv"))
same <- function(r, p) { x <- setNames(r$Community_Name, r$gene); y <- setNames(igraph::V(p)$Community_name, igraph::V(p)$name)
  length(x) == length(y) && all(x[names(y)] == y) }
ph <- function(f) { x <- fread(f); unique(paste(x$Community_Name, x$ID)) }
hs <- function(net) { a <- ph(file.path(OUT, "real", sprintf("Hallmark%s.tsv", net)))
  b <- ph(path.expand(sprintf("~/CESC_Network/06_modules/results/5_2_3_Hallmark%s_louv_max.tsv", net)))
  sprintf("%d here, %d published, %d in both", length(a), length(b), length(intersect(a, b))) }
log_msg("check real vs published modules: A7 %s, A9 %s", same(r7, pub7), same(r9, pub9))
log_msg("check real vs published module-Hallmark enrichments: A7 %s | A9 %s", hs("7"), hs("9"))
print(S[pair %like% "^real"])
print(S[!pair %like% "^real", lapply(.SD, function(x) sprintf("%.2f [%.2f-%.2f]", mean(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE))), .SDcols = -"pair"])
