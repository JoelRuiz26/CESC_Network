#!/usr/bin/env Rscript
############################################################
# 11_figure_label_null_paper.R
#
# Publication figure for the patient-label permutation test (08_pair_metrics.R).
#
#   A  Effect relative to the null, all four metrics on one axis. Each metric
#      is put on a signed "divergence" z scale: (obs - null mean) / null sd,
#      sign flipped for the three similarities so that RIGHT always means
#      "A7 and A9 more different than random patient splits". Grey dots are
#      the pseudo pairs on that same scale; the diamond is the real pair.
#   B-G One panel per metric on its natural scale: stacked dots = pseudo pairs
#      (one dot per random 65/202 split, stratified by FIGO stage x histology),
#      line + diamond = real HPV-A7 vs HPV-A9 pair, with the two-sided empirical (distance to the centre)
#      P, z and the % difference from the null mean.
#
# Colour: the real pair is an A7-vs-A9 contrast, so it takes the purple the
# repo already uses for "both clades" (07_dependency: #5E3C99, the blend of
# #4E79A7 and #CB6A5C). Null in neutral grey. Clade colours themselves appear
# in the legend chips so the contrast reads at a glance.
#
# Args: [matched|full]  (default matched). Writes PDF (cairo) + 600 dpi PNG.
############################################################
options(bitmapType = "cairo")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

W   <- "/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full/results"
VER <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "matched"
OB  <- "real_samerule"          # same sort/dedup as the pseudo networks; original files give the same values
FONT <- if ("Times New Roman" %in% systemfonts::system_fonts()$family) "Times New Roman" else "DejaVu Serif"

COL_A7 <- "#4E79A7"; COL_A9 <- "#CB6A5C"; COL_OBS <- "#5E3C99"
COL_NULL <- "grey62"; COL_NULL_D <- "grey35"

D <- fread(file.path(W, "pair_metrics_all.tsv"))[version == VER]
T <- fread(file.path(W, "label_null_test.tsv"))[version == VER & observed_pair == OB]
B <- T$B[1]

## type: sim = similarity (lower = more different), dist = distance (higher = more different),
## diff = A7 - A9 difference (two-sided, no declared direction; |z| in panel A)
M <- data.table(
  metric = c("Jaccard", "ARI", "ARI_infomap", "Spearman", "Spearman_sig", "KS", "trans_diff", "assort_diff"),
  type   = c("sim", "sim", "sim", "sim", "sim", "dist", "diff", "diff"),
  short  = c("Edge overlap", "Module agreement (Louvain)", "Module agreement (Infomap)",
             "Hub concordance", "Hub concordance, malignant signature", "Degree-distribution distance",
             "Transitivity, A7 \u2212 A9", "Degree assortativity, A7 \u2212 A9"),
  xlab   = c("Edge Jaccard index", "Adjusted Rand index, Louvain", "Adjusted Rand index, Infomap",
             "Degree-sequence Spearman \u03c1", "Degree Spearman \u03c1, A7 \u222a A9 signature genes",
             "Kolmogorov\u2013Smirnov D", "Global transitivity, A7 \u2212 A9", "Degree assortativity r, A7 \u2212 A9"),
  tag    = c("B", "C", "D", "E", "F", "G", "H", "I"),
  a7col  = c(NA, NA, NA, NA, NA, NA, "transitivity_A7", "assort_A7"),
  a9col  = c(NA, NA, NA, NA, NA, NA, "transitivity_A9", "assort_A9"))
D <- D[!is.na(ARI_infomap) & !is.na(Spearman_sig) & !is.na(trans_diff)]

nul <- melt(D[!pair %like% "^real"], id.vars = "pair", measure.vars = M$metric, variable.name = "metric")
obs <- melt(D[pair == OB], id.vars = "pair", measure.vars = M$metric, variable.name = "metric")
nul[, metric := as.character(metric)]; obs[, metric := as.character(metric)]

fmtp <- function(p, fl) if (p <= fl + 1e-12) sprintf("≤ %.3f", fl) else sprintf("= %.2f", p)

thm <- theme_classic(base_family = FONT, base_size = 9) +
  theme(plot.title = element_text(size = 9.5, face = "bold", hjust = 0, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 7.6, colour = "grey30", margin = margin(b = 4)),
        plot.tag = element_text(size = 11, face = "bold", family = FONT),
        axis.text = element_text(size = 7.8, colour = "black"),
        axis.title = element_text(size = 8.4),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.position = "none", plot.margin = margin(5, 8, 3, 5))

## ---------- A: standardised divergence ----------
zt <- rbindlist(lapply(seq_len(nrow(M)), function(i) {
  m <- M[i]; v <- nul[metric == m$metric]$value; o <- obs[metric == m$metric]$value
  f <- switch(m$type, sim = function(z) -z, dist = function(z) z, diff = abs)
  rbind(data.table(metric = m$metric, kind = "null", z = f((v - mean(v)) / sd(v))),
        data.table(metric = m$metric, kind = "obs",  z = f((o - mean(v)) / sd(v))))
}))
zt[, lab := factor(M$short[match(metric, M$metric)], levels = rev(M$short))]
pl <- merge(zt[kind == "obs"], T[, .(metric, p_empirical, p_floor)], by = "metric")
pl[, ptxt := sprintf("P %s", mapply(fmtp, p_empirical, p_floor))]
## P label just outside the null cloud of its row, so it never sits on the grey dots
ext <- zt[, .(zhi = max(z), zlo = min(z)), by = metric]
pl <- merge(pl, ext, by = "metric")
pl[, `:=`(xt = ifelse(z >= 0, zhi + 0.25, zlo - 0.25), hj = ifelse(z >= 0, 0, 1))]
set.seed(7)
zmax <- ceiling(max(abs(zt$z)) + 0.5)
pA <- ggplot(zt[kind == "null"], aes(z, lab)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey96") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey55") +
  geom_jitter(height = 0.13, width = 0, size = 1.2, colour = COL_NULL, alpha = 0.9, stroke = 0) +
  geom_segment(data = pl, aes(x = 0, xend = z, y = lab, yend = lab), colour = COL_OBS, linewidth = 0.55) +
  geom_point(data = pl, shape = 23, size = 3.1, fill = COL_OBS, colour = "white", stroke = 0.4) +
  geom_text(data = pl, aes(x = xt, label = ptxt, hjust = hj), size = 2.6,
            family = FONT, colour = "grey15", fontface = "italic") +
  annotate("text", x = zmax, y = Inf, label = "A7 and A9 more different than chance →",
           hjust = 1, vjust = 1.3, size = 2.45, family = FONT, colour = "grey30") +
  annotate("text", x = -zmax, y = Inf, label = "← more similar than chance",
           hjust = 0, vjust = 1.3, size = 2.45, family = FONT, colour = "grey30") +
  scale_x_continuous(limits = c(-zmax, zmax), breaks = seq(-zmax, zmax, 2), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.95))) +
  coord_cartesian(clip = "off") +
  labs(tag = "A", title = "Real HPV-A7 vs HPV-A9 pair against random patient splits",
       x = "Signed z relative to the permutation null", y = NULL) + thm +
  theme(plot.margin = margin(5, 48, 3, 5))

## stacked dots with a fixed size: bin on x, stack on y (one dot = one pseudo pair)
stack_dots <- function(v, nb = 16) {
  br <- seq(min(v), max(v), length.out = nb + 1); b <- findInterval(v, br, rightmost.closed = TRUE)
  ctr <- (br[-1] + br[-length(br)]) / 2
  d <- data.table(x = ctr[b], b = b)[order(b)]; d[, y := seq_len(.N), by = b]; d
}

mk <- function(i) {
  m <- M[i]; v <- nul[metric == m$metric]$value; o <- obs[metric == m$metric]$value
  t <- T[metric == m$metric]
  rng <- range(c(v, o)); pad <- 0.08 * diff(rng)
  ## diamond and labels sit above the tallest stack, so they never cover the dots
  sd_ <- stack_dots(v); top <- max(sd_$y); ymax <- top + 6; yo <- top + 2; ym <- top + 4.2
  zs <- sub("-", "\u2212", sprintf("%.1f", t$z))
  if (m$type == "diff") {
    r7 <- D[pair == OB][[m$a7col]]; r9 <- D[pair == OB][[m$a9col]]
    sub <- sprintf("Two-sided (A7 = %.3f, A9 = %.3f)\nP %s,  z = %s,  null mean %s",
                   r7, r9, fmtp(t$p_empirical, t$p_floor), zs, sub("-", "\u2212", sprintf("%.3f", mean(v))))
  } else {
    dpct <- 100 * (o - mean(v)) / mean(v)
    sub <- sprintf("%s\nP %s,  z = %s,  %s%.0f%% vs null mean",
                   ifelse(m$type == "sim", "Lower = more different", "Higher = more different"),
                   fmtp(t$p_empirical, t$p_floor), zs, ifelse(dpct > 0, "+", "\u2212"), abs(dpct))
  }
  left <- o < mean(v)
  ggplot(sd_, aes(x, y)) +
    annotate("segment", x = mean(v), xend = mean(v), y = 0.3, yend = ym, linewidth = 0.3,
             linetype = "22", colour = "grey40") +
    annotate("text", x = mean(v), y = ym, label = "null mean", size = 2.3, family = FONT,
             colour = "grey35", vjust = -0.4) +
    geom_point(shape = 21, size = 1.9, fill = COL_NULL, colour = COL_NULL_D, stroke = 0.3) +
    annotate("segment", x = o, xend = o, y = 0.3, yend = yo, colour = COL_OBS, linewidth = 0.7) +
    annotate("point", x = o, y = yo, shape = 23, size = 3.1, fill = COL_OBS, colour = "white", stroke = 0.4) +
    annotate("text", x = o, y = yo, label = "  A7 vs A9  ", hjust = ifelse(left, 0, 1),
             size = 2.6, family = FONT, colour = COL_OBS, fontface = "bold") +
    scale_x_continuous(limits = c(rng[1] - pad, rng[2] + pad), breaks = scales::pretty_breaks(4)) +
    scale_y_continuous(limits = c(0, ymax), breaks = NULL, expand = c(0, 0)) +
    labs(tag = m$tag, title = m$short, subtitle = sub, x = m$xlab, y = NULL) +
    thm + theme(axis.line.y = element_blank())
}
pBE <- lapply(seq_len(nrow(M)), mk)

## ---------- legend strip ----------
leg <- ggplot() +
  annotate("point", x = 0.02, y = 0, size = 2, shape = 21, fill = COL_NULL, colour = COL_NULL_D, stroke = 0.3) +
  annotate("text", x = 0.035, y = 0, label = sprintf("Pseudo pair: random 65 / 202 split within FIGO stage × histology (B = %d)", B),
           hjust = 0, size = 2.6, family = FONT, colour = "grey15") +
  annotate("point", x = 0.64, y = 0, shape = 23, size = 2.9, fill = COL_OBS, colour = "white", stroke = 0.4) +
  annotate("text", x = 0.655, y = 0, label = "Real pair:", hjust = 0, size = 2.6, family = FONT, colour = "grey15") +
  annotate("label", x = 0.765, y = 0, label = "HPV-A7", fill = COL_A7, colour = "white", size = 2.5, hjust = 0,
           family = FONT, fontface = "bold", label.size = 0, label.padding = unit(0.14, "lines")) +
  annotate("text", x = 0.855, y = 0, label = "vs", size = 2.5, family = FONT, colour = "grey15") +
  annotate("label", x = 0.875, y = 0, label = "HPV-A9", fill = COL_A9, colour = "white", size = 2.5, hjust = 0,
           family = FONT, fontface = "bold", label.size = 0, label.padding = unit(0.14, "lines")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(-1, 1)) + theme_void()

cap <- sprintf(paste(
  "ARACNe-AP networks (100 bootstraps, P < 1e-8, DPI), %s.",
  "Null: the 267 tumours are split at random into 65 and 202 within FIGO stage × histology strata, so every pseudo pair has the size",
  "and clinical composition of the real pair and only clade identity is shuffled. Two-sided empirical P = (1 + #null pairs with |null − c| ≥ |observed − c|)",
  "/ (B + 1), c = mean of the B + 1 values; floor 1/(B + 1) = %.3f. z = (observed − null mean) / null SD; in A the sign is set so that positive means more",
  "different than chance (for the two A7 \u2212 A9 differences, |z|: distance from the null in either direction). F: degree Spearman restricted to the union of the A7 and A9 malignant signatures",
  "(%d genes; DEGs A7 vs A9 that are also deregulated against normal tissue). H, I: global transitivity and degree assortativity,",
  "A7 network minus A9 network."),
  ifelse(VER == "matched", "edge-matched as in the main analysis (giant component, equal edge count)", "full consolidated edge sets"),
  1 / (B + 1), D$n_sig[1])
cap <- paste(strwrap(cap, width = 140), collapse = "\n")
capg <- ggplot() + annotate("text", x = 0, y = 1, label = cap, hjust = 0, vjust = 1, size = 2.25,
                            family = FONT, colour = "grey30", lineheight = 1.15) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1)) + theme_void()

## panel A is wrapped so its long y labels do not push the B-E grid to the right
fig <- wrap_elements(full = pA) / leg / wrap_plots(pBE, ncol = 2) / capg +
  plot_layout(heights = c(1.3, 0.06, 3.4, 0.5))
f <- file.path(W, sprintf("Figure_label_permutation_%s_B%d", VER, B))
ggsave(paste0(f, ".pdf"), fig, width = 7.2, height = 13.6, device = cairo_pdf)
ggsave(paste0(f, ".png"), fig, width = 7.2, height = 13.6, dpi = 600, bg = "white")
cat(f, "\n")
