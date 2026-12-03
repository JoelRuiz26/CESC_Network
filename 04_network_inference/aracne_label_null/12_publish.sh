#!/bin/bash
# 12_publish.sh "<commit message>" [--no-compute]
# Recompute the label-null test on every finished pair, redraw the figure, copy
# the complete result tables into the repo and push ONLY the label-null files
# (anything else modified in the working tree is left alone).
# One core (70): ARACNe holds 0-69 and the node limit is 75 processors.
set -e
MSG=${1:-"data: label-null permutation results"}
W=/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full
REPO=$HOME/CESC_Network
HERE=$REPO/04_network_inference/aracne_label_null
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd $HERE
if [ "$2" != "--no-compute" ]; then
  nice -n 5 taskset -c 70 ./09_fix_sort.sh
  nice -n 5 taskset -c 70 Rscript 08_pair_metrics.R > $W/logs/pair_metrics_publish.out 2>&1
  for v in matched full; do nice -n 5 taskset -c 70 Rscript 11_figure_label_null_paper.R $v; done
  ## clade-specific gene sets: cores 50-72 (ARACNe is capped to 0-49 by 15_cap_cores.sh)
  NCORES=22 nice -n 5 taskset -c 50-72 Rscript 16_geneset_features.R > $W/logs/geneset_publish.out 2>&1
fi
NP=$(awk -F'\t' 'NR==2{print $10}' $W/results/label_null_test.tsv)
mkdir -p $REPO/tables $REPO/figures
## complete per-pair topology table (real + pseudo pairs, matched + full) and the test summary
PM=$W/results/pair_metrics_all.tsv; [ -s $PM ] || PM=$W/results/pair_metrics.tsv
tr '\t' ',' < $PM                           > $REPO/tables/label_null_pair_metrics.csv
tr '\t' ',' < $W/results/label_null_test.tsv > $REPO/tables/label_null_test.csv
tr '\t' ',' < $W/permutation_balance.tsv     > $REPO/tables/label_null_permutation_balance.csv
## clade-specific signature genes: two-level test and per-gene values in the real pair (16_geneset_features.R)
[ -s $W/results/geneset_feature_test.tsv ] && tr '\t' ',' < $W/results/geneset_feature_test.tsv > $REPO/tables/label_null_geneset_test.csv
cat $W/results/geneset/real_pergene_matched.tsv <(tail -n +2 $W/results/geneset/real_pergene_full.tsv) | tr '\t' ',' > $REPO/tables/label_null_geneset_real_pergene.csv
for v in matched full; do
  f=$(ls -t $W/results/Figure_label_permutation_${v}_B*.png 2>/dev/null | head -1)
  [ -n "$f" ] && cp "$f" $REPO/figures/Figure_label_permutation_null_${v}.png
done
cd $REPO
P="04_network_inference/aracne_label_null/01_make_permutations.R 04_network_inference/aracne_label_null/05_stop.sh
   04_network_inference/aracne_label_null/07_slots.sh 04_network_inference/aracne_label_null/08_pair_metrics.R
   04_network_inference/aracne_label_null/09_fix_sort.sh 04_network_inference/aracne_label_null/11_figure_label_null_paper.R
   04_network_inference/aracne_label_null/12_publish.sh 04_network_inference/aracne_label_null/15_cap_cores.sh
   04_network_inference/aracne_label_null/16_geneset_features.R
   tables/label_null_geneset_test.csv tables/label_null_geneset_real_pergene.csv
   tables/label_null_pair_metrics.csv tables/label_null_test.csv tables/label_null_permutation_balance.csv
   figures/Figure_label_permutation_null_matched.png figures/Figure_label_permutation_null_full.png"
P=$(for f in $P; do [ -e "$f" ] && echo $f; done)
git add -f -- $P
git diff --cached --quiet -- $P && { echo "nothing new to commit"; exit 0; }
git commit -q -m "$MSG ($NP pseudo pairs)" \
  -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_011RCSiuWsEFJvWDycYPaikT" -- $P
git pull -q --rebase --autostash origin main
git push -q origin main && echo "pushed: $MSG ($NP pseudo pairs) $(git rev-parse --short HEAD)"
