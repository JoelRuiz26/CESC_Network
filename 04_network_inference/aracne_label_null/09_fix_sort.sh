#!/bin/bash
# 09_fix_sort.sh -- re-sort the finished label-null networks by MI (descending).
#
# Why: 07_slots.sh ran `sort -g` under the server locale (es_ES, decimal comma),
# so "2.79" was read as 2. Networks came out ordered by the integer part of MI
# and then by gene name, not by MI. The edge SET is correct; only the order is
# wrong, and the A-B / B-A dedup kept whichever copy sorted first instead of the
# higher-MI copy (the two copies differ by 0.47% on average, max 11%, measured
# on the real A9 raw network).
#
# Fix: re-sort under LC_ALL=C (idempotent; files already in order are skipped).
# The real A7/A9 networks are rebuilt from their raw consolidated files with the
# exact same steps (es_ES sort + dedup, then C re-sort), so real and pseudo
# networks get identical treatment: results/real_{A7,A9}_samerule.txt.
W=/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full
REAL=$HOME/CESC_Network/04_network_inference
export LC_ALL=C
resort () {   # $1 in, $2 out
  { head -1 "$1"; tail -n +2 "$1" | sort -s -t$'\t' -k3,3gr; } > "$2.tmp" && mv "$2.tmp" "$2"
}
sorted () { tail -n +2 "$1" | awk -F'\t' 'NR>1 && $3>p{exit 1} {p=$3}'; }
n=0
for f in $W/networks/*.txt; do
  sorted "$f" || { resort "$f" "$f"; n=$((n+1)); }
done
echo "re-sorted $n network files"
mkdir -p $W/results
for net in A7 A9; do
  out=$W/results/real_${net}_samerule.txt
  [ -s "$out" ] && continue
  raw=$REAL/$net/network_${net}_AP.txt
  { head -1 "$raw"; tail -n +2 "$raw" | LC_ALL=es_ES.UTF-8 sort -t$'\t' -k3,3gr; } |
    awk 'BEGIN{FS=OFS="\t"} NR==1{print;next} {k=($1<$2)?$1"\t"$2:$2"\t"$1; if(!seen[k]++) print}' > "$out.raw"
  resort "$out.raw" "$out"; rm -f "$out.raw"
  echo "$out: $(($(wc -l < $out) - 1)) edges"
done
