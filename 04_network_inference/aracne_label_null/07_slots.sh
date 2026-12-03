#!/bin/bash
# 07_slots.sh [NSLOT] [THR] -- NSLOT networks at a time, THR threads each, cores
# 0..NSLOT*THR-1 (keep NSLOT*THR <= 70: node limit is 75 processors).
# Default 2 x 35. Same per-network recipe and resume logic as 06_serial.sh:
# bootstrap files already in a job's temp dir are kept, missing seeds run in order.
# Slots pull jobs from a shared flock counter, so no job runs twice.
W=/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/label_null_full
AR=/STORAGE/csbig/jruiz/cesc_network/ARACNE_AP/ARACNe-AP
NSLOT=${1:-2}; THR=${2:-35}; NBOOT=100
[ $(( NSLOT * THR )) -le 70 ] || { echo "NSLOT*THR must be <= 70"; exit 1; }
echo $$ > $W/logs/launch.pgid; rm -f $W/logs/extra.pgid
echo 0 > $W/logs/counter; NJ=$(wc -l < $W/jobs.tsv)
run_job () {
  local slot=$1 job=$2 n=$3 cols=$4 t0=$(date +%s) tmp done_b st
  local c0=$(( (slot - 1) * THR )); local c1=$(( c0 + THR - 1 ))
  local J="taskset -c $c0-$c1 java -Xmx60G -XX:ActiveProcessorCount=$THR -cp $AR/dist/aracne.jar:$AR/lib/* aracne.Aracne"
  tmp=$(ls -d /scratch/home/jruiz/.aracne_tmp_${job}_* 2>/dev/null | head -1)
  if [ -z "$tmp" ]; then
    tmp=$(mktemp -d /scratch/home/jruiz/.aracne_tmp_${job}_XXXX); mkdir "$tmp/net"
    cut -f "$cols" $W/combined_A7_A9.tsv > "$tmp/matrix.tsv"
    cp $W/miThreshold_p1E-8_samples${n}.txt "$tmp/net/"
  fi
  done_b=$(ls "$tmp/net" | grep -c '^bootstrapNetwork_')
  for s in $(seq $(( done_b + 1 )) $NBOOT); do
    $J -e "$tmp/matrix.tsv" -o "$tmp/net" --tfs $W/all_genes.txt --pvalue 1E-8 --seed $s --threads $THR >> $W/logs/$job.log 2>&1 || { st=FAIL; break; }
  done
  if [ -z "$st" ] && $J -o "$tmp/net" --consolidate >> $W/logs/$job.log 2>&1 && [ -s "$tmp/net/network.txt" ]; then
    { head -1 "$tmp/net/network.txt"; tail -n +2 "$tmp/net/network.txt" | sort -t$'\t' -k3,3gr; } |
      awk 'BEGIN{FS=OFS="\t"} NR==1{print;next} {k=($1<$2)?$1"\t"$2:$2"\t"$1; if(!seen[k]++) print}' > "$W/networks/$job.txt.part" &&
      mv "$W/networks/$job.txt.part" "$W/networks/$job.txt" && rm -rf "$tmp" && st=OK || st=FAIL
  else st=FAIL; fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "slot$slot" $job $st $(( $(date +%s) - t0 )) >> $W/logs/progress.tsv
}
slot_loop () {
  local slot=$1 k job side n cols
  while :; do
    k=$(flock $W/logs/counter.lock bash -c "k=\$(( \$(cat $W/logs/counter) + 1 )); echo \$k > $W/logs/counter; echo \$k")
    [ "$k" -gt "$NJ" ] && break
    IFS=$'\t' read -r job side n cols <<< "$(sed -n "${k}p" $W/jobs.tsv)"
    [ -s $W/networks/$job.txt ] && continue
    run_job $slot $job $n "$cols"
  done
}
for s in $(seq 1 $NSLOT); do slot_loop $s & done
wait; touch $W/logs/.all_done
