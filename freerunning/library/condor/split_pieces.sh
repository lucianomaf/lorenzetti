#!/bin/bash
# PRE script of the pieces node of the library DAG (submit.sh): writes the sub-DAG pieces.dag of the two passes that build the pieces
# (merge_pieces.py): one split node per group of blocks, then one join node per piece of the plan (pieces.csv), each with three retries,
# so that a job that fails reruns alone and does not stop the others. Writes also split_files.txt, the temporary files the joins read.
# Runs again unchanged on a retry or a rescue of the DAG: the same lists give the same nodes, and a split whose file is already on EOS
# ends at once (lib_job.sh).
# Usage: split_pieces.sh <work folder> <library folder on EOS> <blocks per group>
set -euo pipefail
WORK=$1; OUT=${2%/}; GROUP=$3
cd "$WORK"
[ -s pieces.csv ] || { echo "no pieces.csv in $WORK"; exit 1; }
[ -s block_files.txt ] || { echo "no block_files.txt in $WORK"; exit 1; }
NB=$(wc -l < block_files.txt); NG=$(( (NB + GROUP - 1) / GROUP ))
: > pieces.dag.new; : > split_files.txt.new
for ((g = 0; g < NG; g++)); do
  printf 'JOB split_%04d %s\nVARS split_%04d g="%d"\nRETRY split_%04d 3\n' "$g" "$WORK/split.sub" "$g" "$g" "$g" >> pieces.dag.new
  printf '%s/work/split/group_%04d.root\n' "$OUT" "$g" >> split_files.txt.new
done
while IFS=, read -r det j; do
  [ -n "$det" ] || continue
  printf 'JOB join_%s_%s %s\nVARS join_%s_%s det="%s" j="%s"\nRETRY join_%s_%s 3\n' \
    "$det" "$j" "$WORK/join.sub" "$det" "$j" "$det" "$j" "$det" "$j" >> pieces.dag.new
done < pieces.csv
printf 'PARENT %s CHILD %s\n' "$(grep '^JOB split_' pieces.dag.new | awk '{printf "%s ", $2}')" \
  "$(grep '^JOB join_' pieces.dag.new | awk '{printf "%s ", $2}')" >> pieces.dag.new
mv split_files.txt.new split_files.txt
mv pieces.dag.new pieces.dag
echo "$NG splits of $GROUP blocks, $(grep -c '^JOB join_' pieces.dag) joins"
