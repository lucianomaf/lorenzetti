#!/bin/bash
# PRE script of the check node of the library DAG (submit.sh): writes the sub-DAG check.dag of the two passes of the check
# (check_library.py): one partial node per group of rows of the input list, then the final node, each with three retries. Writes also
# check_files.txt, the partial files the final node reads. Runs again unchanged on a retry or a rescue of the DAG: the same list gives the
# same nodes, and a partial whose file is already on EOS ends at once (lib_job.sh).
# Usage: split_check.sh <work folder> <library folder on EOS> <rows per group>
set -euo pipefail
WORK=$1; OUT=${2%/}; GROUP=$3
cd "$WORK"
[ -s list.csv ] || { echo "no list.csv in $WORK"; exit 1; }
NR=$(grep -vc '^#' list.csv); NG=$(( (NR + GROUP - 1) / GROUP ))
: > check.dag.new; : > check_files.txt.new
for ((g = 0; g < NG; g++)); do
  printf 'JOB partial_%04d %s\nVARS partial_%04d g="%d"\nRETRY partial_%04d 3\n' "$g" "$WORK/check_partial.sub" "$g" "$g" "$g" >> check.dag.new
  printf '%s/work/check/partial_%04d.npz\n' "$OUT" "$g" >> check_files.txt.new
done
printf 'JOB final %s\nRETRY final 3\n' "$WORK/check_final.sub" >> check.dag.new
printf 'PARENT %s CHILD final\n' "$(grep '^JOB partial_' check.dag.new | awk '{printf "%s ", $2}')" >> check.dag.new
mv check_files.txt.new check_files.txt
mv check.dag.new check.dag
echo "$NG partial checks of $GROUP rows, then the final check"
