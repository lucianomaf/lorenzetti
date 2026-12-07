#!/bin/bash
# PRE script of the pieces node of the library DAG (submit.sh): writes the sub-DAG pieces.dag from the list of pieces made by the plan
# step (pieces.csv), one node per piece with three retries, so that a piece that fails reruns alone and does not stop the others. Runs
# again unchanged on a retry or a rescue of the DAG: the same list gives the same nodes.
# Usage: split_pieces.sh <work folder>
set -euo pipefail
WORK=$1
cd "$WORK"
[ -s pieces.csv ] || { echo "no pieces.csv in $WORK"; exit 1; }
: > pieces.dag.new
while IFS=, read -r det j; do
  [ -n "$det" ] || continue
  printf 'JOB piece_%s_%s %s\nVARS piece_%s_%s det="%s" j="%s"\nRETRY piece_%s_%s 3\n' \
    "$det" "$j" "$WORK/pieces.sub" "$det" "$j" "$det" "$j" "$det" "$j" >> pieces.dag.new
done < pieces.csv
mv pieces.dag.new pieces.dag
echo "$(grep -c '^JOB' pieces.dag) pieces"
