#!/bin/bash
# PRE script of the blocks node of the library DAG (submit.sh): cuts the list of blocks made by the events step (blocks.csv) into nodes
# of up to <blocks per node> blocks and writes the sub-DAG blocks.dag, one node per piece of the list, each with its submit file (from
# blocks.sub.in), its log folder and two retries. A node that fails reruns only its own blocks. Runs again unchanged on a retry or a
# rescue of the DAG: the same list gives the same nodes.
# Usage: split_blocks.sh <work folder> <blocks per node>
set -euo pipefail
WORK=$1; PER=$2
cd "$WORK"
[ -s blocks.csv ] || { echo "no blocks.csv in $WORK"; exit 1; }
rm -f blocks_[0-9][0-9][0-9].csv blocks_[0-9][0-9][0-9].sub
split -l "$PER" -d -a 3 --additional-suffix=.csv blocks.csv blocks_
: > blocks.dag.new
for f in blocks_[0-9][0-9][0-9].csv; do
  k=${f%.csv}
  mkdir -p "logs/$k"
  sed "s|@NODE@|$k|g" blocks.sub.in > "$k.sub"
  printf 'JOB %s %s\nRETRY %s 2\n' "$k" "$WORK/$k.sub" "$k" >> blocks.dag.new
done
mv blocks.dag.new blocks.dag
echo "$(wc -l < blocks.csv) blocks in $(ls blocks_[0-9][0-9][0-9].csv | wc -l) nodes of up to $PER"
