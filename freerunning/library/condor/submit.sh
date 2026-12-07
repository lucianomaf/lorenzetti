#!/bin/bash
# Writes and submits the HTCondor DAG that builds a free-running library: events -> blocks (one job per block) -> plan -> pieces (one job
# per piece) and cells -> check, with the geometry step before cells. Light: run it on the submit node; everything else runs in the
# jobs, inside the Lorenzetti image.
# HTCondor takes at most 20 000 jobs per submission and AFS refuses new files in a folder with about 31 000 entries: the blocks run as a
# sub-DAG with one node of up to LIB_BLOCKS_PER_NODE blocks (default 10 000) each, written by split_blocks.sh once the events step has
# made the list of blocks, and every node writes its logs in a folder of its own. The pieces run as a sub-DAG too (split_pieces.sh, from
# the list of the plan step), in two passes with one node per job: split, one job per group of LIB_GROUP_BLOCKS blocks (default 200),
# writes the hits of the group split by piece into a temporary file in <library>/work/split/; join, one job per piece, joins its share of
# every temporary file. No job holds more than a group of blocks or one piece, so they fit in ordinary slots (about 4 and 12 GB); and
# every read is tried again when EOS fails it for a moment (common.read_tree). The check runs the same way (split_check.sh): one partial
# job per group of LIB_GROUP_BLOCKS rows of the input list sums its FRHITS per channel into <library>/work/check/, and the final job adds
# them and compares with the pieces.
# The input list (see ../README.md) must use paths the jobs can read (/eos/...). The code is this checkout of the repository; the work
# folder (lists, logs, check.txt) must be readable and writable by the jobs (AFS with MY.SendCredential at CERN).
# The geometry step needs the package of the build (../../production/condor/make_package.sh): its path on EOS, the home folder where the
# build was made and the folder of the repository in it, as in ../../production/condor/production.sub.
# Usage: bash submit.sh <input list> <library folder on EOS> <work folder> <Lorenzetti .sif> <package .tgz> <home of the build>
#        <repository folder> [hits per piece] [extra submit lines file]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
LIST=$(readlink -f "$1"); OUT=${2%/}; WORK=$(mkdir -p "$3" && readlink -f "$3"); IMAGE=$4; PACKAGE=$5; BHOME=$6; REPO=$7
PER=${8:-160000000}; EXTRA=${9:-}
CODE=$(dirname "$HERE")
PER_NODE=${LIB_BLOCKS_PER_NODE:-10000}
GROUP=${LIB_GROUP_BLOCKS:-200}
mkdir -p "$WORK/logs/pieces" "$WORK/logs/check"
cp "$LIST" "$WORK/list.csv"
common() {
  printf '%s\n' "universe = vanilla" "executable = $HERE/lib_job.sh" "log = $WORK/logs/dag.log" \
    "environment = \"LIB_CODE=$CODE LIB_IMAGE=$IMAGE LIB_OUT=$OUT LIB_WORK=$WORK LIB_PACKAGE=$PACKAGE LIB_HOME=$BHOME LIB_REPO=$REPO\"" \
    "should_transfer_files = YES" "when_to_transfer_output = ON_EXIT" 'transfer_output_files = ""' "MY.SendCredential = True"
  [ -n "$EXTRA" ] && cat "$EXTRA"
  return 0
}
sub() {  # file, arguments, log name, memory MB, flavour, queue line
  { common; printf '%s\n' "arguments = $2" "output = $WORK/logs/$3.out" "error = $WORK/logs/$3.err" "request_memory = $4" \
      "+JobFlavour = \"$5\"" "$6"; } > "$WORK/$1"
}
sub geometry.sub "geometry" geometry 4000 microcentury "queue"
sub events.sub "events" events 4000 longlunch "queue"
sub blocks.sub.in "block \$(name) \$(frhits) \$(marking) \$(first) \$(n)" '@NODE@/block_$(name)' 3000 microcentury \
  "queue name,frhits,marking,first,n from $WORK/@NODE@.csv"  # template: split_blocks.sh writes one per node
sub plan.sub "plan $PER" plan 4000 tomorrow "queue"
sub split.sub "split \$(g) $GROUP" 'pieces/split_$(g)' 4000 microcentury "queue"  # one node per group: split_pieces.sh
sub join.sub "join \$(det) \$(j)" 'pieces/join_$(det)_$(j)' 12000 longlunch "queue"  # one node per piece: split_pieces.sh
sub cells.sub "cells" cells 4000 tomorrow "queue"
sub check_partial.sub "check_partial \$(g) $GROUP" 'check/partial_$(g)' 4000 microcentury "queue"  # one node per group: split_check.sh
sub check_final.sub "check" check 12000 longlunch "queue"
printf '%s\n' "JOB geometry $WORK/geometry.sub" "JOB events $WORK/events.sub" "SUBDAG EXTERNAL blocks $WORK/blocks.dag" \
  "SCRIPT PRE blocks $HERE/split_blocks.sh $WORK $PER_NODE" "JOB plan $WORK/plan.sub" \
  "SUBDAG EXTERNAL pieces $WORK/pieces.dag" "SCRIPT PRE pieces $HERE/split_pieces.sh $WORK $OUT $GROUP" "JOB cells $WORK/cells.sub" \
  "SUBDAG EXTERNAL check $WORK/check.dag" "SCRIPT PRE check $HERE/split_check.sh $WORK $OUT $GROUP" \
  "PARENT events CHILD blocks" "PARENT geometry CHILD cells" "PARENT blocks CHILD plan cells" "PARENT plan CHILD pieces" \
  "PARENT pieces cells CHILD check" \
  "RETRY geometry 2" > "$WORK/library.dag"
cd "$WORK" && condor_submit_dag -f -batch-name "library_$(basename "$OUT")" library.dag
echo "follow: condor_q -dag -nobatch; result in $WORK/check.txt"
