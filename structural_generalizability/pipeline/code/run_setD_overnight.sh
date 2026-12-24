#!/bin/bash
# Unattended S3-S4b for set D (contains A, B, C). Log: $RUN/logs/setD_pipeline.log; status: $RUN/logs/setD_status.txt
# Resumable: finished S4 batches are skipped on rerun. Does not touch set-A outputs.
export PATH=/opt/anaconda3/envs/hcdr2-structure/bin:$PATH
cd "$(dirname "$0")"          # scripts live in pipeline/code/
SG="$(cd ../.. && pwd)"          # structural_generalizability/
RUN=$SG/pipeline/intermediates
CX=/Applications/ChimeraX-1.12.app/Contents/bin/ChimeraX
LOG=$RUN/logs/setD_pipeline.log; ST=$RUN/logs/setD_status.txt
step() { echo "$(date '+%F %T') $*" | tee -a "$LOG" >> "$ST"; }
fail() { step "FAILED at $1"; exit 1; }
rm -f "$RUN/logs/ledger_D_marker"; step "START set D pipeline"
step "S3 chain selection"; python -W ignore 03_number.py D >> "$LOG" 2>&1 || fail S3
step "S3b numbering QC"; python -W ignore 03b_numbering_qc.py D >> "$LOG" 2>&1 || fail S3b
step "S4a crystal contacts (background)"
$CX --nogui --exit --script "$PWD/04a_crystal_contacts.py D $RUN $RUN/qc_config.json $SG/data/structures" > $RUN/logs/s4a_cc_D.log 2>&1 &
CCPID=$!
step "S4 measurements, batches of 50, both frames in parallel"
python -W ignore 04_run.py D --size 50 >> "$LOG" 2>&1 || { step "some S4 batches failed; retrying once"; python -W ignore 04_run.py D --size 50 >> "$LOG" 2>&1 || fail S4; }
step "S4 merge"; python -W ignore 04_merge_batches.py D >> "$LOG" 2>&1 || fail merge
step "waiting for crystal contacts"; wait $CCPID
[ -s $RUN/results/crystal_contacts_setD.tsv ] || fail S4a
step "S4b fit QC"; python -W ignore 04b_fit_qc.py D >> "$LOG" 2>&1 || fail S4b
step "DONE set D pipeline"
