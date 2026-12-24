#!/usr/bin/env bash
# Fetches the inputs that are NOT in this repository (everything else ships in git; see the root README.md).
# Usage: bash envs/fetch_data.sh <what>      what = emdb | oas | sra | pdb | all
# Nothing here is needed to run the figure notebooks: the shipped tables are enough for every panel in PANEL_MAP.tsv.
# Status: written but NOT run (no downloads were made). Items marked TODO need information only the authors have.
set -euo pipefail
cd "$(dirname "$0")/.."   # repository root
what="${1:-}"

emdb() {  # cryo-EM maps used by the Q-score analysis: germline, omi32, I51Y, I51Y-S56G-Y59F (accessions: structure_dynamics/structures.tsv)
  # In each EMDB entry the primary map is the sharpened map and the additional map is the unsharpened (raw) map.
  base=https://ftp.ebi.ac.uk/pub/databases/emdb/structures
  awk -F'\t' 'NR>1 && $4 ~ /^EMD-/ && ($1=="germline" || $1=="omi32" || $1=="I51Y" || $1=="I51Y-S56G-Y59F") {print $1 "\t" $4}' structure_dynamics/structures.tsv | while IFS=$'\t' read -r name emd; do
    n="${emd#EMD-}"; dest="structure_dynamics/qfactor/$name"; mkdir -p "$dest"
    curl -fL -o "$dest/${name}_sharp.map.gz" "$base/$emd/map/emd_${n}.map.gz"
    curl -fL -o "$dest/${name}_raw.map.gz" "$base/$emd/other/emd_${n}_additional_1.map.gz"
  done
  echo "Note: the I51Y (EMD-90360, 40PU) and I51Y-S56G-Y59F (EMD-90362, 40PW) maps are downloadable once the entries are released."
}
oas() {   # Observed Antibody Space (public, ~38 GB); only needed to regenerate recurrence tables
  echo "Download the OAS data units used by recurrence/pipeline/code/23b_oas_full_extract.py into the directory named by OAS_RAW_DIR in recurrence/pipeline/code/00_config.py."
  echo "TODO: exact OAS data-unit list."
}
sra() {   # raw sequencing reads: ~148 GB. Put them OUTSIDE this repository, then set sequencing_data_dir in the HT configs.
  echo "SRA BioProject PRJNA1469908 (runs CT13874, CT14624, ..., CT16395; PSR r3-4 = CT16395)."
  echo "  e.g. with sra-tools:  prefetch <SRR...> && fasterq-dump <SRR...>   (run accessions: see the BioProject page)"
  echo "  then point 'sequencing_data_dir' in biophy_seq_measurements/high-throughput_measurements/metadata/config*.yaml at the directory holding the run folders."
}
pdb() {   # structures for structural_generalizability (id lists are produced by 01_define_sets.py; fetched by 02_fetch.py under ChimeraX)
  echo "cd structural_generalizability/pipeline/code && ChimeraX --nogui --exit --script \"02_fetch.py <ids.txt> <out_dir> <log.tsv>\"   (see structural_generalizability/README.md for the paths)"
}
case "$what" in
  emdb) emdb;; oas) oas;; sra) sra;; pdb) pdb;;
  all) emdb; oas; sra; pdb;;
  *) echo "usage: bash envs/fetch_data.sh emdb|oas|sra|pdb|all"; exit 2;;
esac
