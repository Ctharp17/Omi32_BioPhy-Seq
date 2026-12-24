# structural_generalizability: HCDR2 loop conformation across antibody structures

Whether the HCDR2 loop movements seen in Omi-32 (germline loop rigid and in a non-binding unbound conformation; I51Y moves the loop tip toward the bound conformation; S56G, with or without Y59F, adds flexibility; sequential Omi-32 numbering) occur in other antibodies. Unbound human antibody structures from the PDB are superposed on the VH framework and their HCDR2 backbone is compared with six Omi-32 reference states. Exploratory; descriptive, not inferential.

| folder / file | contents |
|---|---|
| `published/` | the 5 tables that the Figure 7e-g notebooks read (table below) |
| `sensitivity/` | five display notebooks of the sensitivity checks (section 3) and `tables/`: the 34 tables they read, in 7 groups (table below) |
| `pipeline/code/` | the pipeline: 41 scripts, `qc_config.yaml` (thresholds of stages S1-S4b) and `run_setD_overnight.sh`; flat, because 28 scripts import `hcdr2_common` and Python resolves that from the script's own directory (run order and the stage index below) |
| `pipeline/intermediates/` | run outputs: `sets/`, `numbering/`, `results/`, `logs/`, `spike_pairs/` (708 files, with their batch shards kept as the provenance of the merged tables) |
| `data/` | inputs: `sabdab_exports/` (the SAbDab exports), `structures/` (the reference models `Fab100_*.pdb` and `Fab111_*.pdb`) and `structure_analysis/` (`setB_IGHV3-33_mutation_table.tsv`, hand-curated from PDB entry titles, and `landscape_colored/spike_labels.tsv`) |
| `docs/` | `methods.md` |

The published panels of this analysis (Figure 7e-g) are drawn by notebooks in `Figures/Figure_7-S_Figure_17/` (`main_*.ipynb`) and by `pipeline/code/36_fig_panel1_setB_hcdr2.py` (ChimeraX; `Figure_7e_loops.png` is not regenerated, the shipped file is the record).

## Where files live, and why the pipeline reads out of `sensitivity/`

The top level is organised around what was published, not around run order. One rule decides where a table lives: **a file read by a shipped notebook lives where the notebook reads it (`published/` first, then `sensitivity/tables/`), even when a pipeline script also reads it.** Notebook consumption wins over script consumption. Everything else stays in `pipeline/intermediates/`.

The consequence is that some pipeline steps cross a folder boundary. They are not mistakes:

- `11_partner_screen.py` writes `partner_screen_chains.tsv` into `sensitivity/tables/setD_analysis/` and `06_near_hits_phi.py` reads it back from there, so "run `11` before `06`" now crosses a folder. `15` reads the same table.
- The layer tables `distinct_vh_master_<layer>.tsv`: `06` writes them (the main layer `i+ii+pap` to `published/`, the other eleven to `sensitivity/tables/setD_analysis/`), and `07`, `17` and `36` read them from there. `30` reads the unlayered `distinct_vh_master.tsv`.
- The numbering QC table of set D, `numbering_qc_setD.tsv`, is in `sensitivity/tables/numbering/`. `03b` writes it and `04b`, `04_measure_chimerax.py` and `batching.py` read it, all through one helper, `batching.numbering_qc_path(run, setname)`. The other sets' tables stay in `pipeline/intermediates/numbering/`.
- `gl_validation_pairs.tsv` is in `sensitivity/tables/germline_pairs/`: `28a` writes it and `27` and `28b` read it. Both readers load it only if it exists, so a wrong path would drop the validation pairs from a rerun without an error.
- `per_antibody.tsv` and `per_antibody_entry.tsv` (`30` writes; `31`, `34` and `35a` read) and `cross_raw.tsv` (`35` writes; `35b` reads) are in `published/`.

`pipeline/code/hcdr2_common.py` defines the anchors (`SG`, `DATA`, `PUB`, `SENS`, `RUN`), so every script finds these folders from its own location and the working directory does not matter.

**Published tables** (`published/`, 5 files):

| file | panel | written by | also read by |
|---|---|---|---|
| `per_antibody.tsv`, `per_antibody_entry.tsv` | Figure 7f | `30_gl_tables.py` | `31`, `34`, `35a` (`per_antibody.tsv`) |
| `cross_raw.tsv` | Figure 7g | `35_gl_cross_measure.py` | `35b` |
| `lineage_cross_distances.tsv` | Figure 7g | `35b_gl_cross_tables.py` | sensitivity 04 |
| `distinct_vh_master_i+ii+pap.tsv` | Figure 7e | `06_near_hits_phi.py` | `07`, `17`, `36`; sensitivity 01 |

**Sensitivity tables** (`sensitivity/tables/<group>/`, 34 files; the group level is needed because `per_antibody.tsv` also exists in `published/`):

| group | files | written by | read by notebook |
|---|---|---|---|
| `setD_analysis/` (21) | `distinct_vh_master_<layer>.tsv` (11 layers) and the unlayered `distinct_vh_master.tsv`; `headline_main.tsv`, `near_hits_layers_main.tsv`; `partner_screen_chains.tsv`, `partner_screen_entries.tsv`; `window_cluster_summary_11OL_<layer>_cut1.5.tsv` (5 layers) | `06`, `11`, `07` | 01, 03 |
| `germline_pairs/` (6) | `comparisons.tsv`, `comparisons_by_unbound_state.tsv`, `gl_validation_pairs.tsv`, `gl_validation_expected.tsv`, `lineage_name_check.tsv`, `pairs_all.tsv` | `30`, `28a`, `26` | 04 |
| `fit_qc/` (2) | `fit_qc.tsv` (set D), `fit_qc_summary.md` (set A) | `04b` | 02, 03 |
| `logs/` (2) | `s1_attrition.tsv`, `s5b_rmsd_helper_check.txt` | `01`; the second is a ChimeraX redirect from `05b` (no script writes it) | 01, 03 |
| `sets/` (1) | `setD_per_distinct_vh.tsv` | `01` | 01, 05 |
| `numbering/` (1) | `numbering_qc_setD.tsv` | `03b` | 02 |
| `bound_pairs_alllen/` (1) | `per_antibody.tsv` | `30` | 05 |

Only some of each kind of file moved: of the `per_distinct_vh` tables of sets A-D and the numbering QC tables of sets A and D, only set D's is read by a notebook, so only set D's moved; and `04b` writes `fit_qc.tsv` for set D and `fit_qc_summary.md` for set A into `fit_qc/` while the other set's copies stay in `pipeline/intermediates/results/`.

**An empty directory.** `pipeline/intermediates/results/bound_pairs_alllen/` is empty: its one table moved to `sensitivity/tables/bound_pairs_alllen/`, and `30` now writes it there. Nothing writes in the old directory any more, so it is vestigial, not a missing output. Git does not track empty directories, so it will not appear in a clone.

## Stage index

| stage | scripts | what it does |
|---|---|---|
| sets and measurement | `01`-`04b`, `batching.py`, `run_setD_overnight.sh` | sets A-D from the SAbDab unbound export; fetch; ANARCI numbering and chain verification; numbering QC; VH-framework superposition and loop measurement in ChimeraX (batched, both frames); crystal contacts; fit QC. `run_setD_overnight.sh` runs S3-S4b for set D unattended |
| independent check | `05b` | ChimeraX `rmsd` against the numpy loop RMSD, six references |
| analysis layers | `06`, `07`, `11` | layers and one-row-per-distinct-VH tables; average-linkage clustering of HCDR2 loops; partner-at-paratope screen |
| spike pairs | `12`, `12b`, `13`, `14`, `15` | unbound-to-bound HCDR2 for the spike-binding antibodies: the first, narrower version of the Figure 7f comparison; seeds the `28a` validation |
| bound pairs | `17`, `19`-`22` | bound structures of the same antibody for every set-D VH, then unbound-to-bound HCDR2 for all of them (8-residue loops); the baseline that `28a` and `31` check against |
| germline pairs | `24`-`30` | germline/UCA antibodies: sequence annotation, set and pair scope, numbering, all-CDR unbound-to-bound measurement, crystal contacts, tables (Figure 7f) |
| review | `31`, `34` | reconciliation with the 8-residue run; inspection of every background antibody above the Omi-32 germline value |
| lineage cross | `35a`, `35`, `35b` | germline against mature distances within lineages (Figure 7g) |
| figure render | `36` | ChimeraX loop overlay (Figure 7e) |
| shared | `hcdr2_common.py`, `qc_config.yaml` | paths and anchors, the six reference structures and helpers; thresholds for S1-S4b |

Numbering gaps (05, 08, 09, 10, 16, 18, 23, 32, 33) are scripts removed in the slimming pass; surviving scripts keep their original numbers.

## 1. What the analysis asks

Is an HCDR2 conformation like that of Omi-32 (a loop tip displaced toward the bound conformation, a positive phi angle at IMGT 63) found in other antibodies, in unbound structures of antibodies of the same germline family, or only after maturation? How far are germline and mature structures of antibodies from other lineages from each other in the unbound and bound states, in comparison with Omi-32 (germline-pair and bound-pair analyses)?

## 2. Methods

Full text: `docs/methods.md`; the summary follows. Residue positions are given in Omi-32 sequential numbering with IMGT numbers where needed.

**Structure selection.** Unbound antibody structures from the Structural Antibody Database (SAbDab; export dated 2026-11-16, `data/sabdab_exports/`), which flags entries without a detected antigen chain as unbound (an inference; SAbDab's label is not verified). Human heavy chains determined by X-ray crystallography or cryo-EM are kept; heavy-chain variable domains are numbered in IMGT with ANARCI and assigned to human germline V genes. Only chains with an 8-residue IMGT CDR-H2 (positions 56-65), the length of Omi-32's, are kept so that every loop residue has a one-to-one counterpart. Four nested sets are analysed (set A: IGHV3-30 / -30-3 / -30-5 / -33; set B: the IGHV3-33-like subset with Trp at IMGT 57; set C: all IGHV3; set D: all human IGHV, which contains A, B and C and is the set analysed in the follow-up tables). Coordinates are downloaded as mmCIF files.

**Chain verification and numbering.** The heavy chain listed by SAbDab is located by author chain identifier and confirmed by sequence: its modelled residues must form one ANARCI heavy-chain domain, match SAbDab's variable-domain sequence at at least 95 % identity and carry the conserved IMGT Cys23, Trp41 and Cys104. Every exclusion is logged with its reason (`logs/`, `ledger.tsv`, in `pipeline/intermediates/`). ANARCI cannot separate IGHV3-33 from IGHV3-30 / -30-5 (set B is defined by Trp at IMGT 57 only).

**Reference structures.** Six Omi-32 references (all chain H): germline Fab unbound (11OU), I51Y Fab unbound (`Fab100_*.pdb`), I51Y/S56G/Y59F Fab unbound (`Fab111_*.pdb`), Omi-32 Fab unbound (11OR), germline Fab bound to BA.4 RBD (11OO), Omi-32 Fab bound to BA.4 RBD (11OL). 11OU, 11OR, 11OO, 11OL are in `../structure_dynamics/af3/`; the two Fab models are in `data/structures/`.

**Superposition.** Each heavy chain is superposed on a reference using C-alpha atoms of the IMGT VH framework (positions 1-26, 39-53, 68-104; this excludes the CDRs, framework positions flanking the HCDR2 window and FR4), atoms paired by IMGT position, least squares in UCSF ChimeraX with iterative pruning of pairs farther than 2.0 A. Two frames are used: unbound germline (11OU) and BA.4-bound Omi-32 (11OL). A superposition is accepted if the framework C-alpha RMSD is at most 1.5 A (1.0-1.5 A flagged), at least 80 % of pairs are retained after pruning, and the anchor C-alphas (Cys23, Trp41, Cys104) lie within 2.5 A of the reference; ChimeraX matchmaker with its own sequence alignment is a numbering-independent control.

**Loop comparison.** Without further fitting, the C-alpha RMSD of the HCDR2 window (positions 51-59, IMGT 56-66; position 59 is IMGT FR3 but carries Y59F) between each structure and each reference; RMSDs over 51-58 and over backbone atoms, per-residue C-alpha displacements (positions 48-62) and phi / psi dihedrals are also tabulated. Loops are grouped by average-linkage clustering of the window RMSD matrix (`scipy.cluster.hierarchy`, cut 1.5 A; `07_conformational_landscape.py`). Results are summarised per distinct VH sequence (mean over copies).

**Flexibility and crystal environment.** For entries with several copies, conformational heterogeneity is the largest pairwise HCDR2 C-alpha RMSD between copies; crystal contacts within 4.0 A of the HCDR2 window are flagged for X-ray structures (heavy-atom contacts). The Q-score analysis of the Omi-32 reference maps is in `../structure_dynamics/qfactor/`.

**Germline pairs, bound pairs, spike pairs.** `24`-`30` build the germline / UCA antibody pairs and compare unbound-to-bound HCDR2 distances with a background of other antibodies (Figure 7f); `35a`, `35_gl_cross_measure` and `35b` measure germline against mature distances within lineages, including Omi-32 and 4E10 (Figure 7g); `31` and `34_gl_spotcheck_gt2p59` review the results. `12`-`15` (spike-binding antibodies) and `17`, `19`-`22` (bound structures for every set-D VH) are kept because the validation in `28a` and the reconciliation in `31` are measured against them, and the Omi-32 values of Figure 7f (the coloured points) come through the validation rows of `28a`.

**Environment and paths.** Conda environment `hcdr2-structure` (`envs/hcdr2-structure.yml`; numpy < 2; ANARCI and HMMER installed natively on osx-arm64). **ANARCI shells out to `hmmscan`, so the environment's `bin` must be on `PATH`** (activating the environment does that). ChimeraX 1.12 runs headless (`--nogui`; `--offscreen` for PNGs). The scripts are in `pipeline/code/` and find the other folders from their own location (`hcdr2_common.py`, `01`, `35`, `36` and `batching.py` anchor on `__file__`; the other scripts take their paths from `hcdr2_common` or from arguments), so they can be run from any working directory; the commands below are written as if run in `pipeline/code/`. In them `<run>` is `pipeline/intermediates/` and `<structures>` is `data/structures/` (give full paths to the ChimeraX scripts). The PDB / SAbDab entries from RCSB are not in the repository and are fetched by `02_fetch.py` (ChimeraX; `bash envs/fetch_data.sh pdb`) into `data/structures/`; the two real-space-refined Fab models in that folder are shipped.

**Run order** (set A; B is the Trp-IMGT57 subset of A; sets C and D use the same scripts with `D`; `run_setD_overnight.sh` runs S3-S4b for D unattended):

| stage | command |
|---|---|
| S1 sets A-D | `python 01_define_sets.py` |
| S2 fetch | `ChimeraX --nogui --exit --script "02_fetch.py <ids> <dir> <log>"` |
| S3 chain selection and numbering | `python 03_number.py A` |
| S3b numbering QC | `python 03b_numbering_qc.py A` |
| S4a crystal contacts | `ChimeraX --nogui --exit --script "04a_crystal_contacts.py A <run> <cfg.json> <structures>"` |
| S4 measurements | `python 04_run.py <SET> --size 50` (both frames in parallel; a fresh ChimeraX per batch of 50 chains), then `04_merge_batches.py <SET>` |
| S4b fit QC | `python 04b_fit_qc.py A` |
| S5 validation | `05b_check_rmsd_helper.py` (ChimeraX) |
| follow-up | `11_partner_screen.py`, `06_near_hits_phi.py` (reads `partner_screen_chains.tsv`, which `11` writes into `sensitivity/tables/setD_analysis/`, so `11` runs first), `07_conformational_landscape.py [cut]`, then `12`-`15`, `17`, `19`-`22`, `24`-`31`, `34_gl_spotcheck_gt2p59`, `35a`, `35_gl_cross_measure`, `35b`, `36`, in that order |

Outputs are in `pipeline/intermediates/`, apart from the 39 tables above: `sets/` per-chain and per-distinct-VH tables, `numbering/`, `results/<frame>/` (`per_chain.tsv`, `per_distinct_vh.tsv`, `per_residue.tsv`, `phi_psi.tsv`, `fit_positions.tsv`), `results/fit_qc.tsv`, `crystal_contacts_set{A,D}.tsv`, set D in `results/setD/` (`analysis/` holds the other follow-up tables), `results/germline_pairs/`, `results/bound_pairs/`, `spike_pairs/` (including `bound_partners_all.tsv`, written by `12_spike_bound_partners.py` and read by `12b`), and `logs/` with the attrition tables and `ledger.tsv` (every exclusion or flag with check, value and threshold).

**Known caveats.** Crystal-contact distances below 2 A occur in 1UWE, 3EYQ, 5N2K and 6XRJ (likely clash or special position; contacts are a flag, not an exclusion). Some chains were excluded because the sequence fallback resolved them to a chain already assigned to another SAbDab row (the decision to keep them excluded was taken by the authors). Chain labels are `entry_<SAbDab H chain>` throughout. Several set C and D hits are VHH-like or have a length-7 germline CDR-H2 (IGHV3-21, 3-66, 4-30-2); see the near-hit table.

**Inputs with no script.** `data/structure_analysis/setB_IGHV3-33_mutation_table.tsv`: hand-curated from PDB entry titles. `sensitivity/tables/setD_analysis/distinct_vh_master.tsv`: written by an earlier version of `06_near_hits_phi.py` (which now writes only `distinct_vh_master_<layer>.tsv`); read by `17` and `30`; its shared columns match `distinct_vh_master_all.tsv`. `pipeline/intermediates/spike_pairs/pair_table_for_measure.tsv`: assembled outside the scripts from `pair_spec.tsv` (written by `13_spike_setup.py`); input to `14_spike_pairs_measure.py`; its 16 rows beyond `pair_spec.tsv` are 14 pairs from other chains of the same unbound entry and the 2 Omi-32 reference pairs.

## 3. Sensitivity checks

Five display notebooks in `sensitivity/` show the tables of the twelve checks (no figures, nothing refitted); each notebook's header states the question, the tables it reads and the script that wrote them. They read only `sensitivity/tables/` and `published/`, never `pipeline/intermediates/`, and write nothing.

| notebook | checks |
|---|---|
| `01_attrition_layers_framework_partner_screen` | attrition from SAbDab rows to distinct VH; analysis layers (paired only, resolution <= 3.5 A, no partner at the paratope, HCDR2 length; the main layer and the sensitivity layers); framework-identity cut-off (`divergent_framework`, flag only); partner screen (non-antibody partner within 5 A of a CDR, layer `pap`). Reads the twelve layer tables from both `published/` and `sensitivity/tables/setD_analysis/` and asserts that it found twelve |
| `02_numbering_and_fit_qc` | numbering QC; framework fit QC |
| `03_clustering_and_independent_implementation` | clusters under each layer; the independent implementation (`05b_check_rmsd_helper.py`) with the fit-QC summary |
| `04_germline_pairs_multiple_comparisons_4E10` | validation of the germline-pair code path against the main pipeline (sixteen pairs, maximum absolute difference 0.000 A); Holm adjustment across the six CDRs; the 4E10 confound (engineered scaffold against native MPER peptide) |
| `05_loop_length` | loop-length composition (CDR-H2 length 8 in the main analysis against all lengths) |
