# recurrence: independent recurrence of Omi-32 mutations in public antibody repertoires

Tests whether the Omi-32 somatic changes (and focal pairs of them) recur in unrelated human SARS-CoV-2 antibody repertoires (OAS, Wu-lab and Cao datasets) more often than expected from somatic hypermutation targeting (S5F), and whether pairs of Omi-32 mutations co-occur more often than by random chance. The notebooks carry their own header cell; the tables behind the manuscript panels are in `published/`.

The folder is organised by what each part is for.

| folder | what it is for |
|---|---|
| `published/` | the 35 tables the ten published panel notebooks read at their shipped settings (`lc_broad_igkv/` holds the four IGKV-only light-chain-broad twins)|
| `sensitivity/` | the checks: nine display notebooks (section 3); `calldef_sweep/` the same quantities under the six other clone-call definitions; `selector_variants/` tables reached only by a non-default selector (`EXPECTATION`, `START_RESIDUE`, `METRIC`, `LC_BROAD_SCOPE`, `SCOPE`); `tables/` the tables the sensitivity notebooks read and `calldef_summary.tsv` |
| `pipeline/` | `code/` the analysis scripts (`00_config.py` holds every path and threshold; `seqproc.py` and `23_*.py` the shared machinery; scripts are numbered by analysis round) and `intermediates/` everything they write that is not in the three folders above |
| `unpublished_analyses/` | notebooks whose renders are not published panels: `2f_distance` (coupling against codon distance), `sensitivity_figures/` (figure versions of sensitivity checks), `earlier_analyses/` (the first-round donor-concentration and position-58 figures, and the Wu-phase summary documents) |
| `docs/` | `GLMM_EXPLAINER.md` (the mixed model explained) |
| `data/`, `sequences/` | small inputs: IgBLAST germline database, S5F export; the four Omi-32 germline / somatic nucleotide sequences |

The published panels (Figure 7a-d, Supplementary Figure 17a-h) are drawn by the ten notebooks in `Figures/Figure_7-S_Figure_17/`; they read the tables in `published/`. They resolve each table by file name: `published/` first, then `sensitivity/calldef_sweep/`, then `sensitivity/selector_variants/`, so a non-default selector finds its table without any path change. Figure 7e-g are drawn from `structural_generalizability/`, not from this folder.

## 1. What the analysis asks

Do the seven Omi-32 positions and the specific substitutions (S31N, I51Y, S55G, Y58F, A84V, LC V28I, LC Y32F) recur in public repertoires more than the S5F mutability of their sequence context predicts, within the Omi-32 germline (IGHV3-33 / IGKV3-20), its family (IGHV3 / IGKV3) and all IGHV / IGKV genes? Do the focal pairs (HCDR2 51, 55, 58; LC 28, 32) co-occur more than expected given each clone's mutation load, and where do they rank among all position pairs? Is I51Y itself distinguishable from S5F targeting? Results are descriptive and are reported with donor-level uncertainty.

## 2. Methods

What follows is a summary of the pipeline and the three decisions that are not sensitivity checks.

**Pipeline.** (1) *Acquire and standardize*: OAS SARS-CoV-2 studies, the Wu-lab antibody table (Wang et al., Immunity 55:1105, 2022) and the Cao antibody table are standardized to one format; every sequence is numbered (ANARCI; IMGT internally, Kabat as a label). (2) *Clonotype and consensus*: reads are clustered into clones within donor x chain x V x J x CDR3 length (90 % CDR3 identity) and a consensus and an evidence tier are called per clone; Wu and Cao use their own clone labels. (3) *Screens*: allele-level error-floor and contamination screens, the confusable-allele map, conditional mask tables, the nucleotide-level screen. (4) *Expectations*: S5F mutability and substitution tables (SHazaM HH_S5F, HKL_S5F) become per-position replacement shares and per-substitution expected probabilities for each germline allele. (5) *Estimators*: observed / expected ratios per position and per substitution, with clone-pooled, donor-balanced, DerSimonian-Laird (two-stage) and quadrature GLMM (marginal, primary; conditional) estimators and a donor bootstrap. (6) *Coupling*: pair metrics at fixed mutation load (offset-Ising pseudo-likelihood with background-load offsets L_bg; Mantel-Haenszel over L_bg strata), the landscape of all position pairs and percentiles of the Omi-32 pairs, distance- and hotspot-matched percentiles, coupling against measured epistasis. (7) *Special cases*: I51Y units and multi-step paths, all-site enrichment with silent control and region schemes, the light-chain IGKV-only scope, the AHo crosswalk, codon paths, rarefaction. The primary call definition is C1 (majority-rule consensus; clones with at least 2 distinct sequences); the primary estimator is the GLMM marginal estimate.

**Running.** The scripts need the OAS source data (about 38 GB, public, not in this repository: set `OAS_RAW_DIR` in `pipeline/code/00_config.py`, `bash envs/fetch_data.sh oas`), the Wu-lab repository `wu-lab_ab-analysis` (Wang et al. 2022) placed next to `recurrence/` (inputs listed in `pipeline/code/00_config.py`: `AB_TABLE`, `ANARCI_*`, `CDRH3_CLUSTER`), and about 7.6 GB of parquet intermediates that they regenerate. None of this is needed for the figure notebooks, which read the shipped tables. Scripts are not rerun by the figure gate; the result tables were produced earlier under numpy 1.24 (`BioPhy-Seq` environment, `envs/ht-pipeline.yml`) and the plotting notebooks reproduce the shipped panels in `tharp2026-p4` (root `README.md`, "Reproducing the panels"). Several scripts need an environment variable: `23y2_crp.py` asserts `S5F_WINDOW_NORM=1`.

**Three method decisions (not sensitivity checks).**
1. *Window normalization of the S5F absolute enrichments* (`23u_window_norm.py`, switch `S5F_WINDOW_NORM`). The S5F replacement share of a position was first normalised over all positions of the allele below the IMGT cut-off, but the clone's mutations and its load are counted only inside the allele's load window; the share mass that lies before the window is lost, so every expectation was too small by 1 / M_window (M_window = share mass inside the window). The window-normalized share and expectation are share / M_window and E / M_window for positions inside the window; positions outside have no support. The estimators use the window-normalized quantities; the coupling scripts keep the unnormalised tables (written side by side as `s5f_imgt_position_win.tsv`, `s5f_imgt_per_substitution_E_win.tsv`).
2. *The specific-substitution denominator* (`23w_specific_denominator.py`). The per-substitution expectation was built with the total window mutability (replacement, silent and stop outcomes) in the denominator, i.e. per any nucleotide mutation, while the positional share is normalised over replacement propensity and the load counts replacement codons. Per allele and position, sum over destinations of E divided by the positional share is a constant f_R (the nonsynonymous fraction of the window's propensity), so E was too large by 1 / f_R. The fix rescales E_replacement / f_R before thinning (thinning is non-linear, so E is rescaled, not 1 - (1 - E)^L); after it, the sum over destinations of E equals the positional share at every allele and position.
3. *CRP is not used for ranking* (`23y2_crp.py`). The conditional residue preference (CRP: observed over expected share among single-nucleotide-step replacements at a position) is capped at 1 / pi, where pi is the expected share of the destination, so CRP values for destinations with different pi are structurally unequal and cannot be ranked against each other. CRP is kept as a supporting number, quoted next to the observed and S5F-expected shares; ranking uses the specific enrichment.

## 3. Sensitivity checks

Nine notebooks in `sensitivity/` display the verified tables of each check (no figures, nothing refitted); each notebook's header states the question, the tables it reads and the script that wrote them.

| notebook | check |
|---|---|
| `01_clone_call_definitions` | clone call definitions C0 / C1 / C1s / C2 / C3 / C4 / W against the primary C1; the numbers sheet `NUMBERS_C1_vs_C0.md` (every headline quantity under C1 and C0) |
| `02_estimator_comparison` | clone-pooled, donor-balanced, GLMM marginal and two-stage estimators (figure version: `unpublished_analyses/sensitivity_figures/S_estimator_comparison`) |
| `03_coupling_method_validation` | the L_bg offset-Ising J against total-load offset, no offset, interaction ratio; simulation bias and coverage |
| `04_coupling_discriminating_tests` | nearby-pair comparison sets, regression adjustment, the three-way test (figure versions in `unpublished_analyses/sensitivity_figures/`: `S_coupling_distance_sensitivity` for the distance check, `S_coupling_adjusted` for the adjusted-landscape residual histograms, supplement only) |
| `05_depth_and_independence` | rarefaction, depth tertiles, clone-size diagnostic, donor variance (figure version: `unpublished_analyses/sensitivity_figures/S_depth_rarefaction`) |
| `06_numbering_and_regions` | Kabat against IMGT regions, percentiles under both schemes, AHo, numbering defects |
| `07_oas_validation_arms` | allele robustness (arm A), control positions (arm B), exact residue and I51Y (arm C); the AID-hotspot concern, which is resolved: it motivated the S5F mutability null and the manuscript's wording is that I51Y cannot be cleanly distinguished from targeting |
| `08_coupling_vs_epistasis` | repertoire coupling against measured epistasis by metric, scope, weighting, call definition |
| `09_loop_indel_rule` | the alternative loop-indel exclusion rule (computed, not applied to the primary tables) |

## 4. The published panels and the tables each draws

Tables are in `published/` (listed as read at the shipped settings; the `lc_broad_igkv/` twins are read with them).

| notebook | panel(s) | tables read |
|---|---|---|
| `1a_position_enrichment` | S Fig 17a, b | `estimates.tsv`, `estimates_calldef_C1_full.tsv`, `lc_broad_igkv/estimates.tsv` |
| `1b_specific_enrichment` | Fig 7c; S Fig 17c, d | `estimates.tsv`, `estimates_calldef_C1_full.tsv`, `i51y_empirical_baseline_v2.tsv`, `i51y_empirical_baseline_v2_C1.tsv`, `i51y_units.tsv`, `i51y_units_C1.tsv`, `lc_broad_igkv/estimates.tsv`, `lc_broad_igkv/multistep_specific.tsv`, `multistep_specific.tsv`, `rare_events.tsv` |
| `1c_residue_usage_OAS` | Fig 7b | `lc_broad_igkv/residue_usage_v2.tsv`, `lc_broad_igkv/residue_usage_v2_donor.tsv`, `residue_usage_v2.tsv`, `residue_usage_v2_C1.tsv`, `residue_usage_v2_donor.tsv`, `residue_usage_v2_donor_C1.tsv` |
| `1c_residue_usage_Cao` | S Fig 17f (Cao) | `lc_broad_igkv/residue_usage_v2.tsv`, `lc_broad_igkv/residue_usage_v2_donor.tsv`, `residue_usage_v2.tsv`, `residue_usage_v2_donor.tsv` |
| `1c_residue_usage_Wu` | S Fig 17f (Wu) | `lc_broad_igkv/residue_usage_v2.tsv`, `lc_broad_igkv/residue_usage_v2_donor.tsv`, `residue_usage_v2.tsv`, `residue_usage_v2_donor.tsv` |
| `1d_positional_enrichment_hist` | Fig 7a (germline, family, broad) | `all_site_percentiles.tsv`, `all_site_percentiles_boot_C1_broad.tsv`, `all_site_percentiles_boot_C1_std.tsv`, `all_site_positional.tsv`, `all_site_positional_C1.tsv`, `all_site_positional_C1_broad.tsv` |
| `1e_specific_enrichment_hist` | S Fig 17e (germline, family, broad) | `all_site_percentiles.tsv`, `all_site_percentiles_boot_C1_broad.tsv`, `all_site_percentiles_boot_C1_std.tsv`, `all_site_specific.tsv`, `all_site_specific_C1.tsv`, `all_site_specific_C1_broad.tsv` |
| `2g_silent_control` | S Fig 17h | `silent_control30_C1.tsv` |
| `M_coupling_landscape_hist` | Fig 7d (germline, family, broad) | `focal30_C1_full.tsv`, `landscape30_HC_germline_C1_full.tsv`, `landscape30_LC_germline_C1_full.tsv`, `pct_boot30_C1.tsv` |
| `S_coupling_focal_scatter` | S Fig 17g | `coupling_wu_cao_D1.tsv`, `focal30_C1_full.tsv`, `landscape30_HC_broad_C1_full.tsv`, `landscape30_HC_family_C1_full.tsv`, `landscape30_HC_germline_C1_full.tsv`, `landscape30_LC_broad_C1_full.tsv`, `landscape30_LC_family_C1_full.tsv`, `landscape30_LC_germline_C1_full.tsv` |

Several tables serve more than one panel (`all_site_percentiles` three, `estimates` two, `residue_usage_v2` and `residue_usage_v2_donor` the three 1c notebooks): the analysis is one pipeline with one set of outputs drawn ten ways. The `_C1` and unsuffixed versions of a quantity are base and overlay (a default run reads both), not alternatives.

## 5. Plots

**With the shipped settings no notebook under `recurrence/` writes an image file.** Every notebook here has `MAKE_FIGURES = False` (or has no figure at all), and its plots appear as inline displays in the stored outputs. Set `MAKE_FIGURES = True` to write them, as PNG and PDF, into that notebook's own `images/` folder. The 152 published panels are written by the ten notebooks in `Figures/Figure_7-S_Figure_17/` (and the other notebooks of `Figures/`), not from `recurrence/`.

Published panels (`Figures/Figure_7-S_Figure_17/`, written on every run):

| panel | notebook | what it shows |
|---|---|---|
| Fig 7a (3 scopes) | `1d_positional_enrichment_hist` | positional enrichment (observed over S5F-expected) at every position of the load window, with the seven Omi-32 positions marked |
| Fig 7b | `1c_residue_usage_OAS` | residue composition at the focal Omi-32 positions (mutated residues), OAS, three bars per position, one per scope |
| Fig 7c | `1b_specific_enrichment` | I51Y observed over expected, with the empirical multi-hit null, per scope |
| Fig 7d (3 scopes) | `M_coupling_landscape_hist` | coupling landscape: load-matched co-mutation odds ratio over all position pairs, Omi-32 pairs marked |
| S Fig 17a, b | `1a_position_enrichment` | observed over expected at the seven positions, HC (a) and LC (b), Wu / OAS / Cao by scope |
| S Fig 17c, d | `1b_specific_enrichment` | single-step substitution enrichment, HC (c) and LC (d) |
| S Fig 17e (3 scopes) | `1e_specific_enrichment_hist` | enrichment of every single-step substitution at every site, histogram |
| S Fig 17f | `1c_residue_usage_Cao`, `1c_residue_usage_Wu` | residue composition at the focal positions, the two replication datasets |
| S Fig 17g | `S_coupling_focal_scatter` | focal-pair coupling across scopes (fold odds ratio, donor-bootstrap CIs) |
| S Fig 17h | `2g_silent_control` | replacement against silent-control coupling, and their ratio |

In `recurrence/` (off by default; plots are in the stored outputs):

| notebook | what it shows |
|---|---|
| `unpublished_analyses/2f_distance` | coupling against codon distance between the pair, running median and IQR, Omi-32 pairs highlighted |
| `unpublished_analyses/sensitivity_figures/S_coupling_adjusted` | residual histograms after regression adjustment for distance, mutability and pair class (supplement only) |
| `unpublished_analyses/sensitivity_figures/S_coupling_distance_sensitivity` | focal-pair percentile as the comparison set's maximum codon distance is varied |
| `unpublished_analyses/sensitivity_figures/S_depth_rarefaction` | rarefaction curves and depth tertiles: does the signal depend on sequencing depth |
| `unpublished_analyses/sensitivity_figures/S_estimator_comparison` | the focal quantities under clone-pooled, donor-balanced, GLMM marginal and two-stage estimators |
| `unpublished_analyses/earlier_analyses/F5_F7_donor_concentration_and_position58_by_epitope` | F5: donors against maximum antibodies from one donor per substitution; F7: position-58 recurrence by epitope class, IGHV3-33 |

The nine `sensitivity/` notebooks print tables and draw no figures.

**Call definition `W`.** `CALLDEF = 'W'` is supported in `1a_position_enrichment`, `M_coupling_landscape_hist` and `S_coupling_focal_scatter`. In the other six notebooks that offer it the W tables were never computed: `1c_residue_usage_*` stop with a `FileNotFoundError` naming `residue_usage_v2_W.tsv` (the informative case), while `1b_specific_enrichment` (a scope-count assertion) and `1d` / `1e` (an `AttributeError`) stop with uninformative errors. This is a known limitation, unchanged from before the restructure; the selector is left in place.

## 6. `pipeline/intermediates/`

`pipeline/intermediates/` holds the tables the scripts in `pipeline/code/` write (about 160 MB): the per-antibody somatic-mutation calls (`shm_calls_full.tsv`), the headline recurrence table, the coupling and landscape tables, the crosswalks and the intermediate tables of every analysis round, under `full_depth/` (with `lc_broad_igkv/`, `allsite_broad/`, `region_scheme/`). They are derived from the OAS source data (about 38 GB, public, not in this repository) and the Wu-lab and Cao tables. The clone-level parquet files (about 7.6 GB) are regenerated by the scripts and are not shipped; neither is the OAS download. The shipped tables are what the notebooks read, so the analysis can be looked at and the panels redrawn without the download; re-deriving the tables from the reads needs it (root `README.md`, "Data that is not in the repository").

## 7. Restarting the pipeline part-way

Running the scripts in `pipeline/code/` from the start works as before: each stage writes into `pipeline/intermediates/` and the next reads it there.

Restarting at a later script against the shipped tables **worked before this restructure and now needs one change**: some tables that the scripts read now live in `published/` or `sensitivity/` rather than in `pipeline/intermediates/`, so a script that reads one finds it only after its upstream stage has been re-run. To start part-way, change that script's read to `cfg.find(name)` (in `pipeline/code/00_config.py`: it looks in `pipeline/intermediates/`, `pipeline/intermediates/full_depth/`, `published/`, `sensitivity/tables/` and `sensitivity/selector_variants/`, and raises naming all five if the table is absent), or copy the table into `pipeline/intermediates/` first. `cfg.find` is read-only and must not be used to build a path that is written to. Many scripts also read the parquet files that are not shipped, so for those a part-way restart is not possible in any case.

## 8. Tables kept that must not be quoted

These stay because scripts read them; none feeds a published panel or a number in the text.

- `pipeline/intermediates/coupling_landscape.tsv`, `pipeline/intermediates/full_depth/landscape_{HC,LC}_{germline,family,broad}.tsv` and `landscape_omi32_percentiles.tsv`: the retired first-round coupling metric (S5F pair enrichment, approximately the sum of single-site enrichments). Superseded by the Mantel-Haenszel landscape; do not quote.
- `pipeline/intermediates/full_depth/coupling_ising_v2.tsv`, `coupling_load_null_v2_v1.tsv` and `landscape_mh_omi32_pairs_v2.tsv`: the total-load (not background-load) coupling tables, read by `23h3_coupling_epistasis_J_lbg.py` for its comparison. Superseded by the L_bg versions; do not quote.
