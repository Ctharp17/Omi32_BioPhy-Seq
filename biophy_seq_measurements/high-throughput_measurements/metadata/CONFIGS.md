# Pipeline configurations

Four runs, four configs. Every config is the Snakefile's `config` and nothing else (file names, constant regions, fit settings, one declared correction)

## Running a set

Run from `biophy_seq_measurements/high-throughput_measurements/`. Either edit the `configfile:` line near the top of `Snakefile` to the config you want, or leave it and pass `--configfile metadata/config_<RUN>.yaml` on the command line; then `snakemake -j N` (environment `envs/ht-pipeline.yml`). `sequencing_data_dir` is a placeholder in every config and must point at the folder holding the SRA run folders (BioProject PRJNA1469908; `bash envs/fetch_data.sh sra`). Outputs land in `results_Omi-32/rerun/<RUN>/`, so a rerun never overwrites the shipped `results_Omi-32/raw_outputs/`.

| config | run | sample sheet | replicates |
|---|---|---|---|
| `config_psr.yaml` | PSR (polyreactivity) | `omi32_sample_sheet_PSR_r3-4.tsv` | j, l |
| `config_WH.yaml` | WH | `omi32_sample_sheet_WH_r1-2.tsv` | e, f |
| `config_BA1.yaml` | BA1 | `omi32_sample_sheet_BA1_r1-2.tsv` | d, i |
| `config_BA4.yaml` | BA4 | `omi32_sample_sheet_BA4_r1-2.tsv` | a, b |

The three antigen configs (`WH`, `BA1`, `BA4`) differ only in `experiment_name` and the two metadata file names; `config_psr.yaml` is the one that differs in fit settings.

## Keys that differ

| key | psr | WH | BA1 | BA4 | why |
|---|---|---|---|---|---|
| `bounds_3p` | logEC50_min=-5, logEC50_max=0.5, A_min=300, A_max=1.0e6, B_min=100, B_max=1.0e5 | logEC50_min=-12, logEC50_max=-7, A_min=100, A_max=1.0e5, B_min=100, B_max=1.0e4 | logEC50_min=-12, logEC50_max=-7, A_min=100, A_max=1.0e5, B_min=100, B_max=1.0e4 | logEC50_min=-12, logEC50_max=-7, A_min=100, A_max=1.0e5, B_min=100, B_max=1.0e4 | 3-parameter fit bounds; logEC50 range is in the unit of the solute |
| `bounds_4p` | logEC50_min=-5, logEC50_max=0.5, A_min=300, A_max=1.0e6, B_min=100, B_max=1.0e5, n_min=0.1, n_max=10 | absent | absent | absent | 4-parameter block; unused |
| `col_inline_indices` | list of 14 | list of 12 | list of 12 | list of 12 | inline column indices: PSR plates use 14 columns, the antigen plates 12 (the first 12 are identical) |
| `concat_lanes` | `False` | `True` | `True` | `True` | `false` for PSR (the config comment: false for single-lane runs), `true` for the antigen runs (lanes concatenated into `grouped_fastq/`) |
| `corrections` | list of 1 | absent | absent | absent | declared sample-sheet column swap (PSR replicate j, concentration 5); see `CORRECTIONS.md` |
| `experiment_name` | `results_Omi-32/rerun/PSR` | `results_Omi-32/rerun/WH` | `results_Omi-32/rerun/BA1` | `results_Omi-32/rerun/BA4` | output folder of the rerun (`results_Omi-32/rerun/<RUN>`) |
| `maxfev_4p` | `1000000` | absent | absent | absent | 4-parameter block; unused |
| `p0_3p` | logEC50=-3, A=1.0e4, B=1.0e2 | logEC50=-9, A=1.0e4, B=1.0e2 | logEC50=-9, A=1.0e4, B=1.0e2 | logEC50=-9, A=1.0e4, B=1.0e2 | 3-parameter fit start point; logEC50 is in the unit of the solute (see below) |
| `p0_4p` | logEC50=-3.0, A=1.0e4, B=1.0e2, n=1.0 | absent | absent | absent | 4-parameter (Hill) block; unused, `fit_hill` is false |
| `replicate_table_filename` | `metadata/replicate_info_omi-32_PSR_r3-4.tsv` | `metadata/replicate_info_omi-32_WH_r1-2.tsv` | `metadata/replicate_info_omi-32_BA1_r1-2.tsv` | `metadata/replicate_info_omi-32_BA4_r1-2.tsv` | the run's replicate table |
| `row_inline_indices` | list of 14 | list of 12 | list of 12 | list of 12 | inline row indices: PSR plates use 14 rows, the antigen plates 12 (the first 12 are identical) |
| `sample_table_filename` | `metadata/omi32_sample_sheet_PSR_r3-4.tsv` | `metadata/omi32_sample_sheet_WH_r1-2.tsv` | `metadata/omi32_sample_sheet_BA1_r1-2.tsv` | `metadata/omi32_sample_sheet_BA4_r1-2.tsv` | the run's sample sheet |

The two inline-index lists are equal on their first 12 entries: True (computed).

## Keys shared by all four configs

`allow_indels_in_barcode`, `are_indels_tolerated_in_primers`, `cytometry_data_dir`, `debug_mode`, `deduplicate_umis`, `do_plots`, `fit_hill`, `for_const_reg_1`, `for_const_reg_2`, `max_reads_per_file_if_debugging`, `maxfev_3p`, `min_number_counts`, `num_mutations`, `num_substitutions_tolerated_in_barcode`, `num_substitutions_tolerated_in_inline_idx`, `num_substitutions_tolerated_per_ten_bp`, `rev_const_reg_1`, `sequencing_data_dir`, `umi_length`, `variant_barcode_table`.

Values are identical across the four; read any config for them. The fits are all 3-parameter (`fit_hill: false` in every config); the 4-parameter blocks in `config_psr.yaml` (`p0_4p`, `bounds_4p`, `maxfev_4p`) are not used.

BA1 and BA4 were run with the same parse and fit settings as WH.

## Concentration conventions

`concentration_float` in the sample sheets is the negative log10 of the solute concentration, in the unit appropriate to the solute:

- **WH** (antigen): 7 to 12, in -log10(M) (antigen, molar).
- **BA1** (antigen): 7 to 12, in -log10(M) (antigen, molar).
- **BA4** (antigen): 7 to 12, in -log10(M) (antigen, molar).
- **PSR**: -0.5 to 5 in half-log steps, in -log10(mg/mL) (a pool of human proteins measured by mass), the same convention as the low-throughput titration.

In all four the no-solute sample is set to 14, well below the lowest real concentration, because the log of zero is undefined. The fitter negates x.

Concentration steps and bins per run, computed from the sample sheets:

| run | replicates | concentration labels (incl. F, unsorted) | sort bins | sheet rows | expression (F) rows |
|---|---|---|---|---|---|
| psr | j, l | 13 | 4 | 104 | 0 |
| WH | e, f | 8 | 8 | 72 | 16 |
| BA1 | d, i | 7 | 4 | 56 | 0 |
| BA4 | a, b | 9 | 6 | 70 | 12 |

## Which runs carry expression (F) sort bins

F rows in the shipped sheets (computed): psr: none; WH: {'e': 8, 'f': 8}; BA1: none; BA4: {'a': 6, 'b': 6}.

`results_Omi-32/cleaned_datasets/cleaned_affinities-expression.ipynb` median-matches **six expression replicates**: BA4 a and b, WH e and f (all from the sheets above), and replicates g and h of the 2025 run, which are expression-only records (`raw_outputs/20251022_expression_rep_g-h/`; flow exports in `Flow-data/Omi32_expression_{g,h}_gate_events/`). The PSR replicates j and l have no F bins and contribute no expression.

**BA1 has no expression sort in the dataset.** The BA1 sheet has no F rows and the BA1 Kd tables carry no expression column; the BA1 affinity QC uses the average expression of the six median-matched expression replicates: BA4 a and b, WH e and f, and g and h of the 2025 run.

*This markdown file was designed by CT using Claude Opus 5, constructed by Claude Sonnet 5, and further edited by CT
