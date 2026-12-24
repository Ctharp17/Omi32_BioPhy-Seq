# Figures

Index of every published panel: figure, panel, file, and the notebook that draws it. **This file is generated** by
`python Figures/build_README.py` from `PANEL_MAP.tsv` and `panel_records.tsv`; do not edit it by hand
(`python Figures/build_README.py --check` fails if it has drifted).

Each notebook sits in the folder of its figure, runs with that folder as the working directory and writes the published
panel under its published name (`Figure_<n><letter>[_<variant>].png|pdf`, `S_Figure_<n><letter>...`). Each notebook starts
with a markdown cell that states what it does and which inputs it reads; that cell is the documentation of the analysis.
Renders that are not published are off by default (`MAKE_FIGURES = False`; set it to `True` and they are written to an
`unpublished_renders/` folder next to the notebook). Environment: `tharp2026-p4` (root `environment.yml`) unless the
notebook header says otherwise. Panels that are not listed here are assembled by hand and are not regenerated (root `README.md`, "Reproducing the panels").

152 panel files in 19 figures. A notebook name in the last column is relative to the repository root.

## Figure 2

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_2/Figure_2a` | png | `Figures/Figure_2/Figure_2a.ipynb` |
| b | `Figures/Figure_2/Figure_2b_ba1` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| b | `Figures/Figure_2/Figure_2b_ba4` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| b | `Figures/Figure_2/Figure_2b_expr` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| b | `Figures/Figure_2/Figure_2b_psr` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| b | `Figures/Figure_2/Figure_2b_wuhan` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_ba1_vs_ba4` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_ba1_vs_expression` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_ba1_vs_psr` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_ba1_vs_wuhan` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_colorbar_horizontal` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_colorbar_vertical` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| c | `Figures/Figure_2/Figure_2c_expression_vs_psr` | png | `Figures/Figure_2/Figure_2b-c.ipynb` |
| d | `Figures/Figure_2/Figure_2d` | png | `Figures/Figure_2/Figure_2d.ipynb` |

## Figure 3

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| b | `Figures/Figure_3-S_Figure_6/Figure_3b` | png | `Figures/Figure_3-S_Figure_6/Figure_3b.ipynb` |
| b | `Figures/Figure_3-S_Figure_6/tables/Figure_3b_ba1_summary_statistics` | csv | `Figures/Figure_3-S_Figure_6/Figure_3b.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_affinity_only` | pdf/png | `pathway_analysis/pathways_omi32_affinity-only_weak.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_antigen_capture` | pdf/png | `pathway_analysis/pathways_omi32_antigen-capture_weak.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_competitive_capture` | pdf/png | `pathway_analysis/pathways_omi32_competitive-capture_weak_v2.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_landscape_affinity_only` | pdf/png | `pathway_analysis/pathways_omi32_affinity-only_weak.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_landscape_antigen_capture` | pdf/png | `pathway_analysis/pathways_omi32_antigen-capture_weak.ipynb` |
| c | `Figures/Figure_3-S_Figure_6/Figure_3c_landscape_competitive_capture` | pdf/png | `pathway_analysis/pathways_omi32_competitive-capture_weak_v2.ipynb` |
| d | `Figures/Figure_3-S_Figure_6/Figure_3d` | png | `Figures/Figure_3-S_Figure_6/Figure_3d.ipynb` |
| d | `Figures/Figure_3-S_Figure_6/Figure_3d_colorbar` | png | `Figures/Figure_3-S_Figure_6/Figure_3d.ipynb` |

## Figure 4

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| b | `Figures/Figure_4/Figure_4b` | png | `Figures/Figure_4/Figure_4b.ipynb` |
| c | `Figures/Figure_4/Figure_4c` | png | `Figures/Figure_4/Figure_4c.ipynb` |
| c | `Figures/Figure_4/Figure_4c_colorbar_first_order` | png | `Figures/Figure_4/Figure_4c.ipynb` |
| c | `Figures/Figure_4/Figure_4c_colorbar_higher_order` | png | `Figures/Figure_4/Figure_4c.ipynb` |
| d | `Figures/Figure_4/Figure_4d` | png | `Figures/Figure_4/Figure_4d-f.ipynb` |
| e | `Figures/Figure_4/Figure_4e` | png | `Figures/Figure_4/Figure_4d-f.ipynb` |
| f | `Figures/Figure_4/Figure_4f` | png | `Figures/Figure_4/Figure_4d-f.ipynb` |

## Figure 5

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5a_ba1` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5a_expression` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5a_polyreactivity` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5b_ba1` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5b_expression` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5b_polyreactivity` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| e | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5e` | pdf/png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5e.ipynb` |
| f | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5f_TdS` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| f | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5f_dG` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| f | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5f_dH` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| g | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5g` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/tm_bar_plot_2.ipynb` |

## Figure 7

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_7-S_Figure_17/Figure_7a_broad` | pdf/png | `Figures/Figure_7-S_Figure_17/1d_positional_enrichment_hist.ipynb` |
| a | `Figures/Figure_7-S_Figure_17/Figure_7a_family` | pdf/png | `Figures/Figure_7-S_Figure_17/1d_positional_enrichment_hist.ipynb` |
| a | `Figures/Figure_7-S_Figure_17/Figure_7a_germline` | pdf/png | `Figures/Figure_7-S_Figure_17/1d_positional_enrichment_hist.ipynb` |
| b | `Figures/Figure_7-S_Figure_17/Figure_7b` | pdf/png | `Figures/Figure_7-S_Figure_17/1c_residue_usage_OAS.ipynb` |
| c | `Figures/Figure_7-S_Figure_17/Figure_7c` | pdf/png | `Figures/Figure_7-S_Figure_17/1b_specific_enrichment.ipynb` |
| d | `Figures/Figure_7-S_Figure_17/Figure_7d_broad` | pdf/png | `Figures/Figure_7-S_Figure_17/M_coupling_landscape_hist.ipynb` |
| d | `Figures/Figure_7-S_Figure_17/Figure_7d_family` | pdf/png | `Figures/Figure_7-S_Figure_17/M_coupling_landscape_hist.ipynb` |
| d | `Figures/Figure_7-S_Figure_17/Figure_7d_germline` | pdf/png | `Figures/Figure_7-S_Figure_17/M_coupling_landscape_hist.ipynb` |
| e | `Figures/Figure_7-S_Figure_17/Figure_7e_sequences` | pdf/png | `Figures/Figure_7-S_Figure_17/main_1b_setB_hcdr2_sequences.ipynb` |
| f | `Figures/Figure_7-S_Figure_17/Figure_7f` | pdf/png | `Figures/Figure_7-S_Figure_17/main_2_binding_rmsd_by_cdr.ipynb` |
| g | `Figures/Figure_7-S_Figure_17/Figure_7g` | pdf/png | `Figures/Figure_7-S_Figure_17/main_3_germline_vs_mature_by_cdr.ipynb` |

## Supplementary Figure 1

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| kde | `Figures/S_Figure_1/S_Figure_1_Abrilumab` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_BA1-AP03` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_CH65` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_Ixekizumab` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_Omi32` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_UCA860` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_Wuhan-AP01` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |
| kde | `Figures/S_Figure_1/S_Figure_1_germline` | pdf/png | `Figures/S_Figure_1/plot_kde_other_constructs.py` |

## Supplementary Figure 2

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_hist_ba1_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_hist_ba4_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_hist_expression` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_hist_psr` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_polyreactivity.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_hist_wuhan_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_scatter_ba1` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_scatter_ba4` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_scatter_psr` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_polyreactivity.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_scatter_wuhan` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2a_affinity_expression.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b_expression` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4b_expression.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b_polyreactivity` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4b_polyreactivity.ipynb` |
| c | `Figures/S_Figure_2-S_Figure_4/S_Figure_2c_bli_ht` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2c-4c.ipynb` |
| c | `Figures/S_Figure_2-S_Figure_4/S_Figure_2c_bli_lt` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2c-4c.ipynb` |

## Supplementary Figure 3

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_3/S_Figure_3a` | png | `Figures/S_Figure_3/S_Figure_3a.ipynb` |
| b | `Figures/S_Figure_3/S_Figure_3b` | png | `Figures/S_Figure_3/S_Figure_3b.ipynb` |

## Supplementary Figure 4

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_4a_ba1_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_4a_ba4_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_4a_expression` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_4a_polyreactivity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| a | `Figures/S_Figure_2-S_Figure_4/S_Figure_4a_wuhan_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_4b_affinity` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4a-4b.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_4b_expression` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4b_expression.ipynb` |
| b | `Figures/S_Figure_2-S_Figure_4/S_Figure_4b_polyreactivity` | pdf/png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2b-4b_polyreactivity.ipynb` |
| c | `Figures/S_Figure_2-S_Figure_4/S_Figure_4c` | png | `Figures/S_Figure_2-S_Figure_4/S_Figure_2c-4c.ipynb` |

## Supplementary Figure 5

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_5/S_Figure_5a` | pdf | `Figures/S_Figure_5/S_Figure_5a.ipynb` |
| b | `Figures/S_Figure_5/S_Figure_5b` | pdf | `Figures/S_Figure_5/S_Figure_5b.ipynb` |

## Supplementary Figure 6

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_3-S_Figure_6/S_Figure_6a_affinity_only` | pdf/png | `pathway_analysis/pathways_omi32_affinity-only_weak.ipynb` |
| a | `Figures/Figure_3-S_Figure_6/S_Figure_6a_antigen_capture` | pdf/png | `pathway_analysis/pathways_omi32_antigen-capture_weak.ipynb` |
| a | `Figures/Figure_3-S_Figure_6/S_Figure_6a_competitive_capture` | pdf/png | `pathway_analysis/pathways_omi32_competitive-capture_weak_v2.ipynb` |
| b | `Figures/Figure_3-S_Figure_6/S_Figure_6b_affinity_only` | pdf/png | `pathway_analysis/pathways_omi32_affinity-only_weak.ipynb` |
| b | `Figures/Figure_3-S_Figure_6/S_Figure_6b_antigen_capture` | pdf/png | `pathway_analysis/pathways_omi32_antigen-capture_weak.ipynb` |
| b | `Figures/Figure_3-S_Figure_6/S_Figure_6b_competitive_capture` | pdf/png | `pathway_analysis/pathways_omi32_competitive-capture_weak_v2.ipynb` |
| e | `Figures/Figure_3-S_Figure_6/S_Figure_6e` | png | `Figures/Figure_3-S_Figure_6/S-Figure_6e-g.ipynb` |
| f | `Figures/Figure_3-S_Figure_6/S_Figure_6f` | png | `Figures/Figure_3-S_Figure_6/S-Figure_6e-g.ipynb` |
| g | `Figures/Figure_3-S_Figure_6/S_Figure_6g` | png | `Figures/Figure_3-S_Figure_6/S-Figure_6e-g.ipynb` |

## Supplementary Figure 7

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_7/S_Figure_7a` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |
| b | `Figures/S_Figure_7/S_Figure_7b` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |
| c | `Figures/S_Figure_7/S_Figure_7c` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |
| d | `Figures/S_Figure_7/S_Figure_7d` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |
| e | `Figures/S_Figure_7/S_Figure_7e` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |
| f | `Figures/S_Figure_7/S_Figure_7f` | png | `Figures/S_Figure_7/S_Figure_7.ipynb` |

## Supplementary Figure 8

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| 8 | `Figures/S_Figure_8-S_Figure_9/S_Figure_8_ba1_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 8 | `Figures/S_Figure_8-S_Figure_9/S_Figure_8_ba4_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 8 | `Figures/S_Figure_8-S_Figure_9/S_Figure_8_expression` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 8 | `Figures/S_Figure_8-S_Figure_9/S_Figure_8_psr` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 8 | `Figures/S_Figure_8-S_Figure_9/S_Figure_8_wuhan_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |

## Supplementary Figure 9

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| 9 | `Figures/S_Figure_8-S_Figure_9/S_Figure_9_ba1_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 9 | `Figures/S_Figure_8-S_Figure_9/S_Figure_9_ba4_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 9 | `Figures/S_Figure_8-S_Figure_9/S_Figure_9_expression` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 9 | `Figures/S_Figure_8-S_Figure_9/S_Figure_9_psr` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |
| 9 | `Figures/S_Figure_8-S_Figure_9/S_Figure_9_wuhan_affinity` | png | `Figures/S_Figure_8-S_Figure_9/S_Figure_8-9.ipynb` |

## Supplementary Figure 10

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_10/S_Figure_10a` | png | `Figures/S_Figure_10/S_Figure_10.ipynb` |
| b | `Figures/S_Figure_10/S_Figure_10b` | png | `Figures/S_Figure_10/S_Figure_10.ipynb` |
| c | `Figures/S_Figure_10/S_Figure_10c` | png | `Figures/S_Figure_10/S_Figure_10.ipynb` |
| d | `Figures/S_Figure_10/S_Figure_10d_no_I51Y` | png | `Figures/S_Figure_10/S_Figure_10d.ipynb` |
| d | `Figures/S_Figure_10/S_Figure_10d_with_I51Y` | png | `Figures/S_Figure_10/S_Figure_10d.ipynb` |

## Supplementary Figure 11

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_11a_ba4` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_11a_wuhan` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_11b_ba4` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_11b_wuhan` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb` |

## Supplementary Figure 15

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/S_Figure_15/S_Figure_15a` | pdf/png | `Figures/S_Figure_15/S_Figure_15.ipynb` |
| b | `Figures/S_Figure_15/S_Figure_15b` | pdf/png | `Figures/S_Figure_15/S_Figure_15.ipynb` |
| c | `Figures/S_Figure_15/S_Figure_15c` | pdf/png | `Figures/S_Figure_15/S_Figure_15.ipynb` |
| d | `Figures/S_Figure_15/S_Figure_15d` | pdf/png | `Figures/S_Figure_15/S_Figure_15.ipynb` |

## Supplementary Figure 16

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16a_linear_alldata` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16a_linear_bestrange` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| a | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16a_nonlinear` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16b_linear_alldata` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16b_linear_bestrange` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| b | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16b_nonlinear` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| c | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16c_linear_alldata` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| c | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16c_linear_bestrange` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| c | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16c_nonlinear` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| d | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16d_linear_alldata` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| d | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16d_linear_bestrange` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |
| d | `Figures/Figure_5-S_Figure_11-S_Figure_16/S_Figure_16d_nonlinear` | png | `Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb` |

## Supplementary Figure 17

| panel | file | formats | producing notebook / script |
|---|---|---|---|
| a | `Figures/Figure_7-S_Figure_17/S_Figure_17a` | pdf/png | `Figures/Figure_7-S_Figure_17/1a_position_enrichment.ipynb` |
| b | `Figures/Figure_7-S_Figure_17/S_Figure_17b` | pdf/png | `Figures/Figure_7-S_Figure_17/1a_position_enrichment.ipynb` |
| c | `Figures/Figure_7-S_Figure_17/S_Figure_17c` | pdf/png | `Figures/Figure_7-S_Figure_17/1b_specific_enrichment.ipynb` |
| d | `Figures/Figure_7-S_Figure_17/S_Figure_17d` | pdf/png | `Figures/Figure_7-S_Figure_17/1b_specific_enrichment.ipynb` |
| e | `Figures/Figure_7-S_Figure_17/S_Figure_17e_broad` | pdf/png | `Figures/Figure_7-S_Figure_17/1e_specific_enrichment_hist.ipynb` |
| e | `Figures/Figure_7-S_Figure_17/S_Figure_17e_family` | pdf/png | `Figures/Figure_7-S_Figure_17/1e_specific_enrichment_hist.ipynb` |
| e | `Figures/Figure_7-S_Figure_17/S_Figure_17e_germline` | pdf/png | `Figures/Figure_7-S_Figure_17/1e_specific_enrichment_hist.ipynb` |
| f | `Figures/Figure_7-S_Figure_17/S_Figure_17f_cao` | pdf/png | `Figures/Figure_7-S_Figure_17/1c_residue_usage_Cao.ipynb` |
| f | `Figures/Figure_7-S_Figure_17/S_Figure_17f_wu` | pdf/png | `Figures/Figure_7-S_Figure_17/1c_residue_usage_Wu.ipynb` |
| g | `Figures/Figure_7-S_Figure_17/S_Figure_17g` | pdf/png | `Figures/Figure_7-S_Figure_17/S_coupling_focal_scatter.ipynb` |
| h | `Figures/Figure_7-S_Figure_17/S_Figure_17h` | pdf/png | `Figures/Figure_7-S_Figure_17/2g_silent_control.ipynb` |
