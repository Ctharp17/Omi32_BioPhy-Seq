# pathway_analysis

Evolutionary pathway analysis of the Omi-32 lineage on the measured genotype-phenotype landscapes (Figure 3 and Supplementary Figures 5 and 6), and the force-directed layout of the library and its interactive browser. The notebooks carry their own header cell (inputs, outputs, figures drawn); this README states the model.

| folder / file | contents |
|---|---|
| `pathways_omi32_<model>_<strong|weak>.ipynb` | one notebook per fitness model and selection strength (competitive capture has `_v2` notebooks) |
| `affinity_only/`, `antigen_capture/`, `competitive_antigen_capture/` | result tables (`strong_data/` or `strong_norm_data/`, `weak_data/` or `weak_norm_data/`: path likelihoods, edge-bootstrap tables, mutation-order probabilities) and unpublished renders folders |
| `force-directed-layouts/` | `browser-Omi32_predicted.ipynb`, the layout data and the static files of the browser (published at https://amphilli.github.io/Omi32_browser_git/) |

## 1. What the analysis asks

Which of the 13! mutational orders from germline to Omi-32 are favoured when fitness is set by the measured phenotypes, and does the answer depend on what selection acts on (affinity only, antigen capture, competitive capture with the polyspecificity reagent) and on how strong selection is? Figure 3b counts uphill paths, 3c shows the most likely paths, 3d the probability of each mutation at each step, 3e the layout of variant probability, Supplementary Figure 5 the overlap of uphill paths and steps between models, Supplementary Figure 6 the least likely paths and the effect of antigen and reagent concentration.

## 2. Methods

**Landscape.** All 2^13 = 8,192 variants are nodes. Phenotypes are the values predicted for every genotype by the selected raw-phenotype interaction models of `epistasis_inference/linear_interaction_models/<phenotype>/reference-based/predicted_phenotypes/` (Wuhan-Hu-1, BA.1 and BA.4 affinity, expression, half-log polyreactivity / PSR); the single-antigen scenario used in the paper is BA.1 (`SINGLE_ANTIGEN_SCENARIOS = ['ba1']`). Edges join genotypes that differ by one mutation. `GERMLINE_NONBINDING = False` because the predicted data let the germline bind.

**Fitness models** (`fitness_model`): `affinity` (fitness is log10 affinity), `capture` (antigen capture: affinity and expression), `competitive_capture` (capture with competition from the polyspecificity reagent, so polyreactivity lowers fitness). At the concentrations set in the notebooks (`ANTIGEN_CONCENTRATION = 1e-20` M, `PSR_CONCENTRATION = 1e10` M) the fitness difference of a step is linear in the change of log10 affinity (+ log10 expression for the capture models, - log10 PSR for competitive capture); the concentrations can be changed to explore the non-linear regime (Supplementary Figure 6e-g, `Figures/Figure_3-S_Figure_6/S-Figure_6e-g.ipynb`). With `NORMALIZE_PHENOTYPES = True` the expression and PSR ranges are rescaled to the affinity range so the phenotypes weigh equally.

**Selection strength** (`selection_strength`): `strong` is a step function (a step with positive fitness change has fixation probability 1, otherwise 0: uphill paths only); `weak` uses the Kimura fixation probability with N = 20 and gamma = 0.5; `moderate` N = 1000, gamma = 1.0 (not used for the published panels). The transition probability of a single-mutation step is its fixation probability (`get_fixation_probability`); the path-likelihood and normalisation code is in the notebook.

**Paths and uncertainty.** All sequential orders from germline to Omi-32 are enumerated through the contexts in `all_contexts`, iterated in sorted order so that rerunning gives byte-identical tables. Measurement uncertainty is propagated by `Nbootstrap = 10` perturbed landscapes (independent random streams from `BOOTSTRAP_MASTER_SEED = 42`; the same replicate index gives the same perturbation in every model). For strong selection, all uphill paths are equally likely, so the "most / least likely" displays use a random sample of 1,000 viable paths (`NUM_BEST_PATHS`, `NUM_WORST_PATHS`) and the mutation-order probabilities are computed from uphill steps.

**Outputs.** The weak notebooks write the published panels (`Figures/Figure_3-S_Figure_6/Figure_3c_*`, `S_Figure_6a/b_*`, `Figure_3c_landscape_*`) under their published names; the strong notebooks write only tables (they feed Figure 3b and Supplementary Figure 5, drawn in `Figures/Figure_3-S_Figure_6/Figure_3b.ipynb`, `Figures/S_Figure_5/`). Other renders are off (`MAKE_FIGURES = False`) and go to `unpublished_renders/` when switched on.

**Force-directed layout.** `force-directed-layouts/browser-Omi32_predicted.ipynb` builds the layout from edge weights computed from the BA.1 affinity data and overlays the other datasets; the same code can weight the layout from the other datasets.

**Environment.** `tharp2026-p4` (`envs/environment.yml`); the layout notebook also runs there (`envs/force-directed-layout.yml` is the original environment).

## 3. Sensitivity checks

- Selection strength: every model is run under strong and weak selection; the strong-against-weak comparison of uphill paths and steps is Supplementary Figure 5 and Figure 3b.
- Fitness model: affinity-only, antigen capture and competitive capture are run on the same landscapes (Figure 3c, 3d).
- Antigen and reagent concentration: Supplementary Figure 6e-g.
- Edge bootstrap: the `omi-32_edges_*_bootstrap<k>.csv` tables in each result folder.
- Row-order determinism: the notebooks iterate `sorted(all_contexts)`, so two consecutive runs write byte-identical tables; set `PYTHONHASHSEED=0` to compare across runs.
