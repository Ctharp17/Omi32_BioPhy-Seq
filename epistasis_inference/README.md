# epistasis_inference

Inference of epistatic interactions between the 13 Omi-32 mutations from the measured phenotypes: nonlinear (global-epistasis) transformation, linear interaction models with cross-validated order selection, and the predicted phenotype of every genotype. Each notebook carries its own header cell (inputs, outputs); this README gives the question, the methods and the selection record for the final linear interaction models that were used for publication.

| folder | contents |
|---|---|
| `datasets_for_inference/` | `convert_files_for_epistasis.ipynb` assigns `pos1..pos13` and `num_mutations` to the cleaned measurement tables and writes `<phenotype>_epistasis.csv` (also a QC check of the binary genotype encodings) |
| `global_epistasis_inference/<phenotype>/<framework>/` | `global_ep_<phenotype>_FINAL.ipynb`: step 1, nonlinear link comparison and the linearized (latent) datasets |
| `linear_interaction_models/<phenotype>/<framework>/` | `epistasis_infer_and_predict_*.py` (step 2 fits and predictions), `<phenotype>_ep_orders_*.csv` (configuration: which models to fit and predict), `find_best_order_CVs/` (cross-validation), `model_coeffs/`, `predicted_phenotypes/`, `epistasis_heatmaps/` |

Phenotypes: `wuhan`, `ba1`, `ba4` (affinity), `expression`, `psr_half-log` (polyreactivity, current generation). Frameworks: `reference-based` (genotype coded 0/1, germline as reference) and `reference-free` (coded -1/+1). **The predicted phenotypes used in Figures 2-3 and the supplementary figures that use them are under `reference-based/predicted_phenotypes/`.**

## 1. What the analysis asks

How much of the variation of each phenotype across the 8,192 variants is additive, and how much is explained by pairwise and higher-order interactions between the mutations? Which interaction terms are significant after Bonferroni correction? What is the predicted phenotype of every genotype, including those with no measurement? Is the interaction structure the same when the data are first passed through a monotonic nonlinearity (global epistasis)? The coefficients feed Figure 4, Supplementary Figures 7-10 and the structural analysis of Figure 5; the predicted phenotypes feed Figures 2-3 and the pathway analysis.

## 2. Methods

Two analyses, in this order. Step 1 (global epistasis) produces the **latent-phenotype** models. Step 2 (cross-validated order selection) is what the figures read, through the **raw-phenotype** models, which apply no nonlinearity. Selection in both was made phenotype by phenotype; non-linear link functions were selected for highest r^2 (excluding the i-spline, which generally overfits the data but shows the maximum empircal r^2 that can be fit) and the 'best' truncated linear interaction models were selected per phenotype (where 'best' is the model that has the same cross-validation r^2 unless it is within error of the next-lowest model). The numbers below were audited against the shipped tables (step 2: the `CV_summaries/` tables; step 1: the stored outputs of the `global_ep_*_FINAL.ipynb` notebooks, rerun in the consolidated environment; the audit scripts themselves are not part of this repository).

*Data preparation.* `convert_files_for_epistasis.ipynb` is run once per dataset (set `in_csv` and `out_csv`). Never open and save a file with a `geno` column in a spreadsheet application (leading zeros are removed, long runs become scientific notation, which creates major artefacts in epistasis inference).

*Linear interaction models.* `epistasis_infer_and_predict_<phenotype>_<biochem|stat>.py` fits, for every row of the configuration CSV (`scope` full or pos4, `phenotype` raw or latent_<link>, `order`, `predict_phenotypes`), epistasis models of orders 1 to `order` by ordinary least squares on polynomial features of the binary genotype (0/1 for `biochem`, the reference-based encoding; -1/+1 for `stat`, the reference-free encoding). It exports the coefficients, covariance matrix and metadata to `model_coeffs/` and, when requested, the full 2^13 genotype predictions with uncertainty to `predicted_phenotypes/`. Confidence intervals of the coefficients are Bonferroni-corrected (alpha = 0.05 divided by the number of parameters). For the latent models the filename carries the link function and the version (`..._linearized_<link>_v<VERSION>_<encoding>.csv`; version 1 = full scope, version 2 = the S75G-restricted scope `pos4`).

*Thread caps.* The cross-validation notebooks set `OMP_NUM_THREADS` and `OPENBLAS_NUM_THREADS` to 4 before importing numpy (a stall of oversubscribed BLAS threads was seen with some numpy 2 / OpenBLAS builds). Run these notebooks in a real kernel or with `python script.py`; a runner that imports numpy before the first cell needs the two variables exported in the shell.

## Step 1: global epistasis (latent-phenotype models), `global_epistasis_inference/`
Global epistasis (step 1) fits a monotonic nonlinearity to each phenotype. Five functions were compared (power, logistic, exponential-saturation, Hill, and I-spline) and residual R-squared recorded for each. Hill was used by default: it is simple, widely used, and for four of the five phenotypes no alternative fit meaningfully better (the best non-I-spline alternative was ahead by at most 0.012 residual R-squared). I-splines were fit for comparison but deliberately not used in models for publication: their flexibility invites overfitting, but they are included to show that the simpler functions perform essentially as well and sets a ceiling for the amount of variance that can be explained by global epistasis. Expression is the one phenotype where a different function fit substantially better (logistic 0.373 vs Hill 0.203), and logistic was used there.

This choice affects only the latent-phenotype models. Every figure panel in the main analysis reads the raw-phenotype models, which apply no nonlinearity; the latent models appear only in S Fig 7.

Residual R-squared of each shape (step-1 comparison; best shape in bold; polyreactivity: Hill and logistic tie to four decimals):

| phenotype / scope | hill | logistic | exp_sat | power | I-spline | highest |
|---|---|---|---|---|---|---|
| wuhan, all data | 0.8182 | 0.8177 | **0.8256** | 0.7720 | 0.8255 | exp_sat |
| BA.1, all data | 0.7595 | 0.7589 | 0.7608 | 0.7502 | **0.7674** | ispline |
| BA.4, all data (full scope) | 0.8490 | 0.8496 | 0.8605 | 0.8064 | **0.8628** | ispline |
| BA.4, S75G-restricted | 0.7238 | 0.7313 | 0.7164 | 0.7127 | **0.7340** | ispline |
| expression, all data | 0.2027 | **0.3728** | 0.3692 | 0.2616 | 0.3675 | logistic |
| polyreactivity (psr_half-log), all data | **0.4571** | 0.4571 | 0.4502 | 0.4431 | 0.4309 | hill |

Sources: the `global_ep_<phenotype>_FINAL.ipynb` notebooks in `global_epistasis_inference/<phenotype>/<framework>/` as rerun in the consolidated environment (all 49 values that also exist in the originally stored notebook outputs are identical to four decimals). Rows for wuhan, BA.1, expression and polyreactivity are from the reference-based notebooks (reference-free gives identical values). The two BA.4 rows are different scopes and are not interchangeable: "all data" (`VERSION = 1`) comes from the **reference-free** notebook, "S75G-restricted" (`VERSION = 2`) from the **reference-based** notebook (the reference-based notebook was last run with `VERSION = 2`; its `VERSION = 1` comparison exists only as the PNG `ba4_nonlinear_comparison_v1_biochem.png`).

Which link each latent model uses is set in the `latent_<link>` row of the `<phenotype>_ep_orders_<framework>.csv` configuration file (Hill for wuhan, BA.1, BA.4 and polyreactivity; logistic for expression). Selection of the link was manual, phenotype by phenotype.

## Step 2: polynomial order (cross-validation), `linear_interaction_models/`
Cross-validation (`find_best_order_CVs/`, `determine_best_order_*.ipynb`) tests the order of the interaction model (orders 1-4). The model files the figures read are the `*_raw_*` ones (the model fit directly to the measured phenotype); the latent-transform fits are the alternative. For expression the raw fits substantially outperform the logistic latent fits at every order (order 3: test R2 0.42 raw vs 0.11 latent_logistic), so this is a result, not a default.

**Rule.** Take the lowest-order model whose cross-validated test R2 is within error of the best-performing order, where "within error" means the +/-1 SD bars overlap (gap between the means <= the sum of the two SDs).

| phenotype | production order | best order (test R2) | lowest order overlapping best | verdict |
|---|---|---|---|---|
| wuhan | 2 | 3 (0.8192 +/- 0.0135) | 2 | rule holds |
| ba1 | 3 | 3 (0.7997 +/- 0.0139) | 2 | boundary (below) |
| ba4 | 3 | 4 (0.8746 +/- 0.0101) | 3 | rule holds |
| expression | 2 | 3 (0.4225 +/- 0.0486) | 2 | rule holds, close call (below) |
| psr_half-log | 2 | 3 (0.5527 +/- 0.0196) | 2 | rule holds |

Two close calls:
- **BA.1.** Order 2's upper bar (0.78578059) and order 3's lower bar (0.78577431) overlap by 6e-6. The gap and the sum of the SDs agree to four significant figures, so this is a tie; order 3 was taken because the number of Bonferroni-significant coefficients increased from order 2 to order 3 (given that Bonferroni is a conservative correction, we assess that an increased coefficient account corresponds to a biophysically-relevant improvement in model performance).
- **Expression.** The overlap margin is 0.0009 (order 2 upper 0.3748, order 3 lower 0.3740). This is also a close call, but we went with the lower-order model given that model performance was significantly worse for this phenotype (and polyreactivity) than the affinity measurements and did not want to overfit the data.

Regardless of the rule or non-linear link function assessed, linear interaction models performed significantly better than additive models at predicting experimentally-determined phenotypes.

## 3. Sensitivity checks

- **Link function (step 1).** Five link shapes are compared by residual R-squared for each phenotype (table in step 1); the choice affects only the latent models (Supplementary Figure 7), not the figures that read the raw models.
- **Order selection (step 2).** The order rule and its two close calls (BA.1 and expression) are stated in step 2; the cross-validation tables are in `find_best_order_CVs/CV_summaries/` for every phenotype and framework.
- **Raw against latent models.** For expression the raw models outperform the logistic latent models at every order (step 2).
- **Reproducibility of the tables on rerun.** The cross-validation and global-epistasis tables reproduce to a relative 2.7e-6, not byte for byte (optimiser noise and BLAS reduction order); compare them with a relative tolerance of about 1e-5.
