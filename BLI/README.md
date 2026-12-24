# BLI

Biolayer interferometry (BLI), apparent melting temperatures (thermal stability) and van't Hoff analysis of the Omi-32 antibodies (Figure 5 bars, Supplementary Figures 3b and 16). The drawing notebooks are in `Figures/Figure_5-S_Figure_11-S_Figure_16/` (`vant_hoff_replicate_analysis_v19_1.ipynb`, `tm_bar_plot_2.ipynb`); this folder holds their inputs, each notebook's header cell states inputs and outputs.

| folder / file | contents |
|---|---|
| `vant_hoff/` | `data/` (one folder per antibody, one Octet `.xlsx` report per replicate and temperature), `output/` (CSV outputs of the notebook; not shipped) |
| `Tm/` | `Tm_omi_input.csv` (replicate apparent melting temperatures), `environment.yml` |
| `steady_state/` | steady-state BLI runs per antigen and replicate (`<date>_Exp<n>_Omi_<antigen>_r<k>/`) and `Omi_BLI_steadystate_summary_AP.xlsx` |

## 1. What the analysis asks

What are the enthalpic and entropic contributions to binding of the germline, Omi-32 and the intermediate variants, estimated from the temperature dependence of the BLI affinity, how do the apparent melting temperatures of the variants compare, and do BLI affinities agree with BioPhy-Seq (drawn in `Figures/S_Figure_2-S_Figure_4/S_Figure_2c-4c.ipynb`)?

## 2. Methods

**Van't Hoff** (`Figures/Figure_5-S_Figure_11-S_Figure_16/vant_hoff_replicate_analysis_v19_1.ipynb`). Each temperature has several biological replicates, each a separate Octet report (sheet `Group Result Table`, columns `KD (M)` and `KD Error`). The notebook averages K_D across replicates at each temperature, uses the spread between replicates (not each fit's own error) as the K_D error entering the van't Hoff fit, and runs three analyses per antibody: linear (all data), linear excluding the temperature extremes, and nonlinear (with a heat-capacity change). The Figure 5 entropy panel shows T*dS (kJ/mol, T = 298.15 K) of the linear best-range fits (*`TdS`_ files; earlier `dS`_* files in J/mol/K are kept next to them and are not the panel). The notebook writes its CSV outputs to `vant_hoff/output/`, which is not shipped.

`data/` holds one Octet report per antibody, temperature and replicate: germline 22 (15-40 °C and 17-37 °C, both in 5 °C steps, two replicates each), Omi-32 24 (15 and 20 °C three replicates, the other nine temperatures two), I51Y and I51Y-S56G-Y59F 12 each (15-40 °C, two replicates). Figure 5f uses the linear best-range fit for all four antibodies.

**Melting temperature** (`tm_bar_plot_2.ipynb`). Reads one row per antibody (name, replicate Tm columns) and plots the mean with its SEM and the replicates as points. A different Tm table is used by Supplementary Figure 3b (`Figures/S_Figure_3/data/S_Figure_3b/tm_vals_omi32.csv`); both tables come from the same experiment (rep1 and rep2 are biological replicates); per-replicate values differ by up to 0.7 °C because different numbers of technical replicates were averaged.

**Steady-state BLI** is summarised in `steady_state/Omi_BLI_steadystate_summary_AP.xlsx` (hand-built).

## 3. Sensitivity checks

- Van't Hoff: three analyses per antibody (all data, extremes excluded, nonlinear with heat capacity) are computed in the notebook; the replicate-spread error model replaces the per-fit error.
- Two Tm tables for the same variants: see the note above.

*All BLI K_Ds fit using Sartorius analysis software, Van't Hoff and melting temperature analyses designed by AP using Claude Opus 5, code primarily written by Claude Sonnet 5
