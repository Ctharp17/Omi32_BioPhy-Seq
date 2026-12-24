# SUMMARY_06c -- load-line gradient (position 51 vs HCDR2 group)

Q1/Q2 fixes over the old quartile-binned Mantel-Haenszel test: background load excludes the outcome/exposure positions (51/55/58), and the load relationship is fit continuously instead of in quartile bins.

## germline_IGHV3-33
n = 255 antibodies, 72 donors (neither=172, single=66, both=17)
- Adjusted OR (both vs neither), load x group model: **5.33** [0.08, 375.83], p = 0.441; permutation p = 0.572; bootstrap 95% CI (np.float64(0.0), np.float64(329.88))
- No-interaction (parallel-shift) adjusted OR = 0.20 -- compare to **old MH OR = 1.02** (p=0.99, quartile-binned on raw, uncorrected n_mutations)
- Interaction (load x both): beta_bL = -0.2457, LRT p = 0.253 (no evidence load modulates the lift -- report the parallel-shift OR)
- Excess count (both, observed - load-predicted): -4.19, permutation p = 0.808, bootstrap 95% CI (-10.79, 0.61)
- Load fix diagnostic: mean total n_mutations (both) = 13.41 vs mean background L = 11.29; 23.5% of 'both' antibodies change load quartile when switching total->background

## family_IGHV3
n = 4014 antibodies, 164 donors (neither=2444, single=1316, both=254)
- Adjusted OR (both vs neither), load x group model: **1.24** [0.41, 3.73], p = 0.698; permutation p = 0.567; bootstrap 95% CI (np.float64(0.27), np.float64(2.85))
- No-interaction (parallel-shift) adjusted OR = 1.23 -- compare to **old MH OR = 1.21** (p=0.39, quartile-binned on raw, uncorrected n_mutations)
- Interaction (load x both): beta_bL = -0.0311, LRT p = 0.0028 (no evidence load modulates the lift -- report the parallel-shift OR)
- Excess count (both, observed - load-predicted): -5.81, permutation p = 0.732, bootstrap 95% CI (-17.1, 6.58)
- Load fix diagnostic: mean total n_mutations (both) = 16.17 vs mean background L = 13.97; 12.6% of 'both' antibodies change load quartile when switching total->background
