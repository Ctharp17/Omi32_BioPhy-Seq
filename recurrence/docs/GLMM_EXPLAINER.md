# How the recurrence-analysis GLMM works

Reference explainer for the donor-level Poisson–lognormal GLMM used for every primary (`glmm_marginal`) estimate in the
Omi-32 recurrence analysis. Code: `code/23_glmm_quad.py` (the model and fit) and `code/23e2_estimators.py` (estimators and the
donor bootstrap). Written 2026-11-18. The real-data numbers are OAS HC55 positional, germline, from `estimates.tsv` /
`donor_stats.parquet`. The toy example (Part B) was computed with an exact copy of `23_glmm_quad.py`.

- Part A: overview of the whole model
- Part B: a worked toy example with three donors, every step computed

---

# Part A — Overview

## A1. What goes in: three numbers per donor

The GLMM never sees individual clones. Earlier steps (`23_stats.py` / `23e1`) reduce each metric (a position, substitution or pair)
to three sums per donor:

- **n_d**: the donor's clones eligible at that position (callable, not masked, not screened out).
- **O_d**: how many show the event (positional: any replacement; specific: Omi-32's residue; CRP: Omi-32's residue among
single-step mutants).
- **E_d**: how many S5F expects. For positional and specific this is Σ over the donor's clones of the thinned probability 1 − (1 − p)^L.
For CRP it is Σ π over the single-step-mutated clones.

HC55 germline example: 75 donors, 115,979 clones, ΣO = 22,500, ΣE = 16,626. The donors are very uneven:

| | clones (n) | O | E | O/E |
|---|---|---|---|---|
| deepest donor | 7,772 | 277 | 301.7 | 0.92 |
| 2nd | 7,493 | 2,040 | 1,302.1 | 1.57 |
| 3rd | 6,673 | 1,008 | 717.1 | 1.41 |
| a 115-clone donor | 115 | 13 | 13.4 | 0.97 |
| smallest | 5 | 4 | 2.2 | 1.84 |

Clones per donor range from 5 to 7,772 (median 889), and per-donor O/E from 0.48 to 3.23 (median 1.30). The estimation problem is how
to combine 75 ratios of very different reliability.

## A2. The model

  **O_d ~ Poisson( E_d · e^{β + u_d} )**,  **u_d ~ Normal(0, σ²)**

Donor d's true enrichment is e^{β+u_d}. Its observed count is a Poisson draw around its expected count scaled by that enrichment.

- **log E_d is an offset** (a fixed coefficient of 1), so the model is about the ratio O/E.
- **β** is the log enrichment of a typical donor (u = 0).
- **u_d** is donor d's deviation from typical, on the log scale.
- **σ²** is how much donors genuinely differ beyond counting noise. It is estimated from the data.

This is the standard Poisson–lognormal random-intercept GLMM. In R it would be
`lme4::glmer(O ~ 1 + offset(log(E)) + (1|donor), family = poisson, nAGQ = 25)`. The repo implements it in about 100 lines of
numpy/scipy so that it runs in the BioPhy-Seq env.

## A3. The likelihood

The u_d values are never observed, so each donor's likelihood averages over all values u could take:

  L_d(β, σ²) = ∫ Poisson(O_d | E_d e^{β+u}) · Normal(u | 0, σ²) du

The total log-likelihood is Σ_d log L_d, and maximizing it over (β, σ²) is the fit. The integral has no closed form, so it is
computed numerically by quadrature.

## A4. Adaptive Gauss–Hermite quadrature (`nll`)

Plain Gauss–Hermite approximates ∫ f(x) e^{−x²} dx ≈ Σ_k w_k f(x_k) with 25 fixed nodes. Used naively it fails here: a donor with
O = 2,040 pins its u_d tightly, so the integrand is a spike far narrower than the node spacing. The adaptive version
(Liu & Pierce 1994) works per donor:

1. Find the donor's mode u₀ (`_donor_modes`). This maximizes O·(β+u) − E·e^{β+u} − u²/(2σ²). The code uses Newton's method from
u = 0, at most 25 iterations, steps clipped to ±5; the function is concave.
2. Compute the curvature there, h = μ₀ + 1/σ², where μ₀ = E·e^{β+u₀}.
3. Place the nodes u_k = u₀ + √(2/h)·x_k.
4. Integral ≈ Σ_k w_k · e^{x_k²} · f(u_k) · √(2/h). The e^{x_k²} factor undoes the Hermite weight.
5. Work in log-sum-exp, to avoid underflow at large counts.

## A5. Optimization (`fit`)

- The parameters are β and log σ (keeping σ² positive).
- Bounds: β ∈ [−20, 20]; log σ ∈ [−7, 1.5], i.e. σ² from about 8×10⁻⁷ to 20.
- The method is scipy L-BFGS-B, from three fixed starts: β₀ = log((ΣO + 0.5)/ΣE) with log σ = 0.1, 0.5 and −2.5. The best is kept.
- There are no random numbers, so the fit is deterministic.
- If log σ ends at its lower bound, σ² ≈ 0 and the fit is noted `sigma2_at_boundary`. The model has then collapsed to clone pooling.
- Donors with E_d = 0 are dropped; donors with O_d = 0 are kept. At least 10 donors with E > 0 are required, otherwise the row is
written as `glmm_not_fit`. Cao has no donors, so no GLMM is fitted for it.

HC55 germline: β = 0.2442, σ² = 0.0914.

## A6. Conditional vs marginal

- **Conditional** = e^β = 1.277: the median donor.
- **Marginal** = e^{β + σ²/2} = 1.336: the average over the donor population. This is the primary estimate.

| estimator | HC55 germline |
|---|---|
| clone_pooled | 1.353 |
| donor_balanced | 1.345 |
| two_stage_dl | 1.288 |
| **glmm_marginal** | **1.336** [1.246, 1.433] |
| glmm_conditional | 1.277 |

## A7. How it weights donors

This is an approximation for intuition; the fit uses the exact likelihood. Donor d's information about β is roughly
w_d ≈ 1/(σ² + 1/μ_d), which is capped at 1/σ² (≈ 11 at σ² = 0.091):

| donor | E_d | approx. weight | clone_pooled weight (∝ E) |
|---|---|---|---|
| 2nd deepest | 1,302 | ~10.9 | 1,302 |
| 115-clone donor | 13.4 | ~6.7 | 13.4 |
| smallest | 2.2 | ~2.2 | 2.2 |

Under clone pooling the deep donor counts about 97× the 115-clone donor; under the GLMM it counts about 1.6×. Once a donor's
own noise is below σ², more clones tell you about that donor, not about the population. With small σ² the weights behave like
clone_pooled; with large σ² they approach equal weighting, with very small donors still down-weighted.

## A8. Confidence intervals: the donor bootstrap (`23e2.process_group`)

1. Resample the donors with E > 0, with replacement, keeping the same number of donors.
2. Refit the full GLMM, warm-started at the full-data estimate.
3. Repeat 2,000 times (`N_BOOTSTRAP`) and take the 2.5th / 97.5th percentiles of the marginal (and conditional) log estimates.
4. At least 50 successful refits are required.
5. The seed is the CRC32 of the cell key plus `RANDOM_SEED = 20261008`, so the CIs are reproducible.

The bootstrap propagates the uncertainty in σ², and is robust to a non-lognormal donor distribution and to within-donor dependence.
The old VB fit (`glmm_marginal_vb`) gave nearly the same point estimate (1.340), but a model-based CI of [1.326, 1.354] that treats
σ² as known. That is about 7× narrower than the bootstrap's [1.246, 1.433].

## A9. Validation (`self_test`)

Simulated data: 60 donors with E log-uniform on 0.2–300, 30 replicates each, under three scenarios: the null (σ² = 0); β = 0.5,
σ² = 0.30; and β = −0.3, σ² = 1.0. The fit must recover β and σ² within tolerance, and refitting the same data must give
bit-identical results.

## A10. Assumptions and limits

1. Donor effects are lognormal.
2. Counts are Poisson within a donor (an approximation to a sum of small-probability Bernoullis).
3. Clones are independent given the donor. Related clones violate this; the bootstrap protects the CI.
4. E is treated as known, so S5F error is not propagated. Percentiles cancel a constant error.
5. Study and protocol effects are folded into u_d.
6. σ² is less certain with fewer donors (LC germline has about 29–31).

## A11. Applying it to CRP

The same fit, with O_d = Omi-32-residue clones among the donor's single-step mutants, and E_d = Σ π over those mutants. The true model
is binomial (a share cannot exceed 1). For a single shared rate the Poisson and binomial MLEs give the same ratio of sums, and
the bootstrap CI does not depend on the Poisson variance, so the effect of the mismatch is small. It is largest for high-π residues.

**Methods paragraph:** *Enrichment was estimated with a donor-level Poisson–lognormal generalized linear mixed model with the
S5F-expected count as offset, O_d ~ Poisson(E_d·exp(β + u_d)), u_d ~ N(0, σ²), fit by maximum likelihood with 25-node adaptive
Gauss–Hermite quadrature (Liu & Pierce 1994). We report the population-average (marginal) enrichment exp(β + σ²/2), with 95%
confidence intervals from 2,000 donor-bootstrap refits.*

---


# Part B — Toy example: three donors, one full fit

Computed with an exact copy of `23_glmm_quad.py` (toy script in the Cowork scratchpad). The real pipeline requires at least 10
donors; three are used here only to keep the arithmetic followable.

## B0. Data

| donor | clones (n) | O | E | O/E |
|---|---|---|---|---|
| A (small) | 50 | 6 | 8 | 0.75 |
| B (medium) | 500 | 128 | 80 | 1.60 |
| C (deep) | 5,000 | 960 | 800 | 1.20 |

clone_pooled = 1,094/888 = **1.232** (C holds 90% of E). donor_balanced = Σ(O/n)/Σ(E/n) = **1.183**.

## B1. Starting guesses

β₀ = ln((1,094 + 0.5)/888) = **0.2091** (e^{0.2091} = 1.23). The three σ starts (log σ = 0.1, 0.5, −2.5) give NLL 16.78, 17.87 and
14.00.

## B2. One complete likelihood evaluation, at β = 0.2091, σ = 0.25 (σ² = 0.0625)

**B2a. The integrand.** With λ = E·e^{β+u}, f(u) = Poisson(O | λ) × Normal(u | 0, σ²), so

  log f(u) = O·(β+u) + O·ln E − λ − ln(O!) − ½·ln(2πσ²) − u²/(2σ²)

**B2b. Donor A's peak (Newton).** The slope is g = O − λ − u/σ² and the curvature is h = λ + 1/σ².

- Iteration 1 from u = 0: λ = 8·e^{0.2091} = 9.86; g = 6 − 9.86 − 0 = −3.86; h = 9.86 + 16 = 25.86; step = −0.149, so u = −0.149.
- Iteration 2: u = −0.15355. Iteration 3 changes nothing.
- **u₀ = −0.1536.** The data pull below typical, the bell curve pulls toward 0, and the peak is where they balance.

**B2c. Width.** λ₀ = 8·e^{0.0555} = 8.457; h = 8.457 + 16 = **24.46**; width 1/√h = **0.202**.

| donor | peak u₀ | λ₀ | h = λ₀ + 1/σ² | width 1/√h |
|---|---|---|---|---|
| A | −0.154 | 8.5 | 24.5 | **0.202** |
| B | +0.232 | 124.3 | 140.3 | **0.084** |
| C | −0.026 | 960.4 | 976.4 | **0.032** |

**B2d. Nodes**, u_k = u₀ + √(2/h)·x_k (x_k from −6.16 to +6.16):

| x_k | −6.16 | −2.71 | 0 | +2.71 | +6.16 |
|---|---|---|---|---|---|
| A: u_k | −1.92 | −0.93 | −0.15 | +0.62 | +1.61 |
| log f | −34.7 | −8.7 | −1.95 | −10.1 | −52.7 |
| C: u_k | −0.31 | −0.15 | −0.03 | +0.10 | +0.25 |
| log f | −38.6 | −10.9 | −3.89 | −11.5 | −45.6 |

Hand check of A at its peak: 0.333 + 12.477 − 8.457 − 6.579 + 0.468 − 0.189 = **−1.947**, which matches the code.

**B2e. Each donor's integral**, L_d ≈ Σ w_k e^{x_k²} f(u_k) √(2/h):

| donor | log L_d | L_d | brute-force check |
|---|---|---|---|
| A | −2.628 | 0.072 | −2.628 ✓ |
| B | −4.914 | 0.0073 | −4.914 ✓ |
| C | −6.414 | 0.0016 | −6.414 ✓ |

These agree with scipy's general integrator to about 12 decimals. C's probability is small only because any exact count near 960 is
unlikely; what matters is how these probabilities change with β and σ².

**B2f. Combine:** log L = −13.956, so NLL = **13.956**.

## B3. The search (L-BFGS-B)

| evaluation | β | σ² | NLL |
|---|---|---|---|
| start | 0.209 | 1.221 | 16.78 |
| | −0.014 | 0.0066 | 21.31 |
| | 0.118 | 0.144 | 14.53 |
| | 0.963 | 0.0026 | 116.2 |
| | 0.315 | 0.057 | 14.03 |
| | 0.270 | 0.027 | 13.65 |
| | 0.263 | 0.016 | 13.586 |
| final | **0.2616** | **0.0164** | **13.5862** |

39 evaluations over 8 iterations; all three starts reach the same answer to 6 decimals. The NLL landscape:

| β \ σ² | 0.01 | 0.05 | 0.10 | 0.20 |
|---|---|---|---|---|
| 0.15 | 14.60 | 14.00 | 14.26 | 14.76 |
| 0.25 | **13.65** | 13.85 | 14.25 | 14.79 |
| 0.35 | 14.24 | 14.12 | 14.47 | 14.95 |

## B4. Result

β = 0.2616, σ² = 0.0164 (σ = 0.128). Conditional = e^{0.2616} = **1.299**; marginal = e^{0.2698} = **1.310**.

| estimator | estimate |
|---|---|
| donor_balanced | 1.183 |
| clone_pooled | 1.232 |
| **GLMM marginal** | **1.310** |
| GLMM conditional | 1.299 |

## B5. Why it landed there

| donor | raw O/E | GLMM estimate e^{β+u₀} | |
|---|---|---|---|
| A (6 events) | 0.75 | **1.22** | pulled most of the way toward typical |
| B (128 events) | 1.60 | **1.49** | pulled a little |
| C (960 events) | 1.20 | **1.21** | barely moves |

This is **shrinkage**: a noisy donor's ratio is mostly noise, so the model trusts the population, while a precise donor is trusted
almost as is.

| donor | GLMM weight (≈ 1/(σ² + 1/λ)) | clone_pooled weight |
|---|---|---|
| A | 8% | 1% |
| B | **38%** | 9% |
| C | **54%** | **90%** |

The GLMM (1.31) is above clone pooling (1.23) because pooling lets C's 1.20 dominate, while the GLMM caps C's influence at 1/σ² ≈ 61
(C is at 57) and lets B's 1.60 count. A is down-weighted for its noise. With more disagreement between donors, σ² would be larger,
the cap lower, and the weights closer to equal.

## B6. The bootstrap

Draw 3 donors with replacement (e.g. B, C, C), redo C1–C4, and record the marginal. Do this 2,000 times; the 2.5th and 97.5th
percentiles are the CI. With 3 donors the CI is very wide, which is correct, and is one reason the code requires at least 10.

**In one sentence:** for each candidate (β, σ²), the code computes how probable each donor's count is after allowing for every
true enrichment it might have, sums the log-probabilities, and the optimizer finds the (β, σ²) that make all the counts jointly
most probable. The averaging step is what trusts precise donors more, shrinks noisy ones toward the group, and stops any one deep
donor from dominating.
