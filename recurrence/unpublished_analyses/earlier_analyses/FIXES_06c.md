# Fix-list — `06c_load_line_gradient.py` reporting/validity corrections

The script ran correctly and the results are sound; these are reporting and inference-validity
fixes, not re-analysis. Do not change the underlying model fits (Steps A–D) except where noted
in #2. Keep everything else identical and re-run; the numbers for the headline OR, excess, and
bootstrap should not move (only #2 changes a reported p-value, and #5 adds a row).

## 1. Interaction verdict wording is contradictory (SUMMARY_06c.md + stdout)

The summary prints the joint 2-df interaction LRT `p` next to a sentence about `beta_bL` that
says "no evidence load modulates the lift." These are different tests and currently read as a
contradiction (family: p=0.0028 printed, but the `both` interaction is n.s.).

Fix: report the two interaction terms **separately**, each with its own Wald test (see #2), and
word the verdict per-term:
- `both × load` (β_bL): the headline both-vs-neither contrast. If n.s., state "the both-vs-
  neither lift does not vary with load; parallel-shift OR is the summary."
- `single × load` (β_sL): report separately. At the family tier this is **significant and
  negative** — do not bury it under a "no interaction" verdict.
Drop the single combined "(no evidence...)" sentence that currently attaches the 2-df p to the
`both` term.

## 2. Interaction significance must be cluster-robust, not a naive LRT

`lrt_int_stat = 2*(m_full.llf - m_noint.llf)` ignores donor clustering, so its p is
anticonservative. Replace the interaction significance test with the **clustered Wald test**
from the already-fitted `cov_type="cluster"` model: report each interaction term's
coefficient, clustered SE, Wald z, p, and CI. (You can keep the LRT value in the QC table
labelled `lrt_naive_not_cluster_robust`, but the headline/verdict must use the clustered Wald
p.) The Step-B model is already fit with clustered SEs — just read the per-coefficient p-values
and CIs for `single:L` and `both:L` from it.

## 3. `MIN_GROUP_N` is too low for the germline tier

Germline `both` n=17 passed `MIN_GROUP_N=10` but is uninformative (OR CI [0.08, 376]). Raise
`MIN_GROUP_N` to 30 in `00_config.py`, OR add a second gate: if the bootstrap OR CI spans more
than, say, two orders of magnitude, hard-label the tier `descriptive_only=True` in all output
rows and skip its inferential sentences in SUMMARY. The germline tier should come out
descriptive-only either way; make the outputs say so explicitly rather than printing a
meaningless OR.

## 4. Cosmetic: bootstrap CIs render as `np.float64(...)`

In SUMMARY_06c.md the bootstrap CIs print as `(np.float64(0.27), np.float64(2.85))`. Cast to
plain float (or format with `f"[{lo:.2f}, {hi:.2f}]"`) before writing.

## 5. Compute `no_interaction_or` for the `single` group too

Currently only the `both` group gets a `no_interaction_or` row. Given the single group carries
the one significant effect, add the parallel-shift (no-interaction) adjusted OR + clustered CI
+ p for `single` as well, as its own row in `cooccurrence_load_line.tsv` and a line in SUMMARY.

## After fixing

Re-run `python3 code/06c_load_line_gradient.py`. Confirm: (a) family both-vs-neither adjusted
OR still ≈1.23 with p≈0.7; (b) the single-group no-interaction OR and its clustered p now
appear; (c) the interaction section reports clustered-Wald p for both `single:L` and `both:L`
separately; (d) germline tier is labelled descriptive-only; (e) no `np.float64` in SUMMARY.
Print a one-line confirmation of each.
