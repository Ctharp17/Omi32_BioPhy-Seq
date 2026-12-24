# SUMMARY_06d -- HCDR2/LCDR1 coupling model (Wu dataset)

Load-adjusted Ising coupling model, generalizing 06c's single-outcome load-line to the full HCDR2 trio (+ LCDR1 pair), with clonotype/donor correction. See SPEC_06d_coupling.md.

## HCDR2 -- family tier
- **Wu-donor**: J_51_55=-0.276, J_51_58=0.507, J_55_58=-0.145, K=-0.187; pairwise-vs-saturated LRT p=0.524
- **Wu-clono_x_donor**: J_51_55=-0.153, J_51_58=0.292, J_55_58=-0.065, K=-0.462; pairwise-vs-saturated LRT p=0.205
- **Wu-clono_x_donor-collapse**: J_51_55=-0.056, J_51_58=0.320, J_55_58=0.001, K=-0.501; pairwise-vs-saturated LRT p=0.186

## HCDR2 -- germline tier
- **Wu-donor** **DESCRIPTIVE ONLY (Firth, small cell)**: J_51_55=0.121, J_51_58=0.304, J_55_58=0.441, K=-0.614; pairwise-vs-saturated LRT p=0.627
- **Wu-clono_x_donor** **DESCRIPTIVE ONLY (Firth, small cell)**: J_51_55=-0.069, J_51_58=0.386, J_55_58=0.684, K=-0.415; pairwise-vs-saturated LRT p=0.765
- **Wu-clono_x_donor-collapse** **DESCRIPTIVE ONLY (Firth, small cell)**: J_51_55=-0.064, J_51_58=0.385, J_55_58=0.704, K=-0.404; pairwise-vs-saturated LRT p=0.771

## LCDR1 -- family tier
- **Wu-donor**: J_28_32=-0.167
- **Wu-clono_x_donor**: J_28_32=-0.315
- **Wu-clono_x_donor-collapse**: J_28_32=-0.484

## LCDR1 -- germline tier
- **Wu-donor**: J_28_32=0.530
- **Wu-clono_x_donor**: J_28_32=0.272
- **Wu-clono_x_donor-collapse**: J_28_32=0.024

## Config comparison (clonal-expansion effect)
- J_51_55: raw=-0.276 -> inverse_clone=-0.153 (move=+0.124)
- J_51_58: raw=0.507 -> inverse_clone=0.292 (move=-0.215)
- J_55_58: raw=-0.145 -> inverse_clone=-0.065 (move=+0.080)
- K: raw=-0.187 -> inverse_clone=-0.462 (move=-0.275)