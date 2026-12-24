"""
14_position_s5f_enrichment.py -- SPEC_11 Part A (amends SPEC_10): position-
level S5F-corrected "any-substitution" enrichment, the position-level
analogue of 08_targeting_null.py Part 3 / 13_family_enrichment.py's
substitution-specific enrichment, summed over destination residues. Adds the
targeting-corrected track for R1-A ("is each position mutated more than AID
5-mer targeting predicts?").

Does NOT reimplement the S5F model -- reuses, by plain pd.read_csv, the
already-computed per-(allele, chain, kabat_pos) table:
  result/shm_targeting_null.tsv  -- `p_pos_replacement_share` IS exactly
                                     P_any_sub(pos)_ab (08 Part 1's own
                                     docstring: "this position's share of
                                     total_replacement_propensity", i.e. the
                                     S5F probability that A replacement lands
                                     at this position, already summed over
                                     all destination residues).
Reuses, by dynamic import (seqproc._load_module), without modification:
  code/06d_coupling.py -- load_oas_standardized_table
  code/seqproc.py      -- position_to_integer

Population: OAS-switched (`load_oas_standardized_table('switched')`) per
SPEC_11's own instruction (not a judgment call here -- the spec names this
population explicitly for all S5F work).

JUDGMENT CALL (per-position coverage denominator): `standardized_oas.tsv`
carries a per-antibody `covered_positions` string (which Kabat labels this
specific read actually reached), independent of the chain-wide
`covers_nodes` gate baked into load_oas_standardized_table (which only
checks the 51/55/58/28/32 node positions). For "any substitution at position
P", an antibody whose read never reached P cannot be called mutated OR
unmutated there -- it must be excluded from BOTH the observed and expected
sums for that position, exactly as 07_position_profile.py's own convention
("a position-specific denominator... donors actually covered at that
position"). This script applies that same per-position coverage gate; the
`n_donors` column is therefore POSITION-SPECIFIC (donors covered at that
position), not a constant per tier/chain/confuser combination.

NOTE (case convention): `shm_targeting_null.tsv`'s insertion-code Kabat
labels are uppercase ('52A', from the ANARCI germline reference row), while
`standardized_oas.tsv`'s `mutations`/`covered_positions` strings use
lowercase ('52a') -- the same case mismatch 08/13's `has_exact` already
handles with `.lower()`. All position matching here is done case-
insensitively for the same reason; output `kabat_pos` labels keep
shm_targeting_null.tsv's own (uppercase) casing.

JUDGMENT CALL (bootstrap, performance only, NOT a different statistic): the
donor-clustered bootstrap (resample whole donors with replacement, N_BOOT
times -- identical algorithm to d06.cluster_bootstrap / 13's
bootstrap_enrichment_ci) is applied here across ALL positions of a
population AT ONCE (one (n_antibodies x n_positions) matrix per population,
one bootstrap loop), rather than once per position as 13 did once per
substitution. With up to ~98 positions x 6 populations, 98 separate
d06.cluster_bootstrap calls per population would repeat the same donor-
resampling index construction ~98x for no reason; batching shares one set of
resampled donor-cluster indices across all position columns per bootstrap
draw -- mathematically identical per-position CIs, ~100x less compute.

JUDGMENT CALL (germline_aa / heterogeneity at a position): for a position
present in multiple alleles (family tier, or even multiple germline-gene
alleles e.g. IGHV3-33*01..*08), `germline_aa` is reported as the MODE germline
residue among antibodies actually covered at that position (weighted by
antibody count, not by allele count); `germline_heterogeneous_flag` is True
iff more than one distinct germline residue is observed among those same
covered antibodies. This is a simple positional pooling-honesty flag (does
"any substitution at this position" span more than one germline amino acid
across the family), separate from and coarser than 13's substitution-level
'heterogeneous_codon_low_confidence' flag (which checks within-same-residue
codon-reachability) -- the position-level "any substitution" event doesn't
require same-germline-residue restriction at all (per spec), so this flag is
descriptive only, not a restriction.

Output: result/position_s5f_enrichment.tsv -- one row per
(chain, kabat_pos, tier, confuser_excluded): chain, kabat_pos, tier,
confuser_excluded, germline_aa, observed, expected, enrichment,
enrich_ci_low, enrich_ci_high, n_donors, is_omi32_position, n_terminal_flag,
germline_heterogeneous_flag.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
load_oas_standardized_table = d06.load_oas_standardized_table
position_to_integer = seqproc.position_to_integer

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP
CONFUSER_GENES = ['IGHV3-72', 'IGHV3-73', 'IGHV3-43', 'IGHV3-9']

OMI32_POSITIONS = {(c, p) for c, p, *_ in cfg.OMI32_MUTATIONS}


def sort_key(pos):
    return (position_to_integer(pos), pos)


def cluster_bootstrap_matrix(ew, obs, donor, rng, n_boot):
    """Donor-clustered bootstrap, same resampling algorithm as
    d06.cluster_bootstrap, batched across all position columns of `ew`/`obs`
    (shape n_antibodies x n_positions) at once. Returns (ci_low, ci_high),
    one value per position column."""
    clusters = np.unique(donor)
    idx_by_cluster = {c: np.flatnonzero(donor == c) for c in clusters}
    n_pos = ew.shape[1]
    boot = np.full((n_boot, n_pos), np.nan)
    for b in range(n_boot):
        sampled = rng.choice(clusters, size=len(clusters), replace=True)
        idx = np.concatenate([idx_by_cluster[c] for c in sampled])
        exp_b = ew[idx, :].sum(axis=0)
        obs_b = obs[idx, :].sum(axis=0)
        with np.errstate(invalid='ignore', divide='ignore'):
            boot[b, :] = np.where(exp_b > 0, obs_b / exp_b, np.nan)
    ci_low = np.full(n_pos, np.nan)
    ci_high = np.full(n_pos, np.nan)
    for j in range(n_pos):
        col = boot[:, j]
        col = col[~np.isnan(col)]
        if len(col):
            ci_low[j], ci_high[j] = np.nanpercentile(col, [2.5, 97.5])
    return ci_low, ci_high


def compute_tier(chain, tier, confuser_excluded, pop, e_pivot, aa_pivot, positions, rng):
    pop = pop.copy()
    pop['n_mutations'] = pop['n_mutations'].astype(float)
    covered_sets = pop['covered_positions'].apply(
        lambda s: set(x.lower() for x in s.split(',')) if s else set())
    mut_sets = pop['mutations'].apply(
        lambda m: set(tok[1:-1].lower() for tok in m.split(',')) if m else set())
    alleles = pd.Series(pop['germline_allele'].to_numpy())
    n_mut = pop['n_mutations'].to_numpy()
    donor = pop['donor'].astype(str).to_numpy()
    n = len(pop)
    n_pos = len(positions)

    obs = np.zeros((n, n_pos), dtype=float)
    ew = np.zeros((n, n_pos), dtype=float)
    germline_aa_out = [np.nan] * n_pos
    het_flag = [False] * n_pos
    n_donors_out = np.zeros(n_pos, dtype=int)

    for j, pos in enumerate(positions):
        pl = pos.lower()
        cov_col = covered_sets.apply(lambda s, pl=pl: pl in s).to_numpy()
        mut_col = mut_sets.apply(lambda s, pl=pl: pl in s).to_numpy() & cov_col
        obs[:, j] = mut_col.astype(float)

        if pos in e_pivot.columns:
            e_vals = alleles.map(e_pivot[pos]).fillna(0.0).to_numpy()
        else:
            e_vals = np.zeros(n)
        ew[:, j] = e_vals * n_mut * cov_col

        if pos in aa_pivot.columns and cov_col.any():
            aa_vals = alleles[cov_col].map(aa_pivot[pos]).dropna()
        else:
            aa_vals = pd.Series([], dtype=object)
        if len(aa_vals):
            vc = aa_vals.value_counts()
            germline_aa_out[j] = vc.idxmax()
            het_flag[j] = vc.shape[0] > 1
        n_donors_out[j] = pop.loc[cov_col, 'donor'].nunique() if cov_col.any() else 0

    expected = ew.sum(axis=0)
    observed = obs.sum(axis=0)
    with np.errstate(invalid='ignore', divide='ignore'):
        enrichment = np.where(expected > 0, observed / expected, np.nan)

    ci_low, ci_high = cluster_bootstrap_matrix(ew, obs, donor, rng, N_BOOT)

    rows = []
    for j, pos in enumerate(positions):
        rows.append({
            'chain': chain, 'kabat_pos': pos, 'tier': tier,
            'confuser_excluded': confuser_excluded, 'germline_aa': germline_aa_out[j],
            'observed': int(observed[j]), 'expected': float(expected[j]),
            'enrichment': float(enrichment[j]), 'enrich_ci_low': float(ci_low[j]),
            'enrich_ci_high': float(ci_high[j]), 'n_donors': int(n_donors_out[j]),
            'is_omi32_position': (chain, pos) in OMI32_POSITIONS,
            'n_terminal_flag': position_to_integer(pos) <= cfg.N_TERMINAL_CUTOFF,
            'germline_heterogeneous_flag': het_flag[j],
        })
    return pd.DataFrame(rows)


def main():
    cfg.ensure_dirs()
    df = load_oas_standardized_table('switched')
    full_props = pd.read_csv(cfg.RESULT / 'shm_targeting_null.tsv', sep='\t',
                              dtype={'kabat_pos': str})
    pos_profile = pd.read_csv(cfg.RESULT / 'position_profile.tsv', sep='\t',
                               dtype={'kabat_pos': str})

    seed_seq = np.random.SeedSequence(RANDOM_SEED)
    all_rows = []

    for chain in ('HC', 'LC'):
        germline_gene = cfg.OMI32_HV if chain == 'HC' else cfg.OMI32_LV
        family_prefix = 'IGHV3-' if chain == 'HC' else 'IGKV3-'
        chain_pop_all = df[df.chain == chain]
        props_chain = full_props[full_props.chain == chain]

        e_pivot = props_chain.pivot_table(index='germline_allele', columns='kabat_pos',
                                           values='p_pos_replacement_share', aggfunc='first')
        aa_pivot = props_chain.pivot_table(index='germline_allele', columns='kabat_pos',
                                            values='germline_aa', aggfunc='first')

        positions_germline = sorted(
            props_chain[props_chain.germline_allele.str.startswith(germline_gene)]['kabat_pos'].unique(),
            key=sort_key)
        positions_family = sorted(props_chain['kabat_pos'].unique(), key=sort_key)

        print(f"\n{chain}: germline tier {len(positions_germline)} positions, "
              f"family tier {len(positions_family)} positions")

        # ---- reconciliation check vs position_profile.tsv (germline tier) --
        pp_pos_lower = set(x.lower() for x in pos_profile[pos_profile.chain == chain]['kabat_pos'])
        germ_pos_lower = set(p.lower() for p in positions_germline)
        extra = germ_pos_lower - pp_pos_lower
        print(f"  position-set reconciliation ({chain}, germline tier) vs position_profile.tsv: "
              f"{'OK (subset)' if not extra else 'MISMATCH, extra=' + str(sorted(extra))}")

        # ---- germline tier ----
        pop_germ = chain_pop_all[chain_pop_all.germline_gene == germline_gene]
        seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
        rng = np.random.default_rng(seed)
        out_germ = compute_tier(chain, 'germline', False, pop_germ, e_pivot, aa_pivot,
                                 positions_germline, rng)
        all_rows.append(out_germ)
        print(f"  germline tier: n_antibodies={len(pop_germ)}, n_donors(overall)="
              f"{pop_germ['donor'].nunique()}")

        # ---- family tier, both confuser settings ----
        pop_fam_base = chain_pop_all[chain_pop_all.germline_gene.str.startswith(family_prefix)]
        for confuser_excluded in (True, False):
            pop_fam = pop_fam_base if not confuser_excluded else \
                pop_fam_base[~pop_fam_base.germline_gene.isin(CONFUSER_GENES)]
            seed = int(seed_seq.spawn(1)[0].generate_state(1)[0])
            rng = np.random.default_rng(seed)
            out_fam = compute_tier(chain, 'family', confuser_excluded, pop_fam, e_pivot, aa_pivot,
                                    positions_family, rng)
            all_rows.append(out_fam)
            print(f"  family tier confuser_excluded={confuser_excluded!s:5}: "
                  f"n_antibodies={len(pop_fam)}, n_donors(overall)={pop_fam['donor'].nunique()}")

    out = pd.concat(all_rows, ignore_index=True)
    out_path = cfg.RESULT / 'position_s5f_enrichment.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")

    print("\n" + "=" * 70)
    print("CHECK -- Omi-32 positions' S5F any-substitution enrichment, both chains/tiers:")
    omi = out[out.is_omi32_position].sort_values(['chain', 'kabat_pos', 'tier', 'confuser_excluded'])
    print(omi[['chain', 'kabat_pos', 'tier', 'confuser_excluded', 'germline_aa', 'observed',
               'expected', 'enrichment', 'enrich_ci_low', 'enrich_ci_high', 'n_donors']]
          .to_string(index=False))

    print("\nI51Y context (position 51 is position-level, not substitution-level -- expect "
          "NONZERO enrichment here even though the I51Y substitution itself is S5F-inaccessible "
          "and its substitution-specific enrichment in enrichment_vs_targeting.tsv/"
          "enrichment_germline_vs_family.tsv is undefined):")
    p51 = out[(out.chain == 'HC') & (out.kabat_pos == '51') & (out.tier == 'germline')]
    print(p51[['chain', 'kabat_pos', 'germline_aa', 'observed', 'expected', 'enrichment',
               'enrich_ci_low', 'enrich_ci_high']].to_string(index=False))

    print("\nDone.")


if __name__ == "__main__":
    main()
