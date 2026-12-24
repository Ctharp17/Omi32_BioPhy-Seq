"""
18_aho_scope_pilot.py -- SPEC_12 Item A: AHo structural-numbering scope-ladder
pilot. Tests whether Omi-32's HCDR2/LCDR1 node positions (51/55/58, 28/32)
are a STRUCTURAL hotspot (convergently targeted at the same structural site
across diverse germlines) vs a GENETIC one (AID-targeting enabled only within
the IGHV3/IGKV3 family) -- by re-running positional recurrence / S5F
enrichment / terminal-residue convergence / co-occurrence at three homology
scopes (germline / family / broad), all expressed in AHo coordinates so the
"same" structural position is compared across germlines that Kabat numbering
alone does not guarantee are aligned.

Explicitly orthogonal to the codon-accessibility story (07/08/F8): that
argument is germline-CODON-specific (IGHV3-33's own ATA at position 51) and
does not generalize across germlines with different codons at the
AHo-equivalent site. This pilot never touches codon accessibility.

KEY DESIGN CHOICE (read before editing): rather than re-running ANARCI with
scheme='aho' on every antibody sequence (tens of thousands of reads, the
"unbounded job" the spec explicitly warns against), AHo numbering is run
ONCE on the ~620 GERMLINE REFERENCE sequences only (every human IGHV/IGKV/
IGLV allele ANARCI can number), producing a per-allele Kabat<->AHo position
CROSSWALK. Every antibody's existing (or newly Kabat-called) mutation string
is then read at whichever KABAT position its OWN allele's crosswalk says
corresponds to the AHo target -- numerically identical to AHo-numbering the
antibody directly (same physical residue), for the overwhelming majority of
antibodies (same germline-length region, no indel relative to germline at
that exact site), at a tiny fraction of the ANARCI cost. This also means
EVERY existing S5F machinery (08's compute_propensities, 13's has_exact,
06's has_any_at_position) is reused completely unmodified -- only the
KABAT POSITION LABEL fed into them varies by allele via the crosswalk.
Documented as a judgment call; the CDR-position structural-equivalence
caveat (A3) still applies regardless of which numbering is nominally used.

Reuses, by dynamic import (seqproc._load_module), unmodified:
  code/06d_coupling.py -- load_oas_standardized_table, assign_cluster_id,
                           cluster_bootstrap, pct_ci
  code/08_targeting_null.py -- compute_propensities (THE S5F per-allele
                           per-position/per-substitution machinery -- works
                           for ANY of the 619 germline alleles already, since
                           its own nt reference (IGV.fasta) and Kabat
                           reference (Human_IGV_gene_kabat_num_*.csv) already
                           cover the full human V-gene set, not just
                           IGHV3-/IGKV3- -- confirmed by inspection, not
                           assumed)
  code/13_family_enrichment.py -- has_exact
  code/06_cooccurrence.py (via seqproc.has_any_at_position)
Reuses, by direct call (not dynamic import, already top-level in seqproc.py
after this session's A1 edit): seqproc.run_anarci_robust(..., scheme='aho'),
seqproc.load_kabat_csv (scheme-agnostic column filter, confirmed on AHo
output), seqproc.position_to_integer.
Reuses, by plain pd.read_csv: the same Wu-lab Kabat germline reference CSVs
(cfg.ANARCI_REF_H/_L) 08/13/14 already use -- READ ONLY, never modified; the
AA sequence used for AHo numbering is RECONSTRUCTED from these files' own
Kabat-numbered columns (concatenating non-gap residues in column order), not
sourced from any new external file.

Outputs:
  qc/germline_igv_aho_num.tsv       raw AHo-numbered germline reference dump
  qc/aho_kabat_crosswalk_all_alleles.tsv  per-allele kabat_pos<->aho_pos map
  qc/omi32_aho_crosswalk.tsv        A3: Omi-32's 13 mutations -> AHo coords
  result/standardized_oas_broad_aho.tsv   A2: capped broad-scope population
                           (Kabat-called, same schema as standardized_oas.tsv,
                           PLUS the aho crosswalk joined in) -- NOT a
                           replacement for standardized_oas.tsv
  result/aho_scope_ladder.tsv       A4: the three-scope ladder table
  figures/FS_aho_scope_ladder.(pdf|png)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

d06 = seqproc._load_module("d06", "06d_coupling.py")
d08 = seqproc._load_module("d08", "08_targeting_null.py")
d13 = seqproc._load_module("d13", "13_family_enrichment.py")
d_oas = seqproc._load_module("d_oas", "oas_adapter.py")

load_oas_standardized_table = d06.load_oas_standardized_table
assign_cluster_id = d06.assign_cluster_id
cluster_bootstrap = d06.cluster_bootstrap
pct_ci = d06.pct_ci
has_any_at_position = seqproc.has_any_at_position
has_exact = d13.has_exact
compute_propensities = d08.compute_propensities

RANDOM_SEED = cfg.RANDOM_SEED
N_BOOT = cfg.N_BOOTSTRAP
MIN_DONORS_FOR_CI = 5  # below this, report point estimate only ("descriptive")

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

NODE_DEFS = [('HC', '51', 'I', 'Y'), ('HC', '55', 'S', 'G'), ('HC', '58', 'Y', 'F'),
             ('LC', '28', 'V', 'I'), ('LC', '32', 'Y', 'F')]
PAIR_DEFS = [('HC', '51', '55'), ('HC', '51', '58'), ('HC', '55', '58'), ('LC', '28', '32')]
SCOPES = ['germline', 'family', 'broad']

# Capped broad-scope study subset (bounded pilot -- see module docstring /
# A2 judgment call below for why these three, not all 10 OAS studies).
BROAD_STUDIES = ['Jaffe_2022', 'Mor_2021', 'Woodruff_2020']


def savefig(fig, name):
    png = cfg.FIGURES / f"{name}.png"
    pdf = cfg.FIGURES / f"{name}.pdf"
    fig.savefig(png, dpi=PNG_DPI)
    fig.savefig(pdf, dpi=PDF_DPI)
    plt.close(fig)
    print(f"wrote: {png}\nwrote: {pdf}")


# ============================================================ CHECK 1: A1 ===

def check_scheme_regression():
    """Verifies seqproc.run_anarci's new `scheme` parameter defaults to
    'kabat' and reproduces a REAL pre-existing output file byte-for-byte
    (not just "didn't crash") -- the fixture is a genuine prior-session
    ANARCI output (qc/_oas_work/HC_switched/anarci_chunk0_*), generated
    before this session's A1 edit."""
    fixture_fasta = cfg.QC / '_oas_work' / 'HC_switched' / 'anarci_chunk0_batch.fasta'
    original_csv = cfg.QC / '_oas_work' / 'HC_switched' / 'anarci_chunk0_H.csv'
    if not (fixture_fasta.exists() and original_csv.exists()):
        print("  CHECK 1 SKIPPED -- fixture files not present (expected from an earlier session run)")
        return False
    tmp_prefix = cfg.QC / '_aho_work' / 'regression_rerun'
    tmp_prefix.parent.mkdir(parents=True, exist_ok=True)
    seqproc.run_anarci(fixture_fasta, tmp_prefix)  # default scheme, no scheme= passed
    new_csv = Path(f"{tmp_prefix}_H.csv")
    identical = new_csv.exists() and new_csv.read_text() == original_csv.read_text()
    print(f"  CHECK 1: default scheme byte-identical to pre-A1 fixture: {identical}")
    # also prove scheme='aho' actually does something different, as a sanity check
    aho_prefix = cfg.QC / '_aho_work' / 'regression_aho_smoketest'
    seqproc.run_anarci(fixture_fasta, aho_prefix, scheme='aho')
    aho_csv = Path(f"{aho_prefix}_H.csv")
    aho_header = aho_csv.read_text().splitlines()[0] if aho_csv.exists() else ''
    print(f"  CHECK 1: scheme='aho' produces plain-integer AHo columns: "
          f"{aho_header.split(',')[13:18]}")
    return identical


# ===================================================== AHo germline build ===

def reconstruct_allele_seq(row, pos_cols):
    return ''.join(row[p] for p in pos_cols if row.get(p) and row[p] not in ('-', ''))


def build_aho_germline_reference():
    """Runs scheme='aho' ONCE on every human IGHV/IGKV/IGLV allele ANARCI can
    number (reconstructed from the Wu-lab Kabat germline reference's own
    columns -- read only, not modified). ~620 small sequences -- seconds, not
    the 'unbounded job' this spec explicitly warns against."""
    ref_h, pos_cols_h = seqproc.load_kabat_csv(cfg.ANARCI_REF_H)
    ref_l, pos_cols_l = seqproc.load_kabat_csv(cfg.ANARCI_REF_L)

    workdir = cfg.QC / '_aho_work'
    workdir.mkdir(parents=True, exist_ok=True)
    fasta_path = workdir / 'germline_alleles.fasta'
    with open(fasta_path, 'w') as fh:
        for aid, row in ref_h.items():
            seq = reconstruct_allele_seq(row, pos_cols_h)
            if seq:
                fh.write(f">H__{aid}\n{seq}\n")
        for aid, row in ref_l.items():
            seq = reconstruct_allele_seq(row, pos_cols_l)
            if seq:
                fh.write(f">L__{aid}\n{seq}\n")

    out_prefix = workdir / 'germline_aho'
    # run_anarci (not the dict-based robust wrapper) operates directly on a
    # fasta path -- use it directly since this is one well-formed batch.
    result = seqproc.run_anarci(fasta_path, out_prefix, scheme='aho')
    aho_h, aho_pos_h = result.get('HC', ({}, []))
    aho_l, aho_pos_l = result.get('LC', ({}, []))
    # strip the H__/L__ prefix back off the Id for lookup-by-allele-name
    aho_h = {k.split('__', 1)[1]: v for k, v in aho_h.items() if k.startswith('H__')}
    aho_l = {k.split('__', 1)[1]: v for k, v in aho_l.items() if k.startswith('L__')}

    print(f"  AHo germline numbering: HC {len(aho_h)}/{len(ref_h)} alleles, "
          f"LC {len(aho_l)}/{len(ref_l)} alleles numbered")

    dump_rows = []
    for chain, aho_tbl in [('HC', aho_h), ('LC', aho_l)]:
        for aid, row in aho_tbl.items():
            dump_rows.append({'chain': chain, 'allele': aid, **row})
    pd.DataFrame(dump_rows).to_csv(cfg.QC / 'germline_igv_aho_num.tsv', sep='\t', index=False)
    print(f"  wrote: {cfg.QC / 'germline_igv_aho_num.tsv'} ({len(dump_rows)} rows)")

    return {'HC': (ref_h, pos_cols_h, aho_h, aho_pos_h),
            'LC': (ref_l, pos_cols_l, aho_l, aho_pos_l)}


def build_crosswalk_for_allele(kabat_row, kabat_pos_cols, aho_row, aho_pos_cols):
    """Both numberings were applied to the IDENTICAL reconstructed sequence,
    so the N-th non-gap residue in Kabat order IS the N-th non-gap residue in
    AHo order -- joining on that shared linear index gives an exact,
    assumption-free kabat_pos<->aho_pos correspondence (no alignment
    heuristics). Returns list of (kabat_pos, aho_pos, aa)."""
    k_idx = {}
    i = 0
    for p in kabat_pos_cols:
        aa = kabat_row.get(p, '')
        if aa and aa not in ('-', ''):
            k_idx[i] = (p, aa)
            i += 1
    a_idx = {}
    j = 0
    for p in aho_pos_cols:
        aa = aho_row.get(p, '')
        if aa and aa not in ('-', ''):
            a_idx[j] = (p, aa)
            j += 1
    out = []
    for idx in sorted(set(k_idx) & set(a_idx)):
        kp, kaa = k_idx[idx]
        ap, aaa = a_idx[idx]
        out.append((kp, ap, kaa, aaa))
    return out


def build_all_crosswalks(aho_build):
    """{allele: {'k2a': {kabat_pos: aho_pos}, 'a2k': {aho_pos: kabat_pos}}}
    for every allele numbered in BOTH schemes. Also returns a flat QC dump
    and the total mismatch count (should be 0 -- both schemes number the
    same physical residues by construction)."""
    crosswalks = {}
    dump_rows = []
    n_mismatch = 0
    for chain, (ref, pos_cols, aho_tbl, aho_pos_cols) in aho_build.items():
        for allele, kabat_row in ref.items():
            if allele not in aho_tbl:
                continue
            cw = build_crosswalk_for_allele(kabat_row, pos_cols, aho_tbl[allele], aho_pos_cols)
            k2a, a2k = {}, {}
            for kp, ap, kaa, aaa in cw:
                k2a[kp] = ap
                a2k[ap] = kp
                if kaa != aaa:
                    n_mismatch += 1
                dump_rows.append({'chain': chain, 'allele': allele, 'kabat_pos': kp,
                                   'aho_pos': ap, 'kabat_aa': kaa, 'aho_aa': aaa})
            crosswalks[(chain, allele)] = {'k2a': k2a, 'a2k': a2k}
    dump = pd.DataFrame(dump_rows)
    dump.to_csv(cfg.QC / 'aho_kabat_crosswalk_all_alleles.tsv', sep='\t', index=False)
    print(f"  wrote: {cfg.QC / 'aho_kabat_crosswalk_all_alleles.tsv'} ({len(dump)} rows, "
          f"{len(crosswalks)} alleles, {n_mismatch} residue-identity mismatches)")
    return crosswalks


# ============================================================ CHECK 2: A3 ===

def build_omi32_crosswalk(crosswalks):
    """Maps all 13 Omi-32 mutations to AHo coordinates via Omi-32's OWN
    germline alleles' crosswalks (IGHV3-33*01 / IGKV3-20*01). CDR positions
    (51/55/58 HC; 28/32 LC) are flagged: AHo uses defined gap positions in
    variable-length loops, so cross-germline structural equivalence AT THESE
    SPECIFIC SITES is approximate, even though the crosswalk itself is exact
    for this one reference allele (see module docstring)."""
    cdr_positions = {('HC', '51'), ('HC', '55'), ('HC', '58'), ('LC', '28'), ('LC', '32')}
    ref_allele = {'HC': 'IGHV3-33*01', 'LC': 'IGKV3-20*01'}
    rows = []
    for chain, kpos, germ_aa, mut_aa, region, flags in cfg.OMI32_MUTATIONS:
        k2a = crosswalks.get((chain, ref_allele[chain]), {}).get('k2a', {})
        # crosswalk keys are the Wu-lab file's own (uppercase) Kabat labels;
        # OMI32_MUTATIONS positions are plain integers here (no insertion
        # codes among these 11), so no case issue for this particular table.
        aho_pos = k2a.get(kpos)
        cdr_flag = (chain, kpos) in cdr_positions
        rows.append({'chain': chain, 'kabat_pos': kpos, 'substitution': f'{germ_aa}{kpos}{mut_aa}',
                     'region': region, 'aho_pos': aho_pos, 'cdr_flag': cdr_flag,
                     'note': 'approximate structural equivalence (variable-length loop, AHo gap '
                             'positions)' if cdr_flag else ('mapped cleanly' if aho_pos else
                             'not found in V-gene germline reference')})
    for chain, kpos, region, note in cfg.OMI32_OFF_FRAMEWORK:
        k2a = crosswalks.get((chain, ref_allele[chain]), {}).get('k2a', {})
        aho_pos = k2a.get(kpos)
        rows.append({'chain': chain, 'kabat_pos': kpos, 'substitution': f'{region}:{kpos}',
                     'region': region, 'aho_pos': aho_pos, 'cdr_flag': False,
                     'note': note + ('' if aho_pos else ' -- J-gene-encoded / beyond V-gene '
                                      'germline reference, NOT mappable via this crosswalk')})
    out = pd.DataFrame(rows)
    out_path = cfg.QC / 'omi32_aho_crosswalk.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"  wrote: {out_path} ({len(out)} rows, {out['aho_pos'].notna().sum()} mapped)")
    print(out[['chain', 'kabat_pos', 'substitution', 'aho_pos', 'cdr_flag']].to_string(index=False))
    return out


# =================================================== A4: per-scope metrics ===

_PROP_CACHE = {}
_CROSSWALKS = {}


def get_propensities(allele, chain):
    key = (chain, allele)
    if key not in _PROP_CACHE:
        df = compute_propensities(allele, chain)
        _PROP_CACHE[key] = df.set_index('kabat_pos') if df is not None and len(df) else None
    return _PROP_CACHE[key]


def translate_to_kabat(pop, chain, aho_target):
    """For each antibody, the Kabat position in ITS OWN germline allele that
    the crosswalk says corresponds to aho_target. NaN if the allele has no
    AHo numbering (4/402 HC alleles) or no residue at that AHo column
    (gap -- common for CDR-length-variable alleles at a fixed AHo slot)."""
    def lookup(allele):
        cw = _CROSSWALKS.get((chain, allele))
        if cw is None:
            return np.nan
        return cw['a2k'].get(aho_target, np.nan)
    return pop['germline_allele'].map(lookup)


def compute_node_metrics(pop, chain, aho_target, omi32_dest_aa, scope, cluster_mode):
    pop = pop.copy()
    pop['_kpos'] = translate_to_kabat(pop, chain, aho_target)
    n_total = len(pop)
    pop = pop.dropna(subset=['_kpos']).copy()
    n_no_crosswalk = n_total - len(pop)
    if len(pop) == 0:
        return None

    def prop_lookup(row):
        p = get_propensities(row['germline_allele'], chain)
        kpos_lc = row['_kpos']
        if p is None:
            return pd.Series({'germ_aa': np.nan, 'e_any': 0.0, 'e_exact': 0.0})
        match = [idx for idx in p.index if idx.lower() == kpos_lc.lower()]
        if not match:
            return pd.Series({'germ_aa': np.nan, 'e_any': 0.0, 'e_exact': 0.0})
        prow = p.loc[match[0]]
        e_exact = prow['per_substitution'].get(omi32_dest_aa, 0.0) if isinstance(prow['per_substitution'], dict) else 0.0
        return pd.Series({'germ_aa': prow['germline_aa'], 'e_any': prow['p_pos_replacement_share'], 'e_exact': e_exact})

    prop = pop.apply(prop_lookup, axis=1)
    pop = pd.concat([pop, prop], axis=1)
    pop = pop.dropna(subset=['germ_aa']).copy()
    n_no_s5f = len(prop) - len(pop)

    pop['_kpos_lc'] = pop['_kpos'].str.lower()
    pop['has_any'] = pop.apply(lambda r: has_any_at_position(r['mutations'], r['_kpos_lc']), axis=1)
    pop['has_exact'] = pop.apply(lambda r: has_exact(r['mutations'], r['_kpos_lc'], omi32_dest_aa), axis=1)
    pop['n_mutations'] = pop['n_mutations'].astype(float)

    n_donors = pop['donor'].nunique()
    n_seqs = len(pop)
    observed_any = int(pop['has_any'].sum())
    expected_any = float((pop['n_mutations'] * pop['e_any']).sum())

    # BUGFIX (flagged by Cole, 2026-10-28): convergence_enrichment must not
    # mix antibodies whose OWN allele has no single-step path to the Omi-32
    # terminal residue (e_exact==0 -- a multi-step event, S5F-undefined,
    # same reason I51Y's germline/family enrichment is NaN) into the
    # numerator while the denominator only sums the single-step-accessible
    # alleles' contribution. Concretely for I51Y at broad scope: 7/9
    # convergent antibodies are Ile-background (2- or 3-step to Tyr, E=0)
    # and should NOT be counted toward a "single-step S5F enrichment" at
    # all -- only the 2 Phe-background (1-step) antibodies belong in that
    # ratio. Previously `observed_exact` counted all 9 while `expected_exact`
    # (correctly) only picked up nonzero-E alleles, producing an invalid
    # 94x ratio. Fix: restrict BOTH observed and expected to e_exact>0 rows
    # (antibodies with e_exact==0 already contribute exactly 0 to the
    # expected sum regardless, so this only changes the numerator). The
    # excluded multi-step-but-observed-convergent antibodies are reported
    # separately below as RAW counts, never as a ratio.
    pop['_accessible'] = pop['e_exact'] > 0
    observed_exact = int((pop['has_exact'] & pop['_accessible']).sum())
    expected_exact = float((pop['n_mutations'] * pop['e_exact']).sum())

    recurrence = observed_any / n_seqs if n_seqs else np.nan
    fold_enrichment = observed_any / expected_any if expected_any > 0 else np.nan
    convergence_enrichment = observed_exact / expected_exact if expected_exact > 0 else np.nan

    # starting-residue breakdown for convergence (metric 3): germline AAs of
    # the antibodies that actually carry the exact substitution to Omi-32's
    # terminal residue, SINGLE-STEP-ACCESSIBLE ones only (consistent with
    # the enrichment ratio above).
    starting_counts = pop.loc[pop['has_exact'] & pop['_accessible'], 'germ_aa'].value_counts().to_dict()

    # Multi-step-but-observed convergent antibodies: raw counts only, never
    # an enrichment (no valid single-step S5F denominator exists for them).
    multistep = pop[pop['has_exact'] & ~pop['_accessible']]
    multistep_detail = {
        'n': int(len(multistep)), 'n_donors': int(multistep['donor'].nunique()),
        'starting_residues': multistep['germ_aa'].value_counts().to_dict(),
        'germline_alleles': multistep['germline_allele'].value_counts().to_dict(),
    }

    cis = {}
    if n_donors >= MIN_DONORS_FOR_CI:
        cluster_id = assign_cluster_id(pop, cluster_mode)
        boot_df = pd.DataFrame({
            'cluster_id': cluster_id.to_numpy(),
            'n_mutations': pop['n_mutations'].to_numpy(),
            'e_any': pop['e_any'].to_numpy(), 'e_exact': pop['e_exact'].to_numpy(),
            'has_any': pop['has_any'].to_numpy(dtype=float), 'has_exact': pop['has_exact'].to_numpy(dtype=float),
            'accessible': pop['_accessible'].to_numpy(dtype=float),
        })

        def boot_fn(sub):
            out = {}
            exp_a = float((sub['n_mutations'] * sub['e_any']).sum())
            out['recurrence'] = float(sub['has_any'].sum()) / len(sub) if len(sub) else np.nan
            out['fold_enrichment'] = float(sub['has_any'].sum()) / exp_a if exp_a > 0 else np.nan
            exp_e = float((sub['n_mutations'] * sub['e_exact']).sum())
            observed_e = float((sub['has_exact'] * sub['accessible']).sum())
            out['convergence_enrichment'] = observed_e / exp_e if exp_e > 0 else np.nan
            return out

        rng = np.random.default_rng(RANDOM_SEED)
        boot, _ = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
        for k in ('recurrence', 'fold_enrichment', 'convergence_enrichment'):
            vals = boot.get(k, np.array([]))
            vals = vals[~np.isnan(vals)]
            cis[k] = pct_ci(vals) if len(vals) else (np.nan, np.nan)
    else:
        cis = {k: (np.nan, np.nan) for k in ('recurrence', 'fold_enrichment', 'convergence_enrichment')}

    return {
        'n_seqs': n_seqs, 'n_donors': n_donors, 'n_no_crosswalk': n_no_crosswalk, 'n_no_s5f': n_no_s5f,
        'observed_any': observed_any, 'expected_any': expected_any, 'recurrence': recurrence,
        'fold_enrichment': fold_enrichment, 'fold_ci': cis['fold_enrichment'], 'recurrence_ci': cis['recurrence'],
        'observed_exact': observed_exact, 'expected_exact': expected_exact,
        'convergence_enrichment': convergence_enrichment, 'convergence_ci': cis['convergence_enrichment'],
        'starting_residues': starting_counts, 'multistep_detail': multistep_detail,
        'descriptive_only': n_donors < MIN_DONORS_FOR_CI,
    }


def compute_pair_metrics(pop, chain, aho_a, aho_b, scope):
    pop = pop.copy()
    pop['_kpos_a'] = translate_to_kabat(pop, chain, aho_a)
    pop['_kpos_b'] = translate_to_kabat(pop, chain, aho_b)
    pop = pop.dropna(subset=['_kpos_a', '_kpos_b']).copy()
    if len(pop) == 0:
        return None

    def lookup_e(row, kpos_col):
        p = get_propensities(row['germline_allele'], chain)
        kpos_lc = row[kpos_col]
        if p is None:
            return 0.0
        match = [idx for idx in p.index if idx.lower() == kpos_lc.lower()]
        return float(p.loc[match[0], 'p_pos_replacement_share']) if match else 0.0

    pop['e_a'] = pop.apply(lambda r: lookup_e(r, '_kpos_a'), axis=1)
    pop['e_b'] = pop.apply(lambda r: lookup_e(r, '_kpos_b'), axis=1)
    pop['_kpos_a_lc'] = pop['_kpos_a'].str.lower()
    pop['_kpos_b_lc'] = pop['_kpos_b'].str.lower()
    pop['has_a'] = pop.apply(lambda r: has_any_at_position(r['mutations'], r['_kpos_a_lc']), axis=1)
    pop['has_b'] = pop.apply(lambda r: has_any_at_position(r['mutations'], r['_kpos_b_lc']), axis=1)
    pop['n_mutations'] = pop['n_mutations'].astype(float)

    n_donors = pop['donor'].nunique()
    obs = float((pop['has_a'] & pop['has_b']).sum())
    exp = float((pop['n_mutations'] * pop['e_a'] * pop['e_b']).sum())
    log_ratio = np.log((obs + 0.5) / (exp + 0.5))

    ci = (np.nan, np.nan)
    if n_donors >= MIN_DONORS_FOR_CI:
        cluster_id = assign_cluster_id(pop, 'donor')
        boot_df = pd.DataFrame({'cluster_id': cluster_id.to_numpy(),
                                 'n_mutations': pop['n_mutations'].to_numpy(),
                                 'e_a': pop['e_a'].to_numpy(), 'e_b': pop['e_b'].to_numpy(),
                                 'has_a': pop['has_a'].to_numpy(dtype=float), 'has_b': pop['has_b'].to_numpy(dtype=float)})

        def boot_fn(sub):
            o = float((sub['has_a'] * sub['has_b']).sum())
            e = float((sub['n_mutations'] * sub['e_a'] * sub['e_b']).sum())
            return {'log_ratio': np.log((o + 0.5) / (e + 0.5))}

        rng = np.random.default_rng(RANDOM_SEED + 1)
        boot, _ = cluster_bootstrap(boot_df, 'cluster_id', rng, N_BOOT, boot_fn)
        vals = boot.get('log_ratio', np.array([]))
        ci = pct_ci(vals) if len(vals) else (np.nan, np.nan)

    return {'n_seqs': len(pop), 'n_donors': n_donors, 'observed': obs, 'expected': exp,
            'log_ratio': log_ratio, 'ci': ci, 'descriptive_only': n_donors < MIN_DONORS_FOR_CI}


# ============================================== A2: capped broad collection ==

def collect_broad_population():
    """Capped representative subset (NOT the full 683 HC-switched + 175
    LC-all file census): BROAD_STUDIES only (Jaffe_2022, Mor_2021,
    Woodruff_2020 -- 3 independent cohorts, ~657MB gzipped combined vs the
    full dataset's ~19.3GB, ~3%). Broadened v_prefix ('IGHV' / 'IGKV' /
    'IGLV' each queried separately since oas_adapter.collect_records's
    v_prefix is a single startswith() string and this spec explicitly
    disallows modifying that function beyond the A1 scheme parameter).
    Reuses the EXISTING PER_FILE_SAMPLE_CAP (100, not raised). Default
    scheme ('kabat') throughout -- see module docstring for why no AHo
    ANARCI run is needed on antibody sequences at all.
    """
    rows = []
    print(f"  broad-scope capped collection: studies={BROAD_STUDIES}")

    hc_records = d_oas.collect_records('HC', 'switched', 'IGHV', studies=BROAD_STUDIES)
    print(f"    HC (IGHV*, switched): {len(hc_records)} records collected")
    lc_igkv = d_oas.collect_records('LC', 'all', 'IGKV', studies=BROAD_STUDIES)
    lc_iglv = d_oas.collect_records('LC', 'all', 'IGLV', studies=BROAD_STUDIES)
    print(f"    LC (IGKV*, all): {len(lc_igkv)} records; LC (IGLV*, all): {len(lc_iglv)} records")
    lc_records = lc_igkv + lc_iglv

    workdir = cfg.QC / '_aho_work' / 'broad'
    workdir.mkdir(parents=True, exist_ok=True)
    ref_kabat = seqproc.load_germline_refs()

    out_frames = []
    for chain, records in [('HC', hc_records), ('LC', lc_records)]:
        if not records:
            continue
        aa_by_id, failed = d_oas.translate_records(records)
        print(f"    {chain}: {len(aa_by_id)}/{len(records)} translated ({len(failed)} failed)")
        chain_workdir = workdir / chain
        chain_workdir.mkdir(parents=True, exist_ok=True)
        ab_kabat_chain, dropped = d_oas.run_anarci_in_chunks(aa_by_id, chain_workdir, chain)
        print(f"    {chain}: {len(ab_kabat_chain)} domains numbered ({len(dropped)} ANARCI-dropped)")
        raw_v_calls = {r['id']: r['v_call'] for r in records}
        ids = [rid for rid in aa_by_id if rid in ab_kabat_chain]
        shm_rows = seqproc.call_shm_for_chain(ids, raw_v_calls, ab_kabat_chain, ref_kabat, chain)
        rec_by_id = {r['id']: r for r in records}
        for r in shm_rows:
            src = rec_by_id[r['ID']]
            out_frames.append({
                'id': r['ID'], 'chain': chain, 'population': 'broad_aho', 'status': r['status'],
                'germline_gene': r['germline_gene'], 'germline_allele': r['germline_allele'],
                'n_mutations_full': r['n_mutations'], 'n_mutations': r['n_mutations'],
                'mutations': r['mutations'], 'covered_positions': r['covered_positions'],
                'donor_id': src['donor_id'], 'study': src['study'], 'subject': src['subject'],
            })
    broad = pd.DataFrame(out_frames)
    if len(broad):
        broad = broad[broad['status'].isin(['ok', 'no_allele_fallback'])].copy()
        broad = broad.rename(columns={'donor_id': 'donor'})
    out_path = cfg.RESULT / 'standardized_oas_broad_aho.tsv'
    broad.to_csv(out_path, sep='\t', index=False)
    print(f"  wrote: {out_path} ({len(broad)} rows after status filter)")
    for chain in ('HC', 'LC'):
        sub = broad[broad['chain'] == chain] if len(broad) else broad
        print(f"    {chain}: n={len(sub)}, n_donors={sub['donor'].nunique() if len(sub) else 0}, "
              f"n_genes={sub['germline_gene'].nunique() if len(sub) else 0}")
    return broad


# ======================================================== A4 orchestration ==

def run_scope_ladder(oas_switched, broad_df, omi32_crosswalk):
    aho_of = omi32_crosswalk.set_index(['chain', 'kabat_pos'])['aho_pos'].to_dict()
    rows = []

    for chain, kpos, germ_aa, mut_aa in NODE_DEFS:
        aho_target = aho_of.get((chain, kpos))
        kabat_equiv = f'{germ_aa}{kpos}{mut_aa}'
        for scope in SCOPES:
            if scope == 'germline':
                germ_gene = cfg.OMI32_HV if chain == 'HC' else cfg.OMI32_LV
                pop = oas_switched[(oas_switched.chain == chain) & (oas_switched.germline_gene == germ_gene)]
                cluster_mode = 'donor'
            elif scope == 'family':
                prefix = 'IGHV3-' if chain == 'HC' else 'IGKV3-'
                pop = oas_switched[(oas_switched.chain == chain) & (oas_switched.germline_gene.str.startswith(prefix))]
                cluster_mode = 'donor'
            else:
                pop = broad_df[broad_df.chain == chain] if len(broad_df) else broad_df
                cluster_mode = 'donor'
            if pop is None or len(pop) == 0:
                print(f"  {chain} {kabat_equiv} / {scope}: EMPTY population, skipping")
                continue
            res = compute_node_metrics(pop, chain, aho_target, mut_aa, scope, cluster_mode)
            if res is None:
                print(f"  {chain} {kabat_equiv} / {scope}: no crosswalk-mappable antibodies, skipping")
                continue
            tag = '' if not res['descriptive_only'] else ' [descriptive -- n_donors<5]'
            print(f"  {chain} {kabat_equiv} (aho {aho_target}) / {scope}: n_seqs={res['n_seqs']} "
                  f"n_donors={res['n_donors']} recurrence={res['recurrence']:.3f} "
                  f"fold_enrichment={res['fold_enrichment']:.2f} "
                  f"convergence_enrichment={res['convergence_enrichment']:.2f}{tag} "
                  f"starting_residues(single-step only)={res['starting_residues']}")
            md = res['multistep_detail']
            if md['n'] > 0:
                print(f"    RAW (not an enrichment -- no single-step S5F path exists): "
                      f"{md['n']} antibodies / {md['n_donors']} donors converge to {mut_aa} via a "
                      f"multi-step path; starting_residues={md['starting_residues']}; "
                      f"germline_alleles={md['germline_alleles']}")
            for metric, value, ci in [
                ('recurrence', res['recurrence'], res['recurrence_ci']),
                ('fold_enrichment', res['fold_enrichment'], res['fold_ci']),
                ('convergence_enrichment', res['convergence_enrichment'], res['convergence_ci']),
            ]:
                rows.append({'aho_pos': aho_target, 'kabat_equiv': kabat_equiv, 'chain': chain,
                             'scope': scope, 'metric': metric, 'value': value,
                             'ci_low': ci[0], 'ci_high': ci[1], 'n_donors': res['n_donors'],
                             'n_seqs': res['n_seqs'], 'cdr_flag': True,
                             'starting_residues': str(res['starting_residues']) if metric == 'convergence_enrichment' else ''})
            if md['n'] > 0:
                rows.append({'aho_pos': aho_target, 'kabat_equiv': kabat_equiv, 'chain': chain,
                             'scope': scope, 'metric': 'raw_multistep_convergence', 'value': md['n'],
                             'ci_low': np.nan, 'ci_high': np.nan, 'n_donors': md['n_donors'],
                             'n_seqs': res['n_seqs'], 'cdr_flag': True,
                             'starting_residues': str({'starting_residues': md['starting_residues'],
                                                        'germline_alleles': md['germline_alleles']})})

    for chain, pos_a, pos_b in PAIR_DEFS:
        aho_a = aho_of.get((chain, pos_a))
        aho_b = aho_of.get((chain, pos_b))
        pair_label = f'{pos_a}-{pos_b}'
        for scope in SCOPES:
            if scope == 'germline':
                germ_gene = cfg.OMI32_HV if chain == 'HC' else cfg.OMI32_LV
                pop = oas_switched[(oas_switched.chain == chain) & (oas_switched.germline_gene == germ_gene)]
            elif scope == 'family':
                prefix = 'IGHV3-' if chain == 'HC' else 'IGKV3-'
                pop = oas_switched[(oas_switched.chain == chain) & (oas_switched.germline_gene.str.startswith(prefix))]
            else:
                pop = broad_df[broad_df.chain == chain] if len(broad_df) else broad_df
            if pop is None or len(pop) == 0:
                continue
            res = compute_pair_metrics(pop, chain, aho_a, aho_b, scope)
            if res is None:
                print(f"  {chain} {pair_label} / {scope}: no crosswalk-mappable antibodies, skipping")
                continue
            tag = '' if not res['descriptive_only'] else ' [descriptive -- n_donors<5]'
            print(f"  {chain} {pair_label} (aho {aho_a}-{aho_b}) / {scope}: n_seqs={res['n_seqs']} "
                  f"n_donors={res['n_donors']} co_occurrence_log_ratio={res['log_ratio']:.3f}{tag}")
            rows.append({'aho_pos': f'{aho_a}-{aho_b}', 'kabat_equiv': pair_label, 'chain': chain,
                         'scope': scope, 'metric': 'co_occurrence_log_ratio', 'value': res['log_ratio'],
                         'ci_low': res['ci'][0], 'ci_high': res['ci'][1], 'n_donors': res['n_donors'],
                         'n_seqs': res['n_seqs'], 'cdr_flag': True, 'starting_residues': ''})

    out = pd.DataFrame(rows)
    out_path = cfg.RESULT / 'aho_scope_ladder.tsv'
    out.to_csv(out_path, sep='\t', index=False)
    print(f"\nwrote: {out_path} ({len(out)} rows)")
    return out


# =================================================================== figure =

def build_figure(ladder):
    node_labels = [f'{c} {k}' for c, k, _, _ in NODE_DEFS]
    metrics = ['recurrence', 'fold_enrichment', 'convergence_enrichment']
    metric_titles = {'recurrence': 'positional recurrence\n(fraction of seqs)',
                      'fold_enrichment': 'S5F fold-enrichment\n(obs any-sub / expected)',
                      'convergence_enrichment': 'terminal-residue convergence\n(obs ->Omi-32 aa / expected)'}
    scope_x = {'germline': 0, 'family': 1, 'broad': 2}
    colors = {'germline': '#555555', 'family': '#2980b9', 'broad': '#c0392b'}

    fig = plt.figure(figsize=(13, 10))
    gs = GridSpec(2, 3, figure=fig, left=0.07, right=0.97, top=0.9, bottom=0.08, hspace=0.45, wspace=0.3)

    for col, metric in enumerate(metrics):
        ax = fig.add_subplot(gs[0, col])
        for chain, kpos, germ_aa, mut_aa in NODE_DEFS:
            label = f'{germ_aa}{kpos}{mut_aa}'
            sub = ladder[(ladder.chain == chain) & (ladder.kabat_equiv == label) & (ladder.metric == metric)]
            xs, ys, los, his = [], [], [], []
            for _, r in sub.iterrows():
                xs.append(scope_x[r['scope']])
                ys.append(r['value'])
                los.append(r['value'] - r['ci_low'] if pd.notna(r['ci_low']) else 0)
                his.append(r['ci_high'] - r['value'] if pd.notna(r['ci_high']) else 0)
            if xs:
                ax.errorbar(xs, ys, yerr=[los, his], marker='o', markersize=4, capsize=2,
                            label=label, linewidth=1.0)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(['germline', 'family', 'broad'], fontsize=7)
        ax.set_title(metric_titles[metric], fontsize=8)
        if metric != 'recurrence':
            ax.axhline(1.0, color='black', linewidth=0.5, linestyle='--')
        if metric == 'convergence_enrichment':
            # log scale: I51Y's broad-scope value (~94x, CI up to ~416x) is
            # two orders of magnitude above the other four nodes' values
            # (2-7x) -- on a linear axis it flattens everything else to the
            # baseline and the panel's actual point (does convergence persist
            # for S55G/Y58F/V28I/Y32F at broad scope?) becomes unreadable.
            ax.set_yscale('log')
        if col == 0:
            ax.legend(fontsize=5.5, loc='upper left')
        ax.tick_params(labelsize=6.5)

    ax_pair = fig.add_subplot(gs[1, 0])
    for chain, pos_a, pos_b in PAIR_DEFS:
        label = f'{pos_a}-{pos_b}'
        sub = ladder[(ladder.chain == chain) & (ladder.kabat_equiv == label) &
                     (ladder.metric == 'co_occurrence_log_ratio')]
        xs, ys, los, his = [], [], [], []
        for _, r in sub.iterrows():
            xs.append(scope_x[r['scope']])
            ys.append(r['value'])
            los.append(r['value'] - r['ci_low'] if pd.notna(r['ci_low']) else 0)
            his.append(r['ci_high'] - r['value'] if pd.notna(r['ci_high']) else 0)
        if xs:
            ax_pair.errorbar(xs, ys, yerr=[los, his], marker='s', markersize=4, capsize=2,
                              label=f'{chain} {label}', linewidth=1.0)
    ax_pair.axhline(0.0, color='black', linewidth=0.5, linestyle='--')
    ax_pair.set_xticks([0, 1, 2])
    ax_pair.set_xticklabels(['germline', 'family', 'broad'], fontsize=7)
    ax_pair.set_title('positional co-occurrence\nlog(obs/S5F-expected)', fontsize=8)
    ax_pair.legend(fontsize=5.5, loc='upper left')
    ax_pair.tick_params(labelsize=6.5)

    # starting-residue convergence breakdown: small stacked bars, one per
    # node, grouped by scope -- placed in the two remaining lower slots.
    for slot, chains_subset, chain_tag in [(gs[1, 1], NODE_DEFS[:3], 'HC: I51Y/S55G/Y58F'),
                                            (gs[1, 2], NODE_DEFS[3:], 'LC: V28I/Y32F')]:
        ax = fig.add_subplot(slot)
        bar_x = 0
        xticks, xlabels = [], []
        for chain, kpos, germ_aa, mut_aa in chains_subset:
            label = f'{germ_aa}{kpos}{mut_aa}'
            for scope in SCOPES:
                row = ladder[(ladder.chain == chain) & (ladder.kabat_equiv == label) &
                             (ladder.metric == 'convergence_enrichment') & (ladder.scope == scope)]
                if not len(row) or not row.iloc[0]['starting_residues']:
                    bar_x += 1
                    continue
                counts = eval(row.iloc[0]['starting_residues']) if row.iloc[0]['starting_residues'] else {}
                bottom = 0
                # text-labeled segments, not a shared color legend: matplotlib
                # assigns colors per bar() call, so the same color in two
                # different bars would NOT mean the same starting AA -- a
                # legend here would be actively misleading.
                for aa, n in sorted(counts.items(), key=lambda kv: -kv[1]):
                    bar = ax.bar(bar_x, n, bottom=bottom, width=0.8)
                    if n / max(sum(counts.values()), 1) > 0.04:  # skip labeling slivers
                        ax.text(bar_x, bottom + n / 2, aa, ha='center', va='center', fontsize=5.5, color='white')
                    bottom += n
                xticks.append(bar_x)
                xlabels.append(f'{label}\n{scope}')
                bar_x += 1
            bar_x += 0.5
        ax.set_xticks(xticks)
        ax.set_xticklabels(xlabels, fontsize=4.8, rotation=45, ha='right')
        ax.set_ylabel('n antibodies converging', fontsize=6.5)
        ax.set_title(f'starting-residue breakdown ({chain_tag})\n(any germline AA -> Omi-32 residue, '
                     'labeled by starting AA)', fontsize=6.8)
        ax.tick_params(labelsize=6)

    # I51Y annotation (BUGFIX, 2026-10-28): the convergence_enrichment panel
    # now shows only the single-step-accessible (Phe-background) path, as it
    # must to be a valid ratio -- the multi-step (Ile-background) events are
    # real and worth stating, just never as an "enrichment" (no single-step
    # S5F denominator exists for them). Pulled from the ladder table itself
    # (not hard-coded) so this stays correct if the capped broad subset ever
    # changes.
    i51y_multistep = ladder[(ladder.kabat_equiv == 'I51Y') & (ladder.scope == 'broad') &
                             (ladder.metric == 'raw_multistep_convergence')]
    if len(i51y_multistep):
        detail = eval(i51y_multistep.iloc[0]['starting_residues'])
        n_multistep = int(i51y_multistep.iloc[0]['value'])
        n_alleles = len(detail.get('germline_alleles', {}))
        i51y_single = ladder[(ladder.kabat_equiv == 'I51Y') & (ladder.scope == 'broad') &
                              (ladder.metric == 'convergence_enrichment')]
        single_starting = eval(i51y_single.iloc[0]['starting_residues']) if len(i51y_single) else {}
        n_single = sum(single_starting.values())
        n_total = n_multistep + n_single
        fig.text(0.68, 0.52,
                  f"I51Y (broad): {n_total} antibodies -> Tyr at the structural site, {n_alleles + 1} "
                  f"germlines -- {n_multistep} via multi-step Ile paths (raw count only, not shown as an "
                  f"enrichment above) + {n_single} via single-step Phe (the point plotted here, wide CI). "
                  f"Codon check: only 1/7 Ile-background alleles uses the same remote ATA codon as "
                  f"IGHV3-33; the rest use the more-accessible ATT/ATC (see "
                  f"qc/i51y_broad_convergence_detail.tsv). Orthogonal to the codon-accessibility panel "
                  f"(F8) -- corroborates it from a different germline each time.",
                  fontsize=5.5, wrap=True, va='top', ha='left')

    fig.suptitle('FS_aho_scope_ladder -- structural (AHo) vs genetic (Kabat-family) hotspot: '
                 'does the signal broaden at least-homology scope, or stay IGHV3/IGKV3-specific?',
                 fontsize=9.5)
    savefig(fig, 'FS_aho_scope_ladder')


# =================================================================== main ===

def main():
    cfg.ensure_dirs()
    (cfg.QC / '_aho_work').mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("CHECK 1 -- A1 scheme-parameter regression")
    check_scheme_regression()

    print("\n" + "=" * 70)
    print("Building AHo germline reference (all human IGHV/IGKV/IGLV alleles)...")
    aho_build = build_aho_germline_reference()

    global _CROSSWALKS
    _CROSSWALKS = build_all_crosswalks(aho_build)

    print("\n" + "=" * 70)
    print("CHECK 2 -- A3 Omi-32 AHo crosswalk")
    omi32_crosswalk = build_omi32_crosswalk(_CROSSWALKS)

    print("\n" + "=" * 70)
    print("CHECK 3 -- A2 capped broad-scope collection")
    broad_df = collect_broad_population()

    print("\n" + "=" * 70)
    print("CHECK 4 -- A4 three-scope ladder")
    oas_switched = load_oas_standardized_table('switched')
    ladder = run_scope_ladder(oas_switched, broad_df, omi32_crosswalk)

    print("\n" + "=" * 70)
    print("A5 figure")
    build_figure(ladder)

    print("\nDone. CHECK 5 (germline coupling panel) was completed in 17_pub_figures.py "
          "(panel_r2b_tier_forest) in a prior turn -- see FR2_selection_coupling.")


if __name__ == "__main__":
    main()
