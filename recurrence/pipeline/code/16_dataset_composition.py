"""
16_dataset_composition.py -- SPEC_11 Part C: composition QC for the Methods/
supplement. From qc/oas_run_btype_map.tsv + result/standardized_oas.tsv (+
Wu/Cao standardized tables), both chains throughout.

JUDGMENT CALL (strata definition): the spec names the population axis as
"overall / switched / IGHV3- family / IGHV3-33 germline / LC" -- a single
flat list mixing HC-specific tiers with one generic "LC" entry. Read as:
HC gets 5 strata (overall = switched+unswitched combined status-filtered
only; switched; unswitched [needed for the 46% naive disclosure number,
not itself named but required by Part E item 2]; family = IGHV3- within
switched, node-gated via load_oas_standardized_table like every other tier
population in this project; germline = IGHV3-33 within switched, node-gated)
and LC gets the mirror 3 strata (all = status-filtered only, no class
concept; family = IGKV3-; germline = IGKV3-20) -- giving both chains the
same family/germline resolution rather than leaving LC as one opaque row,
consistent with "both chains" elsewhere in this spec. "overall"/"switched"/
"unswitched" are status-filtered only (NOT node-gated) -- these rows exist
to characterize the raw OAS composition (BType, naive fraction) as actually
collected, before the stricter node-coverage/tier gates this project's
analyses apply; "family"/"germline" ARE node-gated, matching every other
analysis population in this project so composition numbers for those rows
are the real analysis-population composition, not a looser proxy.

BType join: reuses d15.derive_file_key (seqproc._load_module, unmodified)
-- confirmed 0 unmapped runs across all 85,853 status-ok OAS rows.

Output:
  result/dataset_composition.tsv -- chain, stratum, n_total, n_donors,
    n_naive, pct_naive, BType, n_btype, pct_btype
  result/dataset_overview.tsv -- dataset, n_antibodies_HC, n_antibodies_LC,
    n_antibodies_total, n_donors, n_genes_family_scope, role
  figures/FS_composition.(pdf|png) -- stacked-bar BType composition, HC/LC
    side by side, across strata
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
d15 = seqproc._load_module("d15", "15_sensitivity_analyses.py")

load_oas_standardized_table = d06.load_oas_standardized_table
load_wu_standardized_table = d06.load_wu_standardized_table
load_cao_standardized_table = d06.load_cao_standardized_table
derive_file_key = d15.derive_file_key

plt.rcParams['font.family'] = 'Arial'
plt.rcParams['pdf.fonttype'] = 42
PNG_DPI = 600
PDF_DPI = 2000

BTYPE_COLORS = {
    'Unsorted-B-Cells': '#9aa5b1', 'Naive-B-Cells': '#7fb3d5', 'Memory-B-Cells': '#f5b041',
    'Plasmablast': '#c0392b', 'ASC': '#7d3c98',
}
BTYPE_ORDER = ['Unsorted-B-Cells', 'Naive-B-Cells', 'Memory-B-Cells', 'Plasmablast', 'ASC']


def savefig(fig, name):
    png = cfg.FIGURES / f"{name}.png"
    pdf = cfg.FIGURES / f"{name}.pdf"
    fig.savefig(png, dpi=PNG_DPI)
    fig.savefig(pdf, dpi=PDF_DPI)
    plt.close(fig)
    print(f"wrote: {png}\nwrote: {pdf}")


def add_btype(df, btype_map):
    file_key = derive_file_key(df)
    run_id = file_key.str.split('_').str[0]
    lookup = btype_map.set_index('run')['BType']
    df = df.copy()
    df['BType'] = run_id.map(lookup)
    return df


def stratum_rows(chain, stratum, df):
    """df: already the stratum's row subset, with 'BType' and 'n_mutations'
    columns and (for HC/LC generically) a 'donor' column."""
    n_total = len(df)
    n_donors = df['donor'].nunique() if n_total else 0
    n_naive = int((df['n_mutations'].astype(int) == 0).sum()) if n_total else 0
    pct_naive = 100 * n_naive / n_total if n_total else np.nan
    rows = []
    counts = df['BType'].value_counts(dropna=False) if n_total else pd.Series(dtype=int)
    for bt in BTYPE_ORDER:
        n_bt = int(counts.get(bt, 0))
        rows.append({'chain': chain, 'stratum': stratum, 'n_total': n_total, 'n_donors': n_donors,
                     'n_naive': n_naive, 'pct_naive': pct_naive, 'BType': bt, 'n_btype': n_bt,
                     'pct_btype': 100 * n_bt / n_total if n_total else np.nan})
    n_unmapped = int(counts.get(np.nan, 0)) if n_total else 0
    if n_unmapped:
        rows.append({'chain': chain, 'stratum': stratum, 'n_total': n_total, 'n_donors': n_donors,
                     'n_naive': n_naive, 'pct_naive': pct_naive, 'BType': 'Unmapped', 'n_btype': n_unmapped,
                     'pct_btype': 100 * n_unmapped / n_total})
    return rows


def main():
    cfg.ensure_dirs()
    btype_map = pd.read_csv(cfg.QC / 'oas_run_btype_map.tsv', sep='\t', dtype=str)

    raw = pd.read_csv(cfg.RESULT / 'standardized_oas.tsv', sep='\t', dtype=str, keep_default_na=False)
    raw = raw[raw['status'].isin(['ok', 'no_allele_fallback'])].copy()
    raw = raw.rename(columns={'donor_id': 'donor'})
    raw = add_btype(raw, btype_map)

    comp_rows = []

    # ---- HC: overall / switched / unswitched (status-filtered only) ----
    hc = raw[raw['chain'] == 'HC']
    comp_rows += stratum_rows('HC', 'overall', hc)
    comp_rows += stratum_rows('HC', 'switched', hc[hc['population'] == 'switched'])
    comp_rows += stratum_rows('HC', 'unswitched', hc[hc['population'] == 'unswitched'])

    # ---- LC: all (status-filtered only) ----
    lc = raw[raw['chain'] == 'LC']
    comp_rows += stratum_rows('LC', 'all', lc)

    # ---- family / germline tiers, node-gated (same population every other
    # analysis script in this project uses) ----
    oas_sw = load_oas_standardized_table('switched')
    oas_sw = add_btype(oas_sw, btype_map)
    hc_sw = oas_sw[oas_sw['chain'] == 'HC']
    comp_rows += stratum_rows('HC', 'IGHV3- family', hc_sw[hc_sw['germline_gene'].str.startswith('IGHV3-')])
    comp_rows += stratum_rows('HC', 'IGHV3-33 germline', hc_sw[hc_sw['germline_gene'] == 'IGHV3-33'])
    lc_sw = oas_sw[oas_sw['chain'] == 'LC']
    comp_rows += stratum_rows('LC', 'IGKV3- family', lc_sw[lc_sw['germline_gene'].str.startswith('IGKV3-')])
    comp_rows += stratum_rows('LC', 'IGKV3-20 germline', lc_sw[lc_sw['germline_gene'] == 'IGKV3-20'])

    comp = pd.DataFrame(comp_rows)
    comp_path = cfg.RESULT / 'dataset_composition.tsv'
    comp.to_csv(comp_path, sep='\t', index=False)
    print(f"wrote: {comp_path} ({len(comp)} rows)")

    print("\n" + "=" * 70)
    print("CHECK -- composition summary (n_total, %Unsorted-B-Cells, %naive) per stratum:")
    summary = comp.drop_duplicates(['chain', 'stratum'])[['chain', 'stratum', 'n_total', 'n_donors', 'pct_naive']]
    unsorted_pct = comp[comp['BType'] == 'Unsorted-B-Cells'].set_index(['chain', 'stratum'])['pct_btype']
    summary = summary.set_index(['chain', 'stratum'])
    summary['pct_unsorted'] = unsorted_pct
    print(summary.to_string())

    # ================================================== dataset_overview ====
    overview_rows = []

    wu_df, _, _ = load_wu_standardized_table()
    wu_fam = wu_df[wu_df['germline_gene'].str.startswith(('IGHV3-', 'IGKV3-'))]
    overview_rows.append({
        'dataset': 'Wu', 'n_antibodies_HC': int((wu_df['chain'] == 'HC').sum()),
        'n_antibodies_LC': int((wu_df['chain'] == 'LC').sum()), 'n_antibodies_total': len(wu_df),
        'n_donors': wu_df['donor'].nunique(), 'n_genes_family_scope': wu_fam['germline_gene'].nunique(),
        'role': 'R1 recurrence primary (raw donor prevalence; 3-dataset concordance anchor)',
    })

    cao_df = load_cao_standardized_table('cao_main')
    cao_fam = cao_df[cao_df['germline_gene'].str.startswith(('IGHV3-', 'IGKV3-'))]
    overview_rows.append({
        'dataset': 'Cao', 'n_antibodies_HC': int((cao_df['chain'] == 'HC').sum()),
        'n_antibodies_LC': int((cao_df['chain'] == 'LC').sum()), 'n_antibodies_total': len(cao_df),
        'n_donors': np.nan, 'n_genes_family_scope': cao_fam['germline_gene'].nunique(),
        'role': 'R1/R2 robustness check (curated; no donor concept; underpowered for coupling)',
    })

    oas_fam = oas_sw[oas_sw['germline_gene'].str.startswith(('IGHV3-', 'IGKV3-'))]
    overview_rows.append({
        'dataset': 'OAS-switched', 'n_antibodies_HC': int((oas_sw['chain'] == 'HC').sum()),
        'n_antibodies_LC': int((oas_sw['chain'] == 'LC').sum()), 'n_antibodies_total': len(oas_sw),
        'n_donors': oas_sw['donor'].nunique(), 'n_genes_family_scope': oas_fam['germline_gene'].nunique(),
        'role': 'R2 selection-coupling primary; R1 S5F-corrected enrichment track',
    })

    overview = pd.DataFrame(overview_rows)
    overview_path = cfg.RESULT / 'dataset_overview.tsv'
    overview.to_csv(overview_path, sep='\t', index=False)
    print(f"\nwrote: {overview_path}")
    print(overview.to_string(index=False))

    # ======================================================= FS_composition =
    fig = plt.figure(figsize=(11, 5))
    gs = GridSpec(1, 2, figure=fig, left=0.08, right=0.82, top=0.85, bottom=0.25, wspace=0.35)

    for col, chain in enumerate(('HC', 'LC')):
        ax = fig.add_subplot(gs[0, col])
        sub = comp[(comp['chain'] == chain) & (comp['BType'].isin(BTYPE_ORDER))]
        strata = sub['stratum'].drop_duplicates().tolist()
        bottom = np.zeros(len(strata))
        for bt in BTYPE_ORDER:
            vals = [sub[(sub['stratum'] == s) & (sub['BType'] == bt)]['pct_btype'].iloc[0]
                    if len(sub[(sub['stratum'] == s) & (sub['BType'] == bt)]) else 0 for s in strata]
            vals = np.array(vals, dtype=float)
            ax.bar(range(len(strata)), vals, bottom=bottom, color=BTYPE_COLORS[bt], label=bt, width=0.65)
            bottom += vals
        ax.set_xticks(range(len(strata)))
        ax.set_xticklabels(strata, rotation=30, ha='right', fontsize=8)
        ax.set_ylabel('% of stratum')
        ax.set_title(f'{chain} BType composition')
        ax.set_ylim(0, 100)
        if col == 1:
            ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=8, frameon=False)

    savefig(fig, 'FS_composition')
    print("\nDone.")


if __name__ == "__main__":
    main()
