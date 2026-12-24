# S4b: fit verification. Nothing downstream may read a chain whose fit_status is 'fail'.
# Usage: python 04b_fit_qc.py A     (set A run; set B = in_set_B subset)
# Outputs (RUN/results/<frame>/): per_chain.tsv, per_distinct_vh.tsv ; RUN/results/fit_qc.tsv, fit_qc_summary.md
import sys
import numpy as np
import os
import pandas as pd
from hcdr2_common import CFG, RUN, FRAMES, Ledger, resdir, SENS
from batching import numbering_qc_path

SETNAME = sys.argv[1] if len(sys.argv) > 1 else 'A'
Q = CFG['fit_qc']
ledger = Ledger(f'{RUN}/logs/ledger.tsv')
if os.path.exists(ledger.path):      # idempotent rerun: drop this set's earlier S4b rows before appending
    _l = pd.read_csv(ledger.path, sep='\t', dtype=str)
    _l[~((_l.stage == 'S4b') & (_l.set == SETNAME))].to_csv(ledger.path, sep='\t', index=False)
CLOSE_NOTE = {'3EYQ_D': 'Tyr53 (HCDR2) OH 0.449 A from Asn216 ND2 of a symmetry mate: side-chain clash in the deposited model; Tyr53 side chain not reliable'}
tab = pd.read_csv(f'{RUN}/sets/set{SETNAME}_per_chain.tsv', sep='\t', dtype={'resolution': str})
sel = pd.read_csv(f'{RUN}/numbering/chain_selection_set{SETNAME}.tsv', sep='\t', dtype=str)
nqc = pd.read_csv(numbering_qc_path(RUN, SETNAME), sep='\t', dtype=str).fillna('')
cc = pd.read_csv(f'{RUN}/results/crystal_contacts_set{SETNAME}.tsv', sep='\t', dtype={'chain': str})
sel = sel[sel.route != 'reference'].rename(columns={'Hchain': 'sabdab_hchain'})
allq = []
for frame, flabel in FRAMES.items():
    raw = pd.read_csv(f'{resdir(SETNAME, frame)}/per_chain_raw.tsv', sep='\t', dtype={'chain': str, 'entry': str,
                      'sabdab_hchain': str})
    rows = []
    for r in raw.itertuples(index=False):
        d = r._asdict()
        fails, flags = [], []
        if isinstance(d.get('measure_error'), str):
            d['fit_fails'], d['fit_flags'], d['fit_status'] = 'measurement_error:' + d['measure_error'], '', 'fail'
            d['pairs_kept_frac'] = d['prune_delta'] = np.nan
            rows.append(d)
            continue
        rm, kept = d['rmsd_pruned'], d['n_kept'] / d['n_pairs']
        if rm > Q['rmsd_flag']:
            fails.append(f'framework_rmsd_{rm:.2f}>{Q["rmsd_flag"]}')
        elif rm > Q['rmsd_pass']:
            flags.append(f'framework_rmsd_{rm:.2f}>{Q["rmsd_pass"]}')
        if kept < Q['min_pairs_kept_frac']:
            flags.append(f'pairs_kept_{kept:.2f}<{Q["min_pairs_kept_frac"]}')
        for a in CFG['numbering_qc']['anchors']:
            v = d[f'anchor_{a}_dist']
            if np.isnan(v):
                flags.append(f'anchor_{a}_missing')
            elif v > Q['anchor_fail']:
                fails.append(f'anchor_{a}_{v:.2f}>{Q["anchor_fail"]}')
            elif v > Q['anchor_flag']:
                flags.append(f'anchor_{a}_{v:.2f}>{Q["anchor_flag"]}')
        w_an = d[f'ca_w1_{flabel}']
        if d['kind'] == 'chain':
            mm = d.get('mm_ca_w1_to_frame')
            if isinstance(d.get('mm_error'), str) or mm is None or np.isnan(mm):
                flags.append('matchmaker_failed')
                dmm = np.nan
            else:
                dmm = abs(mm - w_an)
                if dmm > Q['matchmaker_delta_flag']:
                    flags.append(f'matchmaker_vs_anarci_window_delta_{dmm:.2f}')
            d['mm_delta'] = dmm
        du = abs(w_an - d[f'ca_w1_unpruned_{flabel}'])
        d['prune_delta'] = du
        if du > Q['prune_delta_flag']:
            flags.append(f'pruned_vs_unpruned_window_delta_{du:.2f}')
        d['pairs_kept_frac'] = kept
        d['fit_fails'], d['fit_flags'] = ';'.join(fails), ';'.join(flags)
        d['fit_status'] = 'fail' if fails else ('flag' if flags else 'pass')
        rows.append(d)
    pc = pd.DataFrame(rows)
    ch = pc[pc.kind == 'chain'].copy()
    ch = ch.merge(sel[['entry', 'sabdab_hchain', 'route', 'resolved_chain', 'method', 'resolution', 'v_identity_fw',
                       'divergent_framework', 'v_gene_modeled', 'vh_identity']].rename(columns={'resolved_chain': 'chain_resolved'}),
                  on=['entry', 'sabdab_hchain'], how='left', suffixes=('', '_sel'))
    ch = ch.merge(tab[['entry', 'Hchain', 'in_set_A', 'in_set_B', 'in_set_C', 'compound', 'cdr2', 'aa_imgt63', 'chainsharing_construct']].rename(
        columns={'Hchain': 'sabdab_hchain'}), on=['entry', 'sabdab_hchain'], how='left')
    ch = ch.merge(nqc[['label', 'flags']].rename(columns={'flags': 'numbering_flags'}), on='label', how='left')
    ch = ch.merge(cc.rename(columns={'chain': 'chain', 'status': 'cc_status'}), on=['entry', 'chain'], how='left')
    ch['divergent_framework'] = ch.divergent_framework.astype(str) == 'True'
    ch['close_contact_lt2A'] = pd.to_numeric(ch.min_dist, errors='coerce') < 2.0      # heavy-atom window contact < 2 A; flag only
    ch['close_contact_note'] = [CLOSE_NOTE.get(l, '') for l in ch.label]
    ch['v_identity_fw'] = pd.to_numeric(ch.v_identity_fw)
    ch['ca_w1_n_missing'] = 9 - ch.n_window_present
    ctx = []
    for r in ch.itertuples():
        c = []
        if r.divergent_framework:
            c.append('divergent_framework')
        if str(r.resolution) not in ('', 'nan') and float(r.resolution) > CFG['flags_only_not_decided']['resolution_worse_than']:
            c.append('resolution>3.5')
        if isinstance(r.chainsharing_construct, str):
            c.append('scFv_or_chainsharing')
        if r.window_contact == 1:
            c.append('window_crystal_contact')
        if r.close_contact_lt2A:
            c.append('close_contact_lt2A')
        if r.n_window_present < 9:
            c.append('incomplete_loop')
        if isinstance(r.numbering_flags, str) and r.numbering_flags:
            c.append('numbering_flag')
        ctx.append(';'.join(c))
    ch['context_flags'] = ctx
    pc_out = pd.concat([pc[pc.kind == 'reference'], ch], ignore_index=True)
    pc_out.to_csv(f'{resdir(SETNAME, frame)}/per_chain.tsv', sep='\t', index=False)
    # one row per distinct VH (mean over non-failed chains)
    okc = ch[ch.fit_status != 'fail']
    num = [c for c in okc.columns if c.startswith(('ca_w1_', 'ca_w2_', 'bb_w1_')) and not c.endswith('_n_missing')]
    g = okc.groupby('VH')
    dv = g[num].mean().join(g.agg(n_chains=('label', 'size'), entries=('entry', lambda v: ','.join(sorted(set(v)))),
                                  in_set_A=('in_set_A', 'max'), in_set_B=('in_set_B', 'max'), in_set_C=('in_set_C', 'max'), best_resolution=('resolution', lambda v: pd.to_numeric(v).min()),
                                  cdr2=('cdr2', 'first'), v_gene=('v_gene_modeled', 'first'),
                                  any_flag=('fit_status', lambda v: (v != 'pass').any()),
                                  any_divergent_framework=('divergent_framework', 'max'),
                                  any_window_contact=('window_contact', 'max'), any_close_contact_lt2A=('close_contact_lt2A', 'max'),
                                  max_copy_spread=('copy_spread_ca_w1', 'max'))).reset_index()
    dv.to_csv(f'{resdir(SETNAME, frame)}/per_distinct_vh.tsv', sep='\t', index=False)
    ch['frame'] = frame
    allq.append(pc_out.assign(frame=frame))
    for r in pc_out.itertuples():
        for it, out in ((r.fit_fails, 'excluded'), (r.fit_flags, 'flag')):
            for x in filter(None, str(it).split(';') if isinstance(it, str) else []):
                ledger.add(stage='S4b', item=r.kind, entry=r.label, chain='', set=SETNAME, check=f'{frame}:{x}', outcome=out)
ledger.write()
allq = pd.concat(allq, ignore_index=True)
cols = ['frame', 'kind', 'label', 'entry', 'n_pairs', 'n_kept', 'pairs_kept_frac', 'rmsd_pruned', 'rmsd_unpruned_fit',
        'anchor_23_dist', 'anchor_41_dist', 'anchor_104_dist', 'mm_ca_w1_to_frame', 'mm_delta', 'prune_delta',
        'fit_status', 'fit_fails', 'fit_flags', 'context_flags']
allq[[c for c in cols if c in allq]].to_csv(f'{SENS + "/fit_qc" if SETNAME == "D" else resdir(SETNAME)}/fit_qc.tsv', sep='\t', index=False)

# summary
ch = allq[allq.kind == 'chain']
L = [f'# Fit QC summary — run1, set {SETNAME} (nested subsets B ⊂ A ⊂ C ⊂ D via in_set_* columns)', '',
     'Thresholds: framework Cα RMSD ≤1.0 pass / ≤1.5 flag / >1.5 fail; pairs kept ≥80%; anchors (C23, W41, C104) '
     '≤1.5 Å (fail >2.5); matchmaker-vs-ANARCI window Δ >0.5 flag; pruned-vs-unpruned window Δ >0.5 flag.', '']
SUBS = [('D (all)', ch)] if SETNAME == 'D' else []
SUBS += [(n, ch[ch[f'in_set_{n}'] == True]) for n in ('C', 'A', 'B') if (SETNAME == 'D' or n in ('A', 'B')) and (n != 'C' or SETNAME == 'D')]  # noqa: E712
for name, sub in SUBS:
    L.append(f'## Set {name} (chains per frame: {len(sub[sub.frame == "11OU"])})')
    L.append('')
    L.append('| frame | pass | flag | fail |')
    L.append('|---|---|---|---|')
    for fr in FRAMES:
        s = sub[sub.frame == fr].fit_status.value_counts()
        L.append(f'| {fr} | {s.get("pass", 0)} | {s.get("flag", 0)} | {s.get("fail", 0)} |')
    L.append('')
    reasons = (sub.assign(r=sub.fit_fails.fillna('') + ';' + sub.fit_flags.fillna(''))
               .assign(r=lambda t: t.r.str.split(';')).explode('r'))
    reasons = reasons[reasons.r != ''].assign(r=lambda t: t.r.str.replace(r'[-\d.]+(?=[>_<]|$)', 'N', regex=True)
                                                .str.replace(r'_\d+\.\d+.*$', '', regex=True))
    if len(reasons):
        L.append('Reasons (chain × frame):')
        L.append('')
        for k, v in reasons.groupby(['frame', 'r']).size().items():
            L.append(f'- {k[0]}: {k[1]} — {v}')
    L.append('')
    L.append(f'Framework RMSD (pruned): median {sub.rmsd_pruned.median():.2f}, max {sub.rmsd_pruned.max():.2f} Å; '
             f'pairs kept median {sub.pairs_kept_frac.median():.2f}.')
    L.append('')
ref = allq[allq.kind == 'reference']
L.append('## References (self-fit and reference-reference)')
L.append('')
for fr, fl in FRAMES.items():
    r0 = ref[(ref.frame == fr) & (ref.label == fl)].iloc[0]
    L.append(f'- frame {fr}: self-fit RMSD {r0.rmsd_pruned:.4f} Å; reference framework fit RMSDs: ' +
             ', '.join(f'{r.label} {r.rmsd_pruned:.2f}' for r in ref[ref.frame == fr].itertuples()))
L.append('')
L.append('Context flags (not fit failures; flag-only per Cole): see `per_chain.tsv` column `context_flags`.')
open(f'{SENS + "/fit_qc" if SETNAME == "A" else resdir(SETNAME)}/fit_qc_summary.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
