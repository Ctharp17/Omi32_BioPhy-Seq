"""
12_motif_context.py

Motif-context analysis for the HCDR2 and CDR-L1 mutations.

Asks two separate questions that are easy to conflate:

  (1) POSITION level -- is this position recurrently mutated because its
      germline sequence context is a mutational hotspot?
  (2) SUBSTITUTION level -- can hotspot activity at that codon actually
      PRODUCE Omi-32's specific amino acid change? A hotspot base whose only
      viable mutation is synonymous cannot explain a replacement substitution.

Question (2) is the one that matters and the one a position-level statistic
silently answers wrongly.

Motifs are the classical consensus calls, not a quantitative model:
  AID strong   WRCY / RGYW   (W=A/T, R=A/G, Y=C/T) -- C or G deamination
  AID weak     RC / GY
  Pol-eta      WA / TW       -- A/T mutator, weak and very common
A 5-mer targeting model (S5F) replaces these binaries with continuous
per-context mutability.

Inputs : Omi_ab_seqs/*.rtf, wu-lab result/Human_IGV_gene_kabat_num_{H,KL}.csv,
         result/position_profile.tsv
Outputs: result/motif_context.tsv, qc/motif_class_calibration.tsv
"""

import csv
import re
import sys

import pandas as pd

from config_import import cfg

W, R, Y, S = set('AT'), set('AG'), set('CT'), set('GC')
META = {'Id','domain_no','hmm_species','chain_type','e-value','score','seqstart_index',
        'seqend_index','identity_species','v_gene','v_identity','j_gene','j_identity'}

_B = 'TCAG'
_A = ('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTT'
      'NNKKSSRRVVVVAAAADDEEGGGG')
CODON = {a+b+c: _A[i] for i, (a, b, c) in enumerate(
    (x, y, z) for x in _B for y in _B for z in _B)}


def read_rtf(path):
    raw = path.read_text(encoding='utf-8', errors='replace')
    body = raw.split(r'\cf0')[-1]
    body = re.sub(r'\\[a-zA-Z]+-?\d*\s?', '', body)
    body = body.replace('{', '').replace('}', '').replace('\\', '')
    return ''.join(c for c in body if c.upper() in 'ACGTN').upper()


def translate(nt):
    return ''.join(CODON.get(nt[i:i+3], 'X') for i in range(0, len(nt)-2, 3))


def motif_class(seq, pos):
    """Strongest classical motif the base at `pos` belongs to."""
    b = seq[pos]
    m1 = seq[pos-1] if pos > 0 else 'N'
    m2 = seq[pos-2] if pos > 1 else 'N'
    p1 = seq[pos+1] if pos+1 < len(seq) else 'N'
    p2 = seq[pos+2] if pos+2 < len(seq) else 'N'
    if b == 'C' and m2 in W and m1 in R and p1 in Y: return 'AID_strong'
    if b == 'G' and p2 in W and p1 in Y and m1 in R: return 'AID_strong'
    if b == 'A' and m1 in W: return 'polEta_WA'
    if b == 'T' and p1 in W: return 'polEta_WA'
    if b == 'C' and m1 in R: return 'AID_weak'
    if b == 'G' and p1 in Y: return 'AID_weak'
    return 'none'


def context5(seq, pos):
    lo, hi = max(0, pos-2), min(len(seq), pos+3)
    ctx = seq[lo:hi]
    ctx = 'N'*(2-(pos-lo)) + ctx + 'N'*(2-(hi-1-pos))
    return ctx


def codon_fate(codon):
    """For each base of the codon, classify every single-nt change."""
    out = {}
    for j in range(3):
        fates = []
        for b in 'ACGT':
            if b == codon[j]:
                continue
            alt = codon[:j] + b + codon[j+1:]
            aa = CODON[alt]
            fates.append('stop' if aa == '*'
                         else 'synonymous' if aa == CODON[codon]
                         else f'replacement->{aa}')
        out[j] = fates
    return out


def kabat_order(path, allele):
    with open(path) as fh:
        rdr = csv.DictReader(fh)
        cols = [c for c in rdr.fieldnames if c not in META and c.strip()]
        for r in rdr:
            if r['Id'] == allele:
                return [c for c in cols if r[c] not in ('-', '')]
    return []


# Loop mutations only, per Cole's request. (seq_pos is 1-based codon index.)
TARGETS = {
    'HC': {51: ('I', 'Y', 'CDR-H2', '51'),
           56: ('S', 'G', 'CDR-H2', '55'),
           59: ('Y', 'F', 'CDR-H2', '58')},
    'LC': {29: ('V', 'I', 'CDR-L1', '28'),
           33: ('Y', 'F', 'CDR-L1', '32')},
}
GERM = {'HC': ('Omi32_germline_HC.rtf', cfg.ANARCI_REF_H, 'IGHV3-33*01'),
        'LC': ('Omi32_germline_LC.rtf', cfg.ANARCI_REF_L, 'IGKV3-20*01')}
SOMA = {'HC': 'Omi32_somatic_HC.rtf', 'LC': 'Omi32_somatic_LC.rtf'}


def main():
    cfg.ensure_dirs()
    prof = pd.read_csv(cfg.RESULT / 'position_profile.tsv', sep='\t', dtype=str)
    fcol = [c for c in prof.columns if 'freq' in c.lower() or 'frac' in c.lower()][0]
    prof['f'] = pd.to_numeric(prof[fcol], errors='coerce')

    rows, calib = [], []
    for chain, (gf, reffile, allele) in GERM.items():
        gnt = read_rtf(cfg.OMI_SEQS / gf)
        snt = read_rtf(cfg.OMI_SEQS / SOMA[chain])
        gaa = translate(gnt)
        kab = kabat_order(reffile, allele)
        kmap = {k: i for i, k in enumerate(kab)}

        # ---- calibration: mutation frequency by motif class, this germline ----
        p = prof[prof.chain == chain].copy()
        cls_of = {}
        for _, r in p.iterrows():
            k = str(r['kabat_pos'])
            if k not in kmap:
                continue
            ci = kmap[k]
            cs = [motif_class(gnt, ci*3+j) for j in range(3)]
            best = next((c for c in ('AID_strong', 'polEta_WA', 'AID_weak') if c in cs), 'none')
            cls_of[k] = best
        p['cls'] = p['kabat_pos'].astype(str).map(cls_of)
        p = p.dropna(subset=['cls', 'f'])
        base = p[p.cls == 'none']['f'].mean()
        for c, g in p.groupby('cls'):
            calib.append({'chain': chain, 'motif_class': c, 'n_positions': len(g),
                          'mean_donor_frac_mutated': round(g['f'].mean(), 4),
                          'fold_vs_no_motif': round(g['f'].mean()/base, 2) if base else None})

        # ---- per-target-mutation detail ----
        for seq_pos, (g_aa, m_aa, region, kabat) in TARGETS[chain].items():
            ci = seq_pos - 1
            gcod, scod = gnt[ci*3:ci*3+3], snt[ci*3:ci*3+3]
            assert CODON[gcod] == g_aa, f'{chain} {seq_pos} germline codon mismatch'
            fates = codon_fate(gcod)
            obs_f = p.loc[p.kabat_pos.astype(str) == kabat, 'f']
            obs_f = float(obs_f.iloc[0]) if len(obs_f) else None
            cls_here = cls_of.get(kabat, 'none')

            # which base(s) in this codon are hotspots, and are they silent-only?
            hot = []
            for j in range(3):
                c = motif_class(gnt, ci*3+j)
                if c in ('AID_strong', 'polEta_WA'):
                    viable = [f for f in fates[j] if f != 'stop']
                    silent_only = all(f == 'synonymous' for f in viable) if viable else True
                    hot.append((j, c, silent_only, fates[j]))

            mutated = [j for j in range(3) if gcod[j] != scod[j]]
            for j in mutated:
                rows.append({
                    'chain': chain, 'kabat_pos': kabat, 'region': region,
                    'substitution': f'{g_aa}{kabat}{m_aa}',
                    'germline_codon': gcod, 'somatic_codon': scod,
                    'codon_base_mutated': j+1,
                    'nt_change': f'{gcod[j]}->{scod[j]}',
                    'germline_5mer': context5(gnt, ci*3+j),
                    'motif_of_mutated_base': motif_class(gnt, ci*3+j),
                    'codon_strongest_motif': cls_here,
                    'hotspot_bases_in_codon': ';'.join(
                        f'base{j2+1}:{c2}{" (SILENT-ONLY)" if so else ""}'
                        for j2, c2, so, _ in hot) or 'none',
                    'hotspot_can_produce_this_substitution': any(
                        j2 == j for j2, _, so, _ in hot if not so),
                    'observed_donor_frac_at_position': obs_f,
                    'class_mean_donor_frac': round(
                        p[p.cls == cls_here]['f'].mean(), 4) if cls_here else None,
                })

    out = pd.DataFrame(rows)
    out.to_csv(cfg.RESULT / 'motif_context.tsv', sep='\t', index=False)
    pd.DataFrame(calib).to_csv(cfg.QC / 'motif_class_calibration.tsv', sep='\t', index=False)

    pd.set_option('display.width', 200, 'display.max_columns', 50)
    print('=== motif-class calibration (per germline) ===')
    print(pd.DataFrame(calib).to_string(index=False))
    print('\n=== per-mutation detail ===')
    show = ['chain','substitution','germline_codon','nt_change','germline_5mer',
            'motif_of_mutated_base','hotspot_bases_in_codon',
            'hotspot_can_produce_this_substitution',
            'observed_donor_frac_at_position','class_mean_donor_frac']
    print(out[show].to_string(index=False))
    print(f"\nwrote: {cfg.RESULT/'motif_context.tsv'}")
    print(f"wrote: {cfg.QC/'motif_class_calibration.tsv'}")


if __name__ == '__main__':
    main()
