# Conformational landscape of the HCDR2 window (IMGT 56,57,58,59,62,63,64,65,66; C-alpha) in the 11OL frame.
# One chain per distinct VH in set D (best framework fit among the chains passing the layer) + the six references; pairwise window
# RMSD without further superposition (structures are already in the framework-fitted frame); scipy.cluster.hierarchy average linkage
# (method of record), fcluster(distance, 1.5 A). The in-house numpy UPGMA below is only a cross-check.
# Layers: MAIN = 'i+ii+pap' (paired only 7a, resolution <= 3.5 A 7b, no partner at the paratope 7e; all adopted); 'i+ii' and 'all' = sensitivity; 'i+ii+pap+iii' = sensitivity (also drops divergent_framework, 7c).
# Needs: results/_coords_D/11OL/batch_*/window_ca.tsv (04_run.py D --size 50 --out <RUN>/results/_coords_D --frames 11OL),
#        <SG>/sensitivity/tables/setD_analysis/distinct_vh_master_{all,i+ii,i+ii+pap+iii}.tsv (06_near_hits_phi.py; the main layer i+ii+pap is in <SG>/published/)
# Usage: python 07_conformational_landscape.py [cut=1.5]
import glob
import sys
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from hcdr2_common import RUN, REFERENCES, PUB, SENS

CUT = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
OUT = f'{RUN}/results/setD/analysis'
AS = f'{SENS}/setD_analysis'   # sensitivity tables (layer tables, cluster summaries) live here
WIN = [56, 57, 58, 59, 62, 63, 64, 65, 66]
LAYERS = ['all', 'i+ii', 'i+ii+pap', 'i+ii+pap+iii']   # MAIN = i+ii+pap (7a, 7b, 7e adopted); i+ii and all = sensitivity; +iii = sensitivity (7c)
MAIN = 'i+ii+pap'

w = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{RUN}/results/_coords_D/11OL/batch_*/window_ca.tsv'))])
assert (w.frame == '11OL').all()
xyz = {l: {int(p): np.array([x, y, z]) for p, x, y, z in zip(g.imgt_pos, g.x, g.y, g.z)} for l, g in w.groupby('label')}
pc = pd.read_csv(f'{RUN}/results/setD/11OL/per_chain.tsv', sep='\t').set_index('label')
refl = list(REFERENCES)


def rmsd(a, b):
    ks = [k for k in WIN if k in a and k in b]
    return float(np.sqrt(np.mean([((a[k] - b[k]) ** 2).sum() for k in ks]))) if ks else np.nan


errs = [abs(rmsd(xyz[l], xyz[r]) - pc.loc[l, f'ca_w1_{r}']) for l in xyz if l in pc.index and pc.loc[l, 'kind'] == 'chain' for r in refl if r in xyz]
print(f'validation: {len(errs)} chain-reference RMSDs recomputed from saved coordinates; max abs diff vs per_chain.tsv = {np.nanmax(errs):.4f} A')


def upgma(D, cut):
    """Cross-check only: average linkage, merge while closest pair distance <= cut."""
    clusters = {i: [i] for i in range(len(D))}
    cd = {(i, j): D[i, j] for i in clusters for j in clusters if i < j}
    nxt = len(D)
    while len(clusters) > 1:
        (a, b), d = min(cd.items(), key=lambda kv: (kv[1], kv[0]))
        if d > cut:
            break
        new = nxt
        nxt += 1
        na, nb = len(clusters[a]), len(clusters[b])
        for c in clusters:
            if c not in (a, b):
                cd[(min(c, new), max(c, new))] = (na * cd[(min(a, c), max(a, c))] + nb * cd[(min(b, c), max(b, c))]) / (na + nb)
        for k in [k for k in cd if a in k or b in k]:
            del cd[k]
        clusters[new] = clusters.pop(a) + clusters.pop(b)
    lab = np.zeros(len(D), int)
    for ci, mem_ in enumerate(clusters.values()):
        lab[mem_] = ci
    return lab


def same_partition(a, b):
    return len(set(zip(a, b))) == len(set(a)) == len(set(b))


def top(s, k=4):
    vc = s.value_counts()
    return ', '.join(f'{a} {b}' for a, b in vc.head(k).items()) + (f', +{len(vc) - k}' if len(vc) > k else '')


pd.set_option('display.width', 280)
pd.set_option('display.max_colwidth', 80)
results = {}
for layer in LAYERS:
    m = pd.read_csv(f'{PUB if layer == "i+ii+pap" else AS}/distinct_vh_master_{layer}.tsv', sep='\t')
    mem = m[m.label.isin(xyz)].copy()
    mem['n_pos'] = [len(xyz[l]) for l in mem.label]
    n_inc = int((mem.n_pos < len(WIN)).sum())
    mem = mem[mem.n_pos == len(WIN)]
    labels = refl + list(mem.label)
    pts = [xyz[l] for l in labels]
    n = len(labels)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = rmsd(pts[i], pts[j])
    pd.DataFrame(D, index=labels, columns=labels).round(3).to_csv(f'{OUT}/window_rmsd_matrix_11OL_{layer}.tsv', sep='\t')
    Z = linkage(squareform(D, checks=False), method='average')
    raw = fcluster(Z, t=CUT, criterion='distance')
    # renumber by size (largest = 1)
    order = {c: i + 1 for i, (c, _) in enumerate(pd.Series(raw).value_counts().items())}
    lab = np.array([order[c] for c in raw])
    ok = same_partition(lab, upgma(D, CUT))
    print(f'\n##### layer {layer}: {len(m)} distinct VH, {len(mem)} with complete window ({n_inc} incomplete dropped) + 6 references = {n} structures; '
          f'{lab.max()} clusters at {CUT} A (scipy average linkage); numpy UPGMA cross-check identical partition: {ok}')
    res = pd.DataFrame({'label': labels, 'kind': ['REF'] * 6 + ['VH'] * len(mem), 'cluster': lab})
    res = res.merge(mem[['label', 'entries', 'gene_allele', 'res56', 'res63', 'res66', 'germ63', 'unmutated_loop', 'phi63', 'resolution', 'divergent_framework',
                         'vhh_like']], on='label', how='left')
    res.to_csv(f'{OUT}/window_clusters_11OL_{layer}_cut{CUT}.tsv', sep='\t', index=False)
    idx = {l: i for i, l in enumerate(labels)}
    rows = []
    for c, g in res.groupby('cluster'):
        v = g[g.kind == 'VH']
        ii = [idx[l] for l in g.label]
        sub = D[np.ix_(ii, ii)]
        rows.append({'cluster': c, 'n_VH': len(v), 'refs': ','.join(g[g.kind == 'REF'].label), 'medoid': g.label.iloc[int(np.argmin(sub.mean(axis=1)))],
                     'intra_mean_A': round(sub[np.triu_indices(len(ii), 1)].mean(), 2) if len(ii) > 1 else np.nan,
                     'genes': top(v.gene_allele), 'res56': top(v.res56, 3), 'res63': top(v.res63, 3), 'res66': top(v.res66, 3),
                     'phi63>0': f"{int((v.phi63 > 0).sum())}/{int(v.phi63.notna().sum())}", 'unmut': int(v.unmutated_loop.sum()),
                     'divergent': int((v.divergent_framework.astype(str) == 'True').sum())})
    cs = pd.DataFrame(rows)
    cs.to_csv(f'{AS}/window_cluster_summary_11OL_{layer}_cut{CUT}.tsv', sep='\t', index=False)
    results[layer] = (res, cs, D, labels)
    print(f'cluster sizes (VH): {cs.n_VH.tolist()[:20]}{" ..." if len(cs) > 20 else ""}; singletons {int((cs.n_VH + (cs.refs != "").astype(int) == 1).sum())} of {len(cs)} clusters')
    print(cs[cs.n_VH >= 2].to_string(index=False))
    print('references:', {r: int(res[res.label == r].cluster.iloc[0]) for r in refl})
    # nearest other cluster to each reference's cluster (medoid distance), and ref-ref distances
    print('reference-reference window RMSD (A):'); print(pd.DataFrame(D[:6, :6], index=refl, columns=[r[:9] for r in refl]).round(2).to_string())

# Omi-32 reference group: cluster membership and nearest VH, per layer
GRP = ['I51Y_unbound', 'Omi32_unbound', 'germline_BA4', 'Omi32_BA4']
for layer in LAYERS:
    res, cs, D, labels = results[layer]
    idx = {l: i for i, l in enumerate(labels)}
    rc = res[res.kind == 'REF'].set_index('label').cluster
    gc = rc[GRP].mode()[0]
    members = res[(res.cluster == gc) & (res.kind == 'VH')]
    print(f'\n[{layer}] Omi-32 reference cluster = {gc} (holds {", ".join(rc[rc == gc].index)}); VH members: {len(members)} '
          f'{list(members.entries + " " + members.gene_allele)}; reference-only: {len(members) == 0}')
    vh = res[res.kind == 'VH'].set_index('label')
    for r in GRP + ['triple_unbound']:
        vh['d_' + r] = D[idx[r], [idx[l] for l in vh.index]]
    vh['mean_to_4'] = vh[['d_' + r for r in GRP]].mean(axis=1)
    cols = ['entries', 'gene_allele', 'cluster', 'res56', 'res63', 'res66', 'd_Omi32_BA4', 'd_I51Y_unbound', 'mean_to_4', 'divergent_framework']
    print(vh.nsmallest(6, 'mean_to_4')[cols].round(2).to_string())
    vh.nsmallest(20, 'mean_to_4')[cols].round(3).to_csv(f'{OUT}/window_nearest_to_omi32_group_{layer}.tsv', sep='\t')

# concordance between consecutive layers
for la, lb in [('all', 'i+ii'), ('i+ii', 'i+ii+pap'), ('i+ii+pap', 'i+ii+pap+iii')]:
    ra, rf = results[la][0], results[lb][0]
    j = ra[['label', 'cluster']].merge(rf[['label', 'cluster']], on='label', suffixes=('_a', '_b'))
    ct = pd.crosstab(j['cluster_a'], j['cluster_b'])
    big = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index[:6]]
    big = big[big.sum().sort_values(ascending=False).index[:6]]
    print(f'\nconcordance {la} -> {lb}: {len(j)} structures in both (largest clusters; rows {la}, columns {lb})')
    print(big.to_string())
    removed = ra[(ra.kind == 'VH') & ~ra.label.isin(rf.label)]
    print(f'removed going {la} -> {lb}: {len(removed)} VH; by {la} cluster:', removed.cluster.value_counts().head(8).to_dict())
