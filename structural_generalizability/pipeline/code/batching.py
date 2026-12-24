# Deterministic batching of accepted chains for S4 (shared by the driver and the ChimeraX script; stdlib only).
import csv
import os


def numbering_qc_path(run, setname):
    """numbering_qc_set<S>.tsv. Set D's is one of the sensitivity tables (<SG>/sensitivity/tables/numbering/); the other sets' stay in <run>/numbering/."""
    if setname == 'D':
        return os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'sensitivity', 'tables', 'numbering', 'numbering_qc_setD.tsv'))
    return f'{run}/numbering/numbering_qc_set{setname}.tsv'


def accepted_labels(run, setname):
    """Chains to measure, ordered by entry, from selection + numbering QC (excludes failed chains)."""
    rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))  # noqa: E731
    sel = [r for r in rd(f'{run}/numbering/chain_selection_set{setname}.tsv') if r['status'] == 'accepted' and r['route'] != 'reference']
    nq = {r['label']: r['numbering_status'] for r in rd(numbering_qc_path(run, setname))}
    out = []
    for r in sel:
        label = f"{r['entry']}_{r['Hchain']}"  # numbering files label chains by the SAbDab chain ID
        if nq.get(label) != 'fail':
            out.append((r['entry'], label))
    return sorted(out)


def batches(run, setname, size):
    """List of lists of (entry, label); a batch closes at the first entry boundary at/after `size` chains."""
    chains, out, cur, last = accepted_labels(run, setname), [], [], None
    for e, l in chains:
        if len(cur) >= size and e != last:
            out.append(cur)
            cur = []
        cur.append((e, l))
        last = e
    if cur:
        out.append(cur)
    return out
