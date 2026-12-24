"""
33_multihit_C1.py -- RUNLIST_33 item 6c: C1 multi-hit rate tables, I51Y units and the empirical positional expectation (BioPhy-Seq env; S5F_WINDOW_NORM=1).  Second permitted raw-OAS re-walk
(Cole, 2026-11-19), through the existing 23m2 / 23m3 code by import only.

The 23m2 worker (raw OAS walk, clone partition, clone consensus codons, nt-level allele screen, rate tables by scope x codon-mutability decile x L_bg decile) is imported; two edits are
applied IN MEMORY to its source (the files are not touched):
  (1) the clones entering the rate tables are additionally required to have n_distinct_seqs >= MIN_N (MIN_N = 1 reproduces 23m2 exactly; MIN_N = 2 is C1);
  (2) the worker also returns one row per clone (clone_id, n_distinct_seqs, V gene / allele, load-window start, n_mutations) so that every codon-clone contribution can be traced.
The allele screen is still derived from ALL clones (as in the existing C1 tables, which use the existing screen flags).  Outputs of the walk go to spec33/, never over the existing npz / screen files.
Stages (argv):
  extract <MIN_N> [test]   -> spec33/multihit_rate_tables_v2_{HC,LC}_minn{N}.npz, spec33/allele_screen_nt_{HC,LC}_minn{N}.tsv, spec33/multihit_clones_{HC,LC}_minn{N}.parquet
  check                    MIN_N = 1 npz (donors, T, R, SP) and screen flags must equal the existing multihit_rate_tables_v2_*.npz / allele_screen_nt_*.tsv exactly.  Exit 3 if not.
  analyse                  C1 rate tables (MIN_N = 2) with the 23m2 / 23m3 analysis code on source copies whose inputs / outputs are redirected:
                           spec33/i51y_empirical_baseline_v2_C1.tsv, i51y_units_C1.tsv, estimates_empirical_positional_C1.tsv (+ lineage tables in qc/full_depth/spec33/)
"""
import os, sys, time, types, inspect
from multiprocessing import get_context
from pathlib import Path
import numpy as np, pandas as pd
os.environ.setdefault("S5F_WINDOW_NORM", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from config_import import cfg
import seqproc
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
OUT33, QC33 = OUT, QCD
M2 = seqproc._load_module("m2_c1w", "23m2_multihit_v2.py"); sys.modules["m2_c1w"] = M2


def patch_worker(min_n):
    src = inspect.getsource(M2.worker)
    a = "        inscope = np.array([smap[v] for v in vgene_cl]) & have\n"
    b = "    return donor, dict(T=T, R=R, SP=SP, flags=flag_rows)\n"
    assert src.count(a) == 1 and src.count(b) == 1
    src = src.replace(a, "        inscope = np.array([smap[v] for v in vgene_cl]) & have & (ncd >= MIN_N)\n")
    src = src.replace(b, "    return donor, dict(T=T, R=R, SP=SP, flags=flag_rows, clones=pd.DataFrame({'clone_id': uniq, 'n_distinct_seqs': ncd, 'v_gene': vgene_cl, 'v_allele': allele_cl, 'lo': lo_cl, 'n_mutations': nm}))\n")
    M2.MIN_N = min_n
    exec(compile(src, "23m2.worker(MIN_N patched in memory)", "exec"), M2.__dict__)


def extract(min_n, test=False):
    patch_worker(min_n)
    for chain in ("HC", "LC"):
        t0 = time.time()
        M2.M.setup(chain)
        jobs = M2.M.donor_jobs(chain)
        if test:
            jobs = jobs[len(jobs) // 2: len(jobs) // 2 + 3]
        print(f"{chain}: {len(jobs)} donors, MIN_N = {min_n}", flush=True)
        res, flags, cls = {}, [], []
        with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
            for k, (d, out) in enumerate(pool.imap_unordered(M2.worker, jobs), 1):
                if out is not None:
                    res[d] = out; flags += [(chain,) + r for r in out["flags"]]; cls.append(out["clones"].assign(donor_id=d))
                if k % 10 == 0 or k == len(jobs):
                    print(f"  {chain} {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
        ds = sorted(res)
        F = pd.DataFrame(flags, columns=["chain", "donor_id", "allele", "imgt_pos", "germline_codon", "observed_codon", "k_nt", "germline_aa", "observed_aa", "n_clones_allele", "n_clones_pattern", "frac",
                                         "n_lowshm_allele", "n_lowshm_pattern", "frac_lowshm"])
        suf = f"_minn{min_n}" + ("_test" if test else "")
        F.to_csv(OUT33 / f"allele_screen_nt_{chain}{suf}.tsv", sep="\t", index=False)
        pd.concat(cls, ignore_index=True).to_parquet(OUT33 / f"multihit_clones_{chain}{suf}.parquet", index=False)
        np.savez_compressed(OUT33 / f"multihit_rate_tables_v2_{chain}{suf}.npz", donors=np.array(ds), T=np.stack([res[d]["T"] for d in ds]), R=np.stack([res[d]["R"] for d in ds]), SP=np.stack([res[d]["SP"] for d in ds]))
        print(f"{chain} extract MIN_N={min_n} done {time.time() - t0:.0f}s; screen flags {len(F)}", flush=True)


def check():
    ok = True
    for chain in ("HC", "LC"):
        n = np.load(OUT33 / f"multihit_rate_tables_v2_{chain}_minn1.npz"); o = np.load(OUT / f"multihit_rate_tables_v2_{chain}.npz")
        same = {k: (n[k].shape == o[k].shape and np.array_equal(n[k], o[k])) for k in ("donors", "T", "R", "SP")}
        fn = pd.read_csv(OUT33 / f"allele_screen_nt_{chain}_minn1.tsv", sep="\t", keep_default_na=False); fo = pd.read_csv(QCD / f"allele_screen_nt_{chain}.tsv", sep="\t", keep_default_na=False)
        cols = list(fo.columns)
        fs = len(fn) == len(fo) and fn.sort_values(cols[:6]).reset_index(drop=True)[cols].equals(fo.sort_values(cols[:6]).reset_index(drop=True)[cols])
        print(f"CHECK {chain}: rate tables equal {same}; screen flags equal {fs} ({len(fn)} vs {len(fo)})", flush=True)
        ok &= all(same.values()) and bool(fs)
    print("MULTIHIT REPRODUCTION:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 3)


def make_module(name, fname, subs):
    src = (HERE / fname).read_text()
    for a, b in subs:
        assert src.count(a) >= 1, (fname, a)
        src = src.replace(a, b)
    mod = types.ModuleType(name); mod.__file__ = str(HERE / fname); mod.__dict__["__name__"] = name
    sys.modules[name] = mod
    exec(compile(src, f"{fname}(C1-redirected)", "exec"), mod.__dict__)
    return mod


NPZ_OLD = 'np.load(OUT / f"multihit_rate_tables_v2_{chain}.npz")'
NPZ_NEW = 'np.load(OUT / f"multihit_rate_tables_v2_{chain}_minn2.npz")'


def analyse():
    t0 = time.time()
    m2 = make_module("m2_c1_an", "23m2_multihit_v2.py", [
        (NPZ_OLD, NPZ_NEW),
        ('E1 = seqproc._load_module("e1m2", "23e1_donor_stats.py")', 'E1 = seqproc._load_module("e1m2", "23e1_donor_stats.py")\n    E1.FILES["oas"]["HC"] = "spec32/oas_clones_HC_C1.parquet"'),
        ('E1 = seqproc._load_module("e1m3", "23e1_donor_stats.py")', 'E1 = seqproc._load_module("e1m3", "23e1_donor_stats.py")\n    E1.FILES["oas"]["HC"] = "spec32/oas_clones_HC_C1.parquet"; E1.FILES["oas"]["LC"] = "spec32/oas_clones_LC_C1.parquet"'),
        ('R.to_csv(OUT / "i51y_empirical_baseline_v2.tsv"', 'R.to_csv(OUT / "i51y_empirical_baseline_v2_C1.tsv"'),
        ('T_.to_csv(OUT / "estimates_empirical_positional.tsv"', 'T_.to_csv(OUT / "estimates_empirical_positional_C1.tsv"')])
    print("== analyse_i51y (23m2) on C1", flush=True); m2.analyse_i51y()
    print(f"   {time.time() - t0:.0f}s", flush=True)
    m2.E2G["m"] = seqproc._load_module("e2m3c1", "23e2_estimators.py")
    print("== analyse_positional (23m2) on C1", flush=True); m2.analyse_positional()
    print(f"   {time.time() - t0:.0f}s", flush=True)
    m3 = make_module("i51y_c1b", "23m3_i51y_units.py", [
        (NPZ_OLD, NPZ_NEW),
        ('R.to_csv(OUT / "i51y_units.tsv"', 'R.to_csv(OUT / "i51y_units_C1.tsv"'),
        ('QCD / ("i51y_lineage_merges.tsv" if rname == "any_J_0.80" else f"i51y_lineage_merges_{rname}.tsv")', 'QCD / ("i51y_lineage_merges_C1.tsv" if rname == "any_J_0.80" else f"i51y_lineage_merges_{rname}_C1.tsv")'),
        ('.to_csv(QCD / "i51y_lineage_rules_summary.tsv"', '.to_csv(QCD / "i51y_lineage_rules_summary_C1.tsv"'),
        ('pd.read_csv(OUT / "i51y_empirical_baseline_v2.tsv"', 'pd.read_csv(OUT / "i51y_empirical_baseline_v2_C1.tsv"'),
        ('E1 = seqproc._load_module("e1u", "23e1_donor_stats.py")', 'E1 = seqproc._load_module("e1u", "23e1_donor_stats.py")\n    E1.FILES["oas"]["HC"] = "spec32/oas_clones_HC_C1.parquet"')])
    print("== i51y units (23m3) on C1", flush=True); m3.main()
    print(f"6c analyse done {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "extract":
        extract(int(sys.argv[2]), test="test" in sys.argv)
    elif st == "check":
        check()
    elif st == "analyse":
        analyse()
