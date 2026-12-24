"""
33_silent_broad.py -- RUNLIST_33 item 6b: the 23t silent extract at BROAD scope (HC all IGHV; LC IGKV only) -- the one allowed raw-OAS re-walk besides 6c (Cole, 2026-11-19).  BioPhy-Seq env.
Imports 23t (worker_sil: 23b walk(), the 23c clone partition, the nt-level allele screen, CLONE_CONSENSUS_FRAC; NOT edited).  The only change is in memory: 23t.FAMPREF (the scope filter inside
worker_sil, 'IGHV3-' / 'IGKV3-' for family) is replaced by 'IGHV' / 'IGKV'.  Outputs go to result/full_depth/spec33/, never over the existing silent_*_allpos_* files.
Stages (argv):  extract           both chains (HC then LC) -> spec33/silent_calls_allpos_{chain}_broad.parquet, silent_clones_allpos_{chain}_broad.parquet (times logged)
                check             reproduction: restricted to family-scope clones (V gene IGHV3- / IGKV3-) the new extract must equal the existing silent_calls_allpos_* / silent_clones_allpos_*
                                  exactly (clone_id, imgt_pos, gcod, ocod, n_sil_seqs; n_distinct_seqs, L_nt_raw, L_nt_screened).  Exit 3 on any difference.
                test              3 donors of one chain, written with a _test suffix
"""
import sys, time
from multiprocessing import get_context
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
T = seqproc._load_module("t23_broad", "23t_all_site_enrichment.py"); sys.modules["t23_broad"] = T
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
OUT33 = OUT
T.FAMPREF = {"HC": "IGHV", "LC": "IGKV"}                      # in-memory scope override (broad)


def extract(chains=("HC", "LC"), test=False):
    for chain in chains:
        t0 = time.time()
        T.MH.setup(chain)
        fl_ = pd.read_csv(QCD / f"allele_screen_nt_{chain}.tsv", sep="\t")
        T._FLAGS[chain] = {d_: list(zip(g_.allele, g_.imgt_pos.astype(int), g_.germline_codon, g_.observed_codon)) for d_, g_ in fl_.groupby("donor_id")}
        jobs = T.MH.donor_jobs(chain)
        if test:
            jobs = jobs[len(jobs) // 2: len(jobs) // 2 + 3]
        print(f"{chain}: {len(jobs)} donors (broad scope: {T.FAMPREF[chain]}*)", flush=True)
        sils, cls = [], []
        with get_context("fork").Pool(min(cfg.N_WORKERS, 6)) as pool:
            for k, (d, s_, c_) in enumerate(pool.imap_unordered(T.worker_sil, jobs), 1):
                if s_ is not None:
                    sils.append(s_); cls.append(c_)
                if k % 10 == 0 or k == len(jobs):
                    print(f"  {chain} {k}/{len(jobs)} {time.time() - t0:.0f}s", flush=True)
        sil, cl = pd.concat(sils, ignore_index=True), pd.concat(cls, ignore_index=True)
        suf = "_test" if test else ""
        for name, d in ((f"silent_calls_allpos_{chain}_broad{suf}.parquet", sil), (f"silent_clones_allpos_{chain}_broad{suf}.parquet", cl)):
            d.to_parquet(OUT33 / (name + ".tmp"), index=False); (OUT33 / (name + ".tmp")).replace(OUT33 / name)
        print(f"{chain}: {len(sil):,} silent (clone, codon) calls in {len(cl):,} broad-scope clones; {time.time() - t0:.0f}s", flush=True)


def check():
    ok = True
    for chain in ("HC", "LC"):
        pref = {"HC": "IGHV3-", "LC": "IGKV3-"}[chain]
        cl_new = pd.read_parquet(OUT33 / f"silent_clones_allpos_{chain}_broad.parquet")
        sil_new = pd.read_parquet(OUT33 / f"silent_calls_allpos_{chain}_broad.parquet")
        cl_old = pd.read_parquet(OUT / f"silent_clones_allpos_{chain}.parquet")
        sil_old = pd.read_parquet(OUT / f"silent_calls_allpos_{chain}.parquet")
        # family restriction of the new tables: clones that are in the family-scope set by V gene (from the SPEC_32 C0 clone table)
        cc = pq.read_table(OUT / "spec32" / f"oas_clones_{chain}_C0.parquet", columns=["clone_id", "chain", "variant", "v_gene"]).to_pandas()
        cc = cc[(cc.chain == chain) & (cc.variant == "primary")]
        fam_ids = set(cc.clone_id[cc.v_gene.str.startswith(pref)])
        cl_fam = cl_new[cl_new.clone_id.isin(fam_ids)]
        sil_fam = sil_new[sil_new.clone_id.isin(fam_ids)]
        a = cl_fam.sort_values("clone_id").reset_index(drop=True); b = cl_old.sort_values("clone_id").reset_index(drop=True)
        same_cl = len(a) == len(b) and (a.clone_id.to_numpy() == b.clone_id.to_numpy()).all() and all(np.array_equal(a[c].to_numpy(float), b[c].to_numpy(float)) for c in ("n_distinct_seqs", "L_nt_raw", "L_nt_screened"))
        key = ["clone_id", "imgt_pos"]
        s1 = sil_fam.sort_values(key).reset_index(drop=True); s2 = sil_old.sort_values(key).reset_index(drop=True)
        same_sil = len(s1) == len(s2) and all((s1[c].to_numpy() == s2[c].to_numpy()).all() for c in ("clone_id", "imgt_pos", "gcod", "ocod", "n_sil_seqs"))
        print(f"CHECK {chain}: broad clones {len(cl_new):,} (family-scope {len(cl_fam):,} vs existing {len(cl_old):,}) clones equal: {same_cl}; silent calls family-scope {len(sil_fam):,} vs existing {len(sil_old):,} equal: {same_sil}", flush=True)
        ok &= bool(same_cl and same_sil)
    print("SILENT BROAD REPRODUCTION:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 3)


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "extract":
        extract()
    elif st == "test":
        extract(("LC",), test=True)
    elif st == "check":
        check()
