"""
33_silent_RS_C1.py -- RUNLIST_33 item 8: silent and R/S quantities (primary exposure 'nt') under C1 (BioPhy-Seq env; S5F_WINDOW_NORM=1).
Imports 23t and runs its `stage_exposure` machinery (Chain, attach_nt, the replacement / silent expectations thinned by the clone's screened consensus nt count L_nt, the donor bootstrap of the item CIs,
the 200 shared resamples of the percentile CIs, MIN_EXPECTED_SILENT, LOW_PS_PR = LOW_SILENT_BASELINE, the R/S rank-only rule) on a source copy of that function in which only the input and output PATHS
are redirected (23t.py itself is not touched):
  inputs  : the 'pre-exposure' tables  -> repro: the existing *_pre_exposure.tsv;  C1: spec31/all_site_{positional,specific,percentiles}_C1.tsv (replacement side, C1)
  clone table: E1.FILES['oas'] swapped to spec32/oas_clones_{chain}_C1.parquet for C1 (the silent calls / L_nt of silent_*_allpos_* are joined on clone_id, so the C1 clone set is the n >= 2
  restriction of the existing silent tables automatically)
  outputs : spec33/all_site_{positional,specific,percentiles}_C1_silent.tsv, all_site_exposure_pooled_checks_C1.tsv (+ qc/full_depth/spec33 baseline and item CI tables)
Scopes germline and family (R/S is not drawn at broad: the existing silent extract is family-scope; broad silent calls exist only from item 6b for the 2g control).
Usage:  33_silent_RS_C1.py repro   existing C0 tables -> qc/full_depth/spec33/repro_*; compared with the existing all_site_*.tsv (germline + family rows): must be identical
        33_silent_RS_C1.py c1
"""
import os, sys, time, inspect, re
os.environ["S5F_WINDOW_NORM"] = "1"
os.environ.pop("ALLSITE_BROAD", None)
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
T = seqproc._load_module("t23_rs", "23t_all_site_enrichment.py"); sys.modules["t23_rs"] = T
OUT, QCD = cfg.FULL_DEPTH_RESULT, cfg.FULL_DEPTH_QC
OUT33, QC33 = OUT, QCD
T.NO_SILENT = False; T.BROAD = False


def build_stage(src_paths, dst_paths):
    s = inspect.getsource(T.stage_exposure)
    s = s.replace("def stage_exposure():", "def stage_exposure_c1():")
    a = s.index('    for nm in ("all_site_positional", "all_site_specific", "all_site_percentiles"):')
    b = s.index('    P0 = pd.read_csv(')
    s = s[:a] + s[b:]
    for old, new in (('OUT / "all_site_positional_pre_exposure.tsv"', 'SRC["P"]'), ('OUT / "all_site_specific_pre_exposure.tsv"', 'SRC["S"]'), ('OUT / "all_site_percentiles_pre_exposure.tsv"', 'SRC["PC"]'),
                     ('OUT / "all_site_positional.tsv"', 'DST["P"]'), ('OUT / "all_site_specific.tsv"', 'DST["S"]'), ('OUT / "all_site_percentiles.tsv"', 'DST["PC"]'),
                     ('OUT / "all_site_exposure_pooled_checks.tsv"', 'DST["POOL"]'), ('QCD / "all_site_silent_baseline_germline_hc.tsv"', 'DST["HC84"]'), ('QCD / "all_site_exposure_item_cis.tsv"', 'DST["ITEMS"]')):
        assert s.count(old) == 1, (old, s.count(old))
        s = s.replace(old, new)
    T.SRC, T.DST = src_paths, dst_paths
    exec(compile(s, "23t.stage_exposure(paths redirected)", "exec"), T.__dict__)


def run(mode):
    t0 = time.time()
    if mode == "repro":
        for ch in ("HC", "LC"):
            T.E1.FILES["oas"][ch] = f"oas_clones_{ch}.parquet"
        src = {"P": OUT / "all_site_positional_pre_exposure.tsv", "S": OUT / "all_site_specific_pre_exposure.tsv", "PC": OUT / "all_site_percentiles_pre_exposure.tsv"}
        dst = {"P": QC33 / "repro_all_site_positional.tsv", "S": QC33 / "repro_all_site_specific.tsv", "PC": QC33 / "repro_all_site_percentiles.tsv", "POOL": QC33 / "repro_pooled_checks.tsv",
               "HC84": QC33 / "repro_hc84.tsv", "ITEMS": QC33 / "repro_item_cis.tsv"}
    else:
        for ch in ("HC", "LC"):
            T.E1.FILES["oas"][ch] = f"spec32/oas_clones_{ch}_C1.parquet"
        src = {"P": OUT / "all_site_positional_C1.tsv", "S": OUT / "all_site_specific_C1.tsv", "PC": OUT / "all_site_percentiles_C1.tsv"}
        dst = {"P": OUT33 / "all_site_positional_C1_silent.tsv", "S": OUT33 / "all_site_specific_C1_silent.tsv", "PC": OUT33 / "all_site_percentiles_C1_silent.tsv", "POOL": OUT33 / "all_site_exposure_pooled_checks_C1.tsv",
               "HC84": QC33 / "all_site_silent_baseline_germline_hc_C1.tsv", "ITEMS": QC33 / "all_site_exposure_item_cis_C1.tsv"}
    build_stage(src, dst)
    T.stage_exposure_c1()
    print(f"{mode} done {time.time() - t0:.0f}s", flush=True)


def compare():
    ok = True
    for nm, key in (("positional", ["chain", "scope", "imgt_pos"]), ("specific", ["chain", "scope", "imgt_pos", "dest_aa"])):
        new = pd.read_csv(QC33 / f"repro_all_site_{nm}.tsv", sep="\t", keep_default_na=False, na_values=[""], float_precision="round_trip")
        old = pd.read_csv(OUT / f"all_site_{nm}.tsv", sep="\t", keep_default_na=False, na_values=[""], float_precision="round_trip")
        old = old[old.scope.isin(["germline", "family"])]
        m = new.merge(old, on=key, suffixes=("_n", "_o"), how="outer", indicator=True)
        unm = int((m._merge != "both").sum())
        cols = [c[:-2] for c in m.columns if c.endswith("_n") and c[:-2] + "_o" in m.columns and pd.api.types.is_float_dtype(m[c])]
        worst = {c: float(np.nanmax(np.abs(m[c + "_n"] - m[c + "_o"]))) for c in cols if m[c + "_n"].notna().any()}
        mx = max(worst.values()) if worst else 0.0
        bad = sorted([(v, k) for k, v in worst.items() if v > 1e-9], reverse=True)[:5]
        print(f"REPRO {nm}: rows new {len(new)} old(germline+family) {len(old)}, unmatched {unm}, {len(cols)} numeric columns compared, max |diff| {mx:.3e}; worst {bad}", flush=True)
        ok &= unm == 0 and mx <= 1e-9
    print("SILENT/RS REPRODUCTION:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 3)


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare()
    else:
        run(sys.argv[1])
