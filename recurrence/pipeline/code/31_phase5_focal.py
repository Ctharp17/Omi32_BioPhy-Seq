"""
31_phase5_focal.py -- SPEC_31 item A at production B (C1 only; scopes germline, family, broad).  BioPhy-Seq env.
Purpose.  Runs 31_focal_evidence.run_c('C1', B) with B = cfg.N_BOOTSTRAP (2000) and the scope list extended to broad (LC broad = all IGKV, as 23s).
Outputs.  result/full_depth/spec31/estimates_calldef_C1_full.tsv, pooled_crp_C1_full.tsv.  Pre-G2 files (B = 200) are left in place.
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc
F31 = seqproc._load_module("f31_p5", "31_focal_evidence.py")
sys.modules["f31_p5"] = F31
C = F31.common
_orig = C.scope_pred


def scope_pred(chain):                                    # LC broad = all IGKV (Cole 2026-11-13)
    d = dict(_orig(chain))
    if chain == "LC":
        d["broad"] = lambda g: g.startswith("IGKV")
    return d


C.scope_pred = scope_pred
F31.SCOPES = ("germline", "family", "broad")
if __name__ == "__main__":
    t0 = time.time()
    B = int(sys.argv[1]) if len(sys.argv) > 1 else int(cfg.N_BOOTSTRAP)
    est, PR = F31.run_c("C1", B)
    est.to_csv(F31.SP31 / "estimates_calldef_C1_full.tsv", sep="\t", index=False)
    PR.to_csv(F31.SP31 / "pooled_crp_C1_full.tsv", sep="\t", index=False)
    F31.log(f"PHASE5 focal C1 B={B}: {len(est)} rows, scopes {F31.SCOPES}, {time.time() - t0:.0f}s")
