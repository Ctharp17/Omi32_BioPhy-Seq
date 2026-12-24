"""
23m2w_wording_patch.py -- SPEC_25 item 2 (flag B-03): regenerate ONLY the `wording` column of i51y_empirical_baseline_v2.tsv from the stored obs/E CIs, with the corrected rule
(23m2_multihit_v2.i51y_wording).  No bootstrap is repeated (a full 23m2 rerun would redo ~2000 bootstraps per row).  The previous text is kept in `wording_specfix_v2`.  Refuses to run twice.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from config_import import cfg
import seqproc

M2 = seqproc._load_module("m2w", "23m2_multihit_v2.py")
P = cfg.FULL_DEPTH_RESULT / "i51y_empirical_baseline_v2.tsv"
d = pd.read_csv(P, sep="\t")
if "wording_specfix_v2" in d.columns:
    sys.exit("already patched")
d["wording_specfix_v2"] = d.wording
d["wording"] = [M2.i51y_wording(r.scope, r.ci_low, r.ci_high) for r in d.itertuples()]
d.to_csv(P, sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 90)
print(d[["scope", "variant", "obs_over_E_emp", "ci_low", "ci_high", "wording"]].round(3).to_string(index=False))
