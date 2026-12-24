"""
31_i51y_evidence.py -- SPEC_31 item C (I51Y units under the chosen definition, C1).  BioPhy-Seq env.
Inspection result (SPEC_31 C): the empirical multi-hit null (23m2) rests on donor-level rate tables (`multihit_rate_tables_v2_HC.npz`: counts by codon-mutability decile x L_bg decile)
built by a raw codon re-walk; they carry NO clone_id and NO per-sequence codons.  Per SPEC_31 C ('If no'): do NOT re-walk raw OAS; apply the CLONE RESTRICTION only.
  * clone-level inputs (clone table, eligible set, observed consensus Tyr, lineages, L_bg) come from the C1 table (23e1 input path swapped in memory, clone_ids are a subset of the existing ones);
  * the empirical null's RATE TABLES stay those of the existing (C0) re-walk -> the 'empirical_both' rows are PARTIAL (rates estimated on all clones incl. singletons / n_with <= 0.5n);
  * the s5f_product null needs only clone-level inputs and is fully recomputed under C1.
Implementation: the 23m3 source is executed from memory with its OUTPUT paths redirected (nothing in result/ or qc/ outside spec31 / spec30_31_32 is written) and the E1 input swapped.
Output: result/full_depth/spec31/i51y_units_calldef.tsv (+ lineage merge tables in qc/full_depth/spec30_31_32/i51y_*).
"""
import os, sys, types
os.environ["S5F_WINDOW_NORM"] = "1"
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import seqproc
from config_import import cfg

src = (Path(__file__).resolve().parent / "23m3_i51y_units.py").read_text()
subs = [('R.to_csv(OUT / "i51y_units.tsv"', 'R.to_csv(OUT / "i51y_units_calldef.tsv"'),
        ('QCD / ("i51y_lineage_merges.tsv" if rname == "any_J_0.80" else f"i51y_lineage_merges_{rname}.tsv")',
         'QCD / ("i51y_lineage_merges_C1.tsv" if rname == "any_J_0.80" else f"i51y_lineage_merges_{rname}_C1.tsv")'),
        ('.to_csv(QCD / "i51y_lineage_rules_summary.tsv"', '.to_csv(QCD / "i51y_lineage_rules_summary_C1.tsv"'),
        ('E1 = seqproc._load_module("e1u", "23e1_donor_stats.py")',
         'E1 = seqproc._load_module("e1u", "23e1_donor_stats.py")\n    E1.FILES["oas"]["HC"] = "spec32/oas_clones_HC_C1.parquet"')]
for a, b in subs:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
mod = types.ModuleType("i51y_c1")
mod.__file__ = str(Path(__file__).resolve().parent / "23m3_i51y_units.py")   # the source uses __file__ for sys.path
mod.__dict__["__name__"] = "i51y_c1"
sys.modules["i51y_c1"] = mod
exec(compile(src, "23m3_i51y_units(C1-redirected)", "exec"), mod.__dict__)
if __name__ == "__main__":
    mod.main()
