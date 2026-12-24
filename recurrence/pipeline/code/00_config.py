"""
00_config.py -- configuration script for the Omi-32 recurrence analysis.

Every other script imports from here. Nothing below should be duplicated
in another file; if a path or threshold needs to change, change it here.

"""

from pathlib import Path

# ---------------------------------------------------------------- paths --
# Root of this analysis: recurrence/ (contains pipeline/, published/, sensitivity/, data/, sequences/).
# This file lives in recurrence/pipeline/code/, hence parents[2].
ROOT = Path(__file__).resolve().parents[2]

# The Wu lab repo (Wang et al., Immunity 2022;55(6):1105-1117.e4, doi:10.1016/j.immuni.2022.03.019). Read-only -- we never write here.
WULAB = ROOT.parent / "wu-lab_ab-analysis"

# Omi-32 sequence files supplied by Cole.
OMI_SEQS = ROOT / "sequences"

# Wu lab inputs we depend on.
AB_TABLE      = WULAB / "data"   / "SARS-CoV-2-Abs.xlsx"        # 8,048 antibodies
ANARCI_AB_H   = WULAB / "result" / "SARS-CoV-2-Ab_H.csv"        # 7,362 numbered heavy
ANARCI_AB_L   = WULAB / "result" / "SARS-CoV-2-Ab_KL.csv"       # 6,033 numbered light
ANARCI_REF_H  = WULAB / "result" / "Human_IGV_gene_kabat_num_H.csv"
ANARCI_REF_L  = WULAB / "result" / "Human_IGV_gene_kabat_num_KL.csv"
CDRH3_CLUSTER = WULAB / "result" / "CDRH3_cluster.tsv"

# Our outputs.
INTERMEDIATES = ROOT / "pipeline" / "intermediates"   # everything the pipeline writes that is not published/, sensitivity/ or a figure table
RESULT  = INTERMEDIATES            # (was recurrence/result/; kept as a name so the scripts read unchanged)
FIGURES = ROOT / "pipeline" / "figures"   # scratch figure output of the pipeline scripts (created by ensure_dirs(); not versioned)
QC      = INTERMEDIATES            # (was recurrence/qc/; merged into the same folder)
PUBLISHED        = ROOT / "published"                       # the 35 tables the ten published panel notebooks read
SENS_TABLES      = ROOT / "sensitivity" / "tables"          # inputs of the sensitivity notebooks
SELECTOR_VARIANTS = ROOT / "sensitivity" / "selector_variants"   # tables reached only by a non-default selector

# ------------------------------------------------------------- germlines --
# Confirmed by exact match against the ANARCI-numbered IMGT reference:
# 0 mismatches over 98 (heavy) and 93 (light) V-region residues.
OMI32_HV = "IGHV3-33"
OMI32_LV = "IGKV3-20"

# Stratification tiers. Tier 1 is the germline itself, tier 2 the family,
# tier 3 everything. Prefix matching against the gene call.
STRATA = {
    "germline": {"HC": ["IGHV3-33"],  "LC": ["IGKV3-20"]},
    "family":   {"HC": ["IGHV3-"],    "LC": ["IGKV3-"]},
    "all":      {"HC": [""],          "LC": [""]},
}

# IGHV3-30 / IGHV3-30-3 are ~96% identical and routinely confused by germline
# callers. Run the analysis both ways and confirm conclusions are insensitive.
# This only affects comparison-set composition, not Omi-32 itself (IGHV3-33).
MERGE_3_30_VARIANTS = [True, False]

# ------------------------------------------------------- Omi-32 mutations --
# Re-derived from nucleotide sequences; verified by Cole 2026-09-13.
# Kabat positions mapped via the Wu lab ANARCI germline reference, so they
# are consistent with their pipeline by construction.
# (chain, kabat_position, germline_aa, mutant_aa, region, flags)
OMI32_MUTATIONS = [
    ("HC",   "1", "Q", "E", "FR1",    ["n_terminal"]),
    ("HC",  "31", "S", "N", "CDR-H1", []),
    ("HC",  "51", "I", "Y", "CDR-H2", ["hcdr2_conformational"]),
    ("HC",  "55", "S", "G", "CDR-H2", ["hcdr2_conformational"]),
    ("HC",  "58", "Y", "F", "CDR-H2", ["hcdr2_conformational"]),
    ("HC",  "84", "A", "V", "FR3",    []),
    ("LC",   "1", "E", "A", "FR1",    ["n_terminal"]),
    ("LC",   "3", "V", "R", "FR1",    ["n_terminal"]),
    ("LC",   "4", "L", "M", "FR1",    ["n_terminal"]),
    ("LC",  "28", "V", "I", "CDR-L1", ["kabat_unstable"]),
    ("LC",  "32", "Y", "F", "CDR-L1", []),
]

# Two further substitutions fall outside the V-region framework entirely and
# are handled in a separate hand-annotated panel (script 09), never mixed
# into the recurrence statistics:
#   LC S94T  -- CDR-L3, past the end of the numbered V-gene reference
#   LC E107D -- FR4, IGKJ-encoded; check against IGKJ alleles before calling
#               it somatic at all
OMI32_OFF_FRAMEWORK = [
    ("LC", "S94T",  "CDR-L3", "past end of V-gene reference"),
    ("LC", "E107D", "FR4",    "J-encoded; verify against IGKJ alleles"),
]

# The HCDR2 trio, for the co-occurrence / epistasis panel.
HCDR2_TRIO = [("HC", "51", "I", "Y"), ("HC", "55", "S", "G"), ("HC", "58", "Y", "F")]

# ------------------------------------------------------------ thresholds --
# Kabat positions at or above these are excluded: they are CDR3 / FR4, where
# germline-relative mutation calling is not meaningful. Matches Wu lab.
POS_CUTOFF = {"HC": 92, "LC": 87}

# The 5' primer footprint. Mutations at or below this position in database
# antibodies are frequently primer-derived rather than somatic. The Wu lab
# considered excluding these (the line is commented out in SHM_analysis.py).
# We report them but flag them, and repeat the analysis with them excluded.
N_TERMINAL_CUTOFF = 10

# Pooled-donor IDs. These are study-level pools, not individuals. Primary
# analysis keeps them (conservative); sensitivity analysis drops them.
# Curated by hand against the full donor list (2026-09-17) -- a regex on
# "_mix" missed "_pool"/"_Pool"/"_Patients" spellings of the same concept
# (Ehling_bioRxiv_pool, Bullen_Pool, Dejnirattisai_Cell_Patients), so this is
# an explicit list rather than a pattern. Re-check the full donor list by eye
# if new source data is added.
POOLED_DONOR_IDS = [
    "Aishun_Jin_mix",
    "Bullen_Pool",
    "Chen _CellMolImmunol_mix",
    "Crowe_mix",
    "Dejnirattisai_Cell_Patients",
    "Ehling_bioRxiv_pool",
    "Xie_mix",
]

# Antibodies whose V-region differences aren't somatic hypermutation in a
# natural human repertoire, so they don't belong in the primary recurrence
# analysis. Kept in shm_calls_full.tsv (flagged via is_natural_somatic /
# exclusion_reason) rather than dropped, so a sensitivity check is possible.
NON_SOMATIC_ORIGINS = [
    "B-cells;Humanized Mouse",                        # 25 abs -- mouse V-genes, not human SHM
    "hybridoma;SARS-CoV S immunized transgenic mice",  # 1 ab  -- same reason
]
NON_SOMATIC_DONOR_IDS = [
    "PatientPhageLib1",  # 8 abs -- phage display library; Origin misleadingly
                          # says "B-cells;SARS-CoV-2 Human Patient", but
                          # differences from germline reflect library design,
                          # not SHM.
]

# Antigen-agnostic internal control, not an exclusion: healthy donors were
# never exposed to SARS-CoV-2, so recurrence here isn't epitope-driven.
HEALTHY_DONOR_ORIGIN = "B-cells;Healthy Donor"  # 74 abs

# Minimum donors in a stratum before a frequency is reported at all.
MIN_DONORS = 3

# -------------------------------------------- 06c load-line gradient ------
# Continuous-load replacement for 06_cooccurrence.py's quartile-binned
# Mantel-Haenszel test. Load-line fitting/permutation/bootstrap constants.
N_PERMUTATIONS = 10000
N_BOOTSTRAP = 2000
RANDOM_SEED = 20261008
LOAD_CAP = 12       # display only -- L >= LOAD_CAP pooled into one tail group
MIN_GROUP_N = 10    # below this, the tier's 'both' group is descriptive-only

# ------------------------------------------------- 06d coupling analysis --
# HCDR2/LCDR1 Ising coupling model (06d_coupling.py). Reuses
# N_PERMUTATIONS/N_BOOTSTRAP/RANDOM_SEED from the 06c block above.
MIN_CELL = 5       # weighted count floor for the all-three/co-mutated cell;
                   # below this, Firth-style correction engages and the
                   # term is flagged descriptive-only
CLONO_ID = 0.90    # CDR3 aa identity threshold for the recomputed-clonotype
                   # fallback (V+J+same CDR3 length+>=CLONO_ID identity)


# ------------------------------------------------- full-depth IMGT scopes --
# Full-depth IMGT recurrence/coupling across three homology scopes.
# Nothing above is changed.
import os as _os

FULL_DEPTH_RESULT = RESULT / "full_depth"
FULL_DEPTH_QC     = QC / "full_depth"
OAS_RAW_DIR       = ROOT / "oas_downloads" / "raw"

# 7 analysis positions, Kabat names (Cole 2026-11-12). Drop HC1, LC1, LC3, LC4.
SPEC23_POSITIONS = {"HC": ["31", "51", "55", "58", "84"], "LC": ["28", "32"]}
SPEC23_FOCAL_PAIRS = [("HC", "51", "55"), ("HC", "51", "58"), ("HC", "55", "58"),
                      ("LC", "28", "32")]
# Omi-32 substitutions at the 7 positions: (chain, kabat, germline_aa, omi32_aa)
SPEC23_SUBS = [("HC", "31", "S", "N"), ("HC", "51", "I", "Y"), ("HC", "55", "S", "G"),
               ("HC", "58", "Y", "F"), ("HC", "84", "A", "V"),
               ("LC", "28", "V", "I"), ("LC", "32", "Y", "F")]

# Scopes: prefix match on the V-gene name (empty prefix = everything).
SPEC23_SCOPES = {
    "germline": {"HC": ["IGHV3-33"], "LC": ["IGKV3-20"]},
    "family":   {"HC": ["IGHV3-"],   "LC": ["IGKV3-"]},
    "broad":    {"HC": ["IGHV"],     "LC": ["IGKV", "IGLV"]},
}

# IMGT integer cutoffs equivalent to POS_CUTOFF (Kabat HC 92 = Cys = IMGT 104;
# Kabat LC 87 = Tyr = IMGT 103). Positions >= cutoff are CDR3/FR4 and excluded.
IMGT_POS_CUTOFF = {"HC": 104, "LC": 103}

# 23b: multiprocessing workers and benchmark gating.
N_WORKERS = max(1, (_os.cpu_count() or 2) - 1)
B1_MIN_MATCH = 0.995          # Check B1 aa-vs-ANARCI_numbering agreement
B1_SAMPLE_PER_STUDY = 2000
MAX_FULL_PASS_HOURS = 8.0     # STOP threshold for the 23b benchmark projection

# 23c: clonotyping / evidence tiers.
C1_MIN_ARI = 0.99
CLONE_CONSENSUS_FRAC = 0.50   # call a mutation if carried by >50% of distinct seqs

# 23d: error floor and undocumented-allele screen.
ALLELE_SCREEN_FRAC = 0.30
ALLELE_SCREEN_LOWSHM_FRAC = 0.20
RARE_EVENT_MAX_CLONES = 50
# donor_balanced only (Cole 2026-11-12): donors with fewer eligible clones than this, per scope x chain x metric, are dropped.
MIN_CLONES_PER_DONOR = 20
# Judgment calls for the allele screen (not in the spec): without a floor on group size a single carrier
# among a handful of clones would be flagged.
SCREEN_MIN_CLONES = 10
SCREEN_MIN_LOWSHM_CLONES = 5

# Condition 3 (Cole 2026-11-12): confusable-allele masking. Allele pairs with >= this
# V-region nt identity whose germline aa differ at a position are masked (not called)
# at that position for reads assigned to either member.
CONFUSABLE_NT_IDENTITY = 0.97
CONFUSABLE_MIN_COMPARED_NT = 150
# Gene pairs that are empirically confusable in OAS (Arm A flip rates: 3-72/73 at 58 = 54%,
# 3-43/3-9 at 58 = 15%) but fall BELOW the nt-identity threshold (3-72 vs 3-73 = 90.4% over the
# V region: they differ in the CDRs). Added as a labelled second source, all allele pairs.
CONFUSABLE_EXTRA_GENE_PAIRS = [("IGHV3-72", "IGHV3-73"), ("IGHV3-43", "IGHV3-9")]

# 23e: donor-bootstrap WITH REFIT for the GLMM CI, focal metrics only (a refit per resample for every
# group is cost-prohibitive); 0 disables.
GLMM_BOOT = 100

# 23f: rarefaction.
RAREFACTION_DEPTHS = [50, 100, 300, 1000, 3000, None]   # None = all clones
RAREFACTION_REPS = 20


def find(name):
    """Return the path of table `name`: first existing match over intermediates/, intermediates/full_depth/, published/,
    sensitivity/tables/ and sensitivity/selector_variants/ (that order); FileNotFoundError naming all five if absent.

    READ-ONLY. Never use the result to build a WRITE path: find() resolves to a published or sensitivity table when no
    intermediate copy exists, so writing to it would overwrite a published table.  (Written for restarting the pipeline
    at a later script against the shipped tables: change that script's read to cfg.find(name), or copy the table into
    pipeline/intermediates/ first.)"""
    dirs = (INTERMEDIATES, INTERMEDIATES / "full_depth", PUBLISHED, SENS_TABLES, SELECTOR_VARIANTS)
    for d in dirs:
        if (d / name).exists():
            return d / name
    raise FileNotFoundError(f"{name} not found in: " + ", ".join(str(d) for d in dirs))


def ensure_dirs():
    for d in (RESULT, FIGURES, QC):
        d.mkdir(parents=True, exist_ok=True)


if __name__ == "__main__":
    ensure_dirs()
    print(f"ROOT   : {ROOT}")
    print(f"WULAB  : {WULAB}   exists={WULAB.exists()}")
    print(f"OMI    : {OMI_SEQS} exists={OMI_SEQS.exists()}")
    for f in (AB_TABLE, ANARCI_AB_H, ANARCI_AB_L, ANARCI_REF_H, ANARCI_REF_L):
        print(f"  {'OK ' if f.exists() else 'MISSING'}  {f.name}")
    print(f"\n{len(OMI32_MUTATIONS)} framework mutations + "
          f"{len(OMI32_OFF_FRAMEWORK)} off-framework = "
          f"{len(OMI32_MUTATIONS) + len(OMI32_OFF_FRAMEWORK)} total")
