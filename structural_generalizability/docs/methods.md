# Methods — HCDR2 structural generalizability (Figure 7e–g)

*Methods for the analyses in this folder behind Figure 7e (HCDR2 sequences and loop overlay of the IGHV3-33-like antibodies), Figure 7f (CDR Cα RMSD upon binding) and Figure 7g (germline against mature, per CDR). The panels are drawn by `main_1b_setB_hcdr2_sequences.ipynb`, `main_2_binding_rmsd_by_cdr.ipynb` and `main_3_germline_vs_mature_by_cdr.ipynb` in `../Figures/Figure_7-S_Figure_17/`, and by `pipeline/code/36_fig_panel1_setB_hcdr2.py` (loop overlay). Section 7 lists the sensitivity and validation checks; their tables are in `sensitivity/tables/` and shown by the notebooks in `sensitivity/`. Positions are in the **sequential numbering of the manuscript**, with IMGT numbers in parentheses; the HCDR2 window is sequential 51–59 = IMGT 56–66.*

---

## 1. Structure selection

Antibody structures were taken from the Structural Antibody Database (SAbDab)<sup>ref</sup>, accessed 16 November 2026. Two exports were used: the unbound-entry export (2,438 heavy- and light-chain instances across 1,419 PDB entries), which supplies the unbound comparison sets and the unbound side of every pair, and the full summary of all entries, which supplies antigen-bound structures. SAbDab infers "unbound" from the absence of a detected antigen chain, so unbound entries can still contain non-antigen partners; this is screened for explicitly (Section 3).

Structures were retained if the heavy chain was human, the structure was determined by X-ray crystallography or electron microscopy, and a variable-domain sequence was present. For the comparison sets used in Figure 7e, chains were further restricted to an 8-residue IMGT CDR-H2, the same length as Omi-32, so that every loop position has a one-to-one counterpart. Four nested sets were defined: **B**, IGHV3-33-like (IGHV3-30/33 assignments carrying Trp at IMGT 57, the IGHV3-33-defining CDR-H2 residue; 9 distinct VH); **A**, IGHV3-30/33 (47); **C**, all IGHV3 (169); and **D**, all human IGHV genes (367 distinct VH from 818 measured chains). IGHV3-30 and IGHV3-33 are ~98% identical and cannot be separated by germline assignment, so they are pooled, and set B is defined by the observed residue at IMGT 57.

**Reference structures.** Six Omi-32 states were used: germline Fab unbound (PDB 11OU), I51Y Fab unbound and I51Y/S56G/Y59F Fab unbound (this study), Omi-32 Fab unbound (11OR), germline Fab bound to BA.4 RBD (11OO) and Omi-32 Fab bound to BA.4 RBD (11OL). The two unbound-to-bound reference pairs, 11OU→11OO and 11OR→11OL, are matched on antigen (BA.4 RBD on both sides); the BA.1-bound germline complex (11OQ, 3.2 Å) was not used as the anchor, because selecting it by resolution would have compared a BA.1 complex with a BA.4 complex.

## 2. Numbering and chain verification

Deposited residue numbering is not comparable across entries, so every heavy chain was renumbered from its modelled residues with ANARCI<sup>ref</sup> in the IMGT scheme<sup>ref</sup> (AHo numbering<sup>ref</sup> was stored but not used). A chain was accepted only if it could be located by SAbDab's author chain identifier — or, failing that, identified by containing the entry's CDR-H2 and CDR-H3 — contained exactly one ANARCI heavy domain, matched SAbDab's variable-domain sequence at ≥95% identity, carried an IGHV germline call, and passed numbering quality control: the conserved residues Cys23, Trp41 and Cys104 present, numbering strictly increasing without duplicates, and at least 60 framework positions modelled. Every exclusion is logged with the check applied, the measured value and the threshold.

## 3. Superposition and loop measurement

Loops were compared after superposing the **framework only**, so that the measured quantity is the position of the loop relative to its own framework rather than a global fit dominated by elbow angle and VH–VL packing. Heavy-chain loops use a VH-framework fit on Cα atoms at IMGT 1–26, 39–53 and 68–104, which excludes CDR1, the HCDR2 window together with two flanking positions on each side (54–67), and the J-encoded FR4. Light-chain loops use the equivalent VL-framework fit. Atom pairs are formed by IMGT position regardless of residue identity, so that mutated positions are not dropped differentially between antibodies. Fitting is least-squares rigid-body superposition<sup>ref</sup> as implemented in UCSF ChimeraX<sup>ref</sup>, with iterative pruning of pairs more than 2.0 Å apart.

A superposition was accepted if the framework Cα RMSD was ≤1.0 Å (1.0–1.5 Å flagged, >1.5 Å failed), at least 80% of pairs survived pruning, and the Cα atoms of Cys23, Trp41 and Cys104 lay within 2.5 Å of the reference after fitting — an anchor check that detects misregistered numbering, which can coexist with a low pruned RMSD. Every chain was additionally superposed by ChimeraX `matchmaker` using its own sequence alignment, as a numbering-independent control, and flagged if the resulting loop RMSD differed by more than 0.5 Å.

Without further fitting, the Cα RMSD of each CDR was then computed between the superposed structures. The HCDR2 window is sequential 51–59 (IMGT 56–66); IMGT 66 lies formally in FR3 but carries the Omi-32 Y59F substitution and is included. RMSDs over IMGT 56–65 and over all backbone atoms (N, Cα, C, O) are reported as sensitivity measures; all-atom RMSD is not used, because side chains differ between sequences. A CDR value was retained only when the number of compared residues reached max(3, 0.8 × the shorter loop), which guards against numbering offsets producing an RMSD over one or two atoms.

For comparisons between an unbound and a bound structure of the same antibody, the two windows must be identical in sequence; any residue-type mismatch at a shared IMGT key in 56–66 therefore indicates a numbering artefact and excludes the pair. This guard removed 13 background pair rows across five antibody–entry combinations, in each case caused by an unmodelled stretch inside CDR-H2 that shifted the ANARCI numbering of the modelled residues.

## 4. Conformational change on binding (Figure 7f)

For every antibody with both an unbound and an antigen-bound structure of the *same* antibody, the Cα RMSD of each CDR between the two states was measured as in Section 3. Antibodies were matched between entries by a **same-antibody rule**: identical CDR-H3, identical HCDR2 window, and VH and VL sequence identity of at least 0.95.

The unbound side is the best-resolution unbound entry, excluded if any non-antibody polymer or ligand heavy atom lies within 5 Å of any CDR; this partner screen removed 39 pair rows. The bound side requires a genuine antigen component — ions, crystallisation additives and monosaccharide-only ligands do not count as antigen — determined by X-ray or electron microscopy at 3.5 Å or better. Where an antibody has several bound entries, all were measured and the per-antibody median and range reported; the representative entry is the one in which HCDR2 contacts antigen (any heavy atom within 4 Å), and otherwise the best-resolution entry, with resolution-first selection reported as a sensitivity.

The **mature background** is every human, non-germline, paired-chain antibody with a qualifying unbound–bound pair, with no restriction on CDR-H2 length: *n* = 268 antibodies (190 with an 8-residue CDR-H2), of which 260–261 have measurable light-chain CDRs. Germline and inferred-germline antibodies, lineage intermediates (VH or VL identity below 0.95 to their germline) and the Omi-32 references are excluded from the background.

**Germline and inferred-germline antibodies** were identified by two independent definitions, reported separately and combined: (a) an annotation definition, from entry titles and compound names matching germline, UCA, unmutated common ancestor, inferred precursor or ancestor, least-mutated common ancestor, germline-reverted, or an iGL/GL suffix — every hit hand-checked and false positives such as germline-targeting immunogen papers removed; and (b) a sequence definition, ANARCI V-gene identity ≥0.98 for both VH and VL with an HCDR2 identical to the germline allele. The primary set is the union, restricted to human antibodies and excluding intermediates and the Omi-32 anchor: *n* = 21. Mouse and macaque antibodies (*n* = 14) are reported as a separate sensitivity row. Of 146 human germline/UCA antibodies identified, 25 had both an unbound and a real-antigen bound entry and 24 passed numbering, fit and partner screening.

Distributions were compared by Mann–Whitney *U* with Cliff's δ, across all six CDRs with a Holm correction for the six comparisons. Figure 7f shows the background as violins, the germline/UCA antibodies as individual points, and the Omi-32 germline (11OU→11OO) and mature (11OR→11OL) values as marked points.

## 5. Germline against mature within lineages (Figure 7g)

Figure 7f compares germline antibodies with an unrelated mature background. Figure 7g makes the paired comparison: within one lineage, how different are the germline and mature loops from each other, before and after binding.

Lineages were assembled from the germline/UCA set by finding mature members of the same lineage that themselves have both an unbound and a bound structure. Membership was established from lineage names in the titles of single-antibody entries and from germline-gene and CDR-H3 agreement, with a framework-identity requirement to the lineage's germline antibody (VH and VL framework identity ≥0.70 for medium confidence; ≥0.85 together with CDR-H3 identity ≥0.6 for high confidence). Pairings supported only by gene and CDR-H3 agreement were classed as unverified and excluded. Ten lineages qualified — 10E8, 48G7, 4E10, 652, 7G12, CH58/CH59, CH65–CH67, DH270, PCT64 and the merged VRC01 class — together with Omi-32 as the reference row.

Four cross-structure distances were measured per CDR, each by the framework fit of Section 3 with the first structure as reference:

| | |
|---|---|
| *d*<sub>1</sub> | germline unbound vs mature unbound |
| *d*<sub>2</sub> | germline unbound vs mature bound |
| *d*<sub>3</sub> | mature unbound vs mature bound |
| *d*<sub>4</sub> | germline bound vs mature bound |

Figure 7g shows *d*<sub>1</sub> (apo) and *d*<sub>4</sub> (bound). Because these are comparisons between different antibodies, a CDR is compared only where the two loops have the same length, and only where at least 70% of the loop is modelled in both; CDRs failing either condition are left missing rather than estimated. All germline × mature antibody combinations and all bound copies are pooled, and the median is reported with its range. Omi-32's own values reproduce the reference matrix (*d*<sub>1</sub> 3.39 Å, *d*<sub>2</sub> 3.16 Å, *d*<sub>3</sub> 0.71 Å, *d*<sub>4</sub> 0.92 Å).

Within-lineage induced fit was compared as Δ = (germline unbound→bound) − (mature unbound→bound) per CDR, tested by Wilcoxon signed-rank across the ten lineages.

## 6. HCDR2 sequences and loop overlay (Figure 7e)

The HCDR2 window (sequential 51–59; IMGT 56, 57, 58, 59, 62, 63, 64, 65, 66) was extracted for every set-B antibody in the main analysis layer, one chain per distinct VH sequence (*n* = 9), and aligned against the Omi-32 germline (IGHV3-33) and Omi-32. Rows are ordered by the number of window differences from the Omi-32 germline, with ties broken by the smaller number of V-region amino-acid mutations; residues identical to the germline are shown in grey and differences boxed. Antigens are annotated from PDB entry titles and from the SAbDab entries of the same antibody; two set-B antibodies are myeloma immunoglobulins of unknown specificity, and one (2IG2) is an IGHV3-30 sequence carrying a somatic Trp at IMGT 57. No Omi-32 intermediate structures appear in this panel. Across the full human set of 367 distinct VH sequences with an 8-residue CDR-H2, tyrosine at position 51 occurs only in Omi-32.

The loop overlay shows the HCDR2 of the same nine antibodies with unbound Omi-32 (11OR) and its unbound germline (11OU), after the framework fit of Section 3 in the unbound-germline (11OU) frame. It is rendered in UCSF ChimeraX by `pipeline/code/36_fig_panel1_setB_hcdr2.py`; the view is set by hand, so the shipped image is the record.

## 7. Sensitivity and validation analyses

*None of these is a published panel. The tables behind them are shown in the notebooks in `sensitivity/`.*

**Set definition and layers.** Four nested homology levels (IGHV3-33-like, IGHV3-30/33, IGHV3, all human IGHV) are reported side by side. The main layer requires paired chains, resolution ≤3.5 Å and no partner at the paratope; restriction by CDR-H2 length and by framework divergence from IGHV3-33 are reported as separate layers. An earlier definition requiring ≥80% whole-V identity to IGHV3-33\*01 was rejected because identity falls with CDR mutation, so the cutoff preferentially removed the heavily loop-mutated antibodies of interest.

**Superposition.** Pruned against unpruned fits; ANARCI-paired against `matchmaker` sequence-aligned superposition; two alternative reference frames (unbound germline 11OU and bound Omi-32 11OL), which differ by ≤0.02 Å in reference-to-reference RMSD; reference self-fits.

**Loop metrics.** Cα against all-backbone RMSD; the IMGT 56–65 window against the 56–66 window that includes the Y59F site; per-residue Cα displacement along sequential 48–62, which localises any movement rather than summarising it; backbone φ/ψ at every window position, used to test for the positive-φ conformation that glycine permits at the S56G site.

**Pair construction.** Contact-first against resolution-first representative selection; same-entry pairs kept with an exclude-them sensitivity row; per-antibody median and range across all entries and copies; the annotation and sequence definitions of germline status reported separately as well as combined; intermediates as a sensitivity row; non-human antibodies as a separate row; stratification of every comparison by bound-partner type (native protein or peptide, engineered germline-targeting immunogen, hapten) and by whether the CDR contacts antigen.

**Validation.** Sixteen pairs spanning 0.07–4.46 Å, including both Omi-32 reference pairs, were re-measured through the independent germline-pairs code path and reproduce the main pipeline exactly (maximum absolute difference 0.000 Å). The length-8 background was reconciled against the earlier length-restricted run antibody by antibody, with every difference accounted for. Every antibody in the background exceeding the Omi-32 germline value was inspected individually.

**Flexibility and environment.** Copy-to-copy spread within an asymmetric unit as a crystallographic flexibility measure; crystal contacts within 4.0 Å of the HCDR2 window, flagged rather than excluded; Q-scores for the cryo-EM reference structures (`../structure_dynamics/qfactor/`).

## 8. Software

ANARCI with HMMER 3.4 for numbering and germline assignment; UCSF ChimeraX 1.12 for superposition and crystal contacts, run headless, and for the loop overlay; Python 3.11 with numpy (pinned below 2.0), pandas, scipy and matplotlib for analysis and figures. Thresholds for structure selection, numbering, superposition and fit quality are held in `pipeline/code/qc_config.yaml`; thresholds applied by later stages are stated in the header of the script that applies them. Exclusions, flags and funnel counts are written to ledgers (`pipeline/intermediates/logs/ledger.tsv` and the ledger of each analysis). The environment is `../envs/hcdr2-structure.yml`. Paths in this file are relative to `structural_generalizability/`.

---

## Limitations

1. **The PDB is not a sample.** Structures exist because someone crystallised them, and inferred germlines in particular are solved *because* they bind weakly or because they were co-crystallised with engineered germline-targeting immunogens. The germline/mature comparison inherits that bias directly.
2. **Bound partners differ** between germline and mature structures in most lineages; 4E10's germline is bound to an engineered scaffold while its mature form is bound to native MPER peptide. Omi-32 is the exception, with BA.4 RBD on both sides.
3. **Method mismatch.** The Omi-32 references are cryo-EM models at 3.2–3.4 Å while most comparison structures are X-ray. Coordinate precision, and therefore any sub-ångström difference, is not comparable between them.
4. **Crystal packing** can order or displace a loop; contacts are flagged, not corrected for.
5. **Small numbers.** Twenty-one human germline/UCA antibodies and ten lineages, with no multiplicity correction beyond the Holm adjustment across the six CDRs. The analysis is descriptive.
6. **Sequence germline is not conformational germline.** An antibody with an unmutated V gene need not adopt the germline loop conformation.
7. **IGHV3-30 and IGHV3-33 cannot be separated** where IMGT 57 is somatically mutated, so set B is defined by the observed residue rather than by gene assignment.
8. **The 8-residue restriction** in the sequence sets excludes other CDR-H2 lengths, whose comparison would require a residue-correspondence convention; the unbound→bound pairs, being within-antibody, carry no such restriction.
