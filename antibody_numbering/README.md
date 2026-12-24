# antibody_numbering

Converts the 13 Omi-32 somatic mutations from the manuscript's sequential numbering to IMGT, Kabat, Chothia, Martin (enhanced Chothia) and AHo, using ANARCI.

## 1. What the analysis asks

What is each of the 13 Omi-32 mutations called in each standard numbering scheme, and which of them lies in a CDR or framework under each scheme's usual CDR definition?

## 2. Methods

### Files

| File | What it is |
|---|---|
| `number_omi32_mutations.py` | The script. Its top docstring documents every choice. |
| `omi32_mutation_numbering.csv` | One column per mutation, one row per scheme. Row 1 (`sequential`) is the reference. Other rows read `S55G, CDR2`. |
| `omi32_residue_numbering_map.csv` | Every residue of both chains with its number and region in each scheme. Use it to convert any sequential position, not just the mutations. |

### Run

```bash
conda activate hcdr2-structure   # has ANARCI + hmmer + biopython
python antibody_numbering/number_omi32_mutations.py   # from the repository root
```

Inputs: the four RTFs in `recurrence/sequences/` (override with `--seq-dir`). Runtime is a few seconds.

The script calls the mutations from the germline vs somatic sequences itself. It stops if:

- the mutations it calls differ from the manuscript's list of 13,
- ANARCI numbers the germline and somatic sequences differently, or
- a numbered residue does not match the sequence.

### Region (FW/CDR) definitions

Each row uses the CDR definition that usually goes with its scheme:

- IMGT: IMGT definition.
- Kabat: Kabat definition.
- Chothia and Martin: Chothia definition.
- AHo: no standard CDR definition exists, so the AHo row shows the IMGT region of the same residue.

Exact boundaries are in the script docstring and in `CDR_BOUNDARIES`.

### Things to know when reading the table

- **I51Y is CDR-H2 under IMGT and Kabat, but FW2 under Chothia and Martin.** The Chothia CDR-H2 is short (52-56). The same applies to Y58F: CDR2 in Kabat, FW3 in IMGT, Chothia and Martin. Say which definition you mean whenever you call a mutation CDR or framework.
- **LC V29I is V28I in Kabat but V29I in Chothia and Martin.** IGKV3-20 has one extra CDR-L1 residue. Kabat places the insertion at 27A, before this residue. Chothia places it at 30A, after it. This is the Kabat-28 instability noted in the recurrence analysis.
- Kabat, Chothia and Martin agree everywhere else for these 13.

## 3. Sensitivity checks

- Choice of scheme and of CDR definition: the table shows all five schemes side by side; the differences that change a CDR / framework call (I51Y, Y58F) or a residue name (LC V28I against V29I) are listed under "Things to know" above.
- Agreement with the recurrence analysis: the Kabat row reproduces the Kabat positions used in `recurrence/` (the Kabat-28 instability of LC V28I is the case discussed there; `recurrence/sensitivity/06_numbering_and_regions.ipynb` shows the Kabat / IMGT region comparison for the focal items).
- The script stops if the called mutations differ from the manuscript's 13, if ANARCI numbers germline and somatic differently, or if a numbered residue does not match the sequence.

*Analysis designed by CT using Claude Opus 5, code primarily written by Claude Sonnet 5
