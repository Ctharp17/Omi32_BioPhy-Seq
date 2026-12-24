"""
Apply declared metadata corrections to the assembled count table.

Sits between `assemble_count_table` and `compute_Kds` so that a correction cannot be lost
when a FASTQ reparse rebuilds `count_table.tsv`. Corrections are declared in the config:

    corrections:
      - id: rep_j_conc5_bin2x4
        swap_columns: [Omi32_j_5_2, Omi32_j_5_4]
        reason: "gate 2/4 libraries exchanged at indexing; see metadata/CORRECTIONS.md"

With no `corrections:` key (or an empty list) this rule is a pass-through copy, so runs
configured before this rule ignore it

Why the count table is the right place: `compute_Kds` selects each gate's reads by a column
name built from the gate index, while `cell count` and fluorescence are looked up by
(concentration, bin). A library mix-up that moved DNA between index wells therefore has to
be corrected in the reads alone — the cells and their flow statistics are still correctly
attributed to their gate. See metadata/CORRECTIONS.md.

Outputs the corrected table plus a CORRECTIONS_APPLIED.json marker recording what was done,
which `compute_Kds` checks against the config.
"""
import json

import pandas as pd


def apply_corrections(df, corrections):
    """Return (corrected copy of df, list of records). Pure; no I/O."""
    out = df.copy()
    records = []
    seen = set()
    for c in corrections:
        cid = c.get("id")
        if not cid:
            raise ValueError(f"correction without an 'id': {c}")
        if cid in seen:
            raise ValueError(f"duplicate correction id: {cid}")
        seen.add(cid)

        cols = c.get("swap_columns")
        if not cols or len(cols) != 2:
            raise ValueError(f"{cid}: 'swap_columns' must name exactly two columns, got {cols}")
        x, y = cols
        missing = [col for col in (x, y) if col not in out.columns]
        if missing:
            raise ValueError(f"{cid}: column(s) not in count table: {missing}")

        out[[x, y]] = out[[y, x]].to_numpy()
        records.append({"id": cid, "swap_columns": [x, y], "reason": c.get("reason", "")})
    return out, records


if __name__ == "__main__":
    corrections = list(snakemake.params.corrections or [])

    # every column as a string, so a pass-through is byte-identical to the input
    df = pd.read_csv(snakemake.input.tsv, sep="\t", dtype=str, keep_default_na=False)
    out, records = apply_corrections(df, corrections)
    out.to_csv(snakemake.output.tsv, sep="\t", index=False)

    marker = {
        "source": str(snakemake.input.tsv),
        "written": pd.Timestamp.now().isoformat(timespec="seconds"),
        "applied": records,
    }
    with open(snakemake.output.marker, "w") as fh:
        json.dump(marker, fh, indent=2)

    if records:
        for r in records:
            print(f"applied {r['id']}: swapped {r['swap_columns'][0]} <-> {r['swap_columns'][1]}")
    else:
        print("no corrections declared; count table passed through unchanged")
