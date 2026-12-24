# Other constructs: flow cytometry

Flow cytometry of the other display constructs, with events already gated to singles; one CSV per well. They are drawn as the kernel-density panels of Supplementary Figure 1 by `Figures/S_Figure_1/plot_kde_other_constructs.py`, which reads only `flow_data/` and holds the same file-to-role assignments in its `PANELS` configuration (the script is the authority if the two ever differ). Each panel overlays the blank (negative control) and the sample of two replicates, `r1` and `r2`.

Every table lists the files of one construct set: replicate, file, construct, role, and the fluorescence column the script reads. Paths are under `flow_data/<set>/`.

## spike (`flow_data/spike/<replicate>/`)

| replicate | file | construct | role | column read |
|---|---|---|---|---|
| r1 | `export_Specimen_001_pAP01-PE_singles.csv` | Wuhan spike (pAP01) | blank (negative control) | `ACE2-PE` |
| r1 | `export_Specimen_001_pAP01-PE+cc40_singles.csv` | Wuhan spike (pAP01) | sample | `ACE2-PE` |
| r1 | `export_Specimen_001_pAP03-PE_singles.csv` | BA.1 spike (pAP03) | blank (negative control) | `ACE2-PE` |
| r1 | `export_Specimen_001_pAP03-PE+cc40_singles.csv` | BA.1 spike (pAP03) | sample | `ACE2-PE` |
| r2 | `export_Specimen_001_pAP01-PE_singles.csv` | Wuhan spike (pAP01) | blank (negative control) | `ACE2-PE` |
| r2 | `export_Specimen_001_pAP01-PE+cc40_singles.csv` | Wuhan spike (pAP01) | sample | `ACE2-PE` |
| r2 | `export_Specimen_001_pAP03-PE_singles.csv` | BA.1 spike (pAP03) | blank (negative control) | `ACE2-PE` |
| r2 | `export_Specimen_001_pAP03-PE+cc40_singles.csv` | BA.1 spike (pAP03) | sample | `ACE2-PE` |

The spike files have a single fluorescence column, `ACE2-PE`.

## uca860-ch65 (`flow_data/uca860-ch65/<replicate>/`)

| replicate | file | construct | role | column read |
|---|---|---|---|---|
| r1 | `export_Specimen_001_A1_A01_singles.csv` | CH65 | blank (negative control) | `586_15 YG D-A` |
| r1 | `export_Specimen_001_A8_A08_singles.csv` | CH65 | sample | `586_15 YG D-A` |
| r1 | `export_Specimen_001_B1_B01_singles.csv` | UCA860 | blank (negative control) | `586_15 YG D-A` |
| r1 | `export_Specimen_001_B8_B08_singles.csv` | UCA860 | sample | `586_15 YG D-A` |
| r2 | `export_Specimen_001_A1_A01_singles.csv` | CH65 | blank (negative control) | `585_15 YG E-A` |
| r2 | `export_Specimen_001_A8_A08_singles.csv` | CH65 | sample | `585_15 YG E-A` |
| r2 | `export_Specimen_001_unlabeled_singles.csv` | UCA860 | blank (negative control) | `530_30 Blue B-A` |
| r2 | `export_Specimen_001_ma90_6e12_singles.csv` | UCA860 | sample | `530_30 Blue B-A` |

UCA860 in `r2` was exported under different file names (`unlabeled` = blank, `ma90_6e12` = sample) and is read on the Blue channel; every other file in this set is read on the YG channel.

## ixe-abr (`flow_data/ixe-abr/<replicate>/`)

| replicate | file | construct | role | column read |
|---|---|---|---|---|
| r1 | `export_Specimen_001_A1_A01_singles.csv` | Abrilumab | blank (negative control) | `586_15 YG D-A` |
| r1 | `export_Specimen_001_A9_A09_singles.csv` | Abrilumab | sample | `586_15 YG D-A` |
| r1 | `export_Specimen_001_B1_B01_singles.csv` | Ixekizumab | blank (negative control) | `586_15 YG D-A` |
| r1 | `export_Specimen_001_B9_B09_singles.csv` | Ixekizumab | sample | `586_15 YG D-A` |
| r2 | `export_Specimen_002_A9_A09_singles.csv` | Abrilumab | blank (negative control) | `586_15 YG C-A` |
| r2 | `export_Specimen_001_A1_A01_singles.csv` | Abrilumab | sample | `586_15 YG C-A` |
| r2 | `export_Specimen_002_B9_B09_singles.csv` | Ixekizumab | blank (negative control) | `586_15 YG C-A` |
| r2 | `export_Specimen_002_B1_B01_singles.csv` | Ixekizumab | sample | `586_15 YG C-A` |

In `ixe-abr/r2` the well labels are inverted relative to `r1`: well 9 is the blank and well 1 the sample (in `r1`, well 1 is the blank and well 9 the sample).

## omi32-germline (`flow_data/omi32-germline/omi32-germline_ba1_<replicate>/`)

| replicate | file | construct | role | column read |
|---|---|---|---|---|
| r1 | `Specimen_002_A7_A07_P1_only.csv` | germline | blank (negative control) | `585/15 YG E-A` |
| r1 | `Specimen_001_A1_A01_P1_only.csv` | germline | sample | `585/15 YG E-A` |
| r1 | `Specimen_004_E7_E07_P1_only.csv` | Omi32 | blank (negative control) | `585/15 YG E-A` |
| r1 | `Specimen_004_E1_E01_P1_only.csv` | Omi32 | sample | `585/15 YG E-A` |
| r2 | `Specimen_002_A7_A07_P1_only.csv` | germline | blank (negative control) | `585/15 YG E-A` |
| r2 | `Specimen_001_A1_A01_P1_only.csv` | germline | sample | `585/15 YG E-A` |
| r2 | `Specimen_004_E7_E07_P1_only.csv` | Omi32 | blank (negative control) | `585/15 YG E-A` |
| r2 | `Specimen_004_E1_E01_P1_only.csv` | Omi32 | sample | `585/15 YG E-A` |
