# envs

Environments, the notebook runner and the script that fetches off-tree data.

| file | what it is |
|---|---|
| `environment.yml` | **the environment to install** for every figure, analysis and structure notebook (Python 3.13, numpy 2.3.1, scipy 1.16.0, pandas 2.3.1, statsmodels 0.14.5, scikit-learn 1.7.1, matplotlib 3.10; no build strings, so it solves on Linux and macOS). `conda env create -f envs/environment.yml` creates `Tharp-et-al-2026`; the copy used to verify this repository was created from the same file under the name `tharp2026-p4`. Stored notebook kernels read `Tharp-et-al-2026` |
| `ht-pipeline.yml` (`BioPhy-Seq`) | the BioPhy-Seq Snakemake pipeline and the original recurrence analysis (numpy 1.24) |
| `hcdr2-structure.yml` | `structural_generalizability` and `antibody_numbering` (ANARCI, HMMER, biopython; numpy < 2) |
| `structural-analysis-pymol.yml` (`structural-analysis`) | the PyMOL notebook of Figure 5 / Supplementary Figure 11 (`Figures/Figure_5-S_Figure_11-S_Figure_16/Figure_5-S_Figure_11.ipynb`) |
| `force-directed-layout.yml` | the original environment of the force-directed layout (the layout notebook also runs in the main environment) |
| `bli-tm.yml` (`bli`) | the Tm bar plot (also runs in the main environment) |
| `portable/` | the candidate file, the solved lock for macOS arm64 and the `conda list` of the verification environment |
| `run_notebook.py` | the one shared headless notebook runner: executes a notebook in place in a single process with the notebook's folder as working directory (no Jupyter kernel needed), records outputs, aborts on the first error. `python envs/run_notebook.py <notebook.ipynb>`; set `MPLBACKEND=Agg`. Needs `nbformat` |
| `fetch_data.sh` | fetches the inputs that are not in the repository (`emdb`, `oas`, `sra`, `pdb`); several steps print instructions only (see the root `README.md`, "Data that is not in the repository") |

Not covered by these files: the barcode-variant pipeline (`barcode-variant-table_generation/link_genos_barcodes/environment.yml`, `dms-vep-pipeline-3`) and ChimeraX 1.12 (installed separately; `structural_generalizability/`).

**Thread caps.** Set `OMP_NUM_THREADS` and `OPENBLAS_NUM_THREADS` (4 is what the notebooks use, 3 what the verification runs used) before launching linear-algebra-heavy work; with some numpy 2 / OpenBLAS builds oversubscribed BLAS threads stall without an error. Set `PYTHONHASHSEED=0` to compare tables byte for byte.
