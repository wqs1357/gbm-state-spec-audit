# A specification audit protocol for glioblastoma-state signature scoring

Code and derived data for the manuscript:

> Wang Q. *A specification audit protocol for glioblastoma-state signature scoring: eight answers from one Methods sentence.* Briefings in Bioinformatics (submitted as a Problem Solving Protocol).

The repository implements a **specification (multiverse) audit**: the same three-axis LogNorm grid, the same SCT contrast, and the same four scoring families are run on three public glioblastoma single-cell cohorts, and the resulting shift in cell-state composition is traced through to drug connectivity.

- Cohort A (primary grid): **GSE148842** — 39,952 cells, 43 specimens, 10 donors
- Cohort B (independent cohort, replication of the grid): **GSE231489**
- Cohort C (source-cohort check): **GSE229779** — 6 patients, reported per patient

## Repository layout

```
code/R/            Seurat-side pipeline (normalization, SCT, scoring, connectivity, REML)
code/python/       array-side pipeline (grid bookkeeping, bootstrap, BCa, figures, tables)
data/assignments/  per-cell state labels for every specification (cell, our_state, our_state6, sample)
data/scores/       per-cell score matrices for the reference specification and the SCT contrast
results/tables/    machine-readable versions of every table in the manuscript (tbl_*.csv)
results/r3/        R3 hardening outputs: BCa, donor-blocked resampling, ICC sensitivity (lme4)
figures/           Fig 1-6, Fig S1-S3 and the graphical abstract as PNG (300-400 dpi)
```

## Data provenance

| Cohort | Source | Role in the paper |
|---|---|---|
| GSE148842 | Neftel et al. 2019 (GEO), raw counts + metadata | primary grid (2³ LogNorm), SCT contrast, four scoring families, connectivity |
| GSE231489 | scFOCAL SuperSeries GSE231490 (GEO) | independent cohort; grid replication and cross-cohort transfer |
| GSE229779 | GEO, per-patient metadata | source-cohort check (internal consistency only, not an independent atlas) |

The Neftel six signature gene sets are taken from **Neftel et al. 2019, Table S2**; they are re-exported by `code/python/export_neftel_sets.py` into `results/tables/neftel_six.csv` so that the exact gene lists used are auditable.

Raw expression data are **not** mirrored here (they are large and are governed by the original GEO terms); download them from GEO with the accessions above and point the scripts at the local paths listed under *Configuration*.

## Software

- R 4.6.2: Seurat 6.0.0 (vst v2, glmGamPoi), sctransform, singscore 1.32.0, AUCell 1.34.0, GSVA 2.6.15, lme4, nlme
- Python 3.13: numpy 2.1.3, pandas 3.1.1, statsmodels, scikit-learn, matplotlib 3.10.0, python-docx
- Hardware used: single workstation, 15.7 GB RAM (the memory ceiling is why GSVA is run in specimen-level chunks; see `gsva_part.R`)

`requirements.txt` pins the Python side; `code/R/check_pkgs.R` prints the exact R package versions used.

## Reproducing the main numbers

Run order (each script writes into `results/`; paths at the top of each file point at the analysis root):

1. `code/python/convert_148842.py`, `convert_229779.py` — ingest GEO metadata into the per-specimen layout.
2. `code/R/reproduce_like_148842.R` — the 2³ LogNorm grid (normalization × gene background × cell-cycle regression) and the SCT contrast; writes `assign_148842_*.csv`.
3. `code/R/reproduce_like_GSE231489.R`, `reproduce_like_GSE231489_sct.R`, `prep_231489.R`, `grid_231489.R` — independent-cohort replication.
4. `code/R/reproduce_like_GSE229779.R`, `reproduce_like_GSE229779_group.R` — source-cohort check (global vs per-patient scoring).
5. `code/R/gsva_part.R`, `gsva_half.R`, `gsva_kcdf.R`, `gsva_dnorm.R`, `crossmethod_148842.R` — the four scoring families and the chunking experiment.
6. `code/R/conn_148842.R`, `conn_148842_v2.R`, `conn_by_label.R`, `conn_229779.R` — drug connectivity from the LINCS response signatures.
7. `code/python/modeling_spec8.py`, `boot_specimen_148842.py`, `code/R/reml_crossed_148842.R` — specification curve, specimen-level cluster bootstrap, crossed REML variance decomposition.
8. `code/python/r3_hardening/run_r3.py` → `export_matrices.py` / `export_donor10.py` → `code/R/icc_sensitivity.R` — BCa intervals, donor-blocked resampling, ICC sensitivity. **ICC is computed in R (lme4) only**; the statsmodels MixedLM fit does not converge on the 400 × 8 structure and is not used.
9. `code/python/threshold_provenance.py`, `halfsplit_tv.py`, `margin_check.py`, `label_noise_closure.py`, `depth_by_state.py`, `cc_mechanism.py`, `cc_transition.py`, `extrap_229779_two_spec.py` — the threshold set, split-half stability, margin analysis, label-noise control, depth mechanism, cell-cycle mechanism, and the GSE229779 two-specification check.
10. `code/python/figs_180mm_native.py`, `fig5_merged_180mm.py`, `figs_supp.py`, `make_figS1.py`, `ga_make_v3.py` — figures at native 180 mm width; `make_docx_v2.py` rebuilds the manuscript DOCX from the Markdown source.

## Key derived quantities (for cross-checking a re-run)

| Quantity | Value |
|---|---|
| LogNorm grid composition shift (TV, pp) | 0.00 / 0.64 / 4.20 / 2.86 / 2.21 / 0.77 / 7.58 / 5.53 |
| SCT vs LogNorm shift | 55.43 pp (κ 0.213, macro-F1 0.416) |
| Scoring-family spread | AUCell 2.01, ssGSEA 10.60, GSVA 38.25 pp |
| Variance components | σ²_fixed 5.809, σ²_rep 0.1451, σ²_resid 1.2367, ICC 0.105 |
| Connectivity attenuation | 0.00200 ρ per pp; 2 pp = 36% of median \|C\| |
| BCa (7.58 pp cell) | 4.05 to 10.34 |
| ICC sensitivity (10-donor blocks) | 0.106 / 0.113 / 0.125 |

## Known defects (disclosed in §2.12 of the manuscript)

Two script defects were found after the main runs and are documented rather than silently patched: the GSVA chunk labels in the first exploratory pass were assigned by file order rather than by specimen, and the SCT `scale.data` slot in Seurat 6.0.0 holds only the 3,000 variable features, which is why `simpleScore()` returns zero observations on that matrix and column ranks are computed by hand. Both are fixed in the scripts shipped here; the affected intermediate files were regenerated.

## License

Code: MIT (see `LICENSE`). Derived data in `data/` and `results/` are released under CC BY 4.0, subject to the terms of the source GEO datasets.

## Citation

If you use this code, please cite the manuscript above and the archived release (DOI to be added at acceptance).
