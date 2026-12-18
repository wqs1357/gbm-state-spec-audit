# Auditing implementation choices in glioblastoma cell-state signature scoring: a multiverse analysis and reporting protocol

## Revision v11

Use the file named Supplementary_Data_v11.zip for this revision. Look for the matching asset under [Releases](https://github.com/wqs1357/gbm-state-spec-audit/releases). The [earlier GBM archive](https://zenodo.org/records/24707959) documents v1.0.1. Neither that archive nor legacy outputs should be combined with the v11 estimates. See [revision history](CHANGELOG_v11.md).

SHA-256 of the analysis archive

    a1dc1a17ea0dfa15a665aeb61e348dc1fee9c934d65ac85569663182afb2baac

## What the analyses measure

The reference assigns the highest-scoring signature and then merges related signatures. The study measures sensitivity to changes in processing, scoring and assignment. No independent truth labels were available. In GSE148842, 39,952 cells from 43 specimens and 10 donors entered eight log-normalised settings. The largest total variation distance to the reference was 7.58 percentage points (pp). Changing the rank background gave a mean contrast of +4.14 pp. The two-stage resampling interval was 2.85 to 7.09 pp conditional on the original fitted labels.

The SCTransform comparison changed multiple steps together and yielded 55.43 pp. Holding the 3,000 features and absence of cycle regression fixed gave 20.19 pp between two expression representations. These comparisons cannot be added to assign causal shares. Two pp is an illustrative reporting threshold. Connectivity rankings require direct evaluation of the downstream scores.

## Offline verification

Extract the analysis archive into a new directory and use the package versions in its requirements.txt. From that directory run

    python run_checks.py
    Rscript --vanilla package_test.R checks

The Python checks cover file integrity, score matrices, labels, resampling, paired comparisons, cortical summaries, downstream rank metrics and the numerical snapshot. The R check uses singscore 1.32.0 on the supplied residual subset. Regenerate the six main figures, five supplementary figures and graphical abstract with the command below in a separate working copy.

    python plot.py Artwork

## Inputs and scope

GEO series [GSE148842](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148842), [GSE231489](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231489), [GSE229779](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229779) and [GSE237718](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237718) have distinct roles. The archive includes derived matrices without cell barcode strings. Obtain original counts from the respective providers under applicable reuse terms. The archive README describes the primary refit, software, external response data and original fit objects needed for upstream analyses. A successful offline check verifies the supplied estimates conditional on these inputs.


## Refits from deposited counts

The geo_reanalysis directory inside the analysis archive contains a separate guide for GSE231489, GSE229779 and GSE237718, along with input digests, cohort counts and comparison results. See Table S21 and the verification notes for the computing environments. The primary series, GSE148842, retains its earlier scope of reanalysis.


## License

Code: MIT (see `LICENSE`). Derived data in `data/` and `results/` are released under CC BY 4.0, subject to the terms of the source GEO datasets.

## Citation

If you use this code, please cite the manuscript above and the archived release (DOI to be added at acceptance).
