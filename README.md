# Lepanthes fungal specialization

Analysis code accompanying the manuscript **Low-frequency fungal associations can obscure ecological specialization in tropical epiphytic orchids**.

This repository reconstructs quantitative orchid–fungal interaction networks from individual-level fungal amplicon sequence variant (ASV) occurrences for four co-occurring *Lepanthes* species in Monteverde, Costa Rica. It tests specialization using three recurrence-filtering approaches, three null models, balanced subsampling, species-level specialization, fungal phylogenetic structure, and a Tulasnellaceae-only analysis.

## Requirements

- R (the manuscript reports R 4.3.2 for ASV processing; use the original statistical-analysis R and package versions recorded in the original `sessionInfo.txt` files where available).
- R packages: `bipartite`, `ggplot2`, `ape`, `picante`.
- Four analytical input files are provided in the [data](data/) directory and described in [data/README.md](data/README.md). The ASV feature table represents the final quality-filtered dataset used in the manuscript.

Install missing packages if necessary:

```r
install.packages(c("bipartite", "ggplot2", "ape", "picante"))
```

The scripts retain the original random seeds, 999 null randomizations, and 200 balanced subsampling iterations. Preserve input ordering, ASV identifiers, software versions and RNG settings when reproducing the results. The original package versions have not been pinned in this draft.

## Running the analyses

From the repository root, after placing the inputs in `data/`, run:

```sh
Rscript --vanilla run_analysis.R
```

Alternatively, start a fresh R session in the repository root and source the scripts in numerical order in the **same session**. Scripts 03–07 reuse objects and functions created by scripts 01 and 03; they are not standalone scripts. The `run_analysis.R` driver preserves this dependency structure. Do not run the scripts in separate R processes unless you explicitly restore the required upstream objects. Output files are written to `Results/` and may overwrite earlier results with the same names. Use a separate copy of the repository to preserve a previous run.

| Script | Analysis | Manuscript outputs supported |
|---|---|---|
| `01_Network_reconstruction.R` | Binary ASV occurrences, quantitative networks, structural metrics and observed H2' | Fig. 1 conceptual definitions; Fig. 2; Table S1 |
| `02_Network_Patefield_analysis.R` | Fixed-marginal null models; randomization of complete network before filtering, paired changes, direct B–A contrasts, recurrence | Figs. 2–3; Table 1; Tables S2–S3 |
| `03_Network_sample_permutations.R` | Unrestricted and within-phorophyte permutations, exchangeability diagnostics | Figs. 2–3, S7; Table 1; Tables S2–S4 |
| `04_equal_sample_size_subsampling.R` | 200 iterations, 49 individuals per species, without replacement | Fig. S2; Table S5 |
| `05_Phylogenetic_specialization_SES.MPD.R` | Unweighted MPD, SES.MPD, shared tip-label randomizations, paired delta MPD | Fig. 5; Tables S8–S9 |
| `06_Species_level_specialization_dprime.R` | Orchid and fungal d-prime; sample-size and marginal-total availability; paired B–A fungal comparisons | Figs. 4, S3–S4; Tables S6–S7 |
| `07_Tulasnellaceae_specialization.R` | Family-restricted networks and specialization, all three null models | Figs. 6, S5–S6; Tables S10–S12 |

The script-to-output mapping identifies analyses underlying the manuscript display items; these seven scripts contain analytical plots, not necessarily the final publication layouts. The final publication-specific figure and table formatting scripts should be archived separately if exact graphical/table reproduction is desired.

## Recurrence and inference

- All: complete network. A: retain ASVs recurrent within at least one species, retaining all recorded links. B: retain only recurrent links within species. C: retain ASVs recurrent across the community, retaining all recorded links. Thresholds: 2, 3 and 4 individuals; B2 is primary.
- Null models: fixed-marginal Patefield randomization, unrestricted orchid-label permutation, and permutation within phorophytes. For manuscript comparisons, randomize the complete network before applying recurrence filters. The separately labelled independent-network Patefield analyses in script 02 are exploratory and retained for provenance; do **not** use them for manuscript null comparisons.
- Absolute H2' and counts of recurrent ASVs use upper-tailed empirical tests. Paired changes, B–A contrasts and MPD tests use two-tailed empirical tests, `min(1, 2 * min(p_lower, p_upper))`; one-tailed probabilities include the +1 correction. Benjamini–Hochberg adjustments are applied separately by comparison family, as described in the manuscript.
- Orchid d-prime uses fungal marginal totals. Primary fungal d-prime uses sample sizes (73, 180, 49, 102) as the availability reference; fungal marginal-availability sensitivity uses orchid interaction totals. Species-level specialization is descriptive. Fungal B–A changes use a numerical tolerance of 1e-10 for classifying increases/decreases.
- Fixed-marginal randomization does not enforce individual-level occurrence capacity. The paired capacity diagnostic is reported, not used to reject randomizations.

## Main output directories

- `Results/`: reconstructed matrices, dataset and network summaries, observed specialization.
- `Results/Patefield_999/`: paired and exploratory independent null results. Use `H2_Patefield_paired_results.csv` for the absolute manuscript null comparison.
- `Results/Sample_permutations_999/`: sample-label permutation results and tree diagnostics.
- `Results/Sampling_standardization_200/`: raw balanced-subsampling results and summaries.
- `Results/SES_MPD_999/`: phylogenetic null results, validation and paired changes.
- `Results/Dprime_analysis/`: orchid and fungal specialization statistics.
- `Results/Tulasnellaceae_999/`: family-restricted analyses and diagnostics.

## Citation and license

Repository prepared for the manuscript above. Confirm the complete author list, citation metadata, license and permanent archived release DOI before public release. Do not assign a manuscript DOI until one exists. Data accessions and archive links should be recorded here once confirmed. No license is granted by this draft package.

## Verification status

The uploaded original scripts were inspected and adapted for portable paths and execution. Random seeds and analytical logic were preserved; script 02 now exports a missing paired-summary table and a diagnostic from the existing randomizations. The four original analytical inputs and an R runtime were not available in the review environment; the complete pipeline has not been rerun. Before release, execute the driver with the original inputs, compare outputs against the manuscript's final tables, and retain the session information. See [REVIEW_NOTES.md](REVIEW_NOTES.md).

## License

The R scripts and associated analysis code are distributed under the MIT License (see [LICENSE](LICENSE)). The MIT License does not apply to the datasets.

The original analytical datasets provided in the `data/` directory are distributed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

Users are requested to cite this repository and the associated research article when using the code or data.
