# Required analytical inputs

This directory contains the four processed analytical input files required to reproduce the statistical analyses described in the accompanying manuscript. These files correspond to the final analytical dataset and are used directly by the R scripts provided in the repository.

| File | Format and requirements |
|---|---|
| `outorchidspfilteredtablenochim.txt` | Tab-delimited ASV-by-sample read-count table, first column ASV IDs, first row sample IDs; optional `# Constructed from biom file` line. Use the original upstream quality-filtered feature table after applying the six-read cutoff and excluding samples without retained sequences. The R script transposes and converts positive counts to binary occurrences. |
| `qiime2metadata.tsv` | Tab-delimited sample metadata, sample ID in the first column; orchid species field `orchid sp.` or `orchid.sp.`; phorophyte identifier `tree.no.`, `tree no.`, `tree.no`, or `tree no`. QIIME2 type/missing declaration rows are removed if present. Species labels must match the full four *Lepanthes* names in the scripts. |
| `outtreeorchidsonlyperl.nwk` | Newick fungal tree with finite nonnegative branch lengths and exactly the ASV tip identifiers used in the analytical feature table (6,543). |
| `taxonomy.tsv` | Original headerless tab-delimited taxonomy assignments: ASV identifier followed by seven columns (Kingdom, Phylum, Class, Order, Family, Genus, Species). Script 07 checks exact ASV identifiers and unique terminal VCF identifiers, then aligns taxonomy to the feature table. 

Expected aligned dataset: 404 orchid individuals × 6,543 ASVs, 11,416 presence/absence occurrence records, species sample sizes 73/180/49/102 (cribbii/falx-bellica/mentosa/monteverdensis), 35 phorophytes. All 404 individuals are retained for the Tulasnellaceae subset, including those with no detected family members.

The precision of geographic coordinates in metadata has been reduced to prevent misuse and for species protection. 

## Data License

All original analytical datasets provided in this directory are licensed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

Users are free to share, reproduce, and adapt these datasets, including for commercial purposes, provided that appropriate attribution is given, a link to the license is included, and any modifications are indicated.

Users are requested to cite this repository and the associated research article when using these datasets.
