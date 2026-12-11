# Required analytical inputs

Supply these original files in this directory. They are not bundled with the code. Record the data repository/accession in the root README before release.

| File | Format and requirements |
|---|---|
| `outorchidspfilteredtablenochim.txt` | Tab-delimited ASV-by-sample read-count table, first column ASV IDs, first row sample IDs; optional `# Constructed from biom file` line. Use the original upstream quality-filtered feature table after applying the six-read cutoff and excluding samples without retained sequences. The R script transposes and converts positive counts to binary occurrences. |
| `qiime2metadata.tsv` | Tab-delimited sample metadata, sample ID in the first column; orchid species field `orchid sp.` or `orchid.sp.`; phorophyte identifier `tree.no.`, `tree no.`, `tree.no`, or `tree no`. QIIME2 type/missing declaration rows are removed if present. Species labels must match the full four *Lepanthes* names in the scripts. |
| `outtreeorchidsonlyperl.nwk` | Newick fungal tree with finite nonnegative branch lengths and exactly the ASV tip identifiers used in the analytical feature table (6,543). |
| `taxonomy.tsv` | Original headerless tab-delimited taxonomy assignments: ASV identifier followed by seven columns (Kingdom, Phylum, Class, Order, Family, Genus, Species). Script 07 checks exact ASV identifiers and unique terminal VCF identifiers, then aligns taxonomy to the feature table. Alternatively set `LEPANTHES_TAXONOMY_FILE` to the original filename/path. |

Expected aligned dataset: 404 orchid individuals × 6,543 ASVs, 11,416 presence/absence occurrence records, species sample sizes 73/180/49/102 (cribbii/falx-bellica/mentosa/monteverdensis), 35 phorophytes. Preserve the original order of the sample and ASV rows/columns for reproducibility. All 404 individuals are retained for the Tulasnellaceae subset, including those with no detected family members.

Review metadata before making it public: exact localities of narrowly endemic orchids or other sensitive information need not be disclosed in the analysis metadata if species and phorophyte identifiers suffice. Keep original files in a secure archive. Do not change analytical identifiers or ordering inadvertently.
