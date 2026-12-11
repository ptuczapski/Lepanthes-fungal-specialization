# Run from the repository root: Rscript --vanilla run_analysis.R
# Use a clean analysis environment; scripts share objects in this environment.
local({
  packages <- c("bipartite", "ggplot2", "ape", "picante")
  missing_packages <- packages[!vapply(packages, requireNamespace,
                                        logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Install required packages: ", paste(missing_packages, collapse = ", "))
  }
  taxonomy_path <- Sys.getenv("LEPANTHES_TAXONOMY_FILE",
                              unset = file.path("data", "taxonomy.tsv"))
  inputs <- c(file.path("data", c("outorchidspfilteredtablenochim.txt",
                                  "qiime2metadata.tsv",
                                  "outtreeorchidsonlyperl.nwk")),
              taxonomy_path)
  if (any(!file.exists(inputs))) {
    stop("Missing input files: ", paste(inputs[!file.exists(inputs)], collapse = ", "),
         "\nSee data/README.md.")
  }
  scripts <- file.path("scripts", c(
    "01_Network_reconstruction.R",
    "02_Network_Patefield_analysis.R",
    "03_Network_sample_permutations.R",
    "04_equal_sample_size_subsampling.R",
    "05_Phylogenetic_specialization_SES.MPD.R",
    "06_Species_level_specialization_dprime.R",
    "07_Tulasnellaceae_specialization.R"))
  stopifnot(all(file.exists(scripts)))
  # Check syntax before running the computationally intensive analyses.
  invisible(lapply(scripts, parse))
  analysis_env <- new.env(parent = globalenv())
  for (script in scripts) {
    message("Running ", script)
    sys.source(script, envir = analysis_env)
  }
  writeLines(capture.output(sessionInfo()), "Results/sessionInfo_pipeline.txt")
  message("Analyses complete. Outputs are in Results/.")
})
