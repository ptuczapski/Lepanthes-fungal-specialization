# ============================================================
# 01. Reconstruction of orchid-fungal interaction networks
# ============================================================
# Created by Piotr Tymon Tuczapski
#
# Start in a clean R session, or use run_analysis.R.
# Do not clear the caller's workspace automatically.

set.seed(123)

# Run from the repository root (see README.md).
# Create output directory
dir.create("Results", showWarnings = FALSE)

# ------------------------------------------------------------
# Import fungal ASV feature table
# ------------------------------------------------------------

otu <- read.table(
  file = file.path("data", "outorchidspfilteredtablenochim.txt"),
  sep = "\t",
  header = TRUE,
  row.names = 1,
  comment.char = "",
  check.names = FALSE,
  skip = if (
    grepl(
      "^# Constructed from biom file",
      readLines(
        file.path("data", "outorchidspfilteredtablenochim.txt"),
        n = 1
      )
    )
  ) 1 else 0
)

# Inspect feature table
dim(otu)

otu[1:5, 1:5]

# ------------------------------------------------------------
# Import sample metadata
# ------------------------------------------------------------

metadata <- read.delim(
  file = file.path("data", "qiime2metadata.tsv"),
  header = TRUE,
  sep = "\t",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Remove QIIME2 metadata type declaration, if present
metadata <- metadata[
  !metadata[[1]] %in% c("#q2:types", "#q2:missing"),
  ,
  drop = FALSE
]

# Confirm that sample identifiers are unique
stopifnot(!anyDuplicated(metadata[[1]]))

# Assign sample identifiers as row names
rownames(metadata) <- metadata[[1]]

# Inspect metadata
dim(metadata)

colnames(metadata)

head(metadata)

# ------------------------------------------------------------
# Validate the ASV table
# ------------------------------------------------------------

stopifnot(all(vapply(otu, is.numeric, logical(1))))

otu <- as.matrix(otu)

stopifnot(
  !anyNA(otu),
  all(is.finite(otu)),
  all(otu >= 0),
  !anyDuplicated(rownames(otu)),
  !anyDuplicated(colnames(otu))
)

# Transpose:
# samples in rows, fungal ASVs in columns

otu <- t(otu)

# Input counts must already have undergone upstream quality filtering,
# including the six-read-per-ASV-per-sample cutoff and removal of
# samples with no retained sequences. No new read filter is applied here.
# Convert read counts to presence/absence

otu_pa <- 1L * (otu > 0)

# Inspect dimensions
dim(otu_pa)

# Inspect presence/absence values
table(otu_pa)

# Identify samples without any detected ASVs
empty_samples <- rownames(otu_pa)[
  rowSums(otu_pa) == 0
]

print(empty_samples)

# Stop if empty samples are detected
# The supplied analytical feature table must exclude empty samples.
stopifnot(length(empty_samples) == 0)

# Remove ASVs absent from all samples
otu_pa <- otu_pa[
  ,
  colSums(otu_pa) > 0,
  drop = FALSE
]

dim(otu_pa)

# ------------------------------------------------------------
# Align feature table and metadata
# ------------------------------------------------------------

# Identify samples absent from metadata
missing_metadata <- setdiff(
  rownames(otu_pa),
  rownames(metadata)
)

print(missing_metadata)

# Stop if any feature-table samples lack metadata
stopifnot(length(missing_metadata) == 0)

# Reorder and subset metadata
metadata <- metadata[
  rownames(otu_pa),
  ,
  drop = FALSE
]

# Confirm identical sample order
stopifnot(
  identical(
    rownames(otu_pa),
    rownames(metadata)
  )
)

# Identify orchid species column
species_col <- intersect(
  c("orchid sp.", "orchid.sp."),
  colnames(metadata)
)

stopifnot(length(species_col) == 1)

# Standardize column name for subsequent analyses
metadata$orchid.sp. <- trimws(
  as.character(metadata[[species_col]])
)

# Check orchid species
table(metadata$orchid.sp., useNA = "ifany")

# Check final dimensions
dim(otu_pa)

dim(metadata)

# ------------------------------------------------------------
# Dataset summary
# ------------------------------------------------------------

species_names <- c(
  "Lepanthes cribbii",
  "Lepanthes falx-bellica",
  "Lepanthes mentosa",
  "Lepanthes monteverdensis"
)

stopifnot(
  !anyNA(metadata$orchid.sp.),
  setequal(
    unique(metadata$orchid.sp.),
    species_names
  )
)

# Number of sampled individuals per orchid species

orchid_sample_sizes <- table(
  factor(
    metadata$orchid.sp.,
    levels = species_names
  )
)

print(orchid_sample_sizes)

# Overall dataset summary

dataset_summary <- data.frame(
  Samples = nrow(otu_pa),
  ASVs = ncol(otu_pa),
  Total_occurrence_records = sum(otu_pa),
  Orchid_species = length(unique(metadata$orchid.sp.))
)

print(dataset_summary)

write.csv(
  dataset_summary,
  "Results/dataset_summary.csv",
  row.names = FALSE
)

# ============================================================
# Construct complete orchid-fungal interaction matrix
# ============================================================

# Sum fungal occurrences across individuals
# of each orchid species

orchidotuquant <- t(
  rowsum(
    otu_pa,
    group = metadata$orchid.sp.
  )
)

# Arrange orchid species in a consistent order

orchidotuquant <- orchidotuquant[
  ,
  species_names,
  drop = FALSE
]

# Remove ASVs absent from all orchid species

orchidotuquant <- orchidotuquant[
  rowSums(orchidotuquant) > 0,
  ,
  drop = FALSE
]

# Inspect interaction matrix

dim(orchidotuquant)

head(orchidotuquant)

colSums(orchidotuquant)

summary(rowSums(orchidotuquant))

# Confirm that no fungal occurrence count exceeds
# the number of sampled individuals of an orchid species

stopifnot(
  all(
    sweep(
      orchidotuquant,
      2,
      as.numeric(orchid_sample_sizes),
      FUN = "<="
    )
  )
)

# Confirm that aggregation preserved all occurrence records

stopifnot(
  sum(orchidotuquant) == sum(otu_pa)
)

# Save complete interaction matrix

write.table(
  orchidotuquant,
  "Results/orchidotuquant_reconstructed.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA
)

# ============================================================
# Define recurrence-filtering functions
# ============================================================

# Approach A:
# Retain ASVs detected in at least 'threshold'
# individuals of ANY orchid species.
# Preserve ALL observed associations of retained ASVs (within-species recurrence, preserve all links).

filter_A <- function(web, threshold) {

  keep <- rowSums(web >= threshold) > 0

  web[keep, , drop = FALSE]
}


# Approach B:
# Remove individual orchid-ASV associations occurring
# fewer than 'threshold' times.
# Remove ASVs with no remaining associations. Within-species recurrence, remove low-frequency links.

filter_B <- function(web, threshold) {

  filtered <- web

  filtered[filtered < threshold] <- 0

  filtered[
    rowSums(filtered) > 0,
    ,
    drop = FALSE
  ]
}


# Approach C:
# Retain ASVs detected in at least 'threshold'
# individuals across the entire orchid community (irrespective of orchid sp. identity).
# Preserve ALL observed associations. Community-wide recurrence, preserve all links.

filter_C <- function(web, threshold) {

  web[
    rowSums(web) >= threshold,
    ,
    drop = FALSE
  ]
}

# ------------------------------------------------------------
# Generate interaction networks
# ------------------------------------------------------------

webs <- list(

  All = orchidotuquant,

  A2 = filter_A(orchidotuquant, 2),
  A3 = filter_A(orchidotuquant, 3),
  A4 = filter_A(orchidotuquant, 4),

  B2 = filter_B(orchidotuquant, 2),
  B3 = filter_B(orchidotuquant, 3),
  B4 = filter_B(orchidotuquant, 4),

  C2 = filter_C(orchidotuquant, 2),
  C3 = filter_C(orchidotuquant, 3),
  C4 = filter_C(orchidotuquant, 4)
)

# Inspect network dimensions

lapply(webs, dim)

# ------------------------------------------------------------
# Summarize interaction matrices
# ------------------------------------------------------------

network_summary <- do.call(
  rbind,

  lapply(names(webs), function(x) {

    web <- webs[[x]]

    data.frame(

      Network = x,

      Fungal_ASVs = nrow(web),

      Orchid_species = ncol(web),

      Occurrence_records = sum(web),

      Unique_links = sum(web > 0),

      ASVs_associated_with_one_orchid =
        sum(rowSums(web > 0) == 1),

      ASVs_shared_among_orchids =
        sum(rowSums(web > 0) > 1),

      Percent_shared_ASVs =
        100 * mean(rowSums(web > 0) > 1),

      Connectance =
        sum(web > 0) / length(web)

    )
  })
)

print(network_summary)

write.csv(
  network_summary,
  "Results/network_summary.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# Confirm expected properties of filtering approaches
# ------------------------------------------------------------

for (k in 2:4) {

  A <- webs[[paste0("A", k)]]
  B <- webs[[paste0("B", k)]]
  C <- webs[[paste0("C", k)]]

  stopifnot(
    identical(rownames(A), rownames(B)),
    sum(A) >= sum(B),
    nrow(C) >= nrow(A)
  )
}

# Save each interaction matrix

for (network_name in names(webs)) {

  write.table(

    webs[[network_name]],

    file = paste0(
      "Results/network_",
      network_name,
      ".txt"
    ),

    sep = "\t",
    row.names = TRUE,
    col.names = NA
  )
}

# Run only if bipartite is not already installed
# install.packages("bipartite")

library(bipartite)

# ============================================================
# Calculate observed network specialization (H2')
# ============================================================

H2_results <- do.call(
  rbind,

  lapply(names(webs), function(x) {

    web <- webs[[x]]

    # Confirm that no orchid species has zero interactions
    stopifnot(all(colSums(web) > 0))

    data.frame(

      Network = x,

      Approach = ifelse(
        x == "All",
        "Complete",
        substr(x, 1, 1)
      ),

      Threshold = ifelse(
        x == "All",
        1,
        as.numeric(substr(x, 2, 2))
      ),

      Fungal_ASVs = nrow(web),

      Occurrence_records = sum(web),

      Unique_links = sum(web > 0),

      H2 = as.numeric(
        networklevel(
          web,
          index = "H2"
        )
      )
    )
  })
)

# Calculate change relative to the complete network

H2_complete <- H2_results$H2[
  H2_results$Network == "All"
]

H2_results$Delta_H2 <-
  H2_results$H2 - H2_complete

print(H2_results)

write.csv(
  H2_results,
  "Results/H2_observed_results.csv",
  row.names = FALSE
)

library(ggplot2)

# Add the complete network as the starting point
# for each of the three approaches

plot_data <- H2_results[
  H2_results$Network != "All",
  ,
  drop = FALSE
]

baseline <- H2_results[
  H2_results$Network == "All",
  ,
  drop = FALSE
]

for (approach in c("A", "B", "C")) {

  baseline$Approach <- approach

  plot_data <- rbind(
    plot_data,
    baseline
  )
}

# Rename approaches for plotting

plot_data$Approach <- factor(

  plot_data$Approach,

  levels = c("A", "B", "C"),

  labels = c(
    "Within-species recurrence: all links",
    "Within-species recurrence: filtered links",
    "Community-wide recurrence: all links"
  )
)

# Plot network specialization

H2_plot <- ggplot(

  plot_data,

  aes(
    x = Threshold,
    y = H2,
    color = Approach,
    group = Approach
  )

) +

  geom_line(linewidth = 1) +

  geom_point(size = 3) +

  scale_x_continuous(
    breaks = 1:4,
    labels = c(
      "All ASVs",
      "2",
      "3",
      "4"
    )
  ) +

  scale_color_manual(
    values = c(
      "#0072B2",
      "#D55E00",
      "#009E73"
    )
  ) +

  coord_cartesian(ylim = c(0, 1)) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Network specialization (H2')",
    color = "Filtering approach"
  ) +

  theme_classic(base_size = 13) +

  theme(
    legend.position = "bottom",
    legend.direction = "vertical"
  )

print(H2_plot)

ggsave(
  "Results/H2_filtering_comparison.pdf",
  plot = H2_plot,
  width = 8,
  height = 6
)

# Record the software environment for this step.
writeLines(capture.output(sessionInfo()), "Results/sessionInfo_network_reconstruction.txt")
