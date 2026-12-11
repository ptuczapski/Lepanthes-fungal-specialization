# ============================================================
# 05. Phylogenetic specialization: SES.MPD
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(ape)
library(picante)
library(ggplot2)

# Run from the repository root (see README.md).
# Number of phylogenetic randomizations
# Final manuscript setting; retain 999 for reproduction.

B <- 999

output_dir <- file.path(
  "Results",
  paste0("SES_MPD_", B)
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Validate input objects

stopifnot(
  exists("otu_pa"),
  exists("orchid_labels"),
  exists("species_names"),
  is.function(make_web),
  nrow(otu_pa) == 404,
  ncol(otu_pa) == 6543,
  sum(otu_pa) == 11416
)

# Reconstruct the complete quantitative interaction matrix

phy_web <- make_web(
  labels = orchid_labels,
  pa = otu_pa
)

dim(phy_web)

colSums(phy_web)

sum(phy_web)

# ============================================================
# Import fungal phylogeny
# ============================================================

fungal_tree <- ape::read.tree(
  file.path("data", "outtreeorchidsonlyperl.nwk")
)

# Inspect phylogeny

print(fungal_tree)

length(fungal_tree$tip.label)

head(fungal_tree$tip.label)

head(rownames(phy_web))

ape::is.rooted(fungal_tree)

# Validate tree structure and branch lengths

stopifnot(
  inherits(fungal_tree, "phylo"),
  !anyDuplicated(fungal_tree$tip.label),
  !is.null(fungal_tree$edge.length),
  all(is.finite(fungal_tree$edge.length)),
  all(fungal_tree$edge.length >= 0)
)

summary(fungal_tree$edge.length)

# ============================================================
# Match fungal identifiers
# ============================================================

ASVs_network <- rownames(phy_web)

ASVs_tree <- fungal_tree$tip.label

shared_ASVs <- intersect(
  ASVs_network,
  ASVs_tree
)

missing_from_tree <- setdiff(
  ASVs_network,
  ASVs_tree
)

extra_tree_tips <- setdiff(
  ASVs_tree,
  ASVs_network
)

tree_matching_summary <- data.frame(

  Network_ASVs = length(ASVs_network),

  Tree_tips = length(ASVs_tree),

  Matched_ASVs = length(shared_ASVs),

  Missing_from_tree = length(missing_from_tree),

  Extra_tree_tips = length(extra_tree_tips),

  Percent_network_ASVs_matched =
    100 * length(shared_ASVs) / length(ASVs_network)
)

print(tree_matching_summary)

head(missing_from_tree)

head(extra_tree_tips)

write.csv(
  tree_matching_summary,
  file.path(output_dir, "Tree_matching_summary.csv"),
  row.names = FALSE
)

writeLines(
  missing_from_tree,
  file.path(output_dir, "ASVs_missing_from_tree.txt")
)

writeLines(
  extra_tree_tips,
  file.path(output_dir, "Extra_tree_tips.txt")
)

# Stop if any network ASVs are missing from the tree

stopifnot(length(missing_from_tree) == 0,
          length(extra_tree_tips) == 0)

# ============================================================
# Construct species-specific fungal assemblages
# ============================================================

assemblage_design <- expand.grid(

  Threshold = 1:4,

  Species = species_names,

  KEEP.OUT.ATTRS = FALSE,

  stringsAsFactors = FALSE
)

assemblage_design$Assemblage <- paste(

  assemblage_design$Species,

  assemblage_design$Threshold,

  sep = "__"
)

# Create presence-absence matrix

phy_comm <- matrix(

  0L,

  nrow = nrow(assemblage_design),

  ncol = nrow(phy_web),

  dimnames = list(

    assemblage_design$Assemblage,

    rownames(phy_web)
  )
)

# Populate individual assemblages

for (i in seq_len(nrow(assemblage_design))) {

  sp <- assemblage_design$Species[i]

  k <- assemblage_design$Threshold[i]

  phy_comm[i, ] <- as.integer(
    phy_web[, sp] >= k
  )
}

# Calculate fungal richness for each assemblage

assemblage_design$Fungal_ASVs <- rowSums(
  phy_comm
)

print(assemblage_design)

dim(phy_comm)

#Reorder the assemblage matrix

phy_comm <- phy_comm[
  ,
  fungal_tree$tip.label,
  drop = FALSE
]

# Validate assemblages

stopifnot(
  nrow(phy_comm) == 16,
  ncol(phy_comm) == 6543,
  all(phy_comm %in% c(0, 1)),
  all(rowSums(phy_comm) >= 2),
  identical(
    colnames(phy_comm),
    fungal_tree$tip.label
  )
)

write.csv(
  assemblage_design,
  file.path(output_dir, "Assemblage_summary.csv"),
  row.names = FALSE
)

# ============================================================
# Verify nested recurrence assemblages
# ============================================================

for (sp in species_names) {

  idx <- which(
    assemblage_design$Species == sp
  )

  x <- phy_comm[
    idx,
    ,
    drop = FALSE
  ]

  stopifnot(
    all(x[2, ] <= x[1, ]),
    all(x[3, ] <= x[2, ]),
    all(x[4, ] <= x[3, ])
  )
}

# ============================================================
# Calculate unweighted MPD directly from tree branches
# ============================================================

fungal_tree <- ape::reorder.phylo(
  fungal_tree,
  order = "postorder"
)

calculate_MPD <- function(x, tree) {

  # x: fungal tips in rows, assemblages in columns

  x <- as.matrix(x)

  n_tips <- length(tree$tip.label)

  stopifnot(
    nrow(x) == n_tips,
    all(x %in% c(0, 1))
  )

  # Number of selected fungal ASVs per assemblage

  richness <- colSums(x)

  stopifnot(all(richness >= 2))

  # Storage for numbers of selected descendant tips

  node_counts <- matrix(

    0,

    nrow = n_tips + tree$Nnode,

    ncol = ncol(x)
  )

  node_counts[seq_len(n_tips), ] <- x

  pairwise_sum <- numeric(ncol(x))

  # Traverse branches from descendants toward ancestors

  for (e in seq_len(nrow(tree$edge))) {

    parent <- tree$edge[e, 1]

    child <- tree$edge[e, 2]

    k <- node_counts[child, ]

    # Add branch contribution to pairwise distances

    pairwise_sum <- pairwise_sum +

      tree$edge.length[e] *
      k *
      (richness - k)

    # Transfer descendant counts toward the root

    node_counts[parent, ] <-

      node_counts[parent, ] + k
  }

  # Divide by the number of distinct ASV pairs

  MPD <- pairwise_sum / choose(richness, 2)

  return(MPD)
}

# ============================================================
# Validate MPD against picante
# ============================================================

set.seed(131)

validation_ASVs <- sample(
  fungal_tree$tip.label,
  size = 100,
  replace = FALSE
)

validation_tree <- ape::keep.tip(
  fungal_tree,
  validation_ASVs
)

validation_tree <- ape::reorder.phylo(
  validation_tree,
  order = "postorder"
)

# Construct three test assemblages

validation_comm <- matrix(

  0L,

  nrow = 3,

  ncol = length(validation_tree$tip.label),

  dimnames = list(

    paste0("Test", 1:3),

    validation_tree$tip.label
  )
)

validation_comm[1, sample.int(100, 20)] <- 1L

validation_comm[2, sample.int(100, 50)] <- 1L

validation_comm[3, ] <- 1L

# Calculate standard phylogenetic distance matrix

validation_dist <- ape::cophenetic.phylo(
  validation_tree
)

# Calculate MPD using Picante

MPD_picante <- picante::mpd(

  validation_comm,

  validation_dist,

  abundance.weighted = FALSE
)

# Calculate MPD using our branch-based function

MPD_branch <- calculate_MPD(

  t(validation_comm),

  validation_tree
)

# Compare results

validation_results <- data.frame(

  Picante = as.numeric(MPD_picante),

  Branch_based = as.numeric(MPD_branch),

  Difference =
    as.numeric(MPD_picante) -
    as.numeric(MPD_branch)
)

print(validation_results)

stopifnot(

  isTRUE(

    all.equal(

      as.numeric(MPD_picante),

      as.numeric(MPD_branch),

      tolerance = 1e-10
    )
  )
)

write.csv(
  validation_results,
  file.path(output_dir, "MPD_validation.csv"),
  row.names = FALSE
)

# ============================================================
# Observed MPD for all 16 fungal assemblages
# ============================================================

observed_MPD <- calculate_MPD(

  t(phy_comm),

  fungal_tree
)

names(observed_MPD) <- rownames(phy_comm)

print(observed_MPD)

stopifnot(
  length(observed_MPD) == 16,
  all(is.finite(observed_MPD))
)

# ============================================================
# Generate randomized fungal tip assignments
# ============================================================

n_tips <- length(fungal_tree$tip.label)

set.seed(132)

tip_permutations <- replicate(

  B,

  sample.int(n_tips)
)

dim(tip_permutations)

# Validate randomized assignments

stopifnot(
  nrow(tip_permutations) == n_tips,
  ncol(tip_permutations) == B
)

# ============================================================
# Randomized MPD distributions
# ============================================================

null_MPD <- matrix(

  NA_real_,

  nrow = B,

  ncol = nrow(phy_comm),

  dimnames = list(
    NULL,
    rownames(phy_comm)
  )
)

pb <- txtProgressBar(
  min = 0,
  max = nrow(phy_comm),
  style = 3
)

for (i in seq_len(nrow(phy_comm))) {

  # Generate randomized assemblages on tree tips

  randomized_comm <- matrix(

    phy_comm[i, as.vector(tip_permutations)],

    nrow = n_tips,

    ncol = B
  )

  # Verify preservation of assemblage richness

  stopifnot(

    all(
      colSums(randomized_comm) ==
        sum(phy_comm[i, ])
    )
  )

  # Calculate MPD for all randomized assemblages

  null_MPD[, i] <- calculate_MPD(

    randomized_comm,

    fungal_tree
  )

  setTxtProgressBar(pb, i)
}

close(pb)

# Validate results

stopifnot(
  all(is.finite(null_MPD))
)

head(null_MPD)

colMeans(null_MPD)

# Save raw null distributions immediately

write.csv(

  null_MPD,

  file.path(output_dir, "SES_MPD_null.csv"),

  row.names = FALSE
)

# Save analytical objects

saveRDS(

  list(

    B = B,

    Assemblage_design = assemblage_design,

    Observed_MPD = observed_MPD,

    Null_MPD = null_MPD,

    Tip_permutations = tip_permutations

  ),

  file.path(output_dir, "SES_MPD_objects.rds")
)

# ============================================================
# Summarize MPD null distributions
# ============================================================

summarize_MPD <- function(observed, null) {

  stopifnot(
    all(names(observed) %in% colnames(null)),
    all(is.finite(null))
  )

  nperm <- nrow(null)

  results <- do.call(

    rbind,

    lapply(names(observed), function(x) {

      obs <- observed[[x]]

      simulated <- null[, x]

      null_mean <- mean(simulated)

      null_SD <- sd(simulated)

      p_lower <- (
        1 + sum(simulated <= obs)
      ) / (nperm + 1)

      p_upper <- (
        1 + sum(simulated >= obs)
      ) / (nperm + 1)

      data.frame(

        Assemblage = x,

        MPD_observed = obs,

        MPD_null_mean = null_mean,

        MPD_null_SD = null_SD,

        MPD_null_lower = unname(
          quantile(simulated, 0.025)
        ),

        MPD_null_upper = unname(
          quantile(simulated, 0.975)
        ),

        MPD_excess = obs - null_mean,

        SES_MPD = if (null_SD > 0) {
          (obs - null_mean) / null_SD
        } else {
          NA_real_
        },

        p_lower = p_lower,

        p_upper = p_upper,

        p_two_sided = min(
          1,
          2 * min(p_lower, p_upper)
        )
      )
    })
  )

  rownames(results) <- NULL

  return(results)
}

# ============================================================
# Calculate final SES.MPD results
# ============================================================

SES_MPD_results <- summarize_MPD(

  observed = observed_MPD,

  null = null_MPD
)

# Add species identities and recurrence thresholds

idx <- match(

  SES_MPD_results$Assemblage,

  assemblage_design$Assemblage
)

stopifnot(!anyNA(idx))

SES_MPD_results$Species <-
  assemblage_design$Species[idx]

SES_MPD_results$Threshold <-
  assemblage_design$Threshold[idx]

SES_MPD_results$Fungal_ASVs <-
  assemblage_design$Fungal_ASVs[idx]

# Correct across all 16 comparisons

SES_MPD_results$p_adjusted <- p.adjust(

  SES_MPD_results$p_two_sided,

  method = "BH"
)

# Classify phylogenetic structure

SES_MPD_results$Phylogenetic_structure <- ifelse(

  SES_MPD_results$p_adjusted < 0.05,

  ifelse(

    SES_MPD_results$SES_MPD < 0,

    "Clustered",

    "Overdispersed"
  ),

  "Not significant"
)

# Reorder columns

SES_MPD_results <- SES_MPD_results[, c(

  "Species",
  "Threshold",
  "Fungal_ASVs",
  "MPD_observed",
  "MPD_null_mean",
  "MPD_null_SD",
  "MPD_null_lower",
  "MPD_null_upper",
  "MPD_excess",
  "SES_MPD",
  "p_lower",
  "p_upper",
  "p_two_sided",
  "p_adjusted",
  "Phylogenetic_structure"
)]

print(SES_MPD_results)

write.csv(

  SES_MPD_results,

  file.path(output_dir, "SES_MPD_results.csv"),

  row.names = FALSE
)

SES_MPD_results[, c(

  "Species",

  "Threshold",

  "Fungal_ASVs",

  "SES_MPD",

  "p_adjusted",

  "Phylogenetic_structure"
)]

# ============================================================
# Paired recurrence effects on phylogenetic structure
# ============================================================

filtered_idx <- which(

  assemblage_design$Threshold > 1
)

# Storage objects

observed_delta_MPD <- numeric(
  length(filtered_idx)
)

names(observed_delta_MPD) <-

  assemblage_design$Assemblage[filtered_idx]

null_delta_MPD <- matrix(

  NA_real_,

  nrow = B,

  ncol = length(filtered_idx),

  dimnames = list(

    NULL,

    names(observed_delta_MPD)
  )
)

# Calculate changes relative to complete assemblages

for (j in seq_along(filtered_idx)) {

  i <- filtered_idx[j]

  sp <- assemblage_design$Species[i]

  complete_idx <- which(

    assemblage_design$Species == sp &

      assemblage_design$Threshold == 1
  )

  stopifnot(length(complete_idx) == 1)

  # Observed change

  observed_delta_MPD[j] <-

    observed_MPD[i] -

    observed_MPD[complete_idx]

  # Paired randomized changes

  null_delta_MPD[, j] <-

    null_MPD[, i] -

    null_MPD[, complete_idx]
}

# Summarize paired changes

MPD_recurrence_results <- summarize_MPD(

  observed = observed_delta_MPD,

  null = null_delta_MPD
)

# Add assemblage information

idx <- match(

  MPD_recurrence_results$Assemblage,

  assemblage_design$Assemblage
)

MPD_recurrence_results$Species <-
  assemblage_design$Species[idx]

MPD_recurrence_results$Threshold <-
  assemblage_design$Threshold[idx]

MPD_recurrence_results$Fungal_ASVs <-
  assemblage_design$Fungal_ASVs[idx]

# Correct across the 12 recurrence comparisons

MPD_recurrence_results$p_adjusted <- p.adjust(

  MPD_recurrence_results$p_two_sided,

  method = "BH"
)

# Rename statistics to distinguish them from absolute MPD

colnames(MPD_recurrence_results) <-

  sub(
    "^MPD_",
    "Delta_MPD_",
    colnames(MPD_recurrence_results)
  )

colnames(MPD_recurrence_results)[
  colnames(MPD_recurrence_results) == "SES_MPD"
] <- "SES_Delta_MPD"

print(MPD_recurrence_results)

write.csv(

  MPD_recurrence_results,

  file.path(output_dir, "MPD_recurrence_results.csv"),

  row.names = FALSE
)

write.csv(

  null_delta_MPD,

  file.path(output_dir, "MPD_recurrence_null.csv"),

  row.names = FALSE
)

# ============================================================
# Figure 1: SES.MPD across recurrence thresholds
# ============================================================

SES_MPD_results$Species <- factor(

  SES_MPD_results$Species,

  levels = species_names
)

SES_MPD_results$Significant <-

  SES_MPD_results$p_adjusted < 0.05

SES_MPD_plot <- ggplot(

  SES_MPD_results,

  aes(

    x = Threshold,

    y = SES_MPD
  )

) +

  geom_hline(

    yintercept = 0,

    linetype = "dashed",

    color = "grey50"
  ) +

  geom_line(

    color = "#0072B2",

    linewidth = 0.8
  ) +

  geom_point(

    aes(shape = Significant),

    color = "#0072B2",

    size = 3.5
  ) +

  facet_wrap(

    ~ Species,

    ncol = 2
  ) +

  scale_shape_manual(

    values = c(

      "FALSE" = 1,

      "TRUE" = 16
    ),

    labels = c(

      "Not significant",

      "Significant"
    )
  ) +

  scale_x_continuous(

    breaks = 1:4,

    labels = c("All ASVs", "2", "3", "4")
  ) +

  labs(

    x = "Minimum within-species recurrence",

    y = "SES.MPD",

    shape = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(

    legend.position = "bottom",

    strip.background = element_blank(),

    strip.text = element_text(face = "italic")
  )

print(SES_MPD_plot)

ggsave(

  file.path(output_dir, "SES_MPD_comparison.pdf"),

  plot = SES_MPD_plot,

  width = 9,

  height = 7
)

# ============================================================
# Figure 2: Observed versus expected changes in MPD
# ============================================================

MPD_recurrence_results$Species <- factor(

  MPD_recurrence_results$Species,

  levels = species_names
)

MPD_delta_plot <- ggplot(

  MPD_recurrence_results,

  aes(x = Threshold)

) +

  geom_hline(

    yintercept = 0,

    color = "grey50",

    linetype = "dotted"
  ) +

  geom_ribbon(

    aes(

      ymin = Delta_MPD_null_lower,

      ymax = Delta_MPD_null_upper
    ),

    fill = "grey75",

    alpha = 0.6
  ) +

  geom_line(

    aes(y = Delta_MPD_null_mean),

    color = "grey40",

    linetype = "dashed",

    linewidth = 0.8
  ) +

  geom_line(

    aes(y = Delta_MPD_observed),

    color = "#0072B2",

    linewidth = 1
  ) +

  geom_point(

    aes(y = Delta_MPD_observed),

    color = "#0072B2",

    size = 3
  ) +

  facet_wrap(

    ~ Species,

    ncol = 2
  ) +

  scale_x_continuous(

    breaks = 2:4
  ) +

  labs(

    x = "Minimum within-species recurrence",

    y = "Change in MPD",

    caption = paste(

      "Blue: observed change.",

      "Grey: null mean and central 95% null interval."
    )
  ) +

  theme_classic(base_size = 12) +

  theme(

    strip.background = element_blank(),

    strip.text = element_text(face = "italic")
  )

print(MPD_delta_plot)

ggsave(

  file.path(output_dir, "MPD_recurrence_effects.pdf"),

  plot = MPD_delta_plot,

  width = 9,

  height = 7
)

writeLines(

  capture.output(sessionInfo()),

  file.path(output_dir, "sessionInfo.txt")
)
