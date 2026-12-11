# ============================================================
# 03. Sample-level permutation analysis
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(bipartite)
library(ggplot2)

set.seed(123)

# Working directory
# Run from the repository root (see README.md).
# Number of permutations

B <- 999

output_dir <- file.path(
  "Results",
  paste0("Sample_permutations_", B)
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Define orchid species order

species_names <- c(
  "Lepanthes cribbii",
  "Lepanthes falx-bellica",
  "Lepanthes mentosa",
  "Lepanthes monteverdensis"
)

# Validate input data

stopifnot(
  identical(
    rownames(otu_pa),
    rownames(metadata)
  ),
  nrow(otu_pa) == 404,
  ncol(otu_pa) == 6543,
  sum(otu_pa) == 11416,
  all(otu_pa %in% c(0, 1)),
  all(rowSums(otu_pa) > 0),
  all(colSums(otu_pa) > 0)
)

# Extract orchid species identities

orchid_labels <- as.character(metadata$orchid.sp.)

stopifnot(
  !anyNA(orchid_labels),
  setequal(unique(orchid_labels), species_names)
)

# Number of individuals sampled per orchid species

orchid_sample_sizes <- table(
  factor(
    orchid_labels,
    levels = species_names
  )
)

print(orchid_sample_sizes)

# ============================================================
# Recurrence filtering
# ============================================================

# Approach A:
# Within-species recurrence, all associations retained

filter_A <- function(web, threshold) {

  keep <- rowSums(web >= threshold) > 0

  web[keep, , drop = FALSE]
}


# Approach B:
# Retain recurrent orchid-fungal associations only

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
# Community-wide recurrence, all associations retained

filter_C <- function(web, threshold) {

  web[
    rowSums(web) >= threshold,
    ,
    drop = FALSE
  ]
}


# Generate all ten networks

make_webs <- function(web) {

  list(
    All = web,

    A2 = filter_A(web, 2),
    A3 = filter_A(web, 3),
    A4 = filter_A(web, 4),

    B2 = filter_B(web, 2),
    B3 = filter_B(web, 3),
    B4 = filter_B(web, 4),

    C2 = filter_C(web, 2),
    C3 = filter_C(web, 3),
    C4 = filter_C(web, 4)
  )
}

# ============================================================
# Construct quantitative interaction matrix
# ============================================================

make_web <- function(labels, pa = otu_pa) {

  stopifnot(
    length(labels) == nrow(pa),
    !anyNA(labels),
    setequal(unique(labels), species_names)
  )

  # Aggregate fungal occurrences by orchid species

  web <- t(
    rowsum(
      pa,
      group = labels
    )
  )

  # Standardize orchid species order

  web <- web[
    ,
    species_names,
    drop = FALSE
  ]

  # Remove empty fungal rows

  web <- web[
    rowSums(web) > 0,
    ,
    drop = FALSE
  ]

  # Confirm preservation of occurrence records

  stopifnot(sum(web) == sum(pa))

  # Confirm biological upper bounds

  sample_sizes <- table(
    factor(labels, levels = species_names)
  )

  stopifnot(
    all(
      sweep(
        web,
        2,
        as.numeric(sample_sizes),
        FUN = "<="
      )
    )
  )

  return(web)
}


# ============================================================
# Calculate H2'
# ============================================================

calculate_H2 <- function(web) {

  web <- as.matrix(web)

  web <- web[
    rowSums(web) > 0,
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(web) >= 2,
    ncol(web) == 4,
    all(colSums(web) > 0),
    all(is.finite(web)),
    all(web >= 0),
    all(web == round(web))
  )

  H2 <- as.numeric(
    bipartite::H2fun(
      web,
      H2_integer = TRUE
    )[["H2"]]
  )

  stopifnot(is.finite(H2))

  return(H2)
}

# ============================================================
# Observed interaction networks
# ============================================================

observed_web <- make_web(orchid_labels)

webs <- make_webs(observed_web)

set.seed(123)

observed_H2 <- vapply(
  webs,
  calculate_H2,
  numeric(1)
)

observed_delta <- observed_H2 -
  observed_H2["All"]

observed_ASV_counts <- vapply(
  webs,
  nrow,
  integer(1)
)

# Inspect observed values

print(observed_H2)

print(observed_delta)

print(observed_ASV_counts)

# ============================================================
# Extract phorophyte information
# ============================================================

# Inspect available metadata columns

colnames(metadata)

# Identify tree identity column

tree_col <- intersect(
  c("tree.no.", "tree no.", "tree.no", "tree no"),
  colnames(metadata)
)

stopifnot(length(tree_col) == 1)

# Extract individual tree identifiers

tree_id <- trimws(
  as.character(metadata[[tree_col]])
)

stopifnot(
  length(tree_id) == nrow(otu_pa),
  !anyNA(tree_id),
  all(nzchar(tree_id)),
  !any(tree_id %in% c("NA", "N/A"))
)

# Number of phorophytes

length(unique(tree_id))

# Number of sampled individuals per tree

table(tree_id)

# ============================================================
# Assess phorophyte sampling structure
# ============================================================

tree_species_table <- table(

  Tree = tree_id,

  Orchid = factor(
    orchid_labels,
    levels = species_names
  )
)

print(tree_species_table)

# Number of orchid species sampled on each tree

species_per_tree <- rowSums(
  tree_species_table > 0
)

# Identify trees hosting multiple orchid species

shared_trees <- names(species_per_tree)[
  species_per_tree > 1
]

# Identify samples on shared trees

shared_samples <- tree_id %in% shared_trees

# Summarize sampling design

tree_summary <- data.frame(

  Total_trees = nrow(tree_species_table),

  Single_species_trees =
    sum(species_per_tree == 1),

  Multiple_species_trees =
    sum(species_per_tree > 1),

  Total_individuals = length(tree_id),

  Individuals_on_shared_trees =
    sum(shared_samples),

  Percent_individuals_on_shared_trees =
    100 * mean(shared_samples)
)

print(tree_summary)

# Number of exchangeable individuals per orchid species

exchangeable_samples <- table(
  factor(
    orchid_labels[shared_samples],
    levels = species_names
  )
)

print(exchangeable_samples)

# Save diagnostic results

write.csv(
  tree_species_table,
  file.path(output_dir, "Tree_species_table.csv")
)

write.csv(
  tree_summary,
  file.path(output_dir, "Tree_permutation_summary.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(exchangeable_samples),
  file.path(output_dir, "Exchangeable_samples.csv"),
  row.names = FALSE
)

stopifnot(length(shared_trees) > 0)

# ============================================================
# Define permutation procedures
# ============================================================

# Unrestricted permutation:
# Exchange orchid identities among all individuals

permute_unrestricted <- function(labels) {

  labels[
    sample.int(length(labels))
  ]
}


# Create a list of sample indices for each tree

tree_indices <- split(
  seq_along(orchid_labels),
  tree_id
)


# Restricted permutation:
# Exchange orchid identities only within individual trees

permute_within_tree <- function(labels) {

  permuted_labels <- labels

  for (idx in tree_indices) {

    permuted_labels[idx] <-
      labels[idx][sample.int(length(idx))]
  }

  return(permuted_labels)
}

# Generate example permutations

set.seed(123)

example_unrestricted <-
  permute_unrestricted(orchid_labels)

example_restricted <-
  permute_within_tree(orchid_labels)

# Count individuals in a standardized species order

get_species_counts <- function(x) {

  stopifnot(
    !anyNA(x),
    all(x %in% species_names)
  )

  as.integer(
    table(factor(x, levels = species_names))
  )
}


# Verify preservation of overall sample sizes

stopifnot(

  identical(
    get_species_counts(example_unrestricted),
    get_species_counts(orchid_labels)
  ),

  identical(
    get_species_counts(example_restricted),
    get_species_counts(orchid_labels)
  )
)

# Verify preservation of within-tree sample sizes

stopifnot(

  all(

    table(tree_id, example_restricted) ==

      table(tree_id, orchid_labels)
  )
)


# Number of labels changed

sum(
  example_unrestricted != orchid_labels
)

sum(
  example_restricted != orchid_labels
)


# Verify preservation of ASV occurrence frequencies

example_web <- make_web(example_restricted)

stopifnot(

  all(
    rowSums(example_web) ==
      rowSums(observed_web)
  )
)

# Confirm total occurrence records

sum(example_web)

# ============================================================
# Sample-level permutation function
# ============================================================

run_sample_permutations <- function(

  permutation_function,
  B,
  seed,
  analysis_name

) {

  set.seed(seed)

  network_names <- names(webs)

  # Generate randomized orchid labels in advance

  permuted_labels <- replicate(

    B,

    permutation_function(orchid_labels),

    simplify = FALSE
  )

  # Storage matrices

  null_H2 <- matrix(

    NA_real_,

    nrow = B,

    ncol = length(network_names),

    dimnames = list(NULL, network_names)
  )

  null_ASV_counts <- matrix(

    NA_integer_,

    nrow = B,

    ncol = length(network_names),

    dimnames = list(NULL, network_names)
  )

  # Record how many sample identities change

  changed_labels <- integer(B)

  message("Running: ", analysis_name)

  pb <- txtProgressBar(
    min = 0,
    max = B,
    style = 3
  )

  for (b in seq_len(B)) {

    randomized_labels <- permuted_labels[[b]]

    # Confirm sample sizes remain unchanged
    # Corrected validation procedure

    stopifnot(
      identical(
        get_species_counts(randomized_labels),
        get_species_counts(orchid_labels)
      )
    )

    # Record number of changed labels

    changed_labels[b] <- sum(
      randomized_labels != orchid_labels
    )

    # Construct quantitative interaction matrix

    randomized_web <- make_web(
      randomized_labels
    )

    # Verify preserved fungal marginal totals

    stopifnot(
      all(
        rowSums(randomized_web) ==
          rowSums(observed_web)
      )
    )

    # Apply all recurrence filters

    randomized_webs <- make_webs(
      randomized_web
    )

    # Calculate H2'

    null_H2[b, ] <- vapply(
      randomized_webs,
      calculate_H2,
      numeric(1)
    )

    # Record number of retained ASVs

    null_ASV_counts[b, ] <- vapply(
      randomized_webs,
      nrow,
      integer(1)
    )

    setTxtProgressBar(pb, b)
  }

  close(pb)

  # Validate results

  stopifnot(
    all(is.finite(null_H2)),
    all(is.finite(null_ASV_counts))
  )

  # Calculate paired changes in H2'

  null_delta <- sweep(
    null_H2,
    1,
    null_H2[, "All"],
    FUN = "-"
  )

  # Store results

  results <- list(

    Analysis = analysis_name,

    B = B,

    Seed = seed,

    H2_null = null_H2,

    Delta_null = null_delta,

    ASV_counts = null_ASV_counts,

    Changed_labels = changed_labels
  )

  return(results)
}

# ============================================================
# Unrestricted sample-level permutations
# ============================================================

unrestricted_results <- run_sample_permutations(

  permutation_function = permute_unrestricted,

  B = B,

  seed = 126,

  analysis_name = "Unrestricted"
)

# Inspect null distributions

head(unrestricted_results$H2_null)

colMeans(unrestricted_results$H2_null)

summary(unrestricted_results$Changed_labels)

# Save immediately

saveRDS(

  unrestricted_results,

  file.path(
    output_dir,
    "Unrestricted_permutations.rds"
  )
)

# ============================================================
# Phorophyte-restricted sample-level permutations
# ============================================================

restricted_results <- run_sample_permutations(

  permutation_function = permute_within_tree,

  B = B,

  seed = 127,

  analysis_name = "Phorophyte_restricted"
)

# Inspect null distributions

head(restricted_results$H2_null)

colMeans(restricted_results$H2_null)

summary(restricted_results$Changed_labels)

# Save immediately

saveRDS(

  restricted_results,

  file.path(
    output_dir,
    "Phorophyte_restricted_permutations.rds"
  )
)

# ============================================================
# Export raw permutation results
# ============================================================

permutation_sets <- list(

  Unrestricted = unrestricted_results,

  Phorophyte_restricted = restricted_results
)

for (analysis_name in names(permutation_sets)) {

  result <- permutation_sets[[analysis_name]]

  write.csv(

    result$H2_null,

    file.path(
      output_dir,
      paste0(analysis_name, "_H2_null.csv")
    ),

    row.names = FALSE
  )

  write.csv(

    result$Delta_null,

    file.path(
      output_dir,
      paste0(analysis_name, "_Delta_null.csv")
    ),

    row.names = FALSE
  )

  write.csv(

    result$ASV_counts,

    file.path(
      output_dir,
      paste0(analysis_name, "_ASV_counts.csv")
    ),

    row.names = FALSE
  )
}

# ============================================================
# Summarize empirical null distributions
# ============================================================

summarize_null <- function(observed, null) {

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

      p_upper <- (
        1 + sum(simulated >= obs)
      ) / (nperm + 1)

      p_lower <- (
        1 + sum(simulated <= obs)
      ) / (nperm + 1)

      data.frame(

        Network = x,

        Observed = obs,

        Null_mean = null_mean,

        Null_SD = null_SD,

        Null_lower = unname(
          quantile(simulated, 0.025)
        ),

        Null_upper = unname(
          quantile(simulated, 0.975)
        ),

        Excess = obs - null_mean,

        SES = if (null_SD > 0) {
          (obs - null_mean) / null_SD
        } else {
          NA_real_
        },

        p_upper = p_upper,

        p_lower = p_lower,

        p_two_sided = min(
          1,
          2 * min(p_upper, p_lower)
        )
      )
    })
  )

  rownames(results) <- NULL

  return(results)
}

# ============================================================
# Observed H2' versus randomized H2'
# ============================================================

H2_sample_results <- do.call(

  rbind,

  lapply(names(permutation_sets), function(x) {

    result <- summarize_null(

      observed = observed_H2,

      null = permutation_sets[[x]]$H2_null
    )

    result$Analysis <- x

    # Upper-tail test of greater specialization

    result$p_adjusted <- p.adjust(
      result$p_upper,
      method = "BH"
    )

    result
  })
)

rownames(H2_sample_results) <- NULL

print(H2_sample_results)

write.csv(

  H2_sample_results,

  file.path(
    output_dir,
    "Sample_H2_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Paired recurrence effects
# ============================================================

filtered_names <- setdiff(
  names(observed_delta),
  "All"
)

Delta_sample_results <- do.call(

  rbind,

  lapply(names(permutation_sets), function(x) {

    result <- summarize_null(

      observed = observed_delta[filtered_names],

      null = permutation_sets[[x]]$Delta_null
    )

    result$Analysis <- x

    result$Approach <- substr(
      result$Network, 1, 1
    )

    result$Threshold <- as.integer(
      substr(result$Network, 2, 2)
    )

    # Two-sided tests, adjusted within each approach

    result$p_adjusted <- ave(

      result$p_two_sided,

      result$Approach,

      FUN = function(p) {
        p.adjust(p, method = "BH")
      }
    )

    result
  })
)

rownames(Delta_sample_results) <- NULL

print(Delta_sample_results)

write.csv(

  Delta_sample_results,

  file.path(
    output_dir,
    "Sample_recurrence_effects.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Direct A versus B comparison
# ============================================================

# Observed differences

observed_AB <- setNames(

  observed_H2[paste0("B", 2:4)] -
    observed_H2[paste0("A", 2:4)],

  paste0("AB", 2:4)
)

AB_sample_results <- do.call(

  rbind,

  lapply(names(permutation_sets), function(x) {

    null_H2 <- permutation_sets[[x]]$H2_null

    # Calculate paired differences

    null_AB <-

      null_H2[, paste0("B", 2:4), drop = FALSE] -

      null_H2[, paste0("A", 2:4), drop = FALSE]

    colnames(null_AB) <- paste0("AB", 2:4)

    result <- summarize_null(
      observed = observed_AB,
      null = null_AB
    )

    result$Analysis <- x

    result$Threshold <- 2:4

    result$p_adjusted <- p.adjust(
      result$p_two_sided,
      method = "BH"
    )

    result
  })
)

rownames(AB_sample_results) <- NULL

print(AB_sample_results)

write.csv(

  AB_sample_results,

  file.path(
    output_dir,
    "Sample_AB_comparison.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Number of recurrent fungal ASVs
# ============================================================

ASV_sample_results <- do.call(

  rbind,

  lapply(names(permutation_sets), function(x) {

    result <- summarize_null(

      observed = observed_ASV_counts[
        paste0("A", 2:4)
      ],

      null = permutation_sets[[x]]$ASV_counts
    )

    result$Analysis <- x

    result$Threshold <- 2:4

    result$p_adjusted <- p.adjust(
      result$p_upper,
      method = "BH"
    )

    result
  })
)

rownames(ASV_sample_results) <- NULL

print(ASV_sample_results)

write.csv(

  ASV_sample_results,

  file.path(
    output_dir,
    "Sample_ASV_recurrence_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Figure 1: Observed versus expected H2'
# ============================================================

approach_labels <- c(

  A = "A: Within-species recurrence, all links",

  B = "B: Recurrent associations only",

  C = "C: Community-wide recurrence, all links"
)

# Prepare plotting data

H2_plot_data <- do.call(

  rbind,

  lapply(c("A", "B", "C"), function(a) {

    network_names <- c(
      "All",
      paste0(a, 2:4)
    )

    d <- H2_sample_results[
      H2_sample_results$Network %in% network_names,
      ,
      drop = FALSE
    ]

    d$Threshold <- match(
      d$Network,
      network_names
    )

    d$Approach <- unname(
      approach_labels[a]
    )

    d
  })
)

H2_sample_plot <- ggplot(

  H2_plot_data,

  aes(x = Threshold)

) +

  geom_ribbon(

    aes(
      ymin = Null_lower,
      ymax = Null_upper
    ),

    fill = "grey75",
    alpha = 0.6
  ) +

  geom_line(

    aes(y = Null_mean),

    color = "grey40",
    linetype = "dashed",
    linewidth = 0.9
  ) +

  geom_line(

    aes(y = Observed),

    color = "#0072B2",
    linewidth = 1
  ) +

  geom_point(

    aes(y = Observed),

    color = "#0072B2",
    size = 2.5
  ) +

  facet_grid(
    Analysis ~ Approach
  ) +

  scale_x_continuous(
    breaks = 1:4,
    labels = c("All", "2", "3", "4")
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Network specialization (H2')"
  ) +

  theme_classic(base_size = 12) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9)
  )

print(H2_sample_plot)

ggsave(

  file.path(
    output_dir,
    "Sample_H2_observed_vs_null.pdf"
  ),

  plot = H2_sample_plot,

  width = 12,
  height = 7
)

# ============================================================
# Figure 2: Paired recurrence effects
# ============================================================

delta_plot_data <- Delta_sample_results

delta_plot_data$Approach <- factor(

  delta_plot_data$Approach,

  levels = c("A", "B", "C"),

  labels = unname(approach_labels)
)

Delta_sample_plot <- ggplot(

  delta_plot_data,

  aes(x = Threshold)

) +

  geom_hline(
    yintercept = 0,
    color = "grey50",
    linetype = "dotted"
  ) +

  geom_ribbon(

    aes(
      ymin = Null_lower,
      ymax = Null_upper
    ),

    fill = "grey75",
    alpha = 0.6
  ) +

  geom_line(

    aes(y = Null_mean),

    color = "grey40",
    linetype = "dashed",
    linewidth = 0.9
  ) +

  geom_line(

    aes(y = Observed),

    color = "#0072B2",
    linewidth = 1
  ) +

  geom_point(

    aes(y = Observed),

    color = "#0072B2",
    size = 2.5
  ) +

  facet_grid(
    Analysis ~ Approach
  ) +

  scale_x_continuous(
    breaks = 2:4
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Change in network specialization (Delta H2')"
  ) +

  theme_classic(base_size = 12) +

  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 9)
  )

print(Delta_sample_plot)

ggsave(

  file.path(
    output_dir,
    "Sample_recurrence_effects.pdf"
  ),

  plot = Delta_sample_plot,

  width = 12,
  height = 7
)

writeLines(

  capture.output(sessionInfo()),

  file.path(output_dir, "sessionInfo.txt")
)
