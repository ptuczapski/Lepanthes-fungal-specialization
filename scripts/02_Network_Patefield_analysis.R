# ============================================================
# 02. Network specialization: Patefield null models
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(bipartite)
library(ggplot2)

set.seed(123)

# Set working directory
# Run from the repository root (see README.md).
# Number of randomizations

B <- 999

# Create output directory specific to the number of randomizations
output_dir <- file.path("Results", paste0("Patefield_", B))

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Import the reconstructed complete interaction matrix

orchidotuquant <- read.table(
  file = "Results/orchidotuquant_reconstructed.txt",
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  comment.char = ""
)

orchidotuquant <- as.matrix(orchidotuquant)

# Define consistent orchid species order

species_names <- c(
  "Lepanthes cribbii",
  "Lepanthes falx-bellica",
  "Lepanthes mentosa",
  "Lepanthes monteverdensis"
)

stopifnot(
  setequal(colnames(orchidotuquant), species_names)
)

orchidotuquant <- orchidotuquant[
  ,
  species_names,
  drop = FALSE
]

# Number of sampled orchid individuals

orchid_sample_sizes <- setNames(
  c(73, 180, 49, 102),
  species_names
)

# Validate complete interaction matrix

stopifnot(
  is.numeric(orchidotuquant),
  !anyNA(orchidotuquant),
  all(is.finite(orchidotuquant)),
  all(orchidotuquant >= 0),
  all(orchidotuquant == round(orchidotuquant)),
  !anyDuplicated(rownames(orchidotuquant)),
  nrow(orchidotuquant) == 6543,
  ncol(orchidotuquant) == 4,
  sum(orchidotuquant) == 11416,
  all(rowSums(orchidotuquant) > 0),
  all(colSums(orchidotuquant) > 0)
)

# Inspect the complete network

dim(orchidotuquant)

colSums(orchidotuquant)

sum(orchidotuquant)

head(orchidotuquant)

# ============================================================
# Recurrence-filtering functions
# ============================================================

# Approach A:
# Retain fungi recurrent within at least one orchid species.
# Preserve all recorded interactions of retained fungi.

filter_A <- function(web, threshold) {

  keep <- rowSums(web >= threshold) > 0

  web[keep, , drop = FALSE]
}


# Approach B:
# Remove individual orchid-fungus links below the threshold.
# This reproduces the original analysis.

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
# Retain fungi based on recurrence across the entire
# orchid community.
# Preserve all recorded interactions of retained fungi.

filter_C <- function(web, threshold) {

  web[
    rowSums(web) >= threshold,
    ,
    drop = FALSE
  ]
}

# ============================================================
# Generate all interaction networks
# ============================================================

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

# Generate empirical interaction networks

webs <- make_webs(orchidotuquant)

# Inspect dimensions

lapply(webs, dim)

# Inspect number of interaction records

sapply(webs, sum)

# ============================================================
# Function for calculating H2'
# ============================================================

calculate_H2 <- function(web) {

  web <- as.matrix(web)

  # Remove empty fungal rows

  web <- web[
    rowSums(web) > 0,
    ,
    drop = FALSE
  ]

  # Validate network

  stopifnot(
    nrow(web) >= 2,
    ncol(web) == 4,
    all(colSums(web) > 0),
    all(is.finite(web)),
    all(web >= 0),
    all(web == round(web))
  )

  # Calculate quantitative H2'

  H2 <- as.numeric(
    bipartite::H2fun(
      web,
      H2_integer = TRUE
    )[["H2"]]
  )

  stopifnot(is.finite(H2))

  return(H2)
}

# Calculate observed H2' for all networks

observed_H2 <- vapply(
  webs,
  calculate_H2,
  numeric(1)
)

print(observed_H2)

# Calculate change relative to complete network

observed_delta <- observed_H2 - observed_H2["All"]

print(observed_delta)

# Save results

observed_results <- data.frame(

  Network = names(observed_H2),

  Fungal_ASVs = sapply(webs, nrow),

  Occurrence_records = sapply(webs, sum),

  H2_observed = as.numeric(observed_H2),

  Delta_H2 = as.numeric(observed_delta)
)

write.csv(
  observed_results,
  file.path(output_dir, "H2_observed.csv"),
  row.names = FALSE
)

# ============================================================
# Patefield randomization
# ============================================================

randomize_Patefield <- function(web) {

  randomized_web <- stats::r2dtable(

    n = 1,

    r = rowSums(web),

    c = colSums(web)

  )[[1]]

  # Restore fungal and orchid identifiers

  dimnames(randomized_web) <- dimnames(web)

  # Verify that marginal totals are preserved

  stopifnot(
    all(rowSums(randomized_web) == rowSums(web)),
    all(colSums(randomized_web) == colSums(web)),
    sum(randomized_web) == sum(web)
  )

  return(randomized_web)
}

# Generate an example randomized complete network

example_null <- randomize_Patefield(webs$All)

# Compare fungal marginal totals

all(
  rowSums(example_null) ==
    rowSums(webs$All)
)

# Compare orchid marginal totals

all(
  colSums(example_null) ==
    colSums(webs$All)
)

# Compare total number of interactions

sum(example_null)

sum(webs$All)

# Calculate specialization of randomized network

calculate_H2(example_null)

# ============================================================
# Exploratory independent-network Patefield null models
# Retained for provenance; these are NOT the manuscript null comparisons.
# The manuscript uses the paired, randomize-first analysis below.
# ============================================================

primary_networks <- c(
  "All",
  "C2",
  "C3",
  "C4"
)

# Set to TRUE if you also want independent
# null models for Approaches A and B

include_all_approaches <- FALSE

if (include_all_approaches) {

  test_networks <- names(webs)

} else {

  test_networks <- primary_networks
}

print(test_networks)

# ============================================================
# Randomize the exploratory empirical networks independently
# ============================================================

set.seed(124)

# Store randomized H2' values

null_H2_individual <- matrix(

  NA_real_,

  nrow = B,

  ncol = length(test_networks),

  dimnames = list(
    NULL,
    test_networks
  )
)

# Diagnostic: count randomized matrices with occurrence
# frequencies exceeding sampled orchid numbers

capacity_violations <- matrix(

  FALSE,

  nrow = B,

  ncol = length(test_networks),

  dimnames = list(
    NULL,
    test_networks
  )
)

# Progress bar

pb <- txtProgressBar(

  min = 0,

  max = B * length(test_networks),

  style = 3
)

counter <- 0

# Iterate through networks

for (network_name in test_networks) {

  web <- webs[[network_name]]

  # Generate randomized networks

  for (b in seq_len(B)) {

    randomized_web <- randomize_Patefield(web)

    null_H2_individual[b, network_name] <-
      calculate_H2(randomized_web)

    # Check biological upper bounds on occurrence counts

    capacity_violations[b, network_name] <-
      any(
        sweep(
          randomized_web,
          2,
          orchid_sample_sizes[colnames(randomized_web)],
          FUN = ">"
        )
      )

    counter <- counter + 1

    setTxtProgressBar(pb, counter)
  }
}

close(pb)


# Validate randomized H2' values

stopifnot(all(is.finite(null_H2_individual)))

head(null_H2_individual)

# Save raw null distributions

write.csv(

  null_H2_individual,

  file.path(
    output_dir,
    "H2_Patefield_individual_null.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Summarize Patefield null models
# ============================================================

H2_individual_results <- data.frame(

  Network = test_networks,

  Fungal_ASVs = sapply(
    webs[test_networks],
    nrow
  ),

  Occurrence_records = sapply(
    webs[test_networks],
    sum
  ),

  H2_observed = as.numeric(
    observed_H2[test_networks]
  ),

  H2_null_mean = colMeans(
    null_H2_individual
  ),

  H2_null_SD = apply(
    null_H2_individual,
    2,
    sd
  ),

  H2_null_lower = apply(
    null_H2_individual,
    2,
    quantile,
    probs = 0.025
  ),

  H2_null_upper = apply(
    null_H2_individual,
    2,
    quantile,
    probs = 0.975
  )
)

# Excess specialization above the null expectation

H2_individual_results$H2_excess <-

  H2_individual_results$H2_observed -

  H2_individual_results$H2_null_mean

# Standardized effect size

H2_individual_results$SES_H2 <- ifelse(

  H2_individual_results$H2_null_SD > 0,

  H2_individual_results$H2_excess /
    H2_individual_results$H2_null_SD,

  NA_real_
)

# ============================================================
# Empirical upper-tail p-values
# ============================================================

H2_individual_results$p_value <- sapply(

  test_networks,

  function(network_name) {

    (
      1 + sum(

        null_H2_individual[, network_name] >=

          observed_H2[network_name]

      )
    ) / (B + 1)
  }
)

# Multiple-testing correction

H2_individual_results$p_adjusted <- p.adjust(

  H2_individual_results$p_value,

  method = "BH"
)

# Proportion of independently randomized null matrices violating biological
# upper bounds on fungal occurrence frequencies

H2_individual_results$Capacity_violation_fraction <-
  colMeans(capacity_violations)

# Inspect results

print(H2_individual_results)

# Save results

write.csv(

  H2_individual_results,

  file.path(
    output_dir,
    "H2_Patefield_individual_results.csv"
  ),

  row.names = FALSE
)
#######################################################################

# ============================================================
# Patefield randomization BEFORE recurrence filtering
# ============================================================

set.seed(125)

# All networks will be evaluated

paired_networks <- names(webs)

# Store H2' values

null_H2_paired <- matrix(

  NA_real_,

  nrow = B,

  ncol = length(paired_networks),

  dimnames = list(
    NULL,
    paired_networks
  )
)

# Store number of fungal ASVs retained

null_ASV_counts <- matrix(

  NA_integer_,

  nrow = B,

  ncol = length(paired_networks),

  dimnames = list(
    NULL,
    paired_networks
  )
)

# Progress bar

pb <- txtProgressBar(

  min = 0,

  max = B,

  style = 3
)

# Generate randomized complete networks

paired_capacity_violations <- logical(B)

for (b in seq_len(B)) {

  # Randomize the complete empirical interaction matrix

  randomized_complete <-
    randomize_Patefield(webs$All)

  # Diagnostic only: the fixed-marginal algorithm does not enforce capacity.
  paired_capacity_violations[b] <- any(sweep(
    randomized_complete, 2,
    orchid_sample_sizes[colnames(randomized_complete)], FUN = ">"
  ))

  # Apply all three recurrence-filtering approaches

  randomized_webs <-
    make_webs(randomized_complete)

  # Calculate H2' for each randomized network

  null_H2_paired[b, ] <- vapply(

    randomized_webs,

    calculate_H2,

    numeric(1)
  )

  # Record number of retained fungal ASVs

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
  all(is.finite(null_H2_paired)),
  all(is.finite(null_ASV_counts))
)

# Inspect randomized results

head(null_H2_paired)

head(null_ASV_counts)

# Save raw null distributions

write.csv(

  null_H2_paired,

  file.path(
    output_dir,
    "H2_Patefield_paired_null.csv"
  ),

  row.names = FALSE
)

write.csv(

  null_ASV_counts,

  file.path(
    output_dir,
    "Patefield_paired_ASV_counts.csv"
  ),

  row.names = FALSE
)

# Verify that community-wide recurrence filtering
# retains the same number of ASVs across randomizations

for (network_name in c("C2", "C3", "C4")) {

  stopifnot(

    all(

      null_ASV_counts[, network_name] ==

        nrow(webs[[network_name]])

    )
  )
}

# Capacity check for the manuscript's paired complete-network randomizations.
# Report violations without rejecting or modifying any randomized matrix.
write.csv(data.frame(Randomizations = B,
                     Violations = sum(paired_capacity_violations),
                     Fraction = mean(paired_capacity_violations)),
          file.path(output_dir, "Patefield_paired_capacity_summary.csv"),
          row.names = FALSE)

# ============================================================
# Absolute H2' from the paired (randomize-first) null models
# ============================================================
# Manuscript Figure 2 and Table S2 use these ten-network comparisons,
# not the earlier independently randomized network summaries.
# This export summarizes existing null values; no new randomizations.

H2_paired_results <- data.frame(
  Network = paired_networks,
  Fungal_ASVs = sapply(webs[paired_networks], nrow),
  Occurrence_records = sapply(webs[paired_networks], sum),
  H2_observed = as.numeric(observed_H2[paired_networks]),
  H2_null_mean = colMeans(null_H2_paired[, paired_networks, drop = FALSE]),
  H2_null_SD = apply(null_H2_paired[, paired_networks, drop = FALSE], 2, sd),
  H2_null_lower = apply(null_H2_paired[, paired_networks, drop = FALSE], 2,
                        quantile, probs = 0.025),
  H2_null_upper = apply(null_H2_paired[, paired_networks, drop = FALSE], 2,
                        quantile, probs = 0.975)
)
H2_paired_results$H2_excess <-
  H2_paired_results$H2_observed - H2_paired_results$H2_null_mean
H2_paired_results$SES_H2 <- ifelse(
  H2_paired_results$H2_null_SD > 0,
  H2_paired_results$H2_excess / H2_paired_results$H2_null_SD,
  NA_real_
)
H2_paired_results$p_value <- vapply(paired_networks, function(nm) {
  (1 + sum(null_H2_paired[, nm] >= observed_H2[[nm]])) / (B + 1)
}, numeric(1))
H2_paired_results$p_adjusted <- p.adjust(
  H2_paired_results$p_value, method = "BH"
)
write.csv(H2_paired_results,
          file.path(output_dir, "H2_Patefield_paired_results.csv"),
          row.names = FALSE)

# ============================================================
# Calculate changes in H2' within each randomization
# ============================================================

null_delta <- sweep(

  null_H2_paired,

  MARGIN = 1,

  STATS = null_H2_paired[, "All"],

  FUN = "-"
)

# Exclude the complete network because Delta H2' is zero

filtered_names <- setdiff(

  colnames(null_delta),

  "All"
)

null_delta <- null_delta[

  ,

  filtered_names,

  drop = FALSE
]

# Observed changes in specialization

observed_delta_filtered <-
  observed_delta[filtered_names]

print(observed_delta_filtered)

head(null_delta)

# Save paired null distributions

write.csv(

  null_delta,

  file.path(
    output_dir,
    "H2_Patefield_recurrence_null.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Summarize observed and null changes in specialization
# ============================================================

H2_recurrence_results <- data.frame(

  Network = filtered_names,

  Approach = substr(filtered_names, 1, 1),

  Threshold = as.integer(
    substr(filtered_names, 2, 2)
  ),

  Fungal_ASVs = sapply(
    webs[filtered_names],
    nrow
  ),

  Null_ASV_mean = colMeans(
    null_ASV_counts[, filtered_names, drop = FALSE]
  ),

  H2_observed = as.numeric(
    observed_H2[filtered_names]
  ),

  Delta_observed = as.numeric(
    observed_delta_filtered
  ),

  Delta_null_mean = colMeans(
    null_delta
  ),

  Delta_null_SD = apply(
    null_delta,
    2,
    sd
  ),

  Delta_null_lower = apply(
    null_delta,
    2,
    quantile,
    probs = 0.025
  ),

  Delta_null_upper = apply(
    null_delta,
    2,
    quantile,
    probs = 0.975
  )
)

# Difference between observed change and expected change

H2_recurrence_results$Delta_excess <-

  H2_recurrence_results$Delta_observed -

  H2_recurrence_results$Delta_null_mean

# Standardized effect size of change

H2_recurrence_results$SES_delta <- ifelse(

  H2_recurrence_results$Delta_null_SD > 0,

  H2_recurrence_results$Delta_excess /
    H2_recurrence_results$Delta_null_SD,

  NA_real_
)

# ============================================================
# Empirical p-values for recurrence effects
# ============================================================

# Upper-tail p-value:
# Is the observed change greater than expected?

H2_recurrence_results$p_upper <- sapply(

  filtered_names,

  function(network_name) {

    (
      1 + sum(

        null_delta[, network_name] >=

          observed_delta_filtered[network_name]

      )
    ) / (B + 1)
  }
)

# Lower-tail p-value:
# Is the observed change smaller than expected?

H2_recurrence_results$p_lower <- sapply(

  filtered_names,

  function(network_name) {

    (
      1 + sum(

        null_delta[, network_name] <=

          observed_delta_filtered[network_name]

      )
    ) / (B + 1)
  }
)

# Two-sided empirical p-value

H2_recurrence_results$p_two_sided <- pmin(

  1,

  2 * pmin(

    H2_recurrence_results$p_upper,

    H2_recurrence_results$p_lower
  )
)

# Multiple-testing correction separately
# within each filtering approach

H2_recurrence_results$p_adjusted <- ave(

  H2_recurrence_results$p_two_sided,

  H2_recurrence_results$Approach,

  FUN = function(p) {

    p.adjust(p, method = "BH")
  }
)

# Inspect results

print(H2_recurrence_results)

# Save results

write.csv(

  H2_recurrence_results,

  file.path(
    output_dir,
    "H2_Patefield_recurrence_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Figure 1: Observed H2' (Approach C) versus individual-network null models
# ============================================================

plot_data <- H2_individual_results[

  match(
    primary_networks,
    H2_individual_results$Network
  ),

  ,
  drop = FALSE
]

plot_data$Threshold <- 1:4

H2_null_plot <- ggplot(

  plot_data,

  aes(x = Threshold)

) +

  geom_ribbon(

    aes(
      ymin = H2_null_lower,
      ymax = H2_null_upper
    ),

    fill = "grey75",

    alpha = 0.6
  ) +

  geom_line(

    aes(
      y = H2_null_mean,
      color = "Null expectation"
    ),

    linetype = "dashed",

    linewidth = 1
  ) +

  geom_line(

    aes(
      y = H2_observed,
      color = "Observed"
    ),

    linewidth = 1
  ) +

  geom_point(

    aes(
      y = H2_observed,
      color = "Observed"
    ),

    size = 3
  ) +

  scale_color_manual(

    values = c(
      "Observed" = "#0072B2",
      "Null expectation" = "grey40"
    )
  ) +

  scale_x_continuous(

    breaks = 1:4,

    labels = c(
      "All ASVs",
      "2",
      "3",
      "4"
    )
  ) +

  labs(

    x = "Minimum community-wide recurrence",

    y = "Network specialization (H2')",

    color = NULL
  ) +

  coord_cartesian(ylim = c(0, 1)) +

  theme_classic(base_size = 13) +

  theme(
    legend.position = "bottom"
  )

print(H2_null_plot)

ggsave(

  filename = file.path(
    output_dir,
    "H2_Patefield_observed_vs_null.pdf"
  ),

  plot = H2_null_plot,

  width = 7,

  height = 5
)

# ============================================================
# Figure 2: Excess specialization
# ============================================================

H2_excess_plot <- ggplot(

  plot_data,

  aes(
    x = Threshold,
    y = H2_excess
  )

) +

  geom_hline(

    yintercept = 0,

    linetype = "dashed",

    color = "grey50"
  ) +

  geom_line(

    linewidth = 1,

    color = "#0072B2"
  ) +

  geom_point(

    size = 3,

    color = "#0072B2"
  ) +

  scale_x_continuous(

    breaks = 1:4,

    labels = c(
      "All ASVs",
      "2",
      "3",
      "4"
    )
  ) +

  labs(

    x = "Minimum community-wide recurrence",

    y = "Excess specialization (observed - null H2')"
  ) +

  theme_classic(base_size = 13)

print(H2_excess_plot)

ggsave(

  filename = file.path(
    output_dir,
    "H2_Patefield_excess_specialization.pdf"
  ),

  plot = H2_excess_plot,

  width = 7,

  height = 5
)

# ============================================================
# Figure 3: Paired recurrence effects
# ============================================================

delta_plot_data <- H2_recurrence_results

# Provide descriptive approach names

delta_plot_data$Approach <- factor(

  delta_plot_data$Approach,

  levels = c("A", "B", "C"),

  labels = c(

    "A: Within-species recurrence\nAll links retained",

    "B: Within-species recurrence\nLow-frequency links removed",

    "C: Community-wide recurrence\nAll links retained"
  )
)

H2_delta_plot <- ggplot(

  delta_plot_data,

  aes(x = Threshold)

) +

  geom_hline(

    yintercept = 0,

    linetype = "dotted",

    color = "grey50"
  ) +

  geom_ribbon(

    aes(
      ymin = Delta_null_lower,
      ymax = Delta_null_upper
    ),

    fill = "grey75",

    alpha = 0.6
  ) +

  geom_line(

    aes(
      y = Delta_null_mean,
      color = "Null expectation"
    ),

    linewidth = 1,

    linetype = "dashed"
  ) +

  geom_line(

    aes(
      y = Delta_observed,
      color = "Observed"
    ),

    linewidth = 1
  ) +

  geom_point(

    aes(
      y = Delta_observed,
      color = "Observed"
    ),

    size = 3
  ) +

  facet_wrap(

    ~ Approach,

    nrow = 1
  ) +

  scale_color_manual(

    values = c(
      "Observed" = "#0072B2",
      "Null expectation" = "grey40"
    )
  ) +

  scale_x_continuous(
    breaks = 2:4
  ) +

  labs(

    x = "Minimum recurrence threshold",

    y = "Change in network specialization (Delta H2')",

    color = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(

    legend.position = "bottom",

    strip.background = element_blank(),

    strip.text = element_text(size = 10)
  )

print(H2_delta_plot)

ggsave(

  filename = file.path(
    output_dir,
    "H2_Patefield_recurrence_effect.pdf"
  ),

  plot = H2_delta_plot,

  width = 12,

  height = 5
)

# ============================================================
# Save reproducibility information
# ============================================================

writeLines(

  capture.output(sessionInfo()),

  file.path(
    output_dir,
    "sessionInfo.txt"
  )
)

# Save analytical objects

saveRDS(

  list(

    B = B,

    observed_H2 = observed_H2,

    observed_delta = observed_delta,

    null_H2_individual = null_H2_individual,

    null_H2_paired = null_H2_paired,

    null_delta = null_delta,

    null_ASV_counts = null_ASV_counts,

    capacity_violations = capacity_violations,

    H2_individual_results = H2_individual_results,
    H2_paired_results = H2_paired_results,

    H2_recurrence_results = H2_recurrence_results
  ),

  file.path(
    output_dir,
    "Patefield_analysis_objects.rds"
  )
)

# ============================================================
# Compare Approaches A and B directly
# ============================================================

B <- nrow(null_H2_paired)

AB_results <- do.call(
  rbind,

  lapply(2:4, function(k) {

    name_A <- paste0("A", k)
    name_B <- paste0("B", k)

    # Observed difference
    observed_difference <-
      observed_H2[[name_B]] -
      observed_H2[[name_A]]

    # Paired randomized differences
    null_difference <-
      null_H2_paired[, name_B] -
      null_H2_paired[, name_A]

    # Empirical p-values
    p_upper <- (
      1 + sum(null_difference >= observed_difference)
    ) / (B + 1)

    p_lower <- (
      1 + sum(null_difference <= observed_difference)
    ) / (B + 1)

    data.frame(
      Threshold = k,

      Difference_observed = observed_difference,

      Difference_null_mean = mean(null_difference),

      Difference_null_SD = sd(null_difference),

      Difference_null_lower =
        quantile(null_difference, 0.025),

      Difference_null_upper =
        quantile(null_difference, 0.975),

      Difference_excess =
        observed_difference - mean(null_difference),

      p_upper = p_upper,

      p_lower = p_lower,

      p_two_sided = min(
        1, 2 * min(p_upper, p_lower)
      )
    )
  })
)

AB_results$p_adjusted <- p.adjust(
  AB_results$p_two_sided,
  method = "BH"
)

print(AB_results)

write.csv(
  AB_results,
  file.path(output_dir, "H2_Approach_AB_comparison.csv"),
  row.names = FALSE
)

# ============================================================
# Test whether more ASVs exhibit within-species recurrence than expected
# ============================================================

null_ASV_counts <- as.matrix(
  read.csv(
    file.path(
      output_dir,
      "Patefield_paired_ASV_counts.csv"
    ),
    check.names = FALSE
  )
)

stopifnot(
  nrow(null_ASV_counts) == B,
  all(is.finite(null_ASV_counts))
)

ASV_recurrence_results <- do.call(
  rbind,

  lapply(2:4, function(k) {

    network_name <- paste0("A", k)

    observed_count <- nrow(webs[[network_name]])

    null_counts <- null_ASV_counts[, network_name]

    data.frame(
      Threshold = k,

      ASVs_observed = observed_count,

      ASVs_null_mean = mean(null_counts),

      ASVs_null_SD = sd(null_counts),

      ASVs_null_lower = quantile(null_counts, 0.025),

      ASVs_null_upper = quantile(null_counts, 0.975),

      ASVs_excess = observed_count - mean(null_counts),

      p_value = (
        1 + sum(null_counts >= observed_count)
      ) / (B + 1)
    )
  })
)

ASV_recurrence_results$p_adjusted <- p.adjust(
  ASV_recurrence_results$p_value,
  method = "BH"
)

print(ASV_recurrence_results)

write.csv(
  ASV_recurrence_results,
  file.path(output_dir, "ASV_recurrence_results.csv"),
  row.names = FALSE
)
