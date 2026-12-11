# ============================================================
# 04. Sampling-effort standardization
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(bipartite)
library(ggplot2)

# Run from the repository root (see README.md).
# Number of subsampling replicates

R <- 200

output_dir <- file.path(
  "Results",
  paste0("Sampling_standardization_", R)
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Confirm that required objects are available

stopifnot(
  exists("otu_pa"),
  exists("orchid_labels"),
  exists("metadata"),
  exists("species_names"),
  is.function(make_web),
  is.function(make_webs),
  is.function(calculate_H2)
)

# Validate input data

stopifnot(
  nrow(otu_pa) == 404,
  ncol(otu_pa) == 6543,
  sum(otu_pa) == 11416,
  identical(rownames(otu_pa), rownames(metadata)),
  identical(
    orchid_labels,
    as.character(metadata$orchid.sp.)
  ),
  !anyNA(orchid_labels),
  setequal(unique(orchid_labels), species_names)
)

# Number of individuals per species

sample_sizes <- table(
  factor(
    orchid_labels,
    levels = species_names
  )
)

print(sample_sizes)

# Minimum sample size

n_standardized <- min(sample_sizes)

print(n_standardized)

# Total number of individuals per replicate

n_standardized * length(species_names)

# ============================================================
# Generate equal-sized samples for each orchid species
# ============================================================

# Identify individual samples belonging to each species

species_indices <- split(
  seq_along(orchid_labels),
  factor(
    orchid_labels,
    levels = species_names
  )
)

# Generate subsampling indices. This is random subsampling.

set.seed(128)

subsample_indices <- replicate(

  R,

  unlist(

    lapply(species_indices, function(idx) {

      sample(
        idx,
        size = n_standardized,
        replace = FALSE
      )
    }),

    use.names = FALSE
  ),

  simplify = FALSE
)

# Inspect first replicate

head(subsample_indices[[1]])

length(subsample_indices[[1]])

table(
  orchid_labels[subsample_indices[[1]]]
)

# Validate all replicates

stopifnot(

  all(
    vapply(
      subsample_indices,
      function(idx) {

        length(idx) == 196 &&
          !anyDuplicated(idx) &&
          all(
            table(
              factor(
                orchid_labels[idx],
                levels = species_names
              )
            ) == n_standardized
          )
      },
      logical(1)
    )
  )
)

# Save selected sample indices for reproducibility

saveRDS(
  subsample_indices,
  file.path(output_dir, "Subsample_indices.rds")
)

# ============================================================
# Calculate network metrics
# ============================================================

calculate_network_metrics <- function(network_list) {

  results <- do.call(

    rbind,

    lapply(names(network_list), function(network_name) {

      web <- network_list[[network_name]]

      # Number of orchid species associated with each ASV

      host_counts <- rowSums(web > 0)

      data.frame(

        Network = network_name,

        H2 = calculate_H2(web),

        Fungal_ASVs = nrow(web),

        Occurrence_records = sum(web),

        Unique_links = sum(web > 0),

        Shared_ASVs = sum(host_counts > 1),

        Exclusive_ASVs = sum(host_counts == 1),

        Percent_shared_ASVs =
          100 * mean(host_counts > 1)
      )
    })
  )

  # Change in specialization relative to complete network

  results$Delta_H2 <-

    results$H2 -
    results$H2[results$Network == "All"]

  rownames(results) <- NULL

  return(results)
}

# ============================================================
# Reference results from all 404 individuals
# ============================================================

full_web <- make_web(
  labels = orchid_labels,
  pa = otu_pa
)

full_webs <- make_webs(full_web)

set.seed(129)

full_network_metrics <- calculate_network_metrics(
  full_webs
)

print(full_network_metrics)

write.csv(

  full_network_metrics,

  file.path(
    output_dir,
    "Full_network_metrics.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Calculate metrics for standardized networks
# ============================================================

set.seed(130)

standardized_results_list <- vector(
  "list",
  length = R
)

pb <- txtProgressBar(
  min = 0,
  max = R,
  style = 3
)

for (r in seq_len(R)) {

  # Extract selected sample indices

  idx <- subsample_indices[[r]]

  # Subset original individual-level PA matrix

  pa_standardized <- otu_pa[
    idx,
    ,
    drop = FALSE
  ]

  # Extract corresponding orchid species labels

  labels_standardized <- orchid_labels[idx]

  # Reconstruct quantitative interaction matrix
  # ASVs absent from all retained individuals are removed
  # automatically by make_web()

  standardized_web <- make_web(

    labels = labels_standardized,

    pa = pa_standardized
  )

  # Apply recurrence filters

  standardized_webs <- make_webs(
    standardized_web
  )

  # Calculate all network metrics

  metrics <- calculate_network_metrics(
    standardized_webs
  )

  metrics$Replicate <- r

  standardized_results_list[[r]] <- metrics

  setTxtProgressBar(pb, r)
}

close(pb)

# Combine all subsampling replicates

standardized_results <- do.call(
  rbind,
  standardized_results_list
)

rownames(standardized_results) <- NULL

# Validate results

stopifnot(
  nrow(standardized_results) == R * 10,
  all(is.finite(standardized_results$H2)),
  all(is.finite(standardized_results$Delta_H2)),
  all(is.finite(standardized_results$Percent_shared_ASVs))
)

head(standardized_results)

# Save raw results

write.csv(

  standardized_results,

  file.path(
    output_dir,
    "Sampling_standardized_raw_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Summarize network metrics across replicates
# ============================================================

metrics_to_summarize <- c(

  "H2",

  "Delta_H2",

  "Fungal_ASVs",

  "Occurrence_records",

  "Unique_links",

  "Shared_ASVs",

  "Exclusive_ASVs",

  "Percent_shared_ASVs"
)

standardization_summary <- do.call(

  rbind,

  lapply(names(full_webs), function(network_name) {

    d <- standardized_results[
      standardized_results$Network == network_name,
      ,
      drop = FALSE
    ]

    full_d <- full_network_metrics[
      full_network_metrics$Network == network_name,
      ,
      drop = FALSE
    ]

    do.call(

      rbind,

      lapply(metrics_to_summarize, function(metric) {

        values <- d[[metric]]

        data.frame(

          Network = network_name,

          Metric = metric,

          Original = full_d[[metric]],

          Standardized_mean = mean(values),

          Standardized_median = median(values),

          Standardized_SD = sd(values),

          Standardized_lower = unname(
            quantile(values, 0.025)
          ),

          Standardized_upper = unname(
            quantile(values, 0.975)
          ),

          Standardized_min = min(values),

          Standardized_max = max(values)
        )
      })
    )
  })
)

rownames(standardization_summary) <- NULL

print(standardization_summary)

write.csv(

  standardization_summary,

  file.path(
    output_dir,
    "Sampling_standardization_summary.csv"
  ),

  row.names = FALSE
)

# Network specialization

subset(
  standardization_summary,
  Metric == "H2"
)

# Changes in network specialization

subset(
  standardization_summary,
  Metric == "Delta_H2"
)

# Percentage of shared ASVs

subset(
  standardization_summary,
  Metric == "Percent_shared_ASVs"
)

# ============================================================
# Consistency of recurrence effects
# ============================================================

filtered_networks <- setdiff(
  names(full_webs),
  "All"
)

recurrence_consistency <- do.call(

  rbind,

  lapply(filtered_networks, function(network_name) {

    d <- standardized_results[
      standardized_results$Network == network_name,
      ,
      drop = FALSE
    ]

    original_delta <- full_network_metrics$Delta_H2[
      full_network_metrics$Network == network_name
    ]

    data.frame(

      Network = network_name,

      Original_Delta_H2 = original_delta,

      Mean_standardized_Delta_H2 =
        mean(d$Delta_H2),

      Percent_positive =
        100 * mean(d$Delta_H2 > 0),

      Percent_negative =
        100 * mean(d$Delta_H2 < 0),

      Percent_same_direction =
        100 * mean(
          sign(d$Delta_H2) == sign(original_delta)
        )
    )
  })
)

print(recurrence_consistency)

write.csv(

  recurrence_consistency,

  file.path(
    output_dir,
    "Sampling_recurrence_consistency.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Prepare visualization
# ============================================================

plot_metrics <- c(

  "H2",

  "Delta_H2",

  "Percent_shared_ASVs"
)

plot_data <- standardization_summary[
  standardization_summary$Metric %in% plot_metrics,
  ,
  drop = FALSE
]

# Separate the three approaches

plot_data <- do.call(

  rbind,

  lapply(c("A", "B", "C"), function(a) {

    network_names <- c(
      "All",
      paste0(a, 2:4)
    )

    d <- plot_data[
      plot_data$Network %in% network_names,
      ,
      drop = FALSE
    ]

    d$Approach <- a

    d$Threshold <- match(
      d$Network,
      network_names
    )

    d
  })
)

# Standardize panel labels

plot_data$Metric <- factor(

  plot_data$Metric,

  levels = plot_metrics,

  labels = c(
    "Network specialization (H2')",
    "Change in H2'",
    "Shared ASVs (%)"
  )
)

# Plot

standardization_plot <- ggplot(

  plot_data,

  aes(
    x = Threshold,
    color = Approach,
    fill = Approach,
    group = Approach
  )

) +

  geom_ribbon(

    aes(
      ymin = Standardized_lower,
      ymax = Standardized_upper
    ),

    alpha = 0.12,
    color = NA
  ) +

  geom_line(

    aes(y = Standardized_mean),

    linewidth = 1
  ) +

  geom_point(

    aes(y = Standardized_mean),

    size = 2.5
  ) +

  geom_line(

    aes(y = Original),

    linetype = "dashed",

    linewidth = 0.8
  ) +

  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 1
  ) +

  scale_x_continuous(

    breaks = 1:4,

    labels = c("All ASVs", "2", "3", "4")
  ) +

  scale_color_manual(

    values = c(
      A = "#009E73",
      B = "#0072B2",
      C = "#D55E00"
    )
  ) +

  scale_fill_manual(

    values = c(
      A = "#009E73",
      B = "#0072B2",
      C = "#D55E00"
    )
  ) +

  labs(

    x = "Minimum recurrence threshold",

    y = NULL,

    color = "Approach",

    fill = "Approach",

    caption = paste(
      "Solid lines: standardized means.",
      "Dashed lines: original networks.",
      "Ribbons: central 95% of subsampling results."
    )
  ) +

  theme_classic(base_size = 12) +

  theme(

    legend.position = "bottom",

    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    )
  )

print(standardization_plot)

ggsave(

  file.path(
    output_dir,
    "Sampling_standardization_comparison.pdf"
  ),

  plot = standardization_plot,

  width = 7,

  height = 10
)

writeLines(

  capture.output(sessionInfo()),

  file.path(
    output_dir,
    "sessionInfo.txt"
  )
)
