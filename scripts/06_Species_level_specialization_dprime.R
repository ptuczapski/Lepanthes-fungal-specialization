# ============================================================
# 06. Species-level specialization: d'
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(bipartite)
library(ggplot2)

# Run from the repository root (see README.md).
output_dir <- file.path(
  "Results",
  "Dprime_analysis"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Validate required objects

stopifnot(
  exists("otu_pa"),
  exists("orchid_labels"),
  exists("species_names"),
  is.function(make_web),
  is.function(make_webs),
  nrow(otu_pa) == 404,
  ncol(otu_pa) == 6543,
  sum(otu_pa) == 11416
)

# Reconstruct complete interaction network

dprime_web <- make_web(
  labels = orchid_labels,
  pa = otu_pa
)

# Generate all ten networks

dprime_webs <- make_webs(
  dprime_web
)

# Calculate orchid sample sizes

orchid_sample_sizes <- table(
  factor(
    orchid_labels,
    levels = species_names
  )
)

print(orchid_sample_sizes)

# Convert to named numeric vector

orchid_sample_sizes <- setNames(
  as.numeric(orchid_sample_sizes),
  species_names
)

print(orchid_sample_sizes)

# Inspect network dimensions

sapply(dprime_webs, dim)

# Number of occurrence records

sapply(dprime_webs, sum)

# Verify complete network

stopifnot(
  nrow(dprime_webs$All) == 6543,
  ncol(dprime_webs$All) == 4,
  sum(dprime_webs$All) == 11416
)

# Verify orchid species identities and order

stopifnot(
  all(
    vapply(
      dprime_webs,
      function(x) {
        identical(
          colnames(x),
          species_names
        )
      },
      logical(1)
    )
  )
)

# ============================================================
# Orchid-level specialization
# ============================================================

# Initialize progress bar

counter <- 0

pb <- txtProgressBar(
  min = 0,
  max = length(dprime_webs),
  style = 3
)

# Calculate orchid-level specialization

orchid_dprime_results <- do.call(

  rbind,

  lapply(names(dprime_webs), function(network_name) {

    web <- dprime_webs[[network_name]]

    # Calculate orchid-level d'

    dprime <- bipartite::dfun(
      t(web),
      abuns = NULL
    )[["dprime"]]

    # Validate species correspondence

    stopifnot(
      identical(
        names(dprime),
        colnames(web)
      )
    )

    # Update progress bar

    counter <<- counter + 1

    setTxtProgressBar(pb, counter)

    # Store results

    data.frame(

      Network = network_name,

      Species = colnames(web),

      Dprime = as.numeric(dprime),

      Sample_size = as.numeric(
        orchid_sample_sizes[colnames(web)]
      ),

      Fungal_ASVs = colSums(web > 0),

      Occurrence_records = colSums(web),

      row.names = NULL
    )
  })
)

# Close progress bar

close(pb)

# Remove row names

rownames(orchid_dprime_results) <- NULL

# Inspect results

print(orchid_dprime_results)

# Validate results

stopifnot(
  nrow(orchid_dprime_results) == 40,
  all(is.finite(orchid_dprime_results$Dprime))
)

# Save results

write.csv(

  orchid_dprime_results,

  file.path(
    output_dir,
    "Orchid_dprime_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Changes in orchid-level specialization
# ============================================================

baseline_orchid_dprime <- subset(
  orchid_dprime_results,
  Network == "All"
)

baseline_values <- setNames(

  baseline_orchid_dprime$Dprime,

  baseline_orchid_dprime$Species
)

orchid_dprime_results$Delta_Dprime <-

  orchid_dprime_results$Dprime -

  baseline_values[
    orchid_dprime_results$Species
  ]

print(orchid_dprime_results)

write.csv(

  orchid_dprime_results,

  file.path(
    output_dir,
    "Orchid_dprime_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Fungal ASV-level specialization
# ============================================================

fungal_dprime_results <- do.call(

  rbind,

  lapply(names(dprime_webs), function(network_name) {

    web <- dprime_webs[[network_name]]

    # Match sample sizes to matrix columns

    abuns <- orchid_sample_sizes[
      colnames(web)
    ]

    stopifnot(
      identical(
        names(abuns),
        colnames(web)
      ),
      all(abuns > 0)
    )

    # Primary: sample-size-based availability

    dprime_sample <- bipartite::dfun(

      web,

      abuns = as.numeric(abuns)

    )[["dprime"]]

    # Sensitivity: marginal interaction totals

    dprime_marginal <- bipartite::dfun(

      web,

      abuns = NULL

    )[["dprime"]]

    # Validate ASV correspondence

    stopifnot(
      identical(
        names(dprime_sample),
        rownames(web)
      ),
      identical(
        names(dprime_marginal),
        rownames(web)
      )
    )

    data.frame(

      Network = network_name,

      ASV = rownames(web),

      Dprime_sample = as.numeric(dprime_sample),

      Dprime_marginal = as.numeric(dprime_marginal),

      Occurrence_records = rowSums(web),

      Orchid_partners = rowSums(web > 0),

      row.names = NULL
    )
  })
)

rownames(fungal_dprime_results) <- NULL

head(fungal_dprime_results)

write.csv(

  fungal_dprime_results,

  file.path(
    output_dir,
    "Fungal_dprime_results.csv"
  ),

  row.names = FALSE
)

# Check ranges

summary(fungal_dprime_results$Dprime_sample)

summary(fungal_dprime_results$Dprime_marginal)

# Identify undefined values

sum(
  !is.finite(fungal_dprime_results$Dprime_sample)
)

sum(
  !is.finite(fungal_dprime_results$Dprime_marginal)
)

# Inspect affected ASVs, if any

subset(
  fungal_dprime_results,
  !is.finite(Dprime_sample) |
    !is.finite(Dprime_marginal)
)

# ============================================================
# Summarize fungal d'
# ============================================================

fungal_dprime_summary <- do.call(

  rbind,

  lapply(names(dprime_webs), function(network_name) {

    d <- subset(
      fungal_dprime_results,
      Network == network_name
    )

    do.call(

      rbind,

      lapply(
        c("Dprime_sample", "Dprime_marginal"),

        function(metric) {

          valid <- is.finite(d[[metric]])

          x <- d[[metric]][valid]

          w <- d$Occurrence_records[valid]

          stopifnot(length(x) > 0)

          data.frame(

            Network = network_name,

            Availability_model = metric,

            Total_ASVs = nrow(d),

            Valid_ASVs = length(x),

            Undefined_ASVs = sum(!valid),

            Mean_Dprime = mean(x),

            Weighted_mean_Dprime = weighted.mean(
              x,
              w
            ),

            Median_Dprime = median(x),

            SD_Dprime = sd(x),

            Lower_quartile = unname(
              quantile(x, 0.25)
            ),

            Upper_quartile = unname(
              quantile(x, 0.75)
            )
          )
        }
      )
    )
  })
)

rownames(fungal_dprime_summary) <- NULL

print(fungal_dprime_summary)

write.csv(

  fungal_dprime_summary,

  file.path(
    output_dir,
    "Fungal_dprime_summary.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Summarize orchid d'
# ============================================================

orchid_dprime_summary <- do.call(

  rbind,

  lapply(names(dprime_webs), function(network_name) {

    d <- subset(
      orchid_dprime_results,
      Network == network_name
    )

    data.frame(

      Network = network_name,

      Mean_Dprime = mean(d$Dprime),

      Occurrence_weighted_mean_Dprime =
        weighted.mean(
          d$Dprime,
          d$Occurrence_records
        ),

      Median_Dprime = median(d$Dprime),

      Minimum_Dprime = min(d$Dprime),

      Maximum_Dprime = max(d$Dprime)
    )
  })
)

rownames(orchid_dprime_summary) <- NULL

print(orchid_dprime_summary)

write.csv(

  orchid_dprime_summary,

  file.path(
    output_dir,
    "Orchid_dprime_summary.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Direct fungal d' comparison: A versus B
# ============================================================

fungal_AB_dprime <- do.call(

  rbind,

  lapply(2:4, function(k) {

    A <- subset(
      fungal_dprime_results,
      Network == paste0("A", k)
    )

    B <- subset(
      fungal_dprime_results,
      Network == paste0("B", k)
    )

    # Confirm identical ASV sets

    stopifnot(
      setequal(A$ASV, B$ASV),
      !anyDuplicated(A$ASV),
      !anyDuplicated(B$ASV)
    )

    idx <- match(A$ASV, B$ASV)

    data.frame(

      Threshold = k,

      ASV = A$ASV,

      Dprime_A = A$Dprime_sample,

      Dprime_B = B$Dprime_sample[idx],

      Delta_Dprime =
        B$Dprime_sample[idx] -
        A$Dprime_sample,

      Partners_A = A$Orchid_partners,

      Partners_B = B$Orchid_partners[idx],

      Occurrences_A = A$Occurrence_records,

      Occurrences_B = B$Occurrence_records[idx]
    )
  })
)

rownames(fungal_AB_dprime) <- NULL

head(fungal_AB_dprime)

write.csv(

  fungal_AB_dprime,

  file.path(
    output_dir,
    "Fungal_AB_dprime_comparison.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Summarize changes in fungal d'
# ============================================================

fungal_AB_summary <- do.call(

  rbind,

  lapply(2:4, function(k) {

    d <- subset(
      fungal_AB_dprime,
      Threshold == k
    )

    valid <- is.finite(d$Delta_Dprime)

    x <- d$Delta_Dprime[valid]

    # Tolerance for numerical rounding

    tol <- 1e-10

    data.frame(

      Threshold = k,

      Total_ASVs = nrow(d),

      Valid_ASVs = length(x),

      Mean_change = mean(x),

      Median_change = median(x),

      Percent_increased =
        100 * mean(x > tol),

      Percent_decreased =
        100 * mean(x < -tol),

      Percent_unchanged =
        100 * mean(abs(x) <= tol)
    )
  })
)

print(fungal_AB_summary)

write.csv(

  fungal_AB_summary,

  file.path(
    output_dir,
    "Fungal_AB_dprime_summary.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Prepare orchid plotting data
# ============================================================

add_approaches <- function(d) {

  do.call(

    rbind,

    lapply(c("A", "B", "C"), function(a) {

      network_names <- c(
        "All",
        paste0(a, 2:4)
      )

      x <- d[
        d$Network %in% network_names,
        ,
        drop = FALSE
      ]

      x$Approach <- a

      x$Threshold <- match(
        x$Network,
        network_names
      )

      x
    })
  )
}

orchid_plot_data <- add_approaches(
  orchid_dprime_results
)

orchid_plot_data$Species <- factor(
  orchid_plot_data$Species,
  levels = species_names
)

approach_colors <- c(
  A = "#009E73",
  B = "#0072B2",
  C = "#D55E00"
)

# Plot orchid-level d'

orchid_dprime_plot <- ggplot(

  orchid_plot_data,

  aes(
    x = Threshold,
    y = Dprime,
    color = Approach,
    group = Approach
  )

) +

  geom_line(linewidth = 0.9) +

  geom_point(size = 2.5) +

  facet_wrap(
    ~ Species,
    ncol = 2
  ) +

  scale_color_manual(
    values = approach_colors
  ) +

  scale_x_continuous(
    breaks = 1:4,
    labels = c("All ASVs", "2", "3", "4")
  ) +

  coord_cartesian(
    ylim = c(0, 1)
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Orchid specialization (d')"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "bottom",
    strip.background = element_blank(),
    strip.text = element_text(face = "italic")
  )

print(orchid_dprime_plot)

ggsave(

  file.path(
    output_dir,
    "Orchid_dprime_comparison.pdf"
  ),

  plot = orchid_dprime_plot,

  width = 9,
  height = 7
)

# ============================================================
# Prepare fungal summary plotting data
# ============================================================

fungal_plot_data <- add_approaches(

  subset(
    fungal_dprime_summary,
    Availability_model == "Dprime_sample"
  )
)

# Separate weighted and unweighted means

fungal_plot_long <- rbind(

  data.frame(

    fungal_plot_data,

    Average_type = "Unweighted mean",

    Dprime_value =
      fungal_plot_data$Mean_Dprime
  ),

  data.frame(

    fungal_plot_data,

    Average_type = "Occurrence-weighted mean",

    Dprime_value =
      fungal_plot_data$Weighted_mean_Dprime
  )
)

# Plot

fungal_dprime_plot <- ggplot(

  fungal_plot_long,

  aes(
    x = Threshold,
    y = Dprime_value,
    color = Approach,
    group = Approach
  )

) +

  geom_line(linewidth = 0.9) +

  geom_point(size = 2.5) +

  facet_wrap(
    ~ Average_type,
    ncol = 2
  ) +

  scale_color_manual(
    values = approach_colors
  ) +

  scale_x_continuous(
    breaks = 1:4,
    labels = c("All ASVs", "2", "3", "4")
  ) +

  coord_cartesian(
    ylim = c(0, 1)
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Mean fungal specialization (d')"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "bottom",
    strip.background = element_blank()
  )

print(fungal_dprime_plot)

ggsave(

  file.path(
    output_dir,
    "Fungal_dprime_mean_comparison.pdf"
  ),

  plot = fungal_dprime_plot,

  width = 10,
  height = 5
)

# ============================================================
# Distribution of fungal d'
# ============================================================

fungal_distribution_data <- add_approaches(
  fungal_dprime_results
)

fungal_distribution_data$Threshold <- factor(

  fungal_distribution_data$Threshold,

  levels = 1:4,

  labels = c("All ASVs", "2", "3", "4")
)

fungal_distribution_plot <- ggplot(

  fungal_distribution_data,

  aes(
    x = Threshold,
    y = Dprime_sample,
    fill = Approach
  )

) +

  geom_boxplot(
    width = 0.65,
    outlier.alpha = 0.2,
    na.rm = TRUE
  ) +

  facet_wrap(
    ~ Approach,
    ncol = 3
  ) +

  scale_fill_manual(
    values = approach_colors
  ) +

  coord_cartesian(
    ylim = c(0, 1)
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = "Fungal ASV specialization (d')"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",
    strip.background = element_blank()
  )

print(fungal_distribution_plot)

ggsave(

  file.path(
    output_dir,
    "Fungal_dprime_distributions.pdf"
  ),

  plot = fungal_distribution_plot,

  width = 12,
  height = 5
)

# ============================================================
# Save analytical objects
# ============================================================

saveRDS(

  list(

    Orchid_dprime = orchid_dprime_results,

    Orchid_summary = orchid_dprime_summary,

    Fungal_dprime = fungal_dprime_results,

    Fungal_summary = fungal_dprime_summary,

    Fungal_AB = fungal_AB_dprime,

    Fungal_AB_summary = fungal_AB_summary

  ),

  file.path(
    output_dir,
    "Dprime_analysis_objects.rds"
  )
)

writeLines(

  capture.output(sessionInfo()),

  file.path(
    output_dir,
    "sessionInfo.txt"
  )
)
