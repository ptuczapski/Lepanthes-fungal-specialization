# ============================================================
# 07. Tulasnellaceae network specialization
# ============================================================
# Created by Piotr Tymon Tuczapski
#
library(bipartite)
library(ggplot2)

# Run from the repository root (see README.md).
# 999 randomizations

B <- 999

tul_dir <- file.path(
  "Results",
  paste0("Tulasnellaceae_", B)
)

dir.create(
  tul_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Validate required objects

stopifnot(
  exists("otu_pa"),
  exists("metadata"),
  exists("orchid_labels"),
  exists("species_names"),
  exists("tree_id"),
  is.function(make_web),
  is.function(make_webs),
  is.function(calculate_H2),
  nrow(otu_pa) == 404,
  ncol(otu_pa) == 6543,
  sum(otu_pa) == 11416,
  identical(rownames(otu_pa), rownames(metadata)),
  length(tree_id) == nrow(otu_pa),
  !anyNA(tree_id)
)

# Orchid sample sizes

orchid_sample_sizes <- setNames(

  as.numeric(
    table(
      factor(orchid_labels, levels = species_names)
    )
  ),

  species_names
)

print(orchid_sample_sizes)

# ============================================================
# Import taxonomy assignments
# ============================================================

# Use the original headerless taxonomy table; rename it to taxonomy.tsv
# or set LEPANTHES_TAXONOMY_FILE to its path before running the script.
taxonomy_file <- Sys.getenv("LEPANTHES_TAXONOMY_FILE",
                            unset = file.path("data", "taxonomy.tsv"))
stopifnot(file.exists(taxonomy_file))

taxonomy <- read.table(
  taxonomy_file,
  header = FALSE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  comment.char = "",
  quote = "\"",
  stringsAsFactors = FALSE
)

colnames(taxonomy) <- c(
  "Kingdom",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus",
  "Species"
)

head(taxonomy)
dim(taxonomy)

# ============================================================
# Match taxonomy and ASV identifiers
# ============================================================

ASV_ids <- colnames(otu_pa)

taxonomy_ids <- rownames(taxonomy)

sum(ASV_ids %in% taxonomy_ids)

length(ASV_ids)

head(setdiff(ASV_ids, taxonomy_ids))

stopifnot(
  !anyDuplicated(taxonomy_ids),
  all(ASV_ids %in% taxonomy_ids)
)

taxonomy_aligned <- taxonomy[
  ASV_ids,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(taxonomy_aligned),
    colnames(otu_pa)
  )
)

extract_VCF <- function(x) {

  stopifnot(
    all(grepl("VCF[0-9]+$", x))
  )

  sub(
    "^.*(VCF[0-9]+)$",
    "\\1",
    x
  )
}

network_keys <- extract_VCF(ASV_ids)

taxonomy_keys <- extract_VCF(taxonomy_ids)

stopifnot(
  !anyDuplicated(network_keys),
  !anyDuplicated(taxonomy_keys),
  all(network_keys %in% taxonomy_keys)
)

taxonomy_aligned <- taxonomy[
  match(network_keys, taxonomy_keys),
  ,
  drop = FALSE
]

rownames(taxonomy_aligned) <- ASV_ids

stopifnot(
  identical(
    rownames(taxonomy_aligned),
    colnames(otu_pa)
  )
)

# ============================================================
# Identify Tulasnellaceae
# ============================================================

family_col <- which(
  tolower(colnames(taxonomy_aligned)) == "family"
)

stopifnot(length(family_col) == 1)

family_assignment <- trimws(

  as.character(
    taxonomy_aligned[[family_col]]
  )
)

# Remove conventional taxonomy prefix, if present

family_assignment <- sub(
  "^f__",
  "",
  family_assignment
)

# Inspect family assignments

sort(
  table(family_assignment),
  decreasing = TRUE
)

# Identify Tulasnellaceae

tul_ASVs <- ASV_ids[
  !is.na(family_assignment) &
    family_assignment == "Tulasnellaceae"
]

length(tul_ASVs)

head(tul_ASVs)

stopifnot(
  length(tul_ASVs) >= 2,
  !anyDuplicated(tul_ASVs)
)

# Save retained ASV identifiers

writeLines(
  tul_ASVs,
  file.path(tul_dir, "Tulasnellaceae_ASVs.txt")
)

# ============================================================
# Individual-level Tulasnellaceae matrix
# ============================================================

tul_pa <- otu_pa[
  ,
  tul_ASVs,
  drop = FALSE
]

dim(tul_pa)

sum(tul_pa)

# Validate matrix

stopifnot(
  nrow(tul_pa) == 404,
  ncol(tul_pa) == length(tul_ASVs),
  all(tul_pa %in% c(0, 1)),
  all(colSums(tul_pa) > 0),
  identical(
    rownames(tul_pa),
    rownames(otu_pa)
  )
)

# Number of individuals with and without Tulasnellaceae. Do NOT remove plants with no Tulasnellaceae records

table(
  Tulasnellaceae_present = rowSums(tul_pa) > 0
)

# Percentage of all ASVs assigned to Tulasnellaceae

100 * ncol(tul_pa) / ncol(otu_pa)

# Percentage of all occurrence records

100 * sum(tul_pa) / sum(otu_pa)

# ============================================================
# Species-specific Tulasnellaceae summary
# ============================================================

tul_species_summary <- do.call(

  rbind,

  lapply(species_names, function(sp) {

    idx <- orchid_labels == sp

    x <- tul_pa[idx, , drop = FALSE]

    data.frame(

      Species = sp,

      Individuals = nrow(x),

      Individuals_with_Tulasnellaceae =
        sum(rowSums(x) > 0),

      Prevalence_percent =
        100 * mean(rowSums(x) > 0),

      Fungal_ASVs =
        sum(colSums(x) > 0),

      Occurrence_records = sum(x),

      Mean_ASVs_per_individual =
        mean(rowSums(x))
    )
  })
)

rownames(tul_species_summary) <- NULL

print(tul_species_summary)

write.csv(

  tul_species_summary,

  file.path(
    tul_dir,
    "Tulasnellaceae_species_summary.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Construct Tulasnellaceae interaction networks
# ============================================================

tul_web <- make_web(

  labels = orchid_labels,

  pa = tul_pa
)

tul_webs <- make_webs(tul_web)

# Inspect complete network

dim(tul_web)

colSums(tul_web)

sum(tul_web)

# Validate network

stopifnot(
  nrow(tul_web) == ncol(tul_pa),
  ncol(tul_web) == 4,
  sum(tul_web) == sum(tul_pa)
)

# Inspect network dimensions after filtering

sapply(tul_webs, dim)

sapply(tul_webs, sum)

# Confirm that all networks contain sufficient taxa

stopifnot(

  all(
    vapply(

      tul_webs,

      function(x) {

        nrow(x) >= 2 &&
          ncol(x) == 4 &&
          all(colSums(x) > 0)
      },

      logical(1)
    )
  )
)

# ============================================================
# Observed specialization and network summary
# ============================================================

set.seed(133)

tul_observed_H2 <- vapply(

  tul_webs,

  calculate_H2,

  numeric(1)
)

tul_observed_delta <-

  tul_observed_H2 -
  tul_observed_H2["All"]

tul_observed_ASVs <- vapply(

  tul_webs,

  nrow,

  integer(1)
)

# Network summary

tul_network_summary <- do.call(

  rbind,

  lapply(names(tul_webs), function(network_name) {

    web <- tul_webs[[network_name]]

    host_counts <- rowSums(web > 0)

    data.frame(

      Network = network_name,

      Fungal_ASVs = nrow(web),

      Occurrence_records = sum(web),

      Unique_links = sum(web > 0),

      Shared_ASVs = sum(host_counts > 1),

      Exclusive_ASVs = sum(host_counts == 1),

      Percent_shared_ASVs =
        100 * mean(host_counts > 1),

      H2_observed =
        tul_observed_H2[[network_name]],

      Delta_H2 =
        tul_observed_delta[[network_name]],

      row.names = NULL
    )
  })
)

print(tul_network_summary)

write.csv(

  tul_network_summary,

  file.path(
    tul_dir,
    "Tulasnellaceae_network_summary.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Sample-level permutation functions
# ============================================================

tul_tree_indices <- split(
  seq_along(orchid_labels),
  tree_id
)

# Unrestricted permutation

tul_permute_unrestricted <- function(labels) {

  labels[sample.int(length(labels))]
}

# Phorophyte-restricted permutation

tul_permute_restricted <- function(labels) {

  randomized_labels <- labels

  for (idx in tul_tree_indices) {

    randomized_labels[idx] <-
      labels[idx][sample.int(length(idx))]
  }

  return(randomized_labels)
}

# Standardized species counts

tul_species_counts <- function(labels) {

  as.integer(
    table(
      factor(labels, levels = species_names)
    )
  )
}

# ============================================================
# Tulasnellaceae randomization function
# ============================================================

run_tul_randomizations <- function(model, B, seed) {

  set.seed(seed)

  network_names <- names(tul_webs)

  # Generate randomized matrices or species labels in advance

  randomized_data <- switch(

    model,

    Patefield = stats::r2dtable(
      n = B,
      r = rowSums(tul_web),
      c = colSums(tul_web)
    ),

    Unrestricted = replicate(
      B,
      tul_permute_unrestricted(orchid_labels),
      simplify = FALSE
    ),

    Phorophyte_restricted = replicate(
      B,
      tul_permute_restricted(orchid_labels),
      simplify = FALSE
    ),

    stop("Unknown null model")
  )

  # Initialize storage matrices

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

  capacity_violations <- logical(B)

  message("Running: ", model)

  pb <- txtProgressBar(
    min = 0,
    max = B,
    style = 3
  )

  on.exit(close(pb), add = TRUE)

  for (b in seq_len(B)) {

    if (model == "Patefield") {

      randomized_web <- randomized_data[[b]]

      dimnames(randomized_web) <- dimnames(tul_web)

      # Validate fixed marginal totals

      stopifnot(
        all(rowSums(randomized_web) == rowSums(tul_web)),
        all(colSums(randomized_web) == colSums(tul_web))
      )

    } else {

      randomized_labels <- randomized_data[[b]]

      # Confirm preservation of orchid sample sizes

      stopifnot(
        identical(
          tul_species_counts(randomized_labels),
          tul_species_counts(orchid_labels)
        )
      )

      # Confirm within-tree sample sizes for restricted model

      if (model == "Phorophyte_restricted") {

        stopifnot(
          all(
            table(
              tree_id,
              factor(randomized_labels, levels = species_names)
            ) ==
              table(
                tree_id,
                factor(orchid_labels, levels = species_names)
              )
          )
        )
      }

      # Reconstruct quantitative Tulasnellaceae network

      randomized_web <- make_web(
        labels = randomized_labels,
        pa = tul_pa
      )
    }

    # Confirm preservation of fungal marginal totals

    stopifnot(
      identical(
        rownames(randomized_web),
        rownames(tul_web)
      ),
      all(rowSums(randomized_web) == rowSums(tul_web))
    )

    # Check biological upper bounds

    capacity_violations[b] <- any(

      sweep(
        randomized_web,
        2,
        orchid_sample_sizes[colnames(randomized_web)],
        FUN = ">"
      )
    )

    if (model != "Patefield") {
      stopifnot(!capacity_violations[b])
    }

    # Apply identical recurrence filters

    randomized_webs <- make_webs(randomized_web)

    # Calculate H2' for all ten networks

    null_H2[b, ] <- vapply(

      names(randomized_webs),

      function(nm) {

        tryCatch(

          calculate_H2(randomized_webs[[nm]]),

          error = function(e) {

            stop(
              paste(
                model,
                "iteration", b,
                "network", nm,
                ":", conditionMessage(e)
              )
            )
          }
        )
      },

      numeric(1)
    )

    # Record retained ASV counts

    null_ASV_counts[b, ] <- vapply(
      randomized_webs,
      nrow,
      integer(1)
    )

    setTxtProgressBar(pb, b)
  }

  # Validate results

  stopifnot(
    all(is.finite(null_H2)),
    all(is.finite(null_ASV_counts))
  )

  # Calculate paired recurrence effects

  null_delta <- sweep(
    null_H2,
    1,
    null_H2[, "All"],
    FUN = "-"
  )

  return(

    list(
      Model = model,
      B = B,
      Seed = seed,
      H2_null = null_H2,
      Delta_null = null_delta,
      ASV_counts = null_ASV_counts,
      Capacity_violations = capacity_violations
    )
  )
}

# ============================================================
# Paired Patefield randomizations
# ============================================================

tul_patefield <- run_tul_randomizations(

  model = "Patefield",

  B = B,

  seed = 134
)

saveRDS(

  tul_patefield,

  file.path(
    tul_dir,
    "Tulasnellaceae_Patefield.rds"
  )
)

colMeans(tul_patefield$H2_null)

colMeans(tul_patefield$Delta_null)

mean(tul_patefield$Capacity_violations)

# ============================================================
# Unrestricted permutations
# ============================================================

tul_unrestricted <- run_tul_randomizations(

  model = "Unrestricted",

  B = B,

  seed = 126
)

saveRDS(

  tul_unrestricted,

  file.path(
    tul_dir,
    "Tulasnellaceae_Unrestricted.rds"
  )
)

colMeans(tul_unrestricted$H2_null)

colMeans(tul_unrestricted$Delta_null)

# ============================================================
# Phorophyte-restricted permutations
# ============================================================

tul_restricted <- run_tul_randomizations(

  model = "Phorophyte_restricted",

  B = B,

  seed = 127
)

saveRDS(

  tul_restricted,

  file.path(
    tul_dir,
    "Tulasnellaceae_Phorophyte_restricted.rds"
  )
)

colMeans(tul_restricted$H2_null)

colMeans(tul_restricted$Delta_null)

# ============================================================
# Combine null models
# ============================================================

tul_null_models <- list(

  Patefield = tul_patefield,

  Unrestricted = tul_unrestricted,

  Phorophyte_restricted = tul_restricted
)

# Export raw null distributions

for (model in names(tul_null_models)) {

  result <- tul_null_models[[model]]

  write.csv(
    result$H2_null,
    file.path(tul_dir, paste0(model, "_H2_null.csv")),
    row.names = FALSE
  )

  write.csv(
    result$Delta_null,
    file.path(tul_dir, paste0(model, "_Delta_null.csv")),
    row.names = FALSE
  )

  write.csv(
    result$ASV_counts,
    file.path(tul_dir, paste0(model, "_ASV_counts.csv")),
    row.names = FALSE
  )
}

# Summarize capacity violations

tul_capacity_summary <- data.frame(

  Model = names(tul_null_models),

  Capacity_violation_fraction = vapply(

    tul_null_models,

    function(x) mean(x$Capacity_violations),

    numeric(1)
  )
)

print(tul_capacity_summary)

write.csv(

  tul_capacity_summary,

  file.path(tul_dir, "Tulasnellaceae_capacity_summary.csv"),

  row.names = FALSE
)

# ============================================================
# Summarize null distributions
# ============================================================

summarize_tul_null <- function(observed, null) {

  stopifnot(
    all(names(observed) %in% colnames(null)),
    all(is.finite(null))
  )

  nperm <- nrow(null)

  results <- do.call(

    rbind,

    lapply(names(observed), function(nm) {

      obs <- observed[[nm]]

      simulated <- null[, nm]

      null_mean <- mean(simulated)

      null_SD <- sd(simulated)

      p_upper <- (
        1 + sum(simulated >= obs)
      ) / (nperm + 1)

      p_lower <- (
        1 + sum(simulated <= obs)
      ) / (nperm + 1)

      data.frame(

        Network = nm,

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
# Absolute network specialization
# ============================================================

tul_H2_results <- do.call(

  rbind,

  lapply(names(tul_null_models), function(model) {

    d <- summarize_tul_null(

      observed = tul_observed_H2,

      null = tul_null_models[[model]]$H2_null
    )

    d$Model <- model

    # Upper-tail test of specialization

    d$p_adjusted <- p.adjust(
      d$p_upper,
      method = "BH"
    )

    d
  })
)

rownames(tul_H2_results) <- NULL

print(tul_H2_results)

write.csv(

  tul_H2_results,

  file.path(
    tul_dir,
    "Tulasnellaceae_H2_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Paired recurrence effects
# ============================================================

filtered_names <- setdiff(
  names(tul_observed_delta),
  "All"
)

tul_recurrence_results <- do.call(

  rbind,

  lapply(names(tul_null_models), function(model) {

    d <- summarize_tul_null(

      observed =
        tul_observed_delta[filtered_names],

      null =
        tul_null_models[[model]]$Delta_null
    )

    d$Model <- model

    d$Approach <- substr(
      d$Network, 1, 1
    )

    d$Threshold <- as.integer(
      substr(d$Network, 2, 2)
    )

    # BH correction within each approach

    d$p_adjusted <- ave(

      d$p_two_sided,

      d$Approach,

      FUN = function(p) {
        p.adjust(p, method = "BH")
      }
    )

    d
  })
)

rownames(tul_recurrence_results) <- NULL

print(tul_recurrence_results)

write.csv(

  tul_recurrence_results,

  file.path(
    tul_dir,
    "Tulasnellaceae_recurrence_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Direct A-B comparison
# ============================================================

tul_observed_AB <- setNames(

  tul_observed_H2[paste0("B", 2:4)] -
    tul_observed_H2[paste0("A", 2:4)],

  paste0("AB", 2:4)
)

tul_AB_results <- do.call(

  rbind,

  lapply(names(tul_null_models), function(model) {

    null_H2 <- tul_null_models[[model]]$H2_null

    null_AB <-

      null_H2[, paste0("B", 2:4), drop = FALSE] -

      null_H2[, paste0("A", 2:4), drop = FALSE]

    colnames(null_AB) <- paste0("AB", 2:4)

    d <- summarize_tul_null(
      observed = tul_observed_AB,
      null = null_AB
    )

    d$Model <- model

    d$Threshold <- 2:4

    d$p_adjusted <- p.adjust(
      d$p_two_sided,
      method = "BH"
    )

    d
  })
)

rownames(tul_AB_results) <- NULL

print(tul_AB_results)

write.csv(

  tul_AB_results,

  file.path(
    tul_dir,
    "Tulasnellaceae_AB_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Number of recurrent Tulasnellaceae ASVs
# ============================================================

tul_ASV_recurrence_results <- do.call(

  rbind,

  lapply(names(tul_null_models), function(model) {

    d <- summarize_tul_null(

      observed =
        tul_observed_ASVs[paste0("A", 2:4)],

      null =
        tul_null_models[[model]]$ASV_counts
    )

    d$Model <- model

    d$Threshold <- 2:4

    d$p_adjusted <- p.adjust(
      d$p_upper,
      method = "BH"
    )

    d
  })
)

rownames(tul_ASV_recurrence_results) <- NULL

print(tul_ASV_recurrence_results)

write.csv(

  tul_ASV_recurrence_results,

  file.path(
    tul_dir,
    "Tulasnellaceae_ASV_recurrence_results.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Orchid-level d' within Tulasnellaceae
# ============================================================

pb <- txtProgressBar(
  min = 0,
  max = length(tul_webs),
  style = 3
)

tul_orchid_dprime <- do.call(

  rbind,

  lapply(seq_along(tul_webs), function(i) {

    network_name <- names(tul_webs)[i]

    web <- tul_webs[[i]]

    dprime <- bipartite::dfun(

      t(web),

      abuns = NULL

    )[["dprime"]]

    stopifnot(
      identical(names(dprime), colnames(web))
    )

    setTxtProgressBar(pb, i)

    data.frame(

      Network = network_name,

      Species = colnames(web),

      Dprime = as.numeric(dprime),

      Fungal_ASVs = colSums(web > 0),

      Occurrence_records = colSums(web),

      row.names = NULL
    )
  })
)

close(pb)

rownames(tul_orchid_dprime) <- NULL

# Calculate change relative to complete network

baseline <- subset(
  tul_orchid_dprime,
  Network == "All"
)

baseline_values <- setNames(
  baseline$Dprime,
  baseline$Species
)

tul_orchid_dprime$Delta_Dprime <-

  tul_orchid_dprime$Dprime -

  baseline_values[tul_orchid_dprime$Species]

stopifnot(
  nrow(tul_orchid_dprime) == 40,
  all(is.finite(tul_orchid_dprime$Dprime))
)

print(tul_orchid_dprime)

write.csv(

  tul_orchid_dprime,

  file.path(
    tul_dir,
    "Tulasnellaceae_orchid_dprime.csv"
  ),

  row.names = FALSE
)

# ============================================================
# Prepare plotting data
# ============================================================

tul_plot_data <- function(d) {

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

approach_colors <- c(
  A = "#009E73",
  B = "#0072B2",
  C = "#D55E00"
)

approach_labels <- c(
  A = "A: Within-species recurrence, all links",
  B = "B: Recurrent associations only",
  C = "C: Community-wide recurrence, all links"
)

# ============================================================
# Observed H2' and shared ASVs
# ============================================================

d <- tul_plot_data(tul_network_summary)

plot_data <- rbind(

  data.frame(
    d,
    Metric = "Network specialization (H2')",
    Value = d$H2_observed
  ),

  data.frame(
    d,
    Metric = "Shared ASVs (%)",
    Value = d$Percent_shared_ASVs
  )
)

tul_observed_plot <- ggplot(

  plot_data,

  aes(
    x = Threshold,
    y = Value,
    color = Approach,
    group = Approach
  )

) +

  geom_line(linewidth = 1) +

  geom_point(size = 2.5) +

  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 1
  ) +

  scale_color_manual(
    values = approach_colors
  ) +

  scale_x_continuous(
    breaks = 1:4,
    labels = c("All ASVs", "2", "3", "4")
  ) +

  labs(
    x = "Minimum recurrence threshold",
    y = NULL
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "bottom",
    strip.background = element_blank()
  )

print(tul_observed_plot)

ggsave(
  file.path(tul_dir, "Tulasnellaceae_observed_patterns.pdf"),
  plot = tul_observed_plot,
  width = 7,
  height = 8
)

# ============================================================
# Function for plotting null-model comparisons
# ============================================================

plot_tul_null <- function(d, y_label, delta = FALSE) {

  d <- tul_plot_data(d)

  d$Model <- factor(

    d$Model,

    levels = c(
      "Patefield",
      "Unrestricted",
      "Phorophyte_restricted"
    )
  )

  d$Approach <- factor(

    d$Approach,

    levels = c("A", "B", "C"),

    labels = unname(approach_labels)
  )

  p <- ggplot(d, aes(x = Threshold)) +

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

    facet_grid(Model ~ Approach) +

    scale_x_continuous(
      breaks = if (delta) 2:4 else 1:4,
      labels = if (delta) {
        c("2", "3", "4")
      } else {
        c("All ASVs", "2", "3", "4")
      }
    ) +

    labs(
      x = "Minimum recurrence threshold",
      y = y_label,
      caption = paste(
        "Blue: observed.",
        "Grey: null mean and central 95% null interval."
      )
    ) +

    theme_classic(base_size = 12) +

    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 9)
    )

  if (delta) {

    p <- p + geom_hline(
      yintercept = 0,
      linetype = "dotted",
      color = "grey50"
    )
  }

  return(p)
}

# Plot absolute specialization

tul_H2_plot <- plot_tul_null(

  tul_H2_results,

  y_label = "Network specialization (H2')"
)

print(tul_H2_plot)

ggsave(
  file.path(tul_dir, "Tulasnellaceae_H2_comparison.pdf"),
  plot = tul_H2_plot,
  width = 12,
  height = 9
)

# ============================================================
# Observed versus expected recurrence effects
# ============================================================

tul_delta_plot <- plot_tul_null(

  tul_recurrence_results,

  y_label = "Change in network specialization (Delta H2')",

  delta = TRUE
)

print(tul_delta_plot)

ggsave(
  file.path(tul_dir, "Tulasnellaceae_recurrence_effects.pdf"),
  plot = tul_delta_plot,
  width = 12,
  height = 9
)

# ============================================================
# Save results and reproducibility information
# ============================================================

saveRDS(

  list(

    Tulasnellaceae_ASVs = tul_ASVs,

    Species_summary = tul_species_summary,

    Networks = tul_webs,

    Network_summary = tul_network_summary,

    Observed_H2 = tul_observed_H2,

    Observed_delta = tul_observed_delta,

    Null_models = tul_null_models,

    H2_results = tul_H2_results,

    Recurrence_results = tul_recurrence_results,

    AB_results = tul_AB_results,

    ASV_recurrence_results = tul_ASV_recurrence_results,

    Orchid_dprime = tul_orchid_dprime,

    Capacity_summary = tul_capacity_summary

  ),

  file.path(
    tul_dir,
    "Tulasnellaceae_analysis_objects.rds"
  )
)

writeLines(

  capture.output(sessionInfo()),

  file.path(tul_dir, "sessionInfo.txt")
)
