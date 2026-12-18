#!/usr/bin/env Rscript

# Edoardo Giuili (edoardo.giuili@ugent.be)
# 06 / 2024

# Finding differentially methylated regions from a table
#   of counts produced by bisulfite sequencing data.
# Underlying statistics are performed using the R package 'limma'
#   (https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/intro.html).
# The linear model is fitted on M-values (logit2 of the beta values, Du et al. 2010).
# The significant DMRs are filtered, ranked and split into hyper/hypo (-k) by either:
# - their delta beta (difference in mean methylation between the target and the other
#   groups), filtered on its absolute value (-m), so that small but significant
#   differences (e.g. low-noise aggregated regions) can be removed;
# - their margin, the "soft margin" of Loyfer et al. 2023 (Nature, A DNA methylation atlas
#   of normal human cell types; wgbstools find_markers): the gap between the 75th
#   percentile of the target samples and the 2.5th percentile of all the other samples
#   (hypomethylated), or between the 25th percentile of the target and the 97.5th
#   percentile of the other samples (hypermethylated). It is positive only if the target
#   is separated from (almost) every other sample, and is filtered on -g.
suppressPackageStartupMessages(library(limma))
version <- "0.4"
copyright <- "Copyright (C) 2024 Edoardo Giuili (edoardo.giuili@ugent.be)"



# Create print version header
printVersion <- function() {
  cat("test_DMR.r, version", version, "\n")
  cat(copyright, "\n")
  q()
}


# Create the usage for help
usage <- function() {
  cat('Usage: Rscript test_DMR.r  [options]  -i <input>

    -i <input>            File listing genomic regions and methylation counts

  Options:
    -p <pvalue>           Adjusted p-value threshold (def. 0.001)
    -k <rank_by>          Rank, filter and split the DMRs into hyper/hypo by their
                          "delta_beta" or their "margin" (def. "delta_beta")
    -m <min_delta_beta>   Minimum absolute delta beta of a DMR, between 0 and 1
                          (def. 0, no filter; -k delta_beta only)
    -g <min_margin>       Minimum margin of a DMR, between 0 and 1 (def. 0: the
                          margin must be positive; -k margin only)
    -j <adj_method>       Multiple testing correction method (def. "BH")
                          among the ones available in limma R package
    -c <collapse_method>  How collapsing the samples values for each region
                          (median or mean, def. mean)
    -d <direction>        Direction of methylation: can be either "hypo","hyper",
                          "both" or "random" (def. "None", takes all the regions)
    -t <top>              Take the top x number (integer) of DMRs per cell state
                          (def. "None"): it can be used only if direction flag
                          is specified
    -r <seed>             Seed of the random selection of "-d random" (def. 42)


  ')
  q()
}


# default args/parameters
pvalue <- 0.001
adj_method <- "BH"
collapse_method <- "mean"
top <- "None" # takes all the DMRs
direction <- "None"
min_delta_beta <- 0 # no filter on the effect size
rank_by <- "delta_beta"
min_margin <- 0 # quantiles of the target and of the other samples must not overlap
target_quantile <- 0.25 # quantile of the target samples to ignore (tg_quant of wgbstools)
background_quantile <- 0.025 # quantile of the other samples to ignore (bg_quant of wgbstools)
seed <- 42
beta_eps <- 0.01 # betas of 0 and 1 are clamped to [beta_eps, 1 - beta_eps] to avoid infinite M-values


# get CL args
args <- commandArgs(trailingOnly = TRUE)
infile <- NULL
i <- 1
while (i <= length(args)) {
  if (substr(args[i], 1, 1) == "-") {
    if (args[i] == "-h" || args[i] == "--help") {
      usage()
    } else if (args[i] == "--version") {
      printVersion()
    } else if (i < length(args)) {
      if (args[i] == "-i") {
        infile <- args[i + 1]
      } else if (args[i] == "-p") {
        pvalue <- as.numeric(args[i + 1])
      } else if (args[i] == "-m") {
        min_delta_beta <- as.numeric(args[i + 1])
      } else if (args[i] == "-j") {
        adj_method <- args[i + 1]
      } else if (args[i] == "-c") {
        collapse_method <- args[i + 1]
      } else if (args[i] == "-d") {
        direction <- args[i + 1]
      } else if (args[i] == "-t") {
        top <- args[i + 1]
      } else if (args[i] == "-k") {
        rank_by <- args[i + 1]
      } else if (args[i] == "-g") {
        min_margin <- as.numeric(args[i + 1])
      } else if (args[i] == "-r") {
        seed <- as.numeric(args[i + 1])
      } else {
        cat("Error! Unknown parameter:", args[i], "\n")
        usage()
      }
      i <- i + 1
    } else {
      cat("Error! Unknown parameter with no arg:", args[i], "\n")
      usage()
    }
  }
  i <- i + 1
}


# check for parameter errors
if (is.null(infile)) {
  cat("Error! Must specify the input file\n")
  usage()
}
if (is.na(pvalue) || pvalue < 0 || pvalue > 1) {
  cat("Error! Must specify a number between 0 and 1 for the -p flag\n")
  usage()
}
if (collapse_method != "mean" & collapse_method != "median") {
  cat("Error! Must specify mean or median as collapse method\n")
  usage()
}
if (is.na(min_delta_beta) || min_delta_beta < 0 || min_delta_beta > 1) {
  cat("Error! Must specify a number between 0 and 1 for the -m flag\n")
  usage()
}
if (!(rank_by %in% c("delta_beta", "margin"))) {
  cat('Error! Must specify "delta_beta" or "margin" for the -k flag\n')
  usage()
}
if (is.na(min_margin) || min_margin < 0 || min_margin > 1) {
  cat("Error! Must specify a number between 0 and 1 for the -g flag\n")
  usage()
}
if (top != "None" & direction == "None") {
  cat("Error! Must specify direction parameter before specifying the top parameter\n")
  usage()
}
if (!(direction %in% c("hypo", "hyper", "both", "random", "None"))) {
  cat('Error! Must specify direction parameter among the following ones: "hypo","hyper","both","random","None"\n')
  usage()
}
if (top != "None") {
  if (is.na(suppressWarnings(as.numeric(top))) || as.numeric(top) %% 1 != 0) {
    cat("Error! Must specify an integer for the -t flag \n")
    usage()
  } else {
    top <- as.numeric(top)
  }
}
if (is.na(seed)) {
  cat("Error! Must specify a number for the -r flag\n")
  usage()
}

# Random selection of the DMRs (-d random) is reproducible
set.seed(seed)


# Open a connection to a file to redirect print outputs
sink("dmr_analysis.out")


# Read the input file. The column names are kept as they are (check.names = FALSE),
# so that the cell types keep their names (e.g. 'B-cell' is not renamed 'B.cell').
cat("\n1) Reading the region file...\n")
df <- read.csv(infile, row.names = 1, check.names = FALSE)
region_ids <- paste0(df$chr, ":", df$start, "-", df$end)
beta_matrix <- as.matrix(df[, 4:(dim(df)[2]), drop = FALSE])
rownames(beta_matrix) <- region_ids
print(head(beta_matrix))


# Define groups: the sample columns are named '<cell type>_<n>-V'
cat("\n2) Defining groups for comparison...\n")
columns <- colnames(beta_matrix)
sample_suffix <- "_[0-9]+-V$"
if (!all(grepl(sample_suffix, columns))) {
  stop(paste(
    "The sample columns must be named '<cell type>_<n>-V'. Unexpected columns:",
    paste(columns[!grepl(sample_suffix, columns)], collapse = ", ")
  ))
}
groups <- factor(sub(sample_suffix, "", columns))
group_levels <- levels(groups)
if (length(group_levels) < 2) {
  stop("At least two cell types are needed to select DMRs.")
}
# limma estimates the variability within the cell types from their replicates (residual
# degrees of freedom = samples - cell types): with a single sample per cell type it cannot
# estimate it, and no p-value can be computed
if (length(columns) == length(group_levels)) {
  stop(paste0(
    "Each cell type has a single reference sample (", paste(group_levels, collapse = ", "), "): ",
    "the limma DMR selection needs at least two samples for at least one cell type, to estimate ",
    "the variability between the samples of a cell type. Add replicates to the reference samples (--input), ",
    "or build the atlas from all the regions without DMR selection (--skip_dmr_selection)."
  ))
}
cat("\nGroup levels created: \n")
print(group_levels)
cat("\nSamples per group: \n")
print(table(groups))


# Select the DMRs of each cell type with limma: one table per cell type, with the
# signed 'Score' used to rank them (delta beta) and the limma statistics
select_limma <- function() {
  # Transform beta values into M-values. Only the betas at (or beyond) the boundaries
  # are clamped, so that all the other betas are converted unchanged.
  cat("\n   Converting beta values into M-values (betas clamped to [", beta_eps, ",", 1 - beta_eps, "])...\n")
  beta_to_m <- function(beta, eps = beta_eps) {
    beta <- pmin(pmax(beta, eps), 1 - eps)
    log2(beta / (1 - beta))
  }
  m_matrix <- beta_to_m(beta_matrix)
  print(head(m_matrix))

  # limma needs syntactically valid names in the design and the contrasts: the cell
  # types are renamed only there, and the results keep the original names
  limma_levels <- make.names(group_levels, unique = TRUE)
  design <- model.matrix(~ 0 + groups)
  colnames(design) <- limma_levels

  # Fit the linear model
  cat("\n3) Fitting the linear model on M-values...\n")
  fit <- lmFit(m_matrix, design)

  # Create contrasts for comparisons: each cell type against the mean of the others
  # (with two cell types, a single contrast)
  targets <- if (length(group_levels) == 2) 1 else seq_along(group_levels)
  contrast_pairs <- sapply(targets, function(k) {
    other_levels <- limma_levels[-k]
    if (length(group_levels) == 2) {
      paste0(limma_levels[k], "-", other_levels)
    } else {
      paste0(limma_levels[k], "-(", paste(other_levels, collapse = " + "), ")/", length(other_levels))
    }
  })
  contrast_matrix <- makeContrasts(contrasts = contrast_pairs, levels = design)
  colnames(contrast_matrix) <- group_levels[targets]

  # Apply empirical Bayes moderation
  cat("\n4) Apply empirical Bayes moderation using the following contrasts: \n")
  print(contrast_matrix)
  fit <- contrasts.fit(fit, contrast_matrix)
  fit <- eBayes(fit)

  # Delta beta per contrast (same contrasts applied to the group means of the beta values)
  delta_beta <- contrasts.fit(lmFit(beta_matrix, design), contrast_matrix)$coefficients

  cat("\n5) Extracting the results for each contrast...\n")
  cat("\n   - Multiple testing correction method:", adj_method)
  cat("\n   - Adjusted p-value threshold:", pvalue)
  cat("\n   - Ranked by:", rank_by)
  if (rank_by == "delta_beta") {
    cat("\n   - Minimum absolute delta beta:", min_delta_beta)
  } else {
    cat("\n   - Minimum margin:", min_margin)
    cat("\n   - Quantiles of the target:", target_quantile, "and", 1 - target_quantile)
    cat("\n   - Quantiles of the other samples:", background_quantile, "and", 1 - background_quantile)
  }

  results <- list()
  for (group in colnames(contrast_matrix)) {
    contrast_results <- topTable(fit, coef = group, adjust.method = adj_method, number = Inf, p.value = pvalue)
    contrast_results$MethylDiff <- delta_beta[rownames(contrast_results), group]
    names(contrast_results)[names(contrast_results) == "logFC"] <- "MValueDiff"
    # Regions that cannot be tested (e.g. missing in all the samples of a cell type, only
    # possible with --include_na) have no p-value or delta beta and are removed
    contrast_results <- contrast_results[!is.na(contrast_results$adj.P.Val) & !is.na(contrast_results$MethylDiff), , drop = FALSE]
    if (rank_by == "delta_beta") {
      contrast_results$Score <- contrast_results$MethylDiff
      # Keep only the DMRs with a large enough difference in methylation (effect size)
      if (min_delta_beta > 0) {
        contrast_results <- contrast_results[!is.na(contrast_results$Score) & abs(contrast_results$Score) >= min_delta_beta, , drop = FALSE]
      }
    } else {
      contrast_results <- cbind(contrast_results, margins(rownames(contrast_results), group))
      # Keep only the DMRs whose target is separated from the other samples by a positive
      # margin of at least min_margin. The score is the margin, positive for the
      # hypermethylated DMRs and negative for the hypomethylated ones.
      keep <- !is.na(contrast_results$Margin) & contrast_results$Margin > 0 & contrast_results$Margin >= min_margin
      contrast_results <- contrast_results[keep, , drop = FALSE]
      contrast_results$Score <- ifelse(contrast_results$Direction == "hyper", contrast_results$Margin, -contrast_results$Margin)
    }
    results[[group]] <- contrast_results
  }
  results
}


# Margin of the regions for a target group, as find_markers of wgbstools (Loyfer et al.
# 2023): the samples of the target are compared with all the other samples, on quantiles
# with linear interpolation (type 7, as numpy.nanquantile) and ignoring missing values.
# The hyper margin is the gap between the 25th percentile of the target and the 97.5th
# percentile of the other samples, the hypo margin the gap between the 2.5th percentile of
# the other samples and the 75th percentile of the target. The margin of a region is the
# larger of the two, with its direction: it is positive only if the quantiles of the
# target and of the other samples do not overlap (both cannot be positive).
margins <- function(regions, group) {
  row_quantile <- function(m, q) apply(m, 1, quantile, probs = q, na.rm = TRUE, names = FALSE, type = 7)
  target <- beta_matrix[regions, groups == group, drop = FALSE]
  other <- beta_matrix[regions, groups != group, drop = FALSE]
  if (length(regions) == 0) {
    return(data.frame(Margin = numeric(0), Direction = character(0), TargetQuantile = numeric(0), OtherQuantile = numeric(0)))
  }
  target_low <- row_quantile(target, target_quantile)
  target_high <- row_quantile(target, 1 - target_quantile)
  other_low <- row_quantile(other, background_quantile)
  other_high <- row_quantile(other, 1 - background_quantile)
  hyper_margin <- target_low - other_high
  hypo_margin <- other_low - target_high
  hyper <- hyper_margin >= hypo_margin
  data.frame(
    Margin = ifelse(hyper, hyper_margin, hypo_margin),
    Direction = ifelse(hyper, "hyper", "hypo"),
    TargetQuantile = ifelse(hyper, target_low, target_high),
    OtherQuantile = ifelse(hyper, other_high, other_low),
    row.names = regions
  )
}


# Keep the top DMRs of a cell type in the given direction, ranked by their 'Score'
get_top_genes <- function(topTableResults, n_top = top, direction = direction) {

  # Validate 'direction' input
  valid_directions <- c("both", "hypo", "hyper", "random")
  if (!(direction %in% valid_directions)) {
    stop(paste("Invalid direction. Choose from:", paste(valid_directions, collapse = ", ")))
  }

  # Count hyper/hypo DMRs
  num_over <- sum(topTableResults$Score > 0)
  num_under <- sum(topTableResults$Score < 0)
  total_genes <- nrow(topTableResults)

  # Error handling for zero DMRs in the specified direction
  if (direction %in% c("hyper") && num_over == 0) {
    stop("No hyper- DMRs detected in the dataset.")
  }
  if (direction %in% c("hypo") && num_under == 0) {
    stop("No hypo- DMRs detected in the dataset.")
  }
  if ((direction == "random" || direction == "both") && total_genes == 0) {
    stop("The dataset is empty. No DMRs available for selection.")
  }

  # If n_top is NULL, select all available DMRs
  if (n_top == "None") {
    n_over <- num_over
    n_under <- num_under
    n_random <- total_genes
  } else {
    # Adjust counts with warnings if n_top exceeds available DMRs
    n_over <- if (direction %in% c("both", "hyper")) min(n_top, num_over) else 0
    n_under <- if (direction %in% c("both", "hypo")) min(n_top, num_under) else 0
    n_random <- min(n_top, total_genes)

    if (direction %in% c("both", "hyper") && n_top > num_over) {
      warning(paste("Requested", n_top, "hyper DMRs, but only", num_over, "are available. Returning all available hyper DMRs."))
    }
    if (direction %in% c("both", "hypo") && n_top > num_under) {
      warning(paste("Requested", n_top, "hypo DMRs, but only", num_under, "are available. Returning all available hypo DMRs."))
    }
    if (direction == "random" && n_top > total_genes) {
      warning(paste("Requested", n_top, "random DMRs, but only", total_genes, "are available. Returning all available DMRs."))
    }
  }

  # Select DMRs based on direction
  if (direction == "hyper" || direction == "both") {
    top_overexpressed <- topTableResults[topTableResults$Score > 0, ]
    top_overexpressed <- top_overexpressed[order(-top_overexpressed$Score), ][seq_len(n_over), ]
  } else {
    top_overexpressed <- data.frame()
  }

  if (direction == "hypo" || direction == "both") {
    top_underexpressed <- topTableResults[topTableResults$Score < 0, ]
    top_underexpressed <- top_underexpressed[order(top_underexpressed$Score), ][seq_len(n_under), ]
  } else {
    top_underexpressed <- data.frame()
  }

  # Handle random selection
  if (direction == "random") {
    top_genes <- topTableResults[sample(1:total_genes, n_random), ]
  } else {
    # Combine hyper-/hypo- DMRs
    top_genes <- rbind(top_overexpressed, top_underexpressed)
  }

  return(top_genes)
}


selected <- select_limma()
cat("\n   - Collapsing method:", collapse_method)
cat("\n   - Direction used:", direction)
cat("\n   - Top DMRs retained:", top, "\n")

results_df <- data.frame()
for (group in names(selected)) {
  contrast_results <- selected[[group]]
  if (direction != "None") {
    if (nrow(contrast_results) == 0) {
      stop(paste0(
        "No DMRs left for ", group,
        " with an adjusted p-value below ", pvalue,
        if (rank_by == "margin") {
          paste0(
            " and a margin of at least ", min_margin,
            ". Relax the adjusted p-value threshold (--adjp) or the minimum margin (--min_margin)."
          )
        } else {
          paste0(
            if (min_delta_beta > 0) paste0(" and an absolute delta beta of at least ", min_delta_beta) else "",
            ". Relax the adjusted p-value threshold (--adjp)",
            if (min_delta_beta > 0) " or the minimum delta beta (--min_delta_beta)" else "", "."
          )
        }
      ))
    }
    contrast_results <- get_top_genes(contrast_results, top, direction)
  }
  contrast_results$Score <- NULL
  contrast_results <- data.frame(DMR = rownames(contrast_results), contrast_results, row.names = NULL, check.names = FALSE)
  contrast_results$Contrast <- rep(paste0(group, "-all"), nrow(contrast_results))
  results_df <- rbind(results_df, contrast_results)
}
Sys.sleep(1)

# Collapse the samples of each cell type (mean or median) on the selected DMRs. The samples
# are matched on their cell type, so that e.g. 'T' does not also include the 'Treg' samples.
# The values are kept apart from the statistics, so that a cell type named as a statistic
# (e.g. 'B' or 't') does not replace it.
collapse <- if (collapse_method == "mean") mean else median
collapsed <- do.call(cbind, lapply(group_levels, function(group) {
  apply(beta_matrix[results_df$DMR, groups == group, drop = FALSE], 1, collapse, na.rm = TRUE)
}))
collapsed <- data.frame(collapsed, row.names = NULL, check.names = FALSE)
colnames(collapsed) <- group_levels

# Save the statistics of the selected DMRs of each cell type (one row per DMR and contrast),
# with the coordinates of the DMRs and the collapsed values of each cell type
stats_coordinates <- data.frame(
  chr = sub(":[0-9]+-[0-9]+$", "", results_df$DMR),
  start = sub("^.*:([0-9]+)-[0-9]+$", "\\1", results_df$DMR),
  end = sub("^.*-([0-9]+)$", "\\1", results_df$DMR)
)
dmr_stats <- cbind(stats_coordinates, results_df, collapsed)
print(dmr_stats)
write.table(dmr_stats, "dmr_stats_limma.tsv", row.names = FALSE, sep = "\t", quote = FALSE)

# Generate the reference matrix according to the parameters specified above
reference_matrix <- cbind(data.frame(DMR = results_df$DMR), collapsed)

# Remove duplicate rows based on the 'id' column, retaining only one instance of each duplicate
fin_ref <- reference_matrix[!duplicated(reference_matrix$DMR), , drop = FALSE]

# The deconvolution tools do not accept missing values: remove the DMRs missing in all the
# samples of a cell type (only possible with --include_na)
missing_rows <- !complete.cases(fin_ref[, group_levels, drop = FALSE])
if (any(missing_rows)) {
  cat("\n\n   Removing", sum(missing_rows), "DMRs missing in all the samples of a cell type")
  fin_ref <- fin_ref[!missing_rows, , drop = FALSE]
}
cat("\n\n------> Significant DMRs finally retained:", nrow(fin_ref), "<------")
if (nrow(fin_ref) == 0) {
  stop("No DMRs retained: relax the thresholds of the DMR selection.")
}

# Save the results
cat("\n\n6) Saving results from DMR analysis...")
write.csv(fin_ref, paste0("reference_matrix_limma.csv"), row.names = F)

# Create a tsv matrix
split_chr_position = strsplit(fin_ref$DMR, ":")
chr <- sapply(split_chr_position, `[`, 1)
position <- sapply(split_chr_position, `[`, 2)
split_start_end <- strsplit(position, "-")
start <- sapply(split_start_end, `[`, 1)
end <- sapply(split_start_end, `[`, 2)
fin_ref <- cbind(chr, start, end, fin_ref)
fin_ref$DMR <- NULL

write.table(fin_ref, paste0("reference_matrix_limma.tsv"), row.names = F, sep = "\t", quote = F)
sink()
