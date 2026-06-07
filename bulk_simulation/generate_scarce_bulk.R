suppressPackageStartupMessages(library(data.table))

base_dir <- "/home/xiuyuan/nfs/xiuyuan/selected_7tissues/new"
out_base <- "/home/xiuyuan/nfs/xiuyuan/selected_7tissues/scarce"

tasks <- list(
  list(tissue_dir = "Muscle", out_prefix = "muscle", target = "slow_muscle_cell"),
  list(tissue_dir = "Salivary_Gland", out_prefix = "salivary_gland", target = "mature_NK_T_cell")
)

ratios <- seq(0.005, 0.05, by = 0.005)
n_mixtures <- 30

read_level1 <- function(tissue_dir) {
  level_dir <- file.path(base_dir, tissue_dir, "level1")
  labels <- fread(file.path(level_dir, "singleCellLabels.txt"), data.table = FALSE)[[1]]
  expr <- fread(file.path(level_dir, "singleCellExpr.txt"), data.table = FALSE)
  genes <- expr[[1]]
  expr <- as.matrix(expr[, -1, drop = FALSE])
  storage.mode(expr) <- "numeric"
  rownames(expr) <- genes

  if (ncol(expr) != length(labels)) {
    stop(tissue_dir, ": expression columns (", ncol(expr),
         ") do not match labels (", length(labels), ")")
  }

  list(expr = expr, labels = labels)
}

format_ratio <- function(pct) {
  sub("\\.0$", "", sprintf("%.1f", pct))
}

make_one_ratio <- function(expr, labels, target, target_ratio, n_mixtures) {
  cell_types <- unique(labels)
  if (!target %in% cell_types) {
    stop("Target cell type not found: ", target)
  }

  target_n <- min(5000L, length(labels) * 5L)
  target_count <- max(1L, round(target_n * target_ratio))
  base_counts <- table(labels)
  other_types <- cell_types[cell_types != target]
  other_base <- as.numeric(base_counts[other_types])
  other_base <- other_base / sum(other_base)

  bulk <- matrix(0, nrow = nrow(expr), ncol = n_mixtures,
                 dimnames = list(rownames(expr), paste0("Mixture", seq_len(n_mixtures))))
  bulk_ratio <- matrix(0, nrow = length(cell_types), ncol = n_mixtures,
                       dimnames = list(cell_types, paste0("Mixture", seq_len(n_mixtures))))

  idx_by_type <- split(seq_along(labels), labels)

  for (i in seq_len(n_mixtures)) {
    perturb <- runif(length(other_types), min = 0.5, max = 1.5)
    other_ratio <- other_base * perturb
    other_ratio <- other_ratio / sum(other_ratio) * (1 - target_ratio)
    names(other_ratio) <- other_types

    ratio <- numeric(length(cell_types))
    names(ratio) <- cell_types
    ratio[target] <- target_ratio
    ratio[other_types] <- other_ratio
    bulk_ratio[, i] <- ratio[cell_types]

    selected <- sample(idx_by_type[[target]], target_count, replace = TRUE)
    for (ct in other_types) {
      ct_count <- max(1L, round(target_n * ratio[ct]))
      selected <- c(selected, sample(idx_by_type[[ct]], ct_count, replace = TRUE))
    }

    mixture <- rowMeans(expr[, selected, drop = FALSE])
    total <- sum(mixture)
    if (total <= 0) {
      stop("Generated zero-sum mixture for ", target, " ratio ", target_ratio, " mixture ", i)
    }
    bulk[, i] <- mixture / total * 1e6
  }

  list(bulk = bulk, bulkRatio = bulk_ratio)
}

dir.create(out_base, showWarnings = FALSE, recursive = TRUE)
set.seed(20260606)

summary_rows <- list()
for (task in tasks) {
  data <- read_level1(task$tissue_dir)
  target_dir <- file.path(out_base, paste0(task$out_prefix, "_", task$target))
  dir.create(target_dir, showWarnings = FALSE, recursive = TRUE)

  for (target_ratio in ratios) {
    pct <- target_ratio * 100
    ratio_name <- paste0("ratio", format_ratio(pct))
    out_dir <- file.path(target_dir, ratio_name)
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

    sim <- make_one_ratio(data$expr, data$labels, task$target, target_ratio, n_mixtures)
    fwrite(data.frame(gene = rownames(sim$bulk), sim$bulk, check.names = FALSE),
           file.path(out_dir, "bulk.txt"), sep = "\t", quote = FALSE)
    fwrite(data.frame(cellType = rownames(sim$bulkRatio), sim$bulkRatio, check.names = FALSE),
           file.path(out_dir, "bulkRatio.txt"), sep = "\t", quote = FALSE)

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      tissue = task$tissue_dir,
      target_cell_type = task$target,
      ratio_percent = pct,
      out_dir = out_dir,
      n_genes = nrow(sim$bulk),
      n_cell_types = nrow(sim$bulkRatio),
      n_mixtures = ncol(sim$bulk)
    )
  }
}

summary_df <- do.call(rbind, summary_rows)
fwrite(summary_df, file.path(out_base, "scarce_bulk_summary.tsv"), sep = "\t", quote = FALSE)
print(summary_df)
