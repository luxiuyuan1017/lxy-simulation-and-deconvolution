base_dir <- "/home/xiuyuan/nfs/xiuyuan/selected_7tissues/new"
n_bulk <- 30L
target_n <- 5000L

read_matrix <- function(path) {
  read.table(path, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE,
             quote = "", comment.char = "")
}

read_labels <- function(path) {
  x <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE,
                  quote = "", comment.char = "", stringsAsFactors = FALSE)
  as.character(x[[1]])
}

largest_remainder_counts <- function(ratios, total) {
  raw <- ratios * total
  counts <- floor(raw)
  remainder <- total - sum(counts)
  if (remainder > 0) {
    add <- order(raw - counts, decreasing = TRUE)[seq_len(remainder)]
    counts[add] <- counts[add] + 1L
  }
  counts
}

cleanup_old_outputs <- function(tissue_dirs) {
  level_dirs <- unlist(lapply(tissue_dirs, function(tissue_dir) {
    dirs <- list.dirs(tissue_dir, recursive = FALSE, full.names = TRUE)
    dirs[grepl("/level[0-9]+$", dirs)]
  }), use.names = FALSE)

  for (level_dir in level_dirs) {
    unlink(file.path(level_dir, c("bulk.txt", "bulkRatio.txt")), force = TRUE)
  }
}

make_plan <- function(labels, n_bulk, target_n) {
  cell_types <- unique(labels)
  base_ratios <- table(labels) / length(labels)
  plan <- vector("list", n_bulk)
  ratio_mat <- matrix(0, nrow = length(cell_types), ncol = n_bulk,
                      dimnames = list(cell_types, paste0("Mixture", seq_len(n_bulk))))

  for (i in seq_len(n_bulk)) {
    set.seed(i)
    n_cell_types_test <- seq(from = length(cell_types) - (length(cell_types) %/% 5),
                             to = length(cell_types))
    if (length(n_cell_types_test) > 1) {
      n_cell_types_test <- sample(n_cell_types_test, 1)
    }
    chosen_types <- sample(cell_types, n_cell_types_test)
    chosen_ratios <- base_ratios[chosen_types] / sum(base_ratios[chosen_types])
    chosen_ratios <- chosen_ratios^(1 / 2)
    chosen_ratios <- chosen_ratios * runif(n_cell_types_test, min = 0.5, max = 1.5)
    chosen_ratios <- chosen_ratios / sum(chosen_ratios)
    names(chosen_ratios) <- chosen_types

    counts <- largest_remainder_counts(as.numeric(chosen_ratios), target_n)
    names(counts) <- chosen_types

    sampled <- integer(0)
    for (cell_type in chosen_types) {
      tmp <- which(labels == cell_type)
      tmp <- sample(tmp, round(length(tmp) / 2))
      sampled <- c(sampled, sample(tmp, counts[cell_type], replace = TRUE))
    }

    ratio <- rep(0, length(cell_types))
    names(ratio) <- cell_types
    ratio[chosen_types] <- counts / target_n
    ratio_mat[, i] <- ratio
    plan[[i]] <- sample(sampled, length(sampled), replace = FALSE)
  }

  names(plan) <- paste0("Mixture", seq_len(n_bulk))
  list(indices = plan, ratio = ratio_mat, cells_per_mixture = target_n)
}

write_bulk_for_level <- function(level_dir, plan) {
  expr_path <- file.path(level_dir, "singleCellExpr.txt")
  label_path <- file.path(level_dir, "singleCellLabels.txt")
  expr <- read_matrix(expr_path)
  labels <- read_labels(label_path)

  if (ncol(expr) != length(labels)) {
    stop("Column/label count mismatch in ", level_dir)
  }

  bulk <- sapply(plan$indices, function(idx) {
    counts <- rowSums(expr[, idx, drop = FALSE])
    counts / sum(counts) * 1e6
  })
  colnames(bulk) <- paste0("Mixture", seq_along(plan$indices))
  rownames(bulk) <- rownames(expr)

  ratio <- matrix(0, nrow = length(unique(labels)), ncol = length(plan$indices),
                  dimnames = list(unique(labels), paste0("Mixture", seq_along(plan$indices))))
  for (i in seq_along(plan$indices)) {
    observed <- table(labels[plan$indices[[i]]]) / length(plan$indices[[i]])
    ratio[names(observed), i] <- as.numeric(observed)
  }

  write.table(bulk, file.path(level_dir, "bulk.txt"), sep = "\t", quote = FALSE,
              col.names = NA)
  write.table(ratio, file.path(level_dir, "bulkRatio.txt"), sep = "\t", quote = FALSE,
              col.names = NA)

  invisible(list(
    n_genes = nrow(bulk),
    n_bulk = ncol(bulk),
    n_cell_types = nrow(ratio),
    cells_per_mixture = unique(lengths(plan$indices))
  ))
}

tissues <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)
tissues <- tissues[dir.exists(file.path(tissues, "level1"))]
cleanup_old_outputs(tissues)

summary <- data.frame()

for (tissue_dir in sort(tissues)) {
  level1_dir <- file.path(tissue_dir, "level1")
  level1_labels <- read_labels(file.path(level1_dir, "singleCellLabels.txt"))
  plan <- make_plan(level1_labels, n_bulk, target_n)

  level_dirs <- list.dirs(tissue_dir, recursive = FALSE, full.names = TRUE)
  level_dirs <- level_dirs[grepl("/level[0-9]+$", level_dirs)]
  for (level_dir in sort(level_dirs)) {
    res <- write_bulk_for_level(level_dir, plan)
    summary <- rbind(summary, data.frame(
      tissue = basename(tissue_dir),
      level = basename(level_dir),
      genes = res$n_genes,
      mixtures = res$n_bulk,
      cells_per_mixture = res$cells_per_mixture,
      cell_types = res$n_cell_types,
      stringsAsFactors = FALSE
    ))
  }

  unlink(file.path(tissue_dir, "bulk_sampling_plan_level1_2000cells.rds"), force = TRUE)
  saveRDS(plan, file.path(tissue_dir, "bulk_sampling_plan_level1_5000cells.rds"))
}

write.table(summary, file.path(base_dir, "regenerated_bulk_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)
