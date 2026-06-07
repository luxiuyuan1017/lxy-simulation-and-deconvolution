source("/tmp/DeconBenchmark/R/reference.R")

base_dir <- "/home/xiuyuan/nfs/xiuyuan/selected_7tissues"
input_base <- file.path(base_dir, "old")
out_base <- file.path(base_dir, "new")
tissues <- c(
  "Anterior_Cingulate_Cortex",
  "Bladder",
  "Lymph_Node",
  "Muscle",
  "Salivary_Gland",
  "Skin",
  "Thymus"
)

set.seed(20260602)
max_cells_per_allocation_type <- 1000
n_mixtures <- 30
n_cells_per_mixture <- 500
min_level3_prop <- 0.016

read_labels <- function(path) {
  x <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "", comment.char = "")
  if (ncol(x) != 1) stop("Expected one label column in ", path)
  x[[1]]
}

read_expr <- function(path) {
  read.table(
    path,
    header = TRUE,
    sep = "\t",
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
}

write_matrix <- function(x, path) {
  write.table(x, file = path, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
}

write_vector <- function(x, path, name = "value") {
  write.table(
    data.frame(value = x, check.names = FALSE),
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = name
  )
}

write_markers <- function(markers, path) {
  if (length(markers) == 0) {
    out <- data.frame(cell_type = character(), gene = character())
  } else {
    out <- do.call(rbind, lapply(names(markers), function(cell_type) {
      data.frame(cell_type = cell_type, gene = markers[[cell_type]], stringsAsFactors = FALSE)
    }))
  }
  write.table(out, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

select_reference_cells <- function(labels) {
  selected <- unlist(lapply(unique(labels), function(cell_type) {
    idx <- which(labels == cell_type)
    if (length(idx) > max_cells_per_allocation_type) {
      sample(idx, max_cells_per_allocation_type)
    } else {
      idx
    }
  }), use.names = FALSE)
  sort(selected)
}

largest_remainder_counts <- function(proportions, total) {
  raw <- proportions * total
  counts <- floor(raw)
  diff <- total - sum(counts)
  if (diff > 0) {
    order_idx <- order(raw - counts, decreasing = TRUE)
    counts[order_idx[seq_len(diff)]] <- counts[order_idx[seq_len(diff)]] + 1L
  }
  counts
}

draw_mixture_indices <- function(allocation_labels, selected_idx) {
  labels <- as.character(allocation_labels[selected_idx])
  cell_types <- unique(labels)
  n_types <- length(cell_types)
  min_prop <- if (n_types * min_level3_prop <= 1) min_level3_prop else 0

  out <- vector("list", n_mixtures)
  names(out) <- paste0("Mixture", seq_len(n_mixtures))

  for (i in seq_len(n_mixtures)) {
    base_prop <- rep(min_prop, n_types)
    remaining <- 1 - sum(base_prop)
    extra <- as.numeric(stats::rgamma(n_types, shape = 1, rate = 1))
    extra <- extra / sum(extra) * remaining
    proportions <- base_prop + extra
    proportions <- proportions / sum(proportions)
    counts <- largest_remainder_counts(proportions, n_cells_per_mixture)

    sampled <- unlist(lapply(seq_along(cell_types), function(j) {
      ct_idx <- selected_idx[labels == cell_types[j]]
      replace <- counts[j] > length(ct_idx)
      sample(ct_idx, counts[j], replace = replace)
    }), use.names = FALSE)

    out[[i]] <- sample(sampled, length(sampled), replace = FALSE)
  }

  out
}

bulk_from_indices <- function(expr, mixture_indices) {
  bulk <- sapply(mixture_indices, function(idx) {
    rowSums(as.matrix(expr[, idx, drop = FALSE]))
  })
  bulk <- as.matrix(bulk)
  colnames(bulk) <- names(mixture_indices)
  rownames(bulk) <- rownames(expr)
  bulk
}

ratio_from_indices <- function(labels, mixture_indices) {
  cell_types <- unique(as.character(labels))
  ratios <- matrix(0, nrow = length(cell_types), ncol = length(mixture_indices))
  rownames(ratios) <- cell_types
  colnames(ratios) <- names(mixture_indices)

  for (mix_name in names(mixture_indices)) {
    tab <- table(factor(as.character(labels[mixture_indices[[mix_name]]]), levels = cell_types))
    ratios[, mix_name] <- as.numeric(tab) / length(mixture_indices[[mix_name]])
  }

  ratios
}

write_mixture_indices <- function(mixture_indices, cell_names, out_dir) {
  idx_out <- data.frame(
    mixture = rep(names(mixture_indices), lengths(mixture_indices)),
    cell_index = unlist(mixture_indices, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  idx_out$cell_name <- cell_names[idx_out$cell_index]
  write.table(
    idx_out[, c("mixture", "cell_index")],
    file.path(out_dir, "mixtureCellIndices.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  write.table(
    idx_out[, c("mixture", "cell_name")],
    file.path(out_dir, "mixtureCellNames.txt"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()

for (tissue in tissues) {
  tissue_dir <- file.path(input_base, tissue)
  level_dirs <- list.dirs(tissue_dir, recursive = FALSE, full.names = TRUE)
  level_dirs <- level_dirs[grepl("level[0-9]+$", level_dirs)]
  level_dirs <- level_dirs[order(level_dirs)]
  if (length(level_dirs) == 0) stop("No level directories found for ", tissue)

  allocation_dir <- file.path(tissue_dir, "level3")
  if (!dir.exists(allocation_dir)) {
    allocation_dir <- level_dirs[length(level_dirs)]
  }
  allocation_level <- basename(allocation_dir)

  allocation_expr <- read_expr(file.path(allocation_dir, "singleCellExpr.txt"))
  allocation_labels <- read_labels(file.path(allocation_dir, "singleCellLabels.txt"))
  if (ncol(allocation_expr) != length(allocation_labels)) {
    stop("Expression columns and labels differ for ", tissue, "/", allocation_level)
  }

  selected_idx <- select_reference_cells(allocation_labels)
  selected_cells <- colnames(allocation_expr)[selected_idx]
  # Bulk simulation disabled in this copy.
  # mixture_indices <- draw_mixture_indices(allocation_labels, selected_idx)

  tissue_out_dir <- file.path(out_base, tissue)
  dir.create(tissue_out_dir, recursive = TRUE, showWarnings = FALSE)
  write_vector(selected_cells, file.path(tissue_out_dir, "selected_cells.txt"), name = "cell")
  # write_mixture_indices(mixture_indices, colnames(allocation_expr), tissue_out_dir)

  for (level_dir in level_dirs) {
    level <- basename(level_dir)
    out_dir <- file.path(tissue_out_dir, level)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    expr <- read_expr(file.path(level_dir, "singleCellExpr.txt"))
    labels <- read_labels(file.path(level_dir, "singleCellLabels.txt"))

    if (ncol(expr) != length(labels)) {
      stop("Expression columns and labels differ for ", tissue, "/", level)
    }
    if (!identical(colnames(expr), colnames(allocation_expr))) {
      stop("Cell columns differ from allocation level for ", tissue, "/", level)
    }

    expr_selected <- expr[, selected_idx, drop = FALSE]
    labels_selected <- labels[selected_idx]

    reference <- generateReference(
      as.matrix(expr_selected),
      labels_selected,
      types = c("markers", "sigGenes", "signature", "cellTypeExpr"),
      log2Threshold = 1
    )

    write_matrix(expr_selected, file.path(out_dir, "singleCellExpr.txt"))
    write_vector(labels_selected, file.path(out_dir, "singleCellLabels.txt"))
    write_markers(reference$markers, file.path(out_dir, "markers.txt"))
    write_vector(reference$sigGenes, file.path(out_dir, "sigGenes.txt"))
    write_matrix(reference$signature, file.path(out_dir, "signature.txt"))
    write_matrix(reference$cellTypeExpr, file.path(out_dir, "cellTypeExpr.txt"))

    # Bulk simulation disabled in this copy.
    # bulk <- bulk_from_indices(expr, mixture_indices)
    # ratios <- ratio_from_indices(labels, mixture_indices)
    # write_matrix(bulk, file.path(out_dir, "bulk.txt"))
    # write_matrix(ratios, file.path(out_dir, "bulkRatio.txt"))

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      tissue = tissue,
      level = level,
      allocation_level = allocation_level,
      cells = ncol(expr_selected),
      genes = nrow(expr_selected),
      cell_types = length(unique(labels_selected)),
      markers = length(reference$sigGenes),
      # mixtures = n_mixtures,
      # cells_per_mixture = n_cells_per_mixture,
      stringsAsFactors = FALSE
    )

    message(tissue, "/", level, ": allocation=", allocation_level,
            ", cells=", ncol(expr_selected),
            ", genes=", nrow(expr_selected),
            ", cell_types=", length(unique(labels_selected)),
            ", markers=", length(reference$sigGenes))
  }
}

summary <- do.call(rbind, summary_rows)
write.table(summary, file = file.path(out_base, "generation_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
