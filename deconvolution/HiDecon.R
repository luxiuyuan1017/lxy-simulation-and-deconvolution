library(HiDecon)

## 无层次化结构
root_path <- "/home/xiuyuan/nfs/xiuyuan/use_ref_from_TBB338/bulk_data"

# 初始化计数器
total_exp <- 0
processed_count <- 0
skipped_count <- 0

# 获取该路径下的所有文件夹
folders <- list.dirs(root_path, full.names = TRUE, recursive = FALSE)
total_exp <- length(folders)

# 遍历每个文件夹
for (folder in folders) {
  # 检查结果文件是否存在
  result_file <- file.path(folder, "result", "HiDecon.txt")
  
  # 如果结果文件已存在则跳过
  if (file.exists(result_file)) {
    message(paste("[Skipped]", folder, "HiDecon结果已存在"))
    skipped_count <- skipped_count + 1
    next  # 跳过当前循环
  }
  
  # 如果不存在则继续处理
  message(paste("\n[Processing]", folder))
  
  # 数据加载和处理流程
  tryCatch({
    bulk_file <- file.path(folder, "bulk.txt")
    bk.dat <- read.delim(bulk_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
    bulk.matrix <- as.matrix(bk.dat)  # gene x mixture
    storage.mode(bulk.matrix) <- "numeric"

    sc_dat_file <- file.path(folder, "singleCellExpr.txt")
    sc.df <- read.delim(sc_dat_file, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
    sc_df <- as.matrix(sc.df)  # gene x cell
    storage.mode(sc_df) <- "numeric"
   
    sc_ct_file <- file.path(folder, "singleCellLabels.txt")
    lab.df <- read.delim(sc_ct_file, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(lab.df) != ncol(sc_df)) {
      stop("labels 行数与 singleCellExpr 列数不一致：请检查数据是否配套。")
    }
    cell.type.labels <- lab.df[[1]]
    order.type <- unique(cell.type.labels)

    num_cell_types <- length(unique(cell.type.labels))
    B <- list(
      NULL,  # 占位符（满足函数参数结构要求）
      diag(num_cell_types)  # 创建单位矩阵（表示独立细胞类型）
    )
    select.res <- select_HiDecon(bulk = bulk.matrix, ref = sc_df, B = B, cell_type = cell.type.labels,
                                  type_order = order.type, normalized = F)
        
    # 创建结果目录
    result_folder <- file.path(folder, "result")
    if (!dir.exists(result_folder)) dir.create(result_folder)
    
    # 保存结果
    write.table(select.res$res, result_file, sep = "\t", row.names=TRUE, col.names=TRUE)
    
    processed_count <- processed_count + 1
    message(paste("[Completed]", folder))
    
  }, error = function(e) {
    message(paste("处理失败:", folder))
    message(paste("错误信息:", e$message))
  })
}

# 输出最终统计
message("\n======== 运行统计 ========")
message(paste("总实验数量:", total_exp))
message(paste("成功处理:", processed_count))
message(paste("跳过已存在:", skipped_count))
message(paste("失败数量:", total_exp - processed_count - skipped_count))