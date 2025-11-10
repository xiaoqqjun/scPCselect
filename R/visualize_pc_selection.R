#' Visualize and Select Optimal Number of Principal Components
#'
#' @description
#' This function provides comprehensive visualization and analysis for selecting
#' the optimal number of principal components in single-cell RNA-seq data.
#' It generates four diagnostic plots: elbow plot, cumulative variance,
#' marginal gain, and curvature analysis.
#'
#' @param seurat_obj A Seurat object with PCA reduction computed
#' @param max_pcs Maximum number of PCs to visualize (default: 50)
#' @param variance_thresholds Numeric vector of variance thresholds to mark
#'   (default: c(0.60, 0.70, 0.80, 0.90))
#'
#' @return A data.frame containing PC statistics including standard deviation,
#'   individual variance, cumulative variance, marginal gain, and curvature
#'
#' @details
#' The function generates four diagnostic plots:
#' \itemize{
#'   \item \strong{Elbow Plot}: Shows standard deviation of each PC with
#'     automatic annotation of variance thresholds
#'   \item \strong{Cumulative Variance}: Displays cumulative variance explained
#'     by PCs with threshold lines
#'   \item \strong{Marginal Gain}: Bar plot showing variance gained by each PC
#'   \item \strong{Curvature}: Second derivative analysis to identify elbow points
#' }
#'
#' The function also prints recommendations based on:
#' \itemize{
#'   \item Marginal gain threshold (<0.5%)
#'   \item Maximum curvature (elbow point)
#'   \item Variance thresholds
#' }
#'
#' @examples
#' \dontrun{
#' library(Seurat)
#' library(scPCselect)
#'
#' # Load your Seurat object
#' pbmc <- readRDS("pbmc.rds")
#'
#' # Run PCA if not already done
#' pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc))
#'
#' # Visualize PC selection with default thresholds
#' viz_results <- visualize_pc_selection(pbmc, max_pcs = 50)
#'
#' # Custom variance thresholds
#' viz_results <- visualize_pc_selection(
#'   pbmc,
#'   max_pcs = 50,
#'   variance_thresholds = c(0.65, 0.75, 0.85, 0.90)
#' )
#'
#' # Use recommended PC number in downstream analysis
#' pbmc <- FindNeighbors(pbmc, dims = 1:30)
#' pbmc <- FindClusters(pbmc, resolution = 0.5)
#' pbmc <- RunUMAP(pbmc, dims = 1:30)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_vline geom_hline geom_bar annotate scale_y_continuous labs theme_bw
#' @importFrom patchwork wrap_plots
#' @export
visualize_pc_selection <- function(seurat_obj,
                                   max_pcs = 50,
                                   variance_thresholds = c(0.60, 0.70, 0.80, 0.90)) {
  
  # Check if PCA has been run
  if (!"pca" %in% names(seurat_obj@reductions)) {
    stop("PCA reduction not found in Seurat object. Please run RunPCA() first.")
  }
  
  # Check if required packages are loaded
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required but not installed.")
  }
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' is required but not installed.")
  }
  
  # 提取数据
  stdev <- seurat_obj@reductions$pca@stdev[1:max_pcs]
  variance <- stdev^2
  total_var <- sum(seurat_obj@reductions$pca@stdev^2)
  pct_var <- variance / total_var * 100
  cumulative_pct <- cumsum(variance) / total_var * 100
  
  # 计算边际增益
  marginal_gain <- c(pct_var[1], diff(cumulative_pct))
  
  # 计算二阶导数（曲率）
  diff1 <- diff(stdev)
  diff2 <- diff(diff1)
  curvature <- c(0, 0, diff2, rep(NA, max_pcs - length(diff2) - 2))
  
  # 创建数据框
  plot_data <- data.frame(
    PC = 1:max_pcs,
    stdev = stdev,
    individual_var = pct_var,
    cumulative_var = cumulative_pct,
    marginal_gain = marginal_gain,
    curvature = curvature
  )
  
  # 自动计算方差阈值对应的PC数量
  cumulative_pct_full <- cumsum(seurat_obj@reductions$pca@stdev^2) /
    sum(seurat_obj@reductions$pca@stdev^2)
  
  pc_at_thresholds <- sapply(variance_thresholds, function(thresh) {
    which(cumulative_pct_full > thresh)[1]
  })
  
  # 创建标注信息
  annotation_data <- data.frame(
    pc = pc_at_thresholds,
    threshold = variance_thresholds * 100,
    label = paste0(pc_at_thresholds, " PCs\n(",
                   variance_thresholds * 100, "%)")
  )
  
  # 定义颜色
  colors <- c("red", "orange", "green", "blue", "purple")
  
  cat("\n=== Automatic PC Selection Based on Variance Thresholds ===\n")
  for (i in 1:nrow(annotation_data)) {
    cat(sprintf("  %.0f%% variance → PC %d\n",
                annotation_data$threshold[i],
                annotation_data$pc[i]))
  }
  cat("\n")
  
  # 图1: 标准差肘部图
  p1 <- ggplot2::ggplot(plot_data, ggplot2::aes(x = PC, y = stdev)) +
    ggplot2::geom_line(color = "steelblue", size = 1) +
    ggplot2::geom_point(color = "steelblue", size = 2)
  
  for (i in 1:nrow(annotation_data)) {
    if (!is.na(annotation_data$pc[i]) && annotation_data$pc[i] <= max_pcs) {
      p1 <- p1 +
        ggplot2::geom_vline(xintercept = annotation_data$pc[i],
                            linetype = "dashed",
                            color = colors[i],
                            alpha = 0.6) +
        ggplot2::annotate("text",
                          x = annotation_data$pc[i],
                          y = max(stdev) * (1 - i * 0.1),
                          label = annotation_data$label[i],
                          color = colors[i],
                          size = 3,
                          hjust = -0.1)
    }
  }
  
  p1 <- p1 +
    ggplot2::labs(title = "1. Elbow Plot (Standard Deviation)",
                  x = "Principal Component",
                  y = "Standard Deviation") +
    ggplot2::theme_bw()
  
  # 图2: 累积方差
  p2 <- ggplot2::ggplot(plot_data, ggplot2::aes(x = PC, y = cumulative_var)) +
    ggplot2::geom_line(color = "darkgreen", size = 1) +
    ggplot2::geom_point(color = "darkgreen", size = 1.5)
  
  for (i in 1:length(variance_thresholds)) {
    p2 <- p2 +
      ggplot2::geom_hline(yintercept = variance_thresholds[i] * 100,
                          linetype = "dashed",
                          color = colors[i],
                          alpha = 0.6)
  }
  
  p2 <- p2 +
    ggplot2::scale_y_continuous(limits = c(0, 100)) +
    ggplot2::labs(title = "2. Cumulative Variance Explained",
                  x = "Principal Component",
                  y = "Cumulative Variance (%)") +
    ggplot2::theme_bw()
  
  # 图3: 边际增益
  p3 <- ggplot2::ggplot(plot_data, ggplot2::aes(x = PC, y = marginal_gain)) +
    ggplot2::geom_bar(stat = "identity", fill = "coral", alpha = 0.7) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
    ggplot2::labs(title = "3. Marginal Gain per PC",
                  x = "Principal Component",
                  y = "Variance Gained (%)") +
    ggplot2::theme_bw()
  
  # 图4: 二阶导数
  p4 <- ggplot2::ggplot(plot_data[3:max_pcs, ], ggplot2::aes(x = PC, y = abs(curvature))) +
    ggplot2::geom_line(color = "purple", size = 1) +
    ggplot2::geom_point(color = "purple", size = 1.5) +
    ggplot2::labs(title = "4. Curvature (2nd Derivative)",
                  x = "Principal Component",
                  y = "Absolute Curvature") +
    ggplot2::theme_bw()
  
  # 组合图
  combined <- (p1 | p2) / (p3 | p4)
  
  print(combined)
  
  # 自动推荐
  cat("\n=== Recommendations Based on Analysis ===\n")
  
  threshold_point <- which(marginal_gain < 0.5)[1]
  if (!is.na(threshold_point)) {
    cat(sprintf("• Marginal gain <0.5%%: PC %d\n", threshold_point))
  }
  
  elbow_point <- which.max(abs(curvature[3:30])) + 2
  cat(sprintf("• Maximum curvature (elbow point): PC %d\n", elbow_point))
  
  for (i in 1:nrow(annotation_data)) {
    cat(sprintf("• %.0f%% variance: PC %d\n",
                annotation_data$threshold[i],
                annotation_data$pc[i]))
  }
  
  cat("\n")
  
  return(plot_data)
}
