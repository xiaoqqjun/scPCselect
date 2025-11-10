#' Calculate Optimal PC Number
#'
#' @description
#' A helper function to automatically calculate the recommended number of PCs
#' based on variance explained and marginal gain analysis.
#'
#' @param seurat_obj A Seurat object with PCA reduction computed
#' @param min_variance Minimum variance threshold (default: 0.75)
#' @param max_marginal_gain Maximum marginal gain threshold (default: 0.005)
#'
#' @return An integer representing the recommended number of PCs
#'
#' @examples
#' \dontrun{
#' recommended_pcs <- calculate_optimal_pcs(pbmc)
#' pbmc <- RunUMAP(pbmc, dims = 1:recommended_pcs)
#' }
#'
#' @export
calculate_optimal_pcs <- function(seurat_obj,
                                  min_variance = 0.75,
                                  max_marginal_gain = 0.005) {
  
  if (!"pca" %in% names(seurat_obj@reductions)) {
    stop("PCA reduction not found. Please run RunPCA() first.")
  }
  
  stdev <- seurat_obj@reductions$pca@stdev
  variance <- stdev^2
  total_var <- sum(variance)
  cumulative_pct <- cumsum(variance) / total_var
  
  pcs_variance <- which(cumulative_pct > min_variance)[1]
  
  marginal_gain <- c(variance[1], diff(cumulative_pct * total_var)) / total_var
  pcs_marginal <- which(marginal_gain < max_marginal_gain)[1]
  
  diff1 <- diff(stdev)
  diff2 <- diff(diff1)
  pcs_elbow <- which.max(abs(diff2)) + 1
  
  candidates <- c(pcs_variance, pcs_marginal, pcs_elbow)
  candidates <- candidates[!is.na(candidates)]
  
  recommended <- round(median(candidates))
  
  cat(sprintf("\n=== Optimal PC Calculation ===\n"))
  cat(sprintf("Based on %.0f%% variance: %d PCs\n", 
              min_variance * 100, pcs_variance))
  cat(sprintf("Based on marginal gain <%.3f: %d PCs\n", 
              max_marginal_gain, pcs_marginal))
  cat(sprintf("Based on elbow point: %d PCs\n", pcs_elbow))
  cat(sprintf("\nRecommended: %d PCs (median of methods)\n", recommended))
  cat(sprintf("Variance explained: %.1f%%\n\n", 
              cumulative_pct[recommended] * 100))
  
  return(recommended)
}

#' Get Variance Summary
#'
#' @description
#' Generate a summary table of variance explained by different numbers of PCs.
#'
#' @param seurat_obj A Seurat object with PCA reduction computed
#' @param pc_range Vector of PC numbers to summarize (default: seq(10, 50, by = 5))
#'
#' @return A data.frame with PC numbers and corresponding variance statistics
#'
#' @examples
#' \dontrun{
#' summary <- get_variance_summary(pbmc)
#' print(summary)
#' }
#'
#' @export
get_variance_summary <- function(seurat_obj,
                                pc_range = seq(10, 50, by = 5)) {
  
  if (!"pca" %in% names(seurat_obj@reductions)) {
    stop("PCA reduction not found. Please run RunPCA() first.")
  }
  
  stdev <- seurat_obj@reductions$pca@stdev
  variance <- stdev^2
  total_var <- sum(variance)
  pct_var <- variance / total_var
  cumulative_pct <- cumsum(pct_var)
  
  valid_range <- pc_range[pc_range <= length(stdev)]
  
  summary_df <- data.frame(
    n_PCs = valid_range,
    cumulative_variance = cumulative_pct[valid_range] * 100,
    marginal_variance = sapply(valid_range, function(n) {
      if (n >= 5) {
        sum(pct_var[(n-4):n]) * 100
      } else {
        sum(pct_var[1:n]) * 100
      }
    }),
    avg_variance_per_pc = sapply(valid_range, function(n) {
      mean(pct_var[1:n]) * 100
    })
  )
  
  return(summary_df)
}
