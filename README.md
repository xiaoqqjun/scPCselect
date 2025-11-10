# scPCselect

## Overview

`scPCselect` provides intelligent methods for selecting the optimal number of principal components (PCs) in single-cell RNA-seq analysis.

## Installation
```r
# Install from GitHub
devtools::install_github("xiaoqqjun/scPCselect")

# Or install from local tar.gz
install.packages("scPCselect_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick Start
```r
library(Seurat)
library(scPCselect)

# Load your Seurat object and run PCA
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc))

# Visualize PC selection
viz_results <- visualize_pc_selection(pbmc, max_pcs = 50)

# Get automatic recommendation
recommended_pcs <- calculate_optimal_pcs(pbmc)

# Use in downstream analysis
pbmc <- FindNeighbors(pbmc, dims = 1:recommended_pcs)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:recommended_pcs)
```

## Features

- 📊 Four diagnostic plots for PC selection
- 🎯 Automatic recommendations
- 🎨 Customizable visualization
- 📈 Summary statistics

## Author

**xiaoqqjun**  
Email: xiaoqqjun@sina.com  
ORCID: [0000-0003-1813-1669](https://orcid.org/0000-0003-1813-1669)

## License

MIT License
