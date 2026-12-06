options(stringsAsFactors = FALSE)

library(Seurat)
library(BPCells)

base <- "data/processed/GSE176078"

entrada <- file.path(
  base,
  "A08/windows_20261204_112143_2880",
  "seurat_a08_final_r02.rds"
)

stopifnot(file.exists(entrada))

obj <- readRDS(entrada)

cat("\n=== OBJETO SEURAT FINAL ===\n")

print(obj)

cat("\nDimensiones:\n")
print(dim(obj))

cat("\nIdentidades activas:\n")
print(table(Idents(obj)))

cat("\nColumnas de metadata:\n")
print(colnames(obj[[]]))

cat("\nCapas RNA:\n")
print(Layers(obj[["RNA"]]))

stopifnot(
  nrow(obj) == 29733L,
  ncol(obj) == 100064L,
  length(unique(Idents(obj))) == 24L
)

for (capa in c("counts", "data")) {

  mat <- LayerData(
    obj,
    assay = "RNA",
    layer = capa
  )

  cat("\nCapa:", capa, "\n")

  print(class(mat))
  print(dim(mat))

  if (inherits(mat, "IterableMatrix")) {

    cat("Orden BPCells:",
        BPCells::storage_order(mat),
        "\n")
  }

  print(as.matrix(mat[1:5, 1:5]))
}

cat("\n=== PAQUETES ===\n")

paquetes <- c(
  "Seurat",
  "SeuratObject",
  "BPCells",
  "Matrix",
  "ggplot2",
  "edgeR",
  "DESeq2",
  "limma",
  "BiocManager",
  "MuSiC",
  "SingleCellExperiment",
  "presto"
)

for (p in paquetes) {

  cat(
    p, ":",
    if (requireNamespace(p, quietly = TRUE))
      as.character(packageVersion(p))
    else
      "NO INSTALADO",
    "\n"
  )
}

cat("\n[A09 PREFLIGHT] OK\n")
