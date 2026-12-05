paquetes <- c(
  "renv",
  "Matrix",
  "Seurat",
  "SeuratObject",
  "BPCells",
  "ggplot2",
  "MuSiC",
  "nnls",
  "SingleCellExperiment",
  "SummarizedExperiment",
  "Biobase",
  "TOAST",
  "MCMCpack",
  "remotes",
  "rmarkdown",
  "knitr",
  "base64enc",
  "BiocManager"
)

resultado <- do.call(
  rbind,
  lapply(paquetes, function(p) {

    disponible <- requireNamespace(
      p,
      quietly = TRUE
    )

    data.frame(
      paquete = p,
      instalado = disponible,
      version = if (disponible)
        as.character(packageVersion(p))
      else NA_character_
    )
  })
)

cat("\n=== VERSION DE R ===\n")
print(R.version.string)

cat("\n=== BIBLIOTECAS ===\n")
print(.libPaths())

cat("\n=== PAQUETES INSTALADOS ===\n")
print(resultado, row.names = FALSE)

cat("\n=== VERSION Y ORIGEN MUSIC ===\n")

if (requireNamespace("MuSiC", quietly = TRUE)) {

  d <- packageDescription("MuSiC")

  print(d[c(
    "Version",
    "RemoteType",
    "RemoteUsername",
    "RemoteRepo",
    "RemoteRef",
    "RemoteSha"
  )])
}

cat("\n=== ESTADO RENV ===\n")

renv::status()
