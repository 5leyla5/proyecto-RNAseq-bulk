# ============================================================
# B/05f.1 - Instalacion y validacion de MuSiC
# ============================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

options(timeout = 600)

cat("\n[B05f.1] Preparando MuSiC\n")

# Registrar versiones existentes

protegidos <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "BPCells",
  "ggplot2",
  "SingleCellExperiment",
  "SummarizedExperiment",
  "Biobase",
  "nnls"
)

versiones <- function(paquetes) {
  sapply(paquetes, function(p) {
    if (requireNamespace(p, quietly = TRUE)) {
      as.character(packageVersion(p))
    } else {
      NA_character_
    }
  })
}

antes <- versiones(protegidos)

cat("\nVersion de Bioconductor:\n")
print(BiocManager::version())

# 1. Dependencias CRAN

for (p in c("remotes", "MCMCpack")) {

  if (!requireNamespace(p, quietly = TRUE)) {

    cat("\nInstalando:", p, "\n")

    install.packages(
      p,
      dependencies = NA,
      type = "binary"
    )
  }

  stopifnot(requireNamespace(p, quietly = TRUE))
}

# 2. Dependencia Bioconductor

if (!requireNamespace("TOAST", quietly = TRUE)) {

  cat("\nInstalando TOAST\n")

  BiocManager::install(
    "TOAST",
    ask = FALSE,
    update = FALSE,
    dependencies = NA,
    type = "binary"
  )
}

stopifnot(requireNamespace("TOAST", quietly = TRUE))

# 3. MuSiC desde el repositorio oficial

if (!requireNamespace("MuSiC", quietly = TRUE)) {

  cat("\nInstalando MuSiC desde GitHub\n")

  remotes::install_github(
    "xuranw/MuSiC",
    dependencies = NA,
    upgrade = "never",
    build_vignettes = FALSE
  )
}

# 4. Validar instalacion

library(MuSiC)

stopifnot(
  "music_prop" %in% getNamespaceExports("MuSiC"),
  "music_basis" %in% getNamespaceExports("MuSiC")
)

paquetes <- unique(c(
  protegidos,
  "BiocManager",
  "remotes",
  "TOAST",
  "MCMCpack",
  "MuSiC"
))

registro <- data.frame(
  paquete = paquetes,
  version = unname(versiones(paquetes))
)

stopifnot(!anyNA(registro$version))

despues <- versiones(protegidos)

comparacion <- data.frame(
  paquete = protegidos,
  antes = unname(antes),
  despues = unname(despues),
  sin_cambios = unname(antes == despues)
)

# 5. Guardar trazabilidad

docs <- paste0(
  "docs/B_Referencia_Celular/",
  "05f_MuSiC/01_instalacion"
)

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  registro,
  file.path(docs, "01_versiones_paquetes.csv"),
  row.names = FALSE
)

write.csv(
  comparacion,
  file.path(docs, "02_comparacion_versiones.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "03_sessionInfo.txt")
)

desc <- packageDescription("MuSiC")

campos <- c(
  "Package",
  "Version",
  "RemoteRepo",
  "RemoteUsername",
  "RemoteRef",
  "RemoteSha"
)

writeLines(
  capture.output(print(desc[campos])),
  file.path(docs, "04_version_GitHub_MuSiC.txt")
)

cat("\n=== PAQUETES INSTALADOS ===\n")

print(registro, row.names = FALSE)

cat("\n=== CONTROL DE VERSIONES ===\n")

print(comparacion, row.names = FALSE)

cat("\n=== VERSION MUSIC ===\n")

print(desc[campos])

cat("\n=== ARGUMENTOS MUSIC_PROP ===\n")

print(args(MuSiC::music_prop))

cat("\n=== ARGUMENTOS MUSIC_BASIS ===\n")

print(args(MuSiC::music_basis))

stopifnot(all(comparacion$sin_cambios))

writeLines(
  "OK",
  file.path(docs, "B05f1_OK.txt")
)

cat("\n[B05f.1] COMPLETADO\n")
