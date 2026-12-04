
# ============================================================
# BIOINFORMATICA II - GSE176078
# A/06a local - ScaleData y PCA
# Contingencia Windows / Positron
# ============================================================

options(stringsAsFactors = FALSE, scipen = 999)

set.seed(42)

library(Seurat)
library(SeuratObject)
library(BPCells)
library(ggplot2)

future::plan(future::sequential)

# 1. Rutas ---------------------------------------------------

stopifnot(file.exists("README.md"))

base <- "data/processed/GSE176078/contingencia_local"

entrada <- file.path(base, "seurat_a05_local.rds")

salida <- file.path(base, "seurat_a06a_pca_local.rds")

docs <- paste0(
  "docs/A_Analisis_SingleCell/",
  "contingencia_local/06a_pca"
)

figs <- paste0(
  "figures/A_Analisis_SingleCell/",
  "contingencia_local/06a_pca"
)

dir.create(docs, recursive = TRUE, showWarnings = FALSE)
dir.create(figs, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(entrada))

if (file.exists(salida)) {
  stop("Ya existe el objeto A06a. No se sobrescribe.")
}

inicio <- Sys.time()

# 2. Recuperar A05 -------------------------------------------

cat("\n[A06a LOCAL] Leyendo objeto normalizado\n")

obj <- readRDS(entrada)

DefaultAssay(obj) <- "RNA"

stopifnot(
  identical(as.integer(dim(obj)), c(29733L, 100064L)),
  all(c("counts", "data") %in% Layers(obj[["RNA"]])),
  length(VariableFeatures(obj)) == 2000L
)

hvg <- read.csv(
  "docs/A_Analisis_SingleCell/05_comparacion_hvg/01_hvg_2000.csv"
)$gene

stopifnot(identical(VariableFeatures(obj), hvg))

# Comprobar lectura de la capa normalizada
normal <- LayerData(obj, assay = "RNA", layer = "data")

muestra <- as.matrix(normal[1:500, 1:10])

stopifnot(
  all(is.finite(muestra)),
  any(muestra > 0)
)

rm(normal, muestra)
gc()

# 3. Escalar SOLO los 2000 HVG --------------------------------

cat("\n[A06a LOCAL] Iniciando ScaleData\n")

obj <- ScaleData(
  obj,
  features = hvg,
  verbose = TRUE
)

cat("\n[A06a LOCAL] ScaleData completado\n")

escalado <- LayerData(
  obj,
  assay = "RNA",
  layer = "scale.data"
)

stopifnot(
  identical(as.integer(dim(escalado)), c(2000L, 100064L))
)

rm(escalado)
gc()

# 4. PCA -----------------------------------------------------

cat("\n[A06a LOCAL] Iniciando PCA\n")

obj <- RunPCA(
  obj,
  features = hvg,
  npcs = 30,
  approx = TRUE,
  seed.use = 42,
  verbose = TRUE
)

pca <- Embeddings(obj, reduction = "pca")

stopifnot(
  identical(as.integer(dim(pca)), c(100064L, 30L)),
  all(is.finite(pca))
)

cat("\n[A06a LOCAL] PCA completado\n")

# 5. Elbow Plot ----------------------------------------------

p <- ElbowPlot(obj, ndims = 30) +
  ggtitle("GSE176078 - PCA local - 2000 HVG") +
  theme_classic()

ggsave(
  file.path(figs, "01_elbow_pca_local.png"),
  plot = p,
  width = 9,
  height = 6,
  dpi = 180
)

# 6. Varianza explicada --------------------------------------

desv <- Stdev(obj[["pca"]])

varianza <- data.frame(
  PC = seq_along(desv),
  desviacion_estandar = desv,
  varianza = desv^2,
  porcentaje_relativo_30_PC =
    100 * desv^2 / sum(desv^2)
)

write.csv(
  varianza,
  file.path(docs, "01_varianza_pca.csv"),
  row.names = FALSE
)

# 7. Liberar capa escalada del objeto derivado ----------------
# No se necesita scale.data para FindNeighbors ni FindClusters.
# Se conserva el objeto A05 y las capas counts/data.
# La capa escalada puede reproducirse mediante este script.

obj[["RNA"]]$scale.data <- NULL

gc()

# 8. Guardar punto de recuperacion ---------------------------

cat("\n[A06a LOCAL] Guardando objeto PCA\n")

temporal <- paste0(salida, ".tmp")

saveRDS(obj, temporal)

stopifnot(file.rename(temporal, salida))

# 9. Documentar ejecucion ------------------------------------

fin <- Sys.time()

resumen <- data.frame(
  entorno = "Windows_Positron",
  genes = nrow(obj),
  celulas = ncol(obj),
  hvg = length(VariableFeatures(obj)),
  pcs_calculados = ncol(pca),
  pcs_a_utilizar = 20,
  semilla = 42,
  minutos = as.numeric(
    difftime(fin, inicio, units = "mins")
  )
)

write.csv(
  resumen,
  file.path(docs, "02_resumen_pca.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "03_sessionInfo.txt")
)

writeLines(
  c(
    "# A/06a - Reconstruccion local PCA",
    "",
    "- Entrada: objeto normalizado A05 local.",
    "- Se utilizan los 2000 HVG seleccionados en Kutral.",
    "- ScaleData exclusivamente sobre estos HVG.",
    "- RunPCA: 30 componentes, approx=TRUE, semilla 42.",
    "- No se eliminan genes ni celulas del objeto.",
    "- Se retira scale.data despues del PCA para ahorrar RAM.",
    "- Los embeddings PCA permanecen disponibles.",
    "- Los porcentajes de varianza son relativos a los 30 PC.",
    "- No se ha ejecutado clustering ni UMAP.",
    "- No se sobrescriben resultados de Kutral."
  ),
  file.path(docs, "04_metodologia.md")
)

print(resumen)

cat("\n[A06a LOCAL] COMPLETADO\n")
cat("Objeto:", salida, "\n")
