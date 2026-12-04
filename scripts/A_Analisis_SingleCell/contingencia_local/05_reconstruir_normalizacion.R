
# ============================================================
# BIOINFORMATICA II - GSE176078
# A/05 - Reconstruccion local de normalizacion
# Contingencia por indisponibilidad de Kutral
# Windows / Positron
# ============================================================

options(stringsAsFactors = FALSE, scipen = 999)

set.seed(42)

library(Seurat)
library(SeuratObject)
library(BPCells)
library(Matrix)

# 1. Rutas ----------------------------------------------------

stopifnot(file.exists("README.md"))

base <- "data/processed/GSE176078"

entrada <- file.path(
  base, "seurat_qc_inicial.rds"
)

ruta_bp <- file.path(
  base, "bpcells_counts"
)

ruta_hvg <- paste0(
  "docs/A_Analisis_SingleCell/",
  "05_comparacion_hvg/01_hvg_2000.csv"
)

salida <- file.path(
  base, "contingencia_local"
)

docs <- paste0(
  "docs/A_Analisis_SingleCell/",
  "contingencia_local/05_normalizacion"
)

dir.create(salida, recursive = TRUE, showWarnings = FALSE)
dir.create(docs, recursive = TRUE, showWarnings = FALSE)

archivo_final <- file.path(
  salida, "seurat_a05_local.rds"
)

if (file.exists(archivo_final)) {
  stop("Ya existe el objeto de salida. No se sobrescribe.")
}

stopifnot(
  file.exists(entrada),
  dir.exists(ruta_bp),
  file.exists(ruta_hvg)
)

# 2. Registrar entorno ---------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "01_sessionInfo.txt")
)

inicio <- Sys.time()

cat("\n[A05 LOCAL] Inicio:", format(inicio), "\n")

# 3. Recuperar objeto QC -------------------------------------

obj <- readRDS(entrada)

stopifnot(
  inherits(obj, "Seurat"),
  identical(as.integer(dim(obj)), c(29733L, 100064L)),
  length(unique(obj$Patient)) == 26L,
  length(unique(obj$celltype_major)) == 9L,
  all(obj$nFeature_RNA > 200),
  all(obj$nCount_RNA > 250),
  all(obj$percent.mt < 20)
)

DefaultAssay(obj) <- "RNA"

# 4. Verificar y vincular BPCells local -----------------------

matriz <- BPCells::open_matrix_dir(ruta_bp)

conteos <- LayerData(
  obj, assay = "RNA", layer = "counts"
)

stopifnot(
  identical(rownames(conteos), rownames(matriz)),
  identical(colnames(conteos), colnames(matriz)),
  identical(
    as.matrix(conteos[1:500, 1:10]),
    as.matrix(matriz[1:500, 1:10])
  )
)

# Usar explicitamente la matriz ubicada en el disco B:
obj[["RNA"]]$counts <- matriz

rm(conteos, matriz)
gc()

cat("\n[A05 LOCAL] Conteos y QC verificados\n")

# 5. Recuperar HVG seleccionados en Kutral --------------------

hvg <- read.csv(ruta_hvg)

stopifnot(
  nrow(hvg) == 2000L,
  anyDuplicated(hvg$gene) == 0L,
  all(hvg$gene %in% rownames(obj))
)

# 6. Normalizacion -------------------------------------------

cat("\n[A05 LOCAL] Iniciando LogNormalize\n")

obj <- NormalizeData(
  obj,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

stopifnot(
  all(c("counts", "data") %in% Layers(obj[["RNA"]]))
)

# 7. Conservar capa normalizada en disco ----------------------

normal <- LayerData(
  obj, assay = "RNA", layer = "data"
)

ruta_normal <- file.path(
  salida, "bpcells_normalizado"
)

if (dir.exists(ruta_normal)) {
  stop("Ya existe almacenamiento normalizado. Revisar.")
}

cat("\n[A05 LOCAL] Guardando capa normalizada BPCells\n")

BPCells::write_matrix_dir(
  mat = normal,
  dir = ruta_normal
)

normal_disco <- BPCells::open_matrix_dir(ruta_normal)

stopifnot(
  identical(dim(normal), dim(normal_disco)),
  identical(rownames(normal), rownames(normal_disco)),
  identical(colnames(normal), colnames(normal_disco)),
  isTRUE(all.equal(
    as.matrix(normal[1:500, 1:10]),
    as.matrix(normal_disco[1:500, 1:10]),
    tolerance = 1e-7
  ))
)

obj[["RNA"]]$data <- normal_disco

rm(normal, normal_disco)
gc()

# 8. Asignar los mismos HVG de Kutral -------------------------

VariableFeatures(obj) <- hvg$gene

stopifnot(
  length(VariableFeatures(obj)) == 2000L,
  identical(VariableFeatures(obj), hvg$gene),
  ncol(obj) == 100064L,
  nrow(obj) == 29733L
)

# 9. Guardar objeto ------------------------------------------

cat("\n[A05 LOCAL] Guardando objeto Seurat\n")

temporal <- paste0(archivo_final, ".tmp")

saveRDS(obj, temporal)

stopifnot(file.rename(temporal, archivo_final))

# 10. Documentar resultados ----------------------------------

fin <- Sys.time()

resumen <- data.frame(
  entorno = "Windows_Pos itron",
  genes = nrow(obj),
  celulas = ncol(obj),
  donantes = length(unique(obj$Patient)),
  tipos_celulares = length(unique(obj$celltype_major)),
  hvg = length(VariableFeatures(obj)),
  origen_hvg = "A05_Kutral_GitHub",
  normalizacion = "LogNormalize",
  factor_escala = 10000,
  semilla = 42,
  version_R = as.character(getRversion()),
  version_Seurat = as.character(packageVersion("Seurat")),
  version_BPCells = as.character(packageVersion("BPCells")),
  minutos = as.numeric(difftime(fin, inicio, units = "mins"))
)

resumen$entorno <- "Windows_Positron"

write.csv(
  resumen,
  file.path(docs, "02_resumen_normalizacion.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# A/05 - Reconstruccion local",
    "",
    "- Sin filtrado adicional.",
    "- Conteos crudos conservados.",
    "- LogNormalize con factor 10000.",
    "- HVG recuperados desde A/05 publicado en GitHub.",
    "- No se recalcula el ranking vst.",
    "- Entorno diferente al utilizado en Kutral.",
    "- Resultados exploratorios, no entrenamiento B."
  ),
  file.path(docs, "03_metodologia.md")
)

print(resumen)

cat("\n[A05 LOCAL] COMPLETADO\n")
cat("Objeto:", archivo_final, "\n")
