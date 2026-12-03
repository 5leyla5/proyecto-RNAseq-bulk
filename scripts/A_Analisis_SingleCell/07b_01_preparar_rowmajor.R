# Bioinformatica II | A/07b paso 01 | Preparar la capa RNA/data para DE.
# Fecha: 2026-12-03 | Reproducible desde la raiz del proyecto.
# SOLO cambia el ORDEN FISICO de almacenamiento en una COPIA de data.
# No modifica el objeto A/06 original ni la capa RNA/counts.
# No realiza FindAllMarkers. Ejecutar mediante Slurm en Kutral.

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")
requeridos <- c("Seurat", "SeuratObject", "BPCells")
faltan <- requeridos[!vapply(requeridos, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Paquetes faltantes: ", paste(faltan, collapse = ", "))

base <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(base)) base <- file.path("data", "processed")
base <- file.path(base, "GSE176078")
entrada <- file.path(base, "seurat_a06_hvg2000.rds")
dir_filas <- file.path(base, "bpcells_data_rowmajor_hvg2000")
salida <- file.path(base, "seurat_a07b_rowmajor_hvg2000.rds")
docs <- file.path("docs", "A_Analisis_SingleCell", "07b_preparar_rowmajor")
dir.create(base, recursive = TRUE, showWarnings = FALSE)
dir.create(docs, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(entrada)) stop("Falta objeto original de A/06: ", entrada)
if (file.exists(salida)) stop("Ya existe RDS de salida; NO se sobrescribe: ", salida)

cat("[A07b01] Abriendo objeto ORIGINAL: ", entrada, "\n", sep = "")
obj <- readRDS(entrada)
stopifnot(inherits(obj, "Seurat"))
if (!identical(as.integer(dim(obj)), c(29733L, 100064L))) {
  stop("Dimensiones inesperadas: ", paste(dim(obj), collapse = " x "))
}
if (length(levels(SeuratObject::Idents(obj))) != 32L) stop("Esperabamos 32 clusters")
SeuratObject::DefaultAssay(obj) <- "RNA"
capas <- SeuratObject::Layers(obj[["RNA"]])
if (!all(c("counts", "data") %in% capas)) stop("Faltan capas de RNA")
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(mat, "IterableMatrix")) stop("La capa RNA/data no es BPCells")
orden <- as.character(BPCells::storage_order(mat))
if (!identical(orden, "col")) stop("Orden inesperado: ", orden, "; revisar antes de proceder")
cat("[A07b01] Dimensiones RNA/data: ",
    paste(as.integer(dim(mat)), collapse = " x "),
    "; dimensiones Seurat: ",
    paste(as.integer(dim(obj)), collapse = " x "), "\n", sep = "")
if (!identical(as.integer(dim(mat)), as.integer(dim(obj)))) {
  stop("Dimensiones reales diferentes entre RNA/data y Seurat")
}
cat("[A07b01] Almacenamiento actual: ", orden, "; creando copia ROW en ", dir_filas, "\n", sep="")

# Solo se prepara UNA copia persistente. No usamos /tmp para la transposicion.
# Si un intento anterior dejo una carpeta incompleta, se detiene; NUNCA se borra.
if (dir.exists(dir_filas)) {
  cat("[A07b01] Existe copia previa: intentando abrir y validar SIN sobrescribir\n")
  filas <- tryCatch(BPCells::open_matrix_dir(dir_filas),
                    error=function(e) stop("No se pudo abrir directorio existente: ", conditionMessage(e)))
} else {
  tmpdir <- file.path(base, "_tmp_a07b_rowmajor")
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  filas <- BPCells::transpose_storage_order(
    matrix = mat,
    outdir = dir_filas,
    tmpdir = tmpdir,
    sort_bytes = 268435456L
  )
  cat("[A07b01] Copia creada. Los temporales quedan en ", tmpdir,
      " (revisar antes de eliminarlos manualmente).\n", sep = "")
}

if (!identical(as.character(BPCells::storage_order(filas)), "row")) {
  stop("La nueva copia no tiene orden row")
}
if (!identical(as.integer(dim(filas)), as.integer(dim(mat)))) stop("Cambian dimensiones entre capas")
if (!identical(rownames(filas), rownames(mat)) ||
    !identical(colnames(filas), colnames(mat))) stop("Cambiaron nombres u orden de genes/celulas")

# Verificacion numerica SOLO de una submatriz pequena, nunca de los 29.733 x 100.064.
idx_genes <- unique(c(1L, 7L, 1000L, 8000L, nrow(mat)))
idx_cels <- unique(c(1L, 13L, 5000L, 30000L, ncol(mat)))
antes <- as.matrix(mat[idx_genes, idx_cels, drop=FALSE])
despues <- as.matrix(filas[idx_genes, idx_cels, drop=FALSE])
if (!isTRUE(all.equal(antes, despues, tolerance=0, check.attributes=TRUE))) {
  stop("La copia en row no coincide numericamente con la capa original")
}
rm(antes, despues)
cat("[A07b01] Validacion numerica 5x5 OK; orden ROW OK; identidades intactas\n")

# Se reemplaza la capa DATA de la COPIA EN MEMORIA, NO del objeto A/06 en disco.
obj[["RNA"]]$data <- filas
mat_ver <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!identical(as.character(BPCells::storage_order(mat_ver)), "row")) {
  stop("Seurat no conservo el orden de almacenamiento row")
}
if (!"counts" %in% SeuratObject::Layers(obj[["RNA"]])) {
  stop("Se perdio la capa de conteos originales")
}

# Guardado atomico del RDS nuevo; no se toca el de A/06.
temporal_rds <- paste0(salida, ".tmp_", Sys.getenv("SLURM_JOB_ID", unset = "manual"))
if (file.exists(temporal_rds)) stop("Ya existe temporal de guardado: ", temporal_rds)
saveRDS(obj, temporal_rds, compress = "gzip")
if (!file.rename(temporal_rds, salida)) stop("No se pudo renombrar RDS; revisar temporal: ", temporal_rds)
rm(obj)

# Prueba de reapertura y lectura del archivo que usara A/07b02.
prueba <- readRDS(salida)
mat_prueba <- SeuratObject::LayerData(prueba, assay = "RNA", layer = "data")
if (!identical(as.character(BPCells::storage_order(mat_prueba)), "row") ||
    !identical(as.integer(dim(prueba)), c(29733L, 100064L)) ||
    length(levels(SeuratObject::Idents(prueba))) != 32L) {
  stop("Fallo al reabrir el nuevo objeto A/07b")
}
rm(prueba)

resultado <- data.frame(
  objeto_original = entrada,
  objeto_derivado = salida,
  directorio_data_rowmajor = dir_filas,
  n_genes = 29733L, n_celulas = 100064L, n_clusters = 32L,
  orden_original = orden, orden_derivado = "row",
  validacion_submatriz = "identica 5x5; tolerance=0",
  analisis_diferencial_ejecutado = FALSE,
  stringsAsFactors = FALSE
)
utils::write.csv(resultado, file.path(docs, "01_validacion_rowmajor.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs, "02_sessionInfo.txt"))
writeLines(c(
  "# Objetivo A/07b01 - Preparacion BPCells row-major", "",
  "- Origen: data/processed/GSE176078/seurat_a06_hvg2000.rds (intacto).",
  "- Se reordena solo almacenamiento fisico de RNA/data con BPCells::transpose_storage_order().",
  "- No se aplica t(); las filas siguen siendo genes y las columnas celulas.",
  "- Se preservan las identidades de 32 clusters y la capa RNA/counts.",
  "- Se verifican dimensiones, nombres y 25 valores de expresion antes/despues.",
  "- El nuevo objeto apunta a un directorio BPCells persistente; NO mover ni borrar ese directorio.",
  "- No se ejecuta expresion diferencial: es preparacion para FindAllMarkers() en A/07b02.",
  "- La referencia predictiva del objetivo B usara donantes TRAIN, sin leakage."
), file.path(docs, "03_metodologia_rowmajor.md"))
cat("[A07b01] COMPLETADO. Resultado: ", salida, "\n", sep="")
print(resultado, row.names=FALSE)
