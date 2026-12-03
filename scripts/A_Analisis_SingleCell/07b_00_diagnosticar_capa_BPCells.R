# Bioinformatica II | A/07b paso 00 | Diagnostico de orientacion BPCells
# Reproducible desde la raiz del proyecto, en una sesion limpia.
# No modifica el objeto ni crea pruebas de expresion diferencial.
options(stringsAsFactors = FALSE, scipen = 999)
stopifnot(file.exists("README.md"))
req <- c("Seurat", "SeuratObject", "BPCells")
faltan <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))
base <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(base)) base <- file.path("data", "processed")
entrada <- file.path(base, "GSE176078", "seurat_a06_hvg2000.rds")
if (!file.exists(entrada)) stop("Objeto no encontrado: ", entrada)
carpeta <- file.path("docs", "A_Analisis_SingleCell", "07b_preflight_BPCells")
dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
cat("[A07b-preflight] Leyendo ", entrada, "\n", sep="")
obj <- readRDS(entrada)
if (!inherits(obj, "Seurat")) stop("La entrada no es un objeto Seurat")
if (!identical(as.integer(dim(obj)), c(29733L, 100064L))) stop("Dimensiones inesperadas")
if (length(levels(SeuratObject::Idents(obj))) != 32L) stop("No son 32 clusters")
capas <- SeuratObject::Layers(obj[["RNA"]])
if (!all(c("data", "counts") %in% capas)) stop("Faltan capas RNA esperadas")
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
es_bp <- inherits(mat, "IterableMatrix")
orden <- if (es_bp) {
  tryCatch(as.character(BPCells::storage_order(mat)),
           error = function(e) paste0("ERROR: ", conditionMessage(e)))
} else {
  "no aplica (no IterableMatrix)"
}
# Muestra muy pequena: no convertir toda la matriz a densa.
trozo <- as.matrix(mat[1:2, 1:2, drop = FALSE])
if (!all(is.finite(trozo))) stop("Error leyendo la capa de expresion")
res <- data.frame(
  entrada = entrada, n_genes = nrow(obj), n_celulas = ncol(obj),
  n_clusters = length(levels(SeuratObject::Idents(obj))),
  clase_data = paste(class(mat), collapse = ";"),
  es_BPCells_IterableMatrix = es_bp,
  orden_almacenamiento = paste(orden, collapse=";"),
  destino = "diagnostico previo a FindAllMarkers; no DE ejecutado"
)
print(res, row.names = FALSE)
utils::write.csv(res, file.path(carpeta, "01_diagnostico_orden_capa.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(carpeta, "02_sessionInfo.txt"))
cat("[A07b-preflight] COMPLETADO; resultados guardados en ", carpeta, "\n", sep = "")
