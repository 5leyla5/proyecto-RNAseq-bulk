# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/05f.2 - Preparar referencia SingleCellExperiment
# GSE176078 - Exclusivamente TRAIN
# ============================================================

inicio <- Sys.time()

library(BPCells)
library(Matrix)
library(SingleCellExperiment)
library(MuSiC)

cat("\n[B05f.2] Preparando referencia MuSiC\n")

# 1. Rutas --------------------------------------------------

entrada <- "data/processed/GSE176078/B/03_train"

particion <- "docs/B_Referencia_Celular/02_particion"

docs <- "docs/B_Referencia_Celular/05f_MuSiC/02_referencia"

salida <- "data/processed/GSE176078/B/05f_MuSiC"

archivo_sce <- file.path(
  salida,
  "01_sce_train.rds"
)

stopifnot(
  file.exists(
    "docs/B_Referencia_Celular/05f_MuSiC/01_instalacion/B05f1_OK.txt"
  ),
  file.exists(
    "docs/B_Referencia_Celular/03_preparacion_train/B03_OK.txt"
  ),
  dir.exists(
    file.path(entrada, "bpcells_counts_train")
  ),
  file.exists(
    file.path(entrada, "metadata_train.rds")
  )
)

if (file.exists(archivo_sce)) {
  stop("La referencia SCE ya existe. Revisar antes de repetir.")
}

# 2. Recuperar datos TRAIN ---------------------------------

mat <- BPCells::open_matrix_dir(
  file.path(
    entrada,
    "bpcells_counts_train"
  )
)

meta <- readRDS(
  file.path(
    entrada,
    "metadata_train.rds"
  )
)

train <- readLines(
  file.path(
    particion,
    "07_donantes_train.txt"
  )
)

test <- readLines(
  file.path(
    particion,
    "08_donantes_test.txt"
  )
)

stopifnot(
  identical(
    as.integer(dim(mat)),
    c(29733L, 56093L)
  ),
  identical(
    colnames(mat),
    rownames(meta)
  ),
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L,
  setequal(unique(meta$Patient), train),
  !any(meta$Patient %in% test),
  !anyDuplicated(rownames(mat)),
  !anyDuplicated(colnames(mat)),
  !anyNA(meta)
)

cat("\nDatos TRAIN validados\n")

# 3. Convertir a matriz dispersa ----------------------------

cat("\nConvirtiendo BPCells a dgCMatrix\n")

counts <- as(mat, "dgCMatrix")

# 4. Calcular memoria de matriz dispersa --------------------

nnz <- sum(counts@x != 0)

bytes_estimados <- 12 * length(counts@x) +
  4 * (ncol(counts) + 1)

cat("Valores no cero:", nnz, "\n")

cat(
  "Memoria dispersa estimada (MiB):",
  round(bytes_estimados / 1024^2, 2),
  "\n"
)

stopifnot(
  nnz > 0,
  nnz < .Machine$integer.max
)


stopifnot(
  inherits(counts, "dgCMatrix"),
  identical(dim(counts), dim(mat)),
  identical(dimnames(counts), dimnames(mat)),
  length(counts@x) == nnz,
  all(is.finite(counts@x)),
  all(counts@x >= 0),
  all(counts@x == floor(counts@x)),
  sum(counts) == 412051903
)

cat(
  "Memoria real de counts:",
  format(object.size(counts), units = "auto"),
  "\n"
)

# 5. Validar tamanos de biblioteca -------------------------

stopifnot(
  identical(
    as.numeric(Matrix::colSums(counts)),
    as.numeric(meta$library_size_UMI)
  ),
  identical(
    as.numeric(Matrix::rowSums(counts)),
    as.numeric(rowSums(mat))
  )
)

# 6. Preparar metadatos -------------------------------------

variables <- c(
  "Patient",
  "celltype_major",
  "subtype",
  "nCount_RNA",
  "nFeature_RNA",
  "library_size_UMI"
)

stopifnot(
  all(variables %in% names(meta))
)

meta_sce <- meta[
  ,
  variables,
  drop = FALSE
]

meta_sce$Patient <- as.character(
  meta_sce$Patient
)

meta_sce$celltype_major <- as.character(
  meta_sce$celltype_major
)

meta_sce$subtype <- as.character(
  meta_sce$subtype
)

# 7. Construir SingleCellExperiment -------------------------

cat("\nConstruyendo SingleCellExperiment\n")

sce <- SingleCellExperiment(
  assays = list(
    counts = counts
  ),
  colData = S4Vectors::DataFrame(meta_sce)
)

stopifnot(
  inherits(sce, "SingleCellExperiment"),
  identical(
    as.integer(dim(sce)),
    c(29733L, 56093L)
  ),
  inherits(
    SummarizedExperiment::assay(sce, "counts"),
    "dgCMatrix"
  ),
  identical(
    colnames(sce),
    rownames(colData(sce))
  ),
  setequal(unique(sce$Patient), train),
  !any(sce$Patient %in% test),
  length(unique(sce$celltype_major)) == 9L,
  identical(assayNames(sce), "counts")
)

validObject(sce)

rm(counts, mat, meta, meta_sce)

gc()

# 8. Auditar cobertura --------------------------------------

tipos <- sort(
  unique(sce$celltype_major)
)

cobertura <- table(
  Patient = factor(
    sce$Patient,
    levels = sort(train)
  ),
  celltype_major = factor(
    sce$celltype_major,
    levels = tipos
  )
)

stopifnot(
  sum(cobertura) == 56093L,
  sum(cobertura > 0) == 133L,
  sum(cobertura >= 50) == 103L
)

# 9. Guardar referencia -------------------------------------

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\nGuardando referencia SCE\n")

saveRDS(
  sce,
  archivo_sce,
  compress = "gzip"
)

# 10. Resumen -----------------------------------------------

resumen <- data.frame(
  dataset = "GSE176078",
  conjunto = "train",
  clase = class(sce)[1],
  clase_counts = class(assay(sce, "counts"))[1],
  n_genes = nrow(sce),
  n_cells = ncol(sce),
  n_donantes = length(unique(sce$Patient)),
  n_tipos = length(tipos),
  n_perfiles = sum(cobertura > 0),
  total_UMI = sum(assay(sce, "counts")),
  valores_no_cero = nnz,
  donantes_test_incluidos = 0L,
  conteos_crudos = TRUE,
  normalizacion = FALSE,
  seleccion_genes = FALSE,
  filtrado_adicional = FALSE,
  archivo = archivo_sce
)

write.csv(
  resumen,
  file.path(docs, "01_resumen_SCE.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(cobertura),
  file.path(docs, "02_cobertura_donante_tipo.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    celltype_major = tipos,
    n_cells = as.integer(colSums(cobertura)),
    n_donantes = as.integer(
      colSums(cobertura > 0)
    )
  ),
  file.path(docs, "03_cobertura_por_tipo.csv"),
  row.names = FALSE
)

# 11. Registrar configuracion ------------------------------

write.csv(
  data.frame(
    parametro = c(
      "clusters",
      "samples",
      "markers",
      "cell_size",
      "ct.cov",
      "centered",
      "normalize"
    ),
    valor = c(
      "celltype_major",
      "Patient",
      "NULL",
      "NULL",
      "FALSE",
      "FALSE",
      "FALSE"
    )
  ),
  file.path(docs, "04_configuracion_MuSiC.csv"),
  row.names = FALSE
)

# 12. Metodologia -------------------------------------------

writeLines(
  c(
    "# B/05f.2 - Referencia SingleCellExperiment",
    "",
    "Se reutilizan exclusivamente los datos TRAIN de B03.",
    "Se conservan 29.733 genes y 56.093 celulas.",
    "18 donantes y nueve tipos celulares.",
    "",
    "La matriz BPCells se convierte a dgCMatrix.",
    "No se construye una matriz densa.",
    "",
    "Se verifican dimensiones, nombres, conteos enteros,",
    "sumas por gen, bibliotecas celulares y cobertura.",
    "",
    "Se mantienen las anotaciones celltype_major originales.",
    "No se utilizan clusters, HVG, PCA ni UMAP de A.",
    "",
    "No se seleccionan genes ni se normaliza la expresion.",
    "No se realiza filtrado adicional.",
    "",
    "La referencia completa TRAIN es un objeto de entrada.",
    "No debe utilizarse directamente para evaluar LODO.",
    "Cada fold excluira al donante de validacion antes",
    "de construir la referencia utilizada por MuSiC.",
    "",
    "Los ocho donantes TEST permanecen reservados.",
    "",
    "## Referencias",
    "",
    "Wang et al. (2019). Nature Communications 10:380.",
    "https://doi.org/10.1038/s41467-018-08023-x",
    "",
    "Documentacion oficial MuSiC 1.0.0:",
    "https://xuranw.github.io/MuSiC/articles/MuSiC.html",
    "",
    "https://xuranw.github.io/MuSiC/reference/music_prop.html",
    "",
    "## Limitaciones",
    "",
    "Todavia no se ha ejecutado la deconvolucion.",
    "La compatibilidad operativa y el consumo de memoria",
    "de music_prop se comprobaran mediante un piloto.",
    "La referencia contiene todos los perfiles observados."
  ),
  file.path(docs, "05_metodologia.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "06_sessionInfo.txt")
)

# 13. Mostrar resultados ------------------------------------

cat("\n=== OBJETO SINGLECELLEXPERIMENT ===\n")

show(sce)

cat("\n=== RESUMEN ===\n")

print(resumen, row.names = FALSE)

cat("\n=== COBERTURA POR TIPO CELULAR ===\n")

print(colSums(cobertura))

cat("\n=== TAMANO DEL ARCHIVO RDS ===\n")

print(
  round(
    file.info(archivo_sce)$size / 1024^2,
    2
  )
)

stopifnot(
  file.exists(archivo_sce),
  file.info(archivo_sce)$size > 0
)

# 14. Verificar lectura desde disco -------------------------

rm(sce)

gc()

sce_check <- readRDS(archivo_sce)

stopifnot(
  validObject(sce_check),
  identical(
    as.integer(dim(sce_check)),
    c(29733L, 56093L)
  ),
  inherits(
    assay(sce_check, "counts"),
    "dgCMatrix"
  ),
  sum(assay(sce_check, "counts")) == 412051903,
  setequal(unique(sce_check$Patient), train),
  !any(sce_check$Patient %in% test)
)

writeLines(
  "OK",
  file.path(docs, "B05f2_OK.txt")
)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

cat("\n[B05f.2] COMPLETADO\n")
cat("Referencia:", archivo_sce, "\n")
cat("Documentacion:", docs, "\n")
