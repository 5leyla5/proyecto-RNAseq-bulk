# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C01 - Preparacion exclusiva de donantes TEST
# ============================================================

inicio <- Sys.time()

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Seurat)
  library(BPCells)
  library(Matrix)
})

cat("\n[C01] Preparando donantes TEST\n")

# 1. Rutas --------------------------------------------------

entrada <- paste0(
  "data/processed/GSE176078/A08/",
  "windows_20261204_112143_2880/",
  "seurat_a08_final_r02.rds"
)

particion <- "docs/B_Referencia_Celular/02_particion"

b <- "data/processed/GSE176078/B"

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

ref_path <- file.path(
  b,
  "06_referencias_definitivas/01_referencias_congeladas.rds"
)

docs <- "docs/C_Pseudobulk_Deconvolucion/01_preparacion_test"

proc <- "data/processed/GSE176078/C/01_test"

matriz_dir <- file.path(
  proc,
  "bpcells_counts_test"
)

meta_path <- file.path(
  proc,
  "metadata_test.rds"
)

stopifnot(
  file.exists(entrada),
  file.exists(ref_path),
  file.exists(file.path(b06, "B06_OK.txt")),
  file.exists(file.path(b06, "B06b_OK.txt"))
)

if (dir.exists(proc) || dir.exists(docs)) {
  stop("Existe una salida C01. Revisar antes de repetir.")
}

# 2. Verificar referencias congeladas -----------------------

manifiesto <- read.csv(
  file.path(b06, "05_manifiesto_integridad.csv")
)

stopifnot(
  all(file.exists(manifiesto$path)),
  identical(
    unname(tools::md5sum(manifiesto$path)),
    as.character(manifiesto$md5)
  )
)

ref <- readRDS(ref_path)

train <- sort(readLines(
  file.path(particion, "07_donantes_train.txt")
))

test <- sort(readLines(
  file.path(particion, "08_donantes_test.txt")
))

tipos <- ref$types

stopifnot(
  length(train) == 18L,
  length(test) == 8L,
  !anyDuplicated(train),
  !anyDuplicated(test),
  length(intersect(train, test)) == 0L,
  setequal(train, ref$train),
  setequal(test, ref$test_reserved),
  length(tipos) == 9L,
  identical(dim(ref$NNLS$A), c(450L, 9L))
)

cat("\nReferencias B06 verificadas\n")

cat("\nDonantes TEST reservados:\n")
print(test)

# 3. Recuperar objeto original ------------------------------

obj <- readRDS(entrada)

stopifnot(
  identical(
    as.integer(dim(obj)),
    c(29733L, 100064L)
  ),
  "counts" %in% Layers(obj[["RNA"]])
)

meta <- obj[[]]

variables <- c(
  "Patient",
  "celltype_major",
  "subtype",
  "nCount_RNA",
  "nFeature_RNA"
)

stopifnot(
  all(variables %in% names(meta)),
  !anyDuplicated(rownames(meta)),
  setequal(unique(meta$Patient), c(train, test))
)

# 4. Seleccionar exclusivamente TEST ------------------------

meta_test <- meta[
  meta$Patient %in% test,
  variables,
  drop = FALSE
]

for (v in c("Patient", "celltype_major", "subtype")) {
  meta_test[[v]] <- as.character(meta_test[[v]])
}

stopifnot(
  nrow(meta_test) == 43971L,
  !anyNA(meta_test),
  setequal(unique(meta_test$Patient), test),
  !any(meta_test$Patient %in% train),
  setequal(unique(meta_test$celltype_major), tipos)
)

meta_train <- readRDS(
  file.path(b, "03_train/metadata_train.rds")
)

stopifnot(
  nrow(meta_train) == 56093L,
  length(intersect(
    rownames(meta_train),
    rownames(meta_test)
  )) == 0L
)

rm(meta_train)

# 5. Extraer conteos originales -----------------------------

counts <- LayerData(
  obj,
  assay = "RNA",
  layer = "counts"
)

stopifnot(
  identical(
    as.integer(dim(counts)),
    c(29733L, 100064L)
  ),
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts))
)

idx <- match(
  rownames(meta_test),
  colnames(counts)
)

stopifnot(!anyNA(idx))

counts_test <- counts[, idx, drop = FALSE]

stopifnot(
  identical(
    as.integer(dim(counts_test)),
    c(29733L, 43971L)
  ),
  identical(
    colnames(counts_test),
    rownames(meta_test)
  ),
  all(ref$NNLS$genes %in% rownames(counts_test))
)

rm(obj, counts, meta)
gc()

# 6. Guardar matriz TEST independiente ----------------------

dir.create(proc, recursive = TRUE)

BPCells::write_matrix_dir(
  mat = counts_test,
  dir = matriz_dir,
  overwrite = FALSE
)

mat <- BPCells::open_matrix_dir(matriz_dir)

stopifnot(
  identical(dimnames(mat), dimnames(counts_test)),
  identical(
    as.integer(dim(mat)),
    c(29733L, 43971L)
  )
)

# 7. Comprobar bibliotecas celulares -------------------------

bibliotecas <- as.numeric(colSums(mat))

stopifnot(
  length(bibliotecas) == 43971L,
  all(is.finite(bibliotecas)),
  all(bibliotecas > 0),
  all(bibliotecas == floor(bibliotecas)),
  identical(
    bibliotecas,
    as.numeric(colSums(counts_test))
  ),
  all(bibliotecas == meta_test$nCount_RNA)
)

meta_test$library_size_UMI <- bibliotecas

# 8. Verificar conteos exactos por bloques -------------------

tam_bloque <- 250L

inicios <- seq.int(
  1L,
  ncol(mat),
  by = tam_bloque
)

for (i in seq_along(inicios)) {

  columnas <- seq.int(
    inicios[i],
    min(inicios[i] + tam_bloque - 1L, ncol(mat))
  )

  original <- as(
    counts_test[, columnas, drop = FALSE],
    "dgCMatrix"
  )

  guardado <- as(
    mat[, columnas, drop = FALSE],
    "dgCMatrix"
  )

  stopifnot(
    identical(original@p, guardado@p),
    identical(original@i, guardado@i),
    identical(original@x, guardado@x),
    all(is.finite(guardado@x)),
    all(guardado@x >= 0),
    all(guardado@x == floor(guardado@x))
  )

  rm(original, guardado)

  if (i %% 25L == 0L || i == length(inicios)) {

    cat(
      "Bloques validados:",
      i, "/", length(inicios), "\n"
    )

    gc()
  }
}

# 9. Guardar metadatos --------------------------------------

saveRDS(meta_test, meta_path)

write.csv(
  data.frame(
    cell_id = rownames(meta_test),
    meta_test,
    check.names = FALSE
  ),
  file.path(proc, "metadata_test.csv"),
  row.names = FALSE
)

# 10. Auditar cobertura -------------------------------------

cobertura <- table(
  Patient = factor(
    meta_test$Patient,
    levels = test
  ),
  celltype_major = factor(
    meta_test$celltype_major,
    levels = tipos
  )
)

resumen_tipos <- data.frame(
  celltype_major = tipos,
  n_cells = as.integer(colSums(cobertura)),
  donantes_ge1 = as.integer(colSums(cobertura >= 1)),
  donantes_ge50 = as.integer(colSums(cobertura >= 50))
)

esperado <- read.csv(
  file.path(
    particion,
    "04_cobertura_por_tipo_y_conjunto.csv"
  )
)

comparacion <- merge(
  resumen_tipos,
  esperado,
  by = "celltype_major",
  all = TRUE
)

stopifnot(
  nrow(comparacion) == 9L,
  !anyNA(comparacion),
  sum(cobertura) == 43971L,
  all(comparacion$n_cells == comparacion$cells_test),
  all(comparacion$donantes_ge1 == comparacion$test_ge1),
  all(comparacion$donantes_ge50 == comparacion$test_ge50)
)

por_donante <- data.frame(
  Patient = test,
  n_cells = as.integer(rowSums(cobertura)),
  tipos_presentes = as.integer(rowSums(cobertura > 0)),
  tipos_ausentes = as.integer(rowSums(cobertura == 0))
)

# 11. Resumen general ---------------------------------------

resumen <- data.frame(
  dataset = "GSE176078",
  conjunto = "test",
  n_genes = nrow(mat),
  n_cells = ncol(mat),
  n_donantes = length(test),
  n_tipos = length(tipos),
  donantes_train_incluidos = 0L,
  total_UMI = sum(bibliotecas),
  mediana_UMI = median(bibliotecas),
  bloques_validados = length(inicios),
  conteos_identicos_origen = TRUE,
  normalizacion = FALSE,
  seleccion_genes = FALSE,
  filtrado_adicional = FALSE
)

# 12. Guardar documentacion ---------------------------------

dir.create(docs, recursive = TRUE)

guardar <- function(x, nombre) {
  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(resumen, "01_resumen_test.csv")

guardar(resumen_tipos, "02_cobertura_test.csv")

guardar(
  as.data.frame(cobertura),
  "03_cobertura_donante_tipo.csv"
)

guardar(por_donante, "04_resumen_por_donante.csv")

guardar(comparacion, "05_validacion_cobertura_B02.csv")

guardar(
  manifiesto,
  "06_integridad_referencias_B06.csv"
)

writeLines(
  c(
    "# C01 - Preparacion exclusiva TEST",
    "",
    "Se utiliza la particion congelada en B02.",
    "Ocho donantes y 43971 celulas TEST.",
    "Se conservan los 29733 genes originales.",
    "Se mantienen las nueve anotaciones celulares.",
    "",
    "No se aplica normalizacion ni filtrado adicional.",
    "No se seleccionan nuevos marcadores.",
    "No se modifica ninguna referencia B06.",
    "",
    "Se verifica igualdad exacta de conteos por bloques.",
    "Se contrasta la cobertura con B02.",
    "Se conservan los tipos ausentes como ausencia real.",
    "",
    "Los metadatos celula-nivel y matrices permanecen",
    "fuera de Git bajo data/processed/.",
    "",
    "C01 prepara los datos para construir mezclas en C02.",
    "",
    "Tran et al. (2023):",
    "https://doi.org/10.1038/s41467-023-41385-5"
  ),
  file.path(docs, "07_metodologia.md")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(docs, "08_sessionInfo.txt")
)

# 13. Validacion final --------------------------------------

stopifnot(
  identical(readRDS(meta_path), meta_test),
  identical(
    colnames(mat),
    rownames(meta_test)
  ),
  identical(
    unname(tools::md5sum(manifiesto$path)),
    as.character(manifiesto$md5)
  )
)

cat("\n=== RESUMEN TEST ===\n")
print(resumen, row.names = FALSE)

cat("\n=== COBERTURA POR TIPO ===\n")
print(resumen_tipos, row.names = FALSE)

cat("\n=== COBERTURA POR DONANTE ===\n")
print(por_donante, row.names = FALSE)

cat(
  "\nMinutos:",
  as.numeric(difftime(
    Sys.time(),
    inicio,
    units = "mins"
  )),
  "\n"
)

writeLines("OK", file.path(docs, "C01_OK.txt"))

cat("\n[C01] COMPLETADO\n")
