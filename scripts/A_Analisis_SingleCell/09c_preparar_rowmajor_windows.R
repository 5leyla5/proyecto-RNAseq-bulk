# ============================================================
# BIOINFORMATICA II
# A09c - Preparar BPCells row-major en Windows
# Resolucion definitiva 0.2
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

library(Seurat)
library(BPCells)

stopifnot(file.exists("README.md"))

# 1. Rutas ----------------------------------------------------

base <- "data/processed/GSE176078"

entrada <- file.path(
  base,
  "A08/windows_20261204_112143_2880",
  "seurat_a08_final_r02.rds"
)

local <- file.path(base, "A09")

docs <- paste0(
  "docs/A_Analisis_SingleCell/",
  "09_marcadores_r02/02_rowmajor"
)

dir.create(
  local,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

marca <- file.path(docs, "A09c_OK.txt")

salida <- file.path(
  local,
  "seurat_a09_rowmajor_r02.rds"
)

dir_filas <- file.path(
  local,
  "bpcells_data_rowmajor_r02"
)

dir_temp <- file.path(
  local,
  "_tmp_rowmajor"
)

stopifnot(file.exists(entrada))

if (file.exists(marca) ||
    file.exists(salida) ||
    dir.exists(dir_filas)) {
  stop("Ya existe una salida A09c. Revisar antes de repetir.")
}

dir.create(
  dir_temp,
  recursive = TRUE,
  showWarnings = FALSE
)

hash_antes <- unname(
  tools::md5sum(entrada)
)

# 2. Abrir objeto definitivo --------------------------------

cat("\n[A09c] Abriendo objeto definitivo\n")

obj <- readRDS(entrada)

stopifnot(
  inherits(obj, "Seurat"),
  identical(
    as.integer(dim(obj)),
    c(29733L, 100064L)
  ),
  length(unique(Idents(obj))) == 24L
)

ids_originales <- Idents(obj)

metadata_original <- obj[[]]

mat <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  inherits(mat, "IterableMatrix"),
  as.character(
    BPCells::storage_order(mat)
  ) == "col"
)

cat("Genes:", nrow(mat), "\n")
cat("Celulas:", ncol(mat), "\n")
cat("Clusters:", length(unique(Idents(obj))), "\n")

# 3. Crear copia por filas -----------------------------------

cat("\n[A09c] Preparando almacenamiento por filas\n")

filas <- BPCells::transpose_storage_order(

  matrix = mat,

  outdir = dir_filas,

  tmpdir = dir_temp,

  sort_bytes = 268435456L
)

stopifnot(
  identical(
    as.character(
      BPCells::storage_order(filas)
    ),
    "row"
  ),
  identical(dim(mat), dim(filas)),
  identical(rownames(mat), rownames(filas)),
  identical(colnames(mat), colnames(filas))
)

# 4. Validacion numerica -------------------------------------

cat("\n[A09c] Verificando valores numericos\n")

set.seed(42)

genes <- sort(
  sample.int(nrow(mat), 200L)
)

celulas <- sort(
  sample.int(ncol(mat), 500L)
)

antes <- as.matrix(
  mat[genes, celulas, drop = FALSE]
)

despues <- as.matrix(
  filas[genes, celulas, drop = FALSE]
)

stopifnot(
  all(is.finite(antes)),
  all(is.finite(despues)),
  sum(antes > 0) > 0,
  identical(dimnames(antes), dimnames(despues))
)

diferencia <- max(
  abs(antes - despues)
)

stopifnot(diferencia == 0)

cat("Valores comparados:", length(antes), "\n")
cat("Valores no cero:", sum(antes > 0), "\n")
cat("Diferencia maxima:", diferencia, "\n")

# 5. Reemplazar capa DATA en una copia ------------------------

obj[["RNA"]]$data <- filas

stopifnot(
  identical(Idents(obj), ids_originales),
  identical(obj[[]], metadata_original),
  identical(
    as.integer(dim(obj)),
    c(29733L, 100064L)
  ),
  all(
    c("counts", "data") %in%
      Layers(obj[["RNA"]])
  )
)

verificacion <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  as.character(
    BPCells::storage_order(verificacion)
  ) == "row"
)

# 6. Guardar y reabrir ----------------------------------------

cat("\n[A09c] Guardando copia derivada\n")

temporal <- paste0(salida, ".tmp")

saveRDS(obj, temporal)

stopifnot(
  file.rename(temporal, salida)
)

rm(obj, filas, verificacion)
gc()

prueba <- readRDS(salida)

mat_prueba <- LayerData(
  prueba,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  identical(Idents(prueba), ids_originales),
  identical(prueba[[]], metadata_original),
  as.character(
    BPCells::storage_order(mat_prueba)
  ) == "row",
  identical(
    as.integer(dim(prueba)),
    c(29733L, 100064L)
  )
)

reabierto <- as.matrix(
  mat_prueba[
    genes,
    celulas,
    drop = FALSE
  ]
)

stopifnot(
  max(abs(antes - reabierto)) == 0
)

# 7. Integridad del objeto original --------------------------

hash_despues <- unname(
  tools::md5sum(entrada)
)

stopifnot(
  identical(hash_antes, hash_despues)
)

# 8. Guardar controles ---------------------------------------

controles <- data.frame(

  indicador = c(
    "Genes",
    "Celulas",
    "Clusters",
    "Valores_comparados",
    "Valores_no_cero",
    "Diferencia_maxima",
    "Objeto_original_modificado",
    "Identidades_modificadas",
    "Metadata_modificada"
  ),

  valor = c(
    nrow(prueba),
    ncol(prueba),
    length(unique(Idents(prueba))),
    length(antes),
    sum(antes > 0),
    diferencia,
    0,
    0,
    0
  )
)

write.csv(
  controles,
  file.path(docs, "01_controles_A09c.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    archivo = c(entrada, salida),
    md5 = unname(
      tools::md5sum(c(entrada, salida))
    )
  ),
  file.path(docs, "02_integridad_archivos.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene_index = genes,
    gene = rownames(mat)[genes]
  ),
  file.path(docs, "03_genes_verificados.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    cell_index = celulas,
    cell = colnames(mat)[celulas]
  ),
  file.path(docs, "04_celulas_verificadas.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# A09c - Preparacion row-major",
    "",
    "Objeto derivado de A08, resolucion 0.2.",
    "Se conserva la capa counts.",
    "Se reorganiza fisicamente la capa RNA/data.",
    "No se recalcula normalizacion ni clustering.",
    "Se verifican 100000 valores de expresion.",
    "La comprobacion numerica es muestral.",
    "No se demuestra igualdad exhaustiva de la matriz.",
    "El objeto original permanece intacto.",
    "Ejecucion local Windows mediante BPCells."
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

# 9. Resultado final -----------------------------------------

cat("\n====================================\n")
cat("A09c - PREPARACION ROW-MAJOR\n")
cat("====================================\n\n")

print(controles, row.names = FALSE)

cat("\nOrden original: col\n")
cat("Orden nuevo: row\n")
cat("Reapertura del objeto: OK\n")

cat("\nObjeto generado:\n")
cat(salida, "\n")

cat(
  "\nTiempo en segundos:",
  round(
    as.numeric(
      difftime(Sys.time(), inicio, units = "secs")
    ),
    2
  ),
  "\n"
)

writeLines("OK", marca)

cat("\n[A09c] COMPLETADO\n")
