# R05: armonizacion definitiva GSE255359.
# Objetivo E: aplicacion exploratoria.
# No modifica referencias congeladas.
# No ajusta modelos.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

proc <- "data/processed/GSE255359/R05_armonizacion"

dir.create(
  proc,
  recursive = TRUE,
  showWarnings = FALSE
)

ref_path <- "data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds"

counts_path <- "data/raw/GSE255359/GSE255359_RAW_RNAseq_counts.csv.gz"

map_path <- file.path(
  out, "60_mapeo_definitivo.csv"
)

sample_path <- file.path(
  out, "15_cruce_muestras_validado.csv"
)

coverage_path <- file.path(
  out, "62_cobertura_definitiva.csv"
)

integrity_path <- file.path(
  out, "66_integridad_R04e_03b.csv"
)

ref <- readRDS(ref_path)

sce_path <- ref$MuSiC$sce_path

paths <- c(
  ref_path,
  sce_path,
  counts_path,
  map_path,
  sample_path,
  coverage_path,
  integrity_path
)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

stopifnot(
  unname(tools::md5sum(ref_path)) ==
    "efc045af80485c84410984012fe35fdc",
  unname(tools::md5sum(sce_path)) ==
    ref$MuSiC$md5
)

prev_integrity <- read.csv(
  integrity_path,
  colClasses = "character"
)

stopifnot(
  all(file.exists(prev_integrity$path)),
  identical(
    unname(tools::md5sum(
      prev_integrity$path
    )),
    prev_integrity$md5
  )
)

cat("[R05] Integridad fuentes: OK\n")

# 1. Referencias congeladas

sce <- readRDS(sce_path)

genes_sc <- rownames(sce)

markers <- ref$NNLS$genes

A <- ref$NNLS$A

tipos <- ref$types

stopifnot(
  inherits(sce, "SingleCellExperiment"),
  "counts" %in% assayNames(sce),
  nrow(sce) == 29733L,
  ncol(sce) == 56093L,
  length(markers) == 450L,
  length(tipos) == 9L,
  identical(rownames(A), markers),
  setequal(colnames(A), tipos),
  !anyDuplicated(genes_sc),
  !anyDuplicated(markers),
  all(is.finite(A)),
  all(A >= 0)
)

donantes <- as.character(
  colData(sce)[[ref$MuSiC$params$samples]]
)

tipos_sc <- as.character(
  colData(sce)[[ref$MuSiC$params$clusters]]
)

stopifnot(
  setequal(unique(donantes), ref$train),
  setequal(unique(tipos_sc), tipos),
  length(intersect(
    unique(donantes),
    ref$test_reserved
  )) == 0L
)

cat("[R05] Referencias TRAIN: OK\n")

# 2. Datos originales

x <- read.csv(
  gzfile(counts_path),
  check.names = FALSE,
  colClasses = "character"
)

stopifnot(
  nrow(x) == 60708L,
  ncol(x) == 109L,
  "geneID" %in% names(x),
  !anyDuplicated(names(x)),
  !anyDuplicated(x$geneID),
  !anyNA(x$geneID)
)

# 3. Mapeo definitivo

map <- read.csv(
  map_path,
  check.names = FALSE,
  colClasses = "character"
)

stopifnot(
  all(c(
    "gen_referencia",
    "ensembl",
    "geneID_bulk",
    "aprobado",
    "estado"
  ) %in% names(map)),
  nrow(map) == 20835L,
  all(map$aprobado == "TRUE"),
  all(map$estado == "resuelto_presente"),
  !anyDuplicated(map$gen_referencia),
  !anyDuplicated(map$ensembl),
  !anyDuplicated(map$geneID_bulk),
  !anyNA(map$geneID_bulk),
  !anyNA(map$gen_referencia),
  all(map$gen_referencia %in% genes_sc)
)

idx <- match(
  map$geneID_bulk,
  x$geneID
)

stopifnot(
  !anyNA(idx),
  identical(
    x$geneID[idx],
    map$geneID_bulk
  )
)

# 4. Cohorte definitiva

samples <- read.csv(
  sample_path,
  colClasses = "character",
  check.names = FALSE
)

stopifnot(
  nrow(samples) == 108L,
  !anyDuplicated(samples$GSM),
  !anyDuplicated(samples$columna_original),
  setequal(
    names(x)[names(x) != "geneID"],
    samples$columna_original
  )
)

base <- samples[
  samples$momento_candidato == "BASE",
]

post <- samples[
  samples$momento_candidato == "POST",
]

stopifnot(
  nrow(base) == 76L,
  nrow(post) == 32L,
  all(base$tratamiento_GEO == "none"),
  !anyDuplicated(base$paciente_candidato),
  length(intersect(
    base$GSM,
    post$GSM
  )) == 0L
)

# 5. Conteos originales BASE

Y_original <- vapply(
  x[base$columna_original],
  as.numeric,
  numeric(nrow(x))
)

rownames(Y_original) <- x$geneID
colnames(Y_original) <- base$GSM

stopifnot(
  all(is.finite(Y_original)),
  all(Y_original >= 0),
  all(Y_original == floor(Y_original)),
  all(colSums(Y_original) > 0)
)

library_original <- colSums(Y_original)

# 6. Matriz armonizada

Y <- Y_original[
  idx,
  ,
  drop = FALSE
]

rownames(Y) <- map$gen_referencia

stopifnot(
  nrow(Y) == 20835L,
  ncol(Y) == 76L,
  !anyDuplicated(rownames(Y)),
  !anyDuplicated(colnames(Y)),
  all(colSums(Y) > 0),
  identical(colnames(Y), base$GSM)
)

# 7. Entrada MuSiC
# Mantener el orden de genes del SCE.

genes_music <- genes_sc[
  genes_sc %in% rownames(Y)
]

Y_music <- Y[
  genes_music,
  ,
  drop = FALSE
]

stopifnot(
  nrow(Y_music) == 20835L,
  ncol(Y_music) == 76L,
  identical(
    rownames(Y_music),
    genes_music
  )
)

# No modificar el SCE original.
# MuSiC recibira conteos crudos.

# 8. Entrada NNLS
# Conservar escala de la firma congelada.

genes_nnls <- markers[
  markers %in% rownames(Y)
]

A_nnls <- A[
  genes_nnls,
  tipos,
  drop = FALSE
]

Y_nnls <- Y[
  genes_nnls,
  ,
  drop = FALSE
]

stopifnot(
  length(genes_nnls) == 436L,
  nrow(A_nnls) == 436L,
  ncol(A_nnls) == 9L,
  ncol(Y_nnls) == 76L,
  identical(
    rownames(A_nnls),
    rownames(Y_nnls)
  ),
  identical(colnames(A_nnls), tipos),
  qr(A_nnls)$rank == 9L,
  all(colSums(Y_nnls) > 0)
)

# 9. Control de calidad por muestra

qc <- data.frame(
  GSM = base$GSM,
  paciente_candidato =
    base$paciente_candidato,
  conteos_originales =
    as.numeric(library_original),
  conteos_armonizados =
    as.numeric(colSums(Y)),
  porcentaje_conteos_retenidos =
    100 * colSums(Y) / library_original,
  genes_originales_detectados =
    colSums(Y_original > 0),
  genes_music_detectados =
    colSums(Y_music > 0),
  genes_nnls_detectados =
    colSums(Y_nnls > 0)
)

write.csv(
  qc,
  file.path(out, "69_QC_cohorte_BASE.csv"),
  row.names = FALSE
)

# 10. Cobertura definitiva

resumen <- data.frame(
  referencia = c("NNLS450", "SCE_MuSiC"),
  genes_originales = c(450L, 29733L),
  genes_compartidos = c(
    nrow(Y_nnls),
    nrow(Y_music)
  ),
  genes_detectados = c(
    sum(rowSums(Y_nnls > 0) > 0),
    sum(rowSums(Y_music > 0) > 0)
  ),
  muestras = c(
    ncol(Y_nnls),
    ncol(Y_music)
  )
)

resumen$cobertura_porcentaje <-
  100 * resumen$genes_compartidos /
  resumen$genes_originales

stopifnot(
  identical(
    as.integer(resumen$genes_compartidos),
    c(436L, 20835L)
  ),
  identical(
    as.integer(resumen$genes_detectados),
    c(424L, 19362L)
  )
)

write.csv(
  resumen,
  file.path(out, "70_resumen_armonizacion.csv"),
  row.names = FALSE
)

write.csv(
  base,
  file.path(out, "71_cohorte_BASE_definitiva.csv"),
  row.names = FALSE
)

write.csv(
  post,
  file.path(out, "72_cohorte_POST_reservada.csv"),
  row.names = FALSE
)

# 11. Guardar objeto reproducible

bundle <- list(
  dataset = "GSE255359",
  scope = "exploratorio_BASE",
  metadata = base,
  map = map,
  counts = Y,
  library_size_original = library_original,
  reference_md5 = unname(
    tools::md5sum(ref_path)
  ),
  NNLS = list(
    config_id = ref$NNLS$config_id,
    A = A_nnls,
    Y = Y_nnls,
    genes = genes_nnls,
    types = tipos
  ),
  MuSiC = list(
    Y = Y_music,
    genes = genes_music,
    sce_path = sce_path,
    sce_md5 = ref$MuSiC$md5,
    version = ref$MuSiC$version,
    commit = ref$MuSiC$commit,
    params = ref$MuSiC$params
  )
)

bundle_path <- file.path(
  proc,
  "01_entradas_deconvolucion.rds"
)

saveRDS(
  bundle,
  bundle_path
)

# Verificar que el objeto se puede recuperar.

check <- readRDS(bundle_path)

stopifnot(
  identical(check$metadata, base),
  identical(check$NNLS$A, A_nnls),
  identical(check$NNLS$Y, Y_nnls),
  identical(check$MuSiC$Y, Y_music)
)

rm(check)

# 12. Decision formal de elegibilidad

writeLines(
  c(
    "# Decision de elegibilidad GSE255359",
    "",
    "Elegible para aplicacion exploratoria.",
    "Cohorte principal: 76 muestras BASE.",
    "Cohorte reservada: 32 muestras POST.",
    "Metodo principal: MuSiC.",
    "Metodo alternativo: NNLS U50_S4_N50.",
    "Se mantienen nueve tipos celulares.",
    "Referencias congeladas de 18 donantes TRAIN.",
    "No se incorporan donantes TEST.",
    "",
    "Cobertura NNLS: 436 de 450 marcadores.",
    "Cobertura SCE: 20835 de 29733 genes.",
    "Rango NNLS: 9 de 9.",
    "",
    "Limitaciones:",
    "Sin proporciones celulares reales de referencia.",
    "Deduplicacion UMI no confirmada.",
    "Anotacion genomica original no confirmada.",
    "Diferencias tecnologicas bulk y single-cell.",
    "IGKC e IGLV1-51 sin deteccion en 108 muestras.",
    "Interpretar plasmablastos con especial cautela.",
    "Metadatos moleculares individuales insuficientes.",
    "Discrepancias documentales entre GEO y publicacion.",
    "",
    "No constituye validacion clinica externa.",
    "No se realiza inferencia causal de tratamiento.",
    "No se imputan conteos ni se modifican referencias.",
    "No se normalizan los datos en esta etapa."
  ),
  file.path(out, "73_decision_elegibilidad.md")
)

# 13. Integridad y trazabilidad

stopifnot(
  identical(
    md5_before,
    tools::md5sum(paths)
  )
)

all_paths <- c(paths, bundle_path)

write.csv(
  data.frame(
    path = all_paths,
    md5 = unname(
      tools::md5sum(all_paths)
    ),
    bytes = file.info(all_paths)$size
  ),
  file.path(out, "74_integridad_R05.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(out, "75_sessionInfo.txt")
)

# 14. Resultados

cat("\n=== COHORTE DEFINITIVA ===\n")
cat("BASE:", nrow(base), "\n")
cat("POST reservadas:", nrow(post), "\n")

cat("\n=== MATRIZ ORIGINAL BASE ===\n")
print(dim(Y_original))

cat("\n=== MATRIZ ARMONIZADA ===\n")
print(dim(Y))

cat("\n=== ENTRADAS MUSIC ===\n")
print(dim(Y_music))

cat("\n=== ENTRADAS NNLS ===\n")
print(dim(Y_nnls))

cat("\n=== FIRMA NNLS ===\n")
print(dim(A_nnls))
cat("Rango:", qr(A_nnls)$rank, "\n")

cat("\n=== COBERTURA FINAL ===\n")
print(resumen, row.names = FALSE)

cat("\n=== QC MUESTRAS BASE ===\n")
print(summary(qc[, 3:8]))

cat("\n=== OBJETO GENERADO ===\n")
cat(bundle_path, "\n")

cat(
  "Tamano MB:",
  round(
    file.info(bundle_path)$size / 1024^2,
    2
  ),
  "\n"
)

cat("\nMD5 objeto:\n")
print(tools::md5sum(bundle_path))

cat("\nIntegridad final MD5: OK\n")
cat("\n[R05] COMPLETADO\n")