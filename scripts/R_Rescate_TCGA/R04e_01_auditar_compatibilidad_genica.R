# R04e_01: auditoria de compatibilidad genica.
# No modifica referencias congeladas.
# No realiza normalizacion ni deconvolucion.
# El mapeo GDC existente se utiliza como diagnostico.

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
})

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

map_path <- paste0(
  "docs/E_Analisis_Bulk/13_armonizacion_genica/",
  "01_mapeo_genes_compartidos.csv"
)

counts_path <- paste0(
  "data/raw/GSE255359/",
  "GSE255359_RAW_RNAseq_counts.csv.gz"
)

sample_path <- file.path(
  out, "15_cruce_muestras_validado.csv"
)

ref <- readRDS(ref_path)
sce_path <- ref$MuSiC$sce_path

paths <- c(
  ref_path,
  sce_path,
  map_path,
  counts_path,
  sample_path
)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

stopifnot(
  identical(
    unname(tools::md5sum(sce_path)),
    ref$MuSiC$md5
  ),
  length(ref$train) == 18L,
  length(ref$test_reserved) == 8L,
  length(ref$types) == 9L,
  length(intersect(
    ref$train,
    ref$test_reserved
  )) == 0L
)

cat("[R04e_01] MD5 SCE: OK\n")

# 1. Inspeccion SCE congelado

sce <- readRDS(sce_path)

stopifnot(
  inherits(sce, "SingleCellExperiment"),
  "counts" %in% assayNames(sce)
)

genes_sc <- rownames(sce)

stopifnot(
  !is.null(genes_sc),
  !anyNA(genes_sc),
  all(nzchar(genes_sc)),
  !anyDuplicated(genes_sc)
)

params <- ref$MuSiC$params

sample_field <- params$samples
cluster_field <- params$clusters

stopifnot(
  length(sample_field) == 1L,
  length(cluster_field) == 1L,
  sample_field %in% colnames(colData(sce)),
  cluster_field %in% colnames(colData(sce))
)

donantes <- as.character(
  colData(sce)[[sample_field]]
)

tipos <- as.character(
  colData(sce)[[cluster_field]]
)

stopifnot(
  !anyNA(donantes),
  !anyNA(tipos),
  setequal(unique(donantes), ref$train),
  setequal(unique(tipos), ref$types),
  length(intersect(
    unique(donantes),
    ref$test_reserved
  )) == 0L
)

cat("\n=== SCE CONGELADO ===\n")
print(dim(sce))

cat("Campo donante:", sample_field, "\n")
cat("Campo celular:", cluster_field, "\n")
cat("Donantes:", length(unique(donantes)), "\n")
cat("Donantes TEST encontrados: 0\n")

print(table(tipos))

write.csv(
  as.data.frame(
    table(donante = donantes, tipo = tipos)
  ),
  file.path(out, "23_sce_donantes_tipos.csv"),
  row.names = FALSE
)

# 2. Matriz original GSE255359

x <- read.csv(
  gzfile(counts_path),
  check.names = FALSE,
  colClasses = "character"
)

stopifnot(
  "geneID" %in% names(x),
  !anyDuplicated(names(x)),
  !anyDuplicated(x$geneID),
  !anyNA(x$geneID)
)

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

base_cols <- samples$columna_original[
  samples$momento_candidato == "BASE"
]

stopifnot(
  length(base_cols) == 76L,
  all(base_cols %in% names(x)),
  !anyDuplicated(base_cols)
)

# Diagnostico BASE; no seleccion definitiva.

Y <- vapply(
  x[base_cols],
  as.numeric,
  numeric(nrow(x))
)

stopifnot(
  all(is.finite(Y)),
  all(Y >= 0),
  all(Y == floor(Y))
)

ids <- x$geneID

strip_version <- function(v) {
  sub("\\.[0-9]+$", "", v)
}

valid_ens <- grepl(
  "^ENSG[0-9]+(\\.[0-9]+)?$",
  ids
)

par_y <- grepl("_PAR_Y$", ids)

ids_clean <- rep(NA_character_, length(ids))

ids_clean[valid_ens] <-
  strip_version(ids[valid_ens])

stopifnot(
  !anyDuplicated(ids_clean[valid_ens])
)

# 3. Mapeo diagnostico previo

mp <- read.csv(
  map_path,
  colClasses = "character",
  check.names = FALSE
)

stopifnot(
  all(c(
    "gene_symbol",
    "gene_id_GDC"
  ) %in% names(mp))
)

mp2 <- unique(data.frame(
  ens = strip_version(mp$gene_id_GDC),
  symbol = mp$gene_symbol
))

mp2 <- mp2[
  !is.na(mp2$ens) &
  !is.na(mp2$symbol) &
  nzchar(mp2$symbol) &
  grepl("^ENSG[0-9]+$", mp2$ens),
]

amb_ens <- duplicated(mp2$ens) |
  duplicated(mp2$ens, fromLast = TRUE)

amb_symbol <- duplicated(mp2$symbol) |
  duplicated(mp2$symbol, fromLast = TRUE)

ambiguos <- mp2[amb_ens | amb_symbol, ]

write.csv(
  ambiguos,
  file.path(out, "24_mapeos_ambiguos.csv"),
  row.names = FALSE
)

map_ok <- mp2[!amb_ens & !amb_symbol, ]

stopifnot(
  !anyDuplicated(map_ok$ens),
  !anyDuplicated(map_ok$symbol)
)

idx <- match(ids_clean, map_ok$ens)

symbols <- map_ok$symbol[idx]

stopifnot(
  !anyDuplicated(symbols[!is.na(symbols)])
)

# 4. Registro de todos los genes originales

markers <- as.character(ref$NNLS$genes)
A <- ref$NNLS$A

stopifnot(
  length(markers) == 450L,
  !anyDuplicated(markers),
  identical(rownames(A), markers),
  setequal(colnames(A), ref$types),
  all(is.finite(A)),
  all(A >= 0)
)

n_detect <- rowSums(Y > 0)

gene_audit <- data.frame(
  geneID_original = ids,
  ensembl_sin_version = ids_clean,
  PAR_Y = par_y,
  simbolo = symbols,
  estado = ifelse(
    par_y,
    "PAR_Y_no_armonizado",
    ifelse(
      !valid_ens,
      "formato_no_convencional",
      ifelse(
        ids_clean %in% ambiguos$ens,
        "mapeo_ambiguo",
        ifelse(
          is.na(symbols),
          "sin_mapeo_disponible",
          "mapeado_univoco"
        )
      )
    )
  ),
  marcador_NNLS = symbols %in% markers,
  presente_SCE = symbols %in% genes_sc,
  BASE_n_detectado = n_detect,
  BASE_porcentaje_detectado =
    100 * n_detect / length(base_cols)
)

write.csv(
  gene_audit,
  file.path(out, "25_auditoria_genes_completa.csv"),
  row.names = FALSE
)

# 5. Cobertura NNLS

idx_marker <- match(markers, symbols)

nnls_audit <- data.frame(
  marcador = markers,
  geneID_original = ids[idx_marker],
  mapeado = !is.na(idx_marker),
  BASE_n_detectado = n_detect[idx_marker]
)

nnls_audit$detectado_alguna_BASE <-
  !is.na(nnls_audit$BASE_n_detectado) &
  nnls_audit$BASE_n_detectado > 0

write.csv(
  nnls_audit,
  file.path(out, "26_cobertura_NNLS450.csv"),
  row.names = FALSE
)

keep <- nnls_audit$mapeado

A_reducida <- A[keep, , drop = FALSE]

stopifnot(all(colSums(A) > 0))

# La masa retenida NO representa el numero
# de marcadores originalmente seleccionados
# por cada tipo celular.

senal <- data.frame(
  tipo_celular = colnames(A),
  suma_original = colSums(A),
  suma_mapeada = colSums(A_reducida),
  porcentaje_senal_retenida =
    100 * colSums(A_reducida) / colSums(A),
  porcentaje_senal_detectada_BASE =
    100 * colSums(
      A[nnls_audit$detectado_alguna_BASE, ,
        drop = FALSE]
    ) / colSums(A)
)

write.csv(
  senal,
  file.path(out, "27_senal_NNLS_por_tipo.csv"),
  row.names = FALSE
)

diagnostico_A <- function(M, nombre) {

  s <- svd(M, nu = 0, nv = 0)$d

  data.frame(
    matriz = nombre,
    genes = nrow(M),
    tipos = ncol(M),
    rango = qr(M)$rank,
    condicionamiento =
      if (min(s) > 0) max(s) / min(s) else Inf
  )
}

diag_A <- rbind(
  diagnostico_A(A, "NNLS_original"),
  diagnostico_A(A_reducida, "NNLS_mapeada")
)

write.csv(
  diag_A,
  file.path(out, "28_diagnostico_matriz_NNLS.csv"),
  row.names = FALSE
)

# 6. Cobertura del SCE de MuSiC
# Cobertura por el mapa disponible.
# No equivale al universo definitivo que
# utilizara music_prop.

idx_sc <- match(genes_sc, symbols)

sc_audit <- data.frame(
  gen_SCE = genes_sc,
  geneID_original = ids[idx_sc],
  mapeado = !is.na(idx_sc),
  BASE_n_detectado = n_detect[idx_sc]
)

sc_audit$detectado_alguna_BASE <-
  !is.na(sc_audit$BASE_n_detectado) &
  sc_audit$BASE_n_detectado > 0

write.csv(
  sc_audit,
  file.path(out, "29_cobertura_genes_SCE.csv"),
  row.names = FALSE
)

# 7. Resumen de cobertura

resumen <- data.frame(
  referencia = c("NNLS450", "SCE_MuSiC"),
  genes_originales = c(
    length(markers),
    length(genes_sc)
  ),
  genes_mapeados = c(
    sum(nnls_audit$mapeado),
    sum(sc_audit$mapeado)
  ),
  genes_detectados_BASE = c(
    sum(nnls_audit$detectado_alguna_BASE),
    sum(sc_audit$detectado_alguna_BASE)
  )
)

resumen$porcentaje_mapeado <-
  100 * resumen$genes_mapeados /
  resumen$genes_originales

resumen$porcentaje_detectado_BASE <-
  100 * resumen$genes_detectados_BASE /
  resumen$genes_originales

write.csv(
  resumen,
  file.path(out, "30_resumen_compatibilidad.csv"),
  row.names = FALSE
)

# 8. Version y parametros de MuSiC

desc <- packageDescription("MuSiC")

cat("\n=== MUSIC INSTALADO ===\n")

campos <- c(
  "Package",
  "Version",
  "RemoteSha",
  "GithubSHA1",
  "RemoteRepo",
  "RemoteUsername"
)

print(desc[intersect(campos, names(desc))])

cat("\nCommit esperado:\n")
print(ref$MuSiC$commit)

reporte_music <- capture.output({

  print(desc[intersect(campos, names(desc))])

  cat("\nCommit esperado:\n")
  print(ref$MuSiC$commit)

  cat("\nParametros congelados:\n")
  str(params, max.level = 2)

  cat("\nAssays SCE:\n")
  print(assayNames(sce))

  cat("\nDimensiones:\n")
  print(dim(sce))
})

writeLines(
  reporte_music,
  file.path(out, "31_configuracion_MuSiC.txt")
)

# 9. Inspeccion de firmas originales
# Para localizar la pertenencia de los
# marcadores por tipo sin inferirla.

firma_path <- paste0(
  "data/processed/GSE176078/B/",
  "05b_firmas/01_firmas_candidatas.rds"
)

if (file.exists(firma_path)) {

  firma_md5 <- tools::md5sum(firma_path)

  firmas <- readRDS(firma_path)

  reporte_firmas <- capture.output({
    cat("MD5:", unname(firma_md5), "\n")
    str(
      firmas,
      max.level = 3,
      list.len = 15,
      vec.len = 4
    )
  })

  writeLines(
    reporte_firmas,
    file.path(out, "32_estructura_firmas.txt")
  )

  stopifnot(identical(
    firma_md5,
    tools::md5sum(firma_path)
  ))

  cat("\n=== ESTRUCTURA FIRMAS ===\n")
  cat(paste(reporte_firmas, collapse = "\n"))

  rm(firmas)
}

# 10. Integridad y documentacion

stopifnot(identical(
  md5_before,
  tools::md5sum(paths)
))

write.csv(
  data.frame(
    path = paths,
    md5 = unname(md5_before)
  ),
  file.path(out, "33_integridad_fuentes.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R04e_01: auditoria genica",
    "",
    "Mapeo GDC previo utilizado solo como diagnostico.",
    "El universo del mapa procede del analisis TCGA.",
    "No constituye una anotacion genomica exhaustiva.",
    "Los mapeos ambiguos no se resuelven arbitrariamente.",
    "Los identificadores PAR_Y permanecen registrados.",
    "La deteccion BASE se evalua sin excluir muestras.",
    "La senal NNLS retenida no equivale a pertenencia de marcadores.",
    "No se modifican referencias ni parametros congelados.",
    "No se ajustan modelos.",
    "No se establece elegibilidad definitiva."
  ),
  file.path(out, "34_metodologia_R04e.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(out, "35_sessionInfo.txt")
)

cat("\n\n=== ESTADOS MAPEO ===\n")
print(table(gene_audit$estado))

cat("\n=== RESUMEN COMPATIBILIDAD ===\n")
print(resumen, row.names = FALSE)

cat("\n=== MARCADORES NNLS SIN MAPEO ===\n")
print(
  nnls_audit[!nnls_audit$mapeado, ],
  row.names = FALSE
)

cat("\n=== SENAL NNLS POR TIPO ===\n")
print(senal, row.names = FALSE)

cat("\n=== DIAGNOSTICO MATRIZ NNLS ===\n")
print(diag_A, row.names = FALSE)

cat("\n=== MUSIC PARAMETROS ===\n")
str(params, max.level = 2)

cat("\nIntegridad MD5 final: OK\n")

cat("\n[R04e_01] COMPLETADO\n")