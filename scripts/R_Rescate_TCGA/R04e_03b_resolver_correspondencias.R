# R04e_03b: resolucion de correspondencias genicas.
# No modifica referencias congeladas ni ajusta modelos.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

ref_path <- "data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds"

counts_path <- "data/raw/GSE255359/GSE255359_RAW_RNAseq_counts.csv.gz"

hgnc_path <- "data/raw/annotations/R04e_03/hgnc_complete_set.txt"

gtf_path <- "data/raw/annotations/R04e_03/gencode.v36.annotation.gtf.gz"

gencode_path <- file.path(out, "47_anotacion_genes_GENCODE36.csv")
audit_path <- file.path(out, "25_auditoria_genes_completa.csv")
sample_path <- file.path(out, "15_cruce_muestras_validado.csv")
manifest_path <- file.path(out, "46_fuentes_anotacion.csv")

ref <- readRDS(ref_path)
sce_path <- ref$MuSiC$sce_path

paths <- c(
  ref_path, sce_path, counts_path,
  hgnc_path, gtf_path, gencode_path,
  audit_path, sample_path, manifest_path
)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

stopifnot(
  unname(tools::md5sum(ref_path)) ==
    "efc045af80485c84410984012fe35fdc",
  unname(tools::md5sum(sce_path)) ==
    ref$MuSiC$md5
)

manifest <- read.csv(
  manifest_path,
  colClasses = "character"
)

stopifnot(
  all(file.exists(manifest$path)),
  identical(
    unname(tools::md5sum(manifest$path)),
    manifest$md5
  )
)

cat("[R04e_03b] Integridad fuentes: OK\n")

# 1. Referencias originales

sce <- readRDS(sce_path)

genes_sc <- rownames(sce)
markers <- ref$NNLS$genes
A <- ref$NNLS$A

stopifnot(
  length(genes_sc) == 29733L,
  length(markers) == 450L,
  !anyDuplicated(genes_sc),
  !anyDuplicated(markers),
  all(markers %in% genes_sc),
  identical(rownames(A), markers),
  setequal(colnames(A), ref$types)
)

# 2. Matriz bulk y muestras BASE

x <- read.csv(
  gzfile(counts_path),
  check.names = FALSE,
  colClasses = "character"
)

samples <- read.csv(
  sample_path,
  colClasses = "character"
)

base <- samples[
  samples$momento_candidato == "BASE",
]

stopifnot(
  nrow(base) == 76L,
  nrow(x) == 60708L,
  !anyDuplicated(x$geneID),
  !anyDuplicated(base$GSM),
  !anyDuplicated(base$columna_original),
  all(base$columna_original %in% names(x)),
  all(base$tratamiento_GEO == "none")
)

strip_version <- function(v) {
  sub("\\.[0-9]+$", "", v)
}

valid_ens <- grepl(
  "^ENSG[0-9]+(\\.[0-9]+)?$",
  x$geneID
)

bulk_ids <- data.frame(
  geneID_bulk = x$geneID[valid_ens],
  ensembl = strip_version(x$geneID[valid_ens])
)

stopifnot(!anyDuplicated(bulk_ids$ensembl))

# 3. Mapeo previo

aud <- read.csv(
  audit_path,
  colClasses = "character"
)

old <- aud[aud$estado == "mapeado_univoco", ]

old <- data.frame(
  gen_referencia = old$simbolo,
  ensembl = strip_version(old$geneID_original),
  evidencia = "GDC_previo"
)

stopifnot(
  nrow(old) == 20280L,
  !anyDuplicated(old$gen_referencia),
  !anyDuplicated(old$ensembl)
)

# 4. Anotacion GENCODE

gencode <- read.csv(
  gencode_path,
  colClasses = "character"
)

gc <- data.frame(
  gen_referencia = gencode$gene_name,
  ensembl = strip_version(gencode$gene_id),
  evidencia = "GENCODE36_exacto"
)

# 5. Anotacion HGNC

hgnc <- read.delim(
  hgnc_path,
  sep = "\t",
  quote = "",
  comment.char = "",
  colClasses = "character",
  check.names = FALSE
)

stopifnot(all(c(
  "symbol", "status", "prev_symbol",
  "alias_symbol", "ensembl_gene_id"
) %in% names(hgnc)))

hgnc <- hgnc[
  !is.na(hgnc$status) &
  hgnc$status == "Approved" &
  !is.na(hgnc$ensembl_gene_id) &
  grepl("^ENSG[0-9]+$", hgnc$ensembl_gene_id),
]

hg_exact <- data.frame(
  gen_referencia = hgnc$symbol,
  ensembl = hgnc$ensembl_gene_id,
  evidencia = "HGNC_oficial"
)

expandir <- function(campo, etiqueta) {

  v <- hgnc[[campo]]
  v[is.na(v)] <- ""

  partes <- strsplit(v, "|", fixed = TRUE)

  data.frame(
    gen_referencia = trimws(
      unlist(partes, use.names = FALSE)
    ),
    ensembl = rep(
      hgnc$ensembl_gene_id,
      lengths(partes)
    ),
    evidencia = etiqueta
  )
}

hg_prev <- expandir(
  "prev_symbol", "HGNC_historico"
)

hg_alias <- expandir(
  "alias_symbol", "HGNC_alias"
)

# 6. Integrar evidencias

cand <- unique(rbind(
  old, gc, hg_exact, hg_prev, hg_alias
))

cand <- cand[
  !is.na(cand$gen_referencia) &
  !is.na(cand$ensembl) &
  nzchar(cand$gen_referencia) &
  grepl("^ENSG[0-9]+$", cand$ensembl) &
  cand$gen_referencia %in% genes_sc,
]

cand$presente_bulk <-
  cand$ensembl %in% bulk_ids$ensembl

write.csv(
  cand,
  file.path(out, "58_evidencias_mapeo_completo.csv"),
  row.names = FALSE
)

grupos <- split(cand, cand$gen_referencia)

cat("[R04e_03b] Resolviendo correspondencias...\n")

# 7. Resolver identidad sin utilizar expresion

resolver <- function(g) {

  d <- grupos[[g]]

  resultado <- function(
    id = NA_character_, regla, n = 0L
  ) {
    data.frame(
      gen_referencia = g,
      ensembl = id,
      regla = regla,
      n_candidatos = n
    )
  }

  if (is.null(d) || !nrow(d)) {
    return(resultado(regla = "sin_evidencia"))
  }

  ids <- unique(d$ensembl)

  obtener <- function(tipo) {
    unique(d$ensembl[d$evidencia == tipo])
  }

  oficial <- obtener("HGNC_oficial")
  exacto <- obtener("GENCODE36_exacto")
  previo <- obtener("GDC_previo")
  historico <- obtener("HGNC_historico")

  if (
    length(oficial) == 1L &&
    oficial %in% exacto &&
    all(previo %in% oficial) &&
    all(historico %in% oficial)
  ) {
    return(resultado(
      oficial,
      "HGNC_oficial_y_GENCODE",
      length(ids)
    ))
  }

  fuertes <- unique(c(
    oficial, exacto, previo, historico
  ))

  if (length(fuertes) == 1L) {
    return(resultado(
      fuertes,
      "evidencia_fuerte_univoca",
      length(ids)
    ))
  }

  if (length(fuertes) > 1L) {
    return(resultado(
      regla = "conflicto_anotacion",
      n = length(ids)
    ))
  }

  resultado(
    regla = "solo_alias_no_aprobado",
    n = length(ids)
  )
}

res <- do.call(
  rbind,
  lapply(genes_sc, resolver)
)

stopifnot(
  nrow(res) == length(genes_sc),
  !anyDuplicated(res$gen_referencia)
)

res$geneID_bulk <- bulk_ids$geneID_bulk[
  match(res$ensembl, bulk_ids$ensembl)
]

res$estado <- ifelse(
  is.na(res$ensembl),
  "no_resuelto",
  ifelse(
    is.na(res$geneID_bulk),
    "resuelto_ausente_bulk",
    "resuelto_presente"
  )
)

# 8. Evitar colisiones

valid <- res$estado == "resuelto_presente"

dup <- rep(FALSE, nrow(res))

dup[valid] <-
  duplicated(res$ensembl[valid]) |
  duplicated(
    res$ensembl[valid],
    fromLast = TRUE
  )

res$estado[dup] <- "colision_referencia"

res$aprobado <-
  res$estado == "resuelto_presente"

# 9. Evaluar deteccion BASE

Y <- vapply(
  x[base$columna_original],
  as.numeric,
  numeric(nrow(x))
)

stopifnot(
  all(is.finite(Y)),
  all(Y >= 0),
  all(Y == floor(Y))
)

n_detect <- rowSums(Y > 0)

idx <- match(res$geneID_bulk, x$geneID)

res$BASE_n_detectado <- n_detect[idx]

res$BASE_n_detectado[!res$aprobado] <-
  NA_integer_

res$detectado_BASE <-
  res$aprobado &
  !is.na(res$BASE_n_detectado) &
  res$BASE_n_detectado > 0

res$marcador_NNLS <-
  res$gen_referencia %in% markers

map <- res[res$aprobado, ]

stopifnot(
  !anyDuplicated(map$gen_referencia),
  !anyDuplicated(map$ensembl),
  !anyDuplicated(map$geneID_bulk)
)

write.csv(
  res,
  file.path(out, "59_resolucion_genes_completa.csv"),
  row.names = FALSE
)

write.csv(
  map,
  file.path(out, "60_mapeo_definitivo.csv"),
  row.names = FALSE
)

# 10. Comparar con el mapa previo

old_idx <- match(
  old$gen_referencia,
  res$gen_referencia
)

comparacion <- data.frame(
  gen_referencia = old$gen_referencia,
  ensembl_previo = old$ensembl,
  ensembl_nuevo = res$ensembl[old_idx],
  estado_nuevo = res$estado[old_idx],
  aprobado_nuevo = res$aprobado[old_idx]
)

comparacion$cambio <- ifelse(
  is.na(comparacion$aprobado_nuevo),
  "fuera_universo_SCE",
  ifelse(
    !comparacion$aprobado_nuevo,
    "no_conservado",
    ifelse(
      comparacion$ensembl_previo ==
        comparacion$ensembl_nuevo,
      "conservado",
      "identificador_distinto"
    )
  )
)

write.csv(
  comparacion,
  file.path(out, "61_comparacion_mapeo_previo.csv"),
  row.names = FALSE
)

# 11. Cobertura definitiva

nn <- res[match(markers, res$gen_referencia), ]

stopifnot(
  identical(nn$gen_referencia, markers)
)

resumen <- data.frame(
  referencia = c("NNLS450", "SCE_MuSiC"),
  genes_originales = c(
    length(markers), length(genes_sc)
  ),
  genes_mapeados = c(
    sum(nn$aprobado), sum(res$aprobado)
  ),
  genes_detectados_BASE = c(
    sum(nn$detectado_BASE),
    sum(res$detectado_BASE)
  )
)

resumen$cobertura_porcentaje <-
  100 * resumen$genes_mapeados /
  resumen$genes_originales

resumen$detectado_porcentaje <-
  100 * resumen$genes_detectados_BASE /
  resumen$genes_originales

write.csv(
  resumen,
  file.path(out, "62_cobertura_definitiva.csv"),
  row.names = FALSE
)

write.csv(
  nn,
  file.path(out, "63_resolucion_NNLS450.csv"),
  row.names = FALSE
)

# 12. Senal NNLS

stopifnot(
  all(colSums(A) > 0),
  any(nn$aprobado)
)

A_mapeada <- A[nn$aprobado, , drop = FALSE]

senal <- data.frame(
  tipo_celular = colnames(A),
  porcentaje_senal_mapeada =
    100 * colSums(A_mapeada) / colSums(A),
  porcentaje_senal_detectada =
    100 * colSums(
      A[nn$detectado_BASE, , drop = FALSE]
    ) / colSums(A)
)

write.csv(
  senal,
  file.path(out, "64_senal_NNLS_definitiva.csv"),
  row.names = FALSE
)

s <- svd(A_mapeada, nu = 0, nv = 0)$d

diagnostico <- data.frame(
  genes = nrow(A_mapeada),
  tipos = ncol(A_mapeada),
  rango = qr(A_mapeada)$rank,
  condicionamiento =
    if (min(s) > 0) max(s) / min(s) else Inf
)

write.csv(
  diagnostico,
  file.path(out, "65_diagnostico_NNLS_definitivo.csv"),
  row.names = FALSE
)

# 13. Integridad y metodologia

stopifnot(identical(
  md5_before,
  tools::md5sum(paths)
))

write.csv(
  data.frame(
    path = paths,
    md5 = unname(md5_before)
  ),
  file.path(out, "66_integridad_R04e_03b.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R04e_03b: resolucion de correspondencias",
    "",
    "Universo: genes del SCE TRAIN congelado.",
    "Fuentes: GDC previo, GENCODE v36 y HGNC.",
    "Identidad resuelta sin utilizar expresion.",
    "Correspondencia uno a uno.",
    "HGNC oficial respaldado por GENCODE tiene prioridad",
    "si no contradice GDC ni simbolos historicos.",
    "Conflictos y colisiones no se aprueban.",
    "Alias solos no se incorporan.",
    "No se eliminan sufijos PAR_Y.",
    "No se imputan conteos.",
    "No se modifican referencias congeladas.",
    "Anotacion original GSE255359 no confirmada.",
    "No se ejecuta deconvolucion."
  ),
  file.path(out, "67_metodologia_R04e_03b.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(out, "68_sessionInfo.txt")
)

# 14. Resultados

cat("\n=== ESTADOS DE RESOLUCION ===\n")
print(table(res$estado))

cat("\n=== REGLAS DE RESOLUCION ===\n")
print(table(res$regla))

cat("\n=== COMPARACION CON MAPEO PREVIO ===\n")
print(table(comparacion$cambio))

cat("\n=== COBERTURA DEFINITIVA ===\n")
print(resumen, row.names = FALSE)

cat("\n=== MARCADORES NNLS NO RECUPERADOS ===\n")

print(
  nn[!nn$aprobado, c(
    "gen_referencia",
    "ensembl",
    "regla",
    "estado"
  )],
  row.names = FALSE
)

cat("\n=== RESOLUCION RGS5 ===\n")

print(
  res[res$gen_referencia == "RGS5", ],
  row.names = FALSE
)

cat("\n=== SENAL NNLS DEFINITIVA ===\n")
print(senal, row.names = FALSE)

cat("\n=== DIAGNOSTICO NNLS ===\n")
print(diagnostico, row.names = FALSE)

cat("\nIntegridad final MD5: OK\n")
cat("\n[R04e_03b] COMPLETADO\n")