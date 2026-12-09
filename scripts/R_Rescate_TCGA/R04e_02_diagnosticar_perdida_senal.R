# R04e_02: diagnostico de perdida de senal celular.
# No cambia referencias ni selecciona nuevos marcadores.
# No ejecuta deconvolucion.

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

firma_path <- paste0(
  "data/processed/GSE176078/B/",
  "05b_firmas/01_firmas_candidatas.rds"
)

nnls_path <- file.path(
  out, "26_cobertura_NNLS450.csv"
)

sc_path <- file.path(
  out, "29_cobertura_genes_SCE.csv"
)

ref <- readRDS(ref_path)

sce_path <- ref$MuSiC$sce_path

paths <- c(
  ref_path,
  sce_path,
  firma_path,
  nnls_path,
  sc_path
)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

stopifnot(
  identical(
    unname(tools::md5sum(sce_path)),
    ref$MuSiC$md5
  )
)

cat("[R04e_02] MD5 SCE: OK\n")

# 1. Referencia NNLS congelada

A <- ref$NNLS$A
genes <- ref$NNLS$genes
tipos <- ref$types

stopifnot(
  identical(rownames(A), genes),
  setequal(colnames(A), tipos),
  nrow(A) == 450L,
  ncol(A) == 9L,
  all(is.finite(A)),
  all(A >= 0)
)

aud <- read.csv(
  nnls_path,
  check.names = FALSE
)

stopifnot(
  nrow(aud) == 450L,
  !anyDuplicated(aud$marcador),
  setequal(aud$marcador, genes)
)

aud <- aud[match(genes, aud$marcador), ]

stopifnot(
  identical(aud$marcador, genes),
  !anyNA(aud$mapeado),
  !anyNA(aud$detectado_alguna_BASE)
)

estado <- ifelse(
  !aud$mapeado,
  "sin_mapeo",
  ifelse(
    aud$detectado_alguna_BASE,
    "detectado_BASE",
    "mapeado_sin_deteccion"
  )
)

cat("\n=== ESTADOS MARCADORES ===\n")
print(table(estado))

# 2. Contribucion de cada marcador
# a la senal original por tipo celular

stopifnot(all(colSums(A) > 0))

W <- sweep(
  A,
  2,
  colSums(A),
  FUN = "/"
) * 100

detalle <- do.call(
  rbind,
  lapply(colnames(A), function(ct) {

    data.frame(
      tipo_celular = ct,
      marcador = genes,
      geneID_original = aud$geneID_original,
      estado = estado,
      BASE_n_detectado = aud$BASE_n_detectado,
      valor_referencia = A[, ct],
      porcentaje_senal = W[, ct],
      row.names = NULL
    )
  })
)

detalle <- detalle[
  order(
    detalle$tipo_celular,
    -detalle$porcentaje_senal
  ),
]

write.csv(
  detalle,
  file.path(
    out,
    "36_contribucion_marcadores_NNLS.csv"
  ),
  row.names = FALSE
)

# 3. Genes responsables de la perdida

perdidos <- detalle[
  detalle$estado != "detectado_BASE",
]

write.csv(
  perdidos,
  file.path(
    out,
    "37_marcadores_perdida_senal.csv"
  ),
  row.names = FALSE
)

perdida_resumen <- aggregate(
  porcentaje_senal ~ tipo_celular + estado,
  data = detalle,
  FUN = sum
)

write.csv(
  perdida_resumen,
  file.path(
    out,
    "38_perdida_senal_por_tipo.csv"
  ),
  row.names = FALSE
)

cat("\n=== PERDIDA SENAL POR TIPO ===\n")
print(perdida_resumen, row.names = FALSE)

cat("\n=== PLASMABLASTOS: GENES RESPONSABLES ===\n")

plasma <- perdidos[
  perdidos$tipo_celular == "Plasmablasts",
]

print(
  head(plasma, 20),
  row.names = FALSE
)

cat("\n=== PVL: GENES RESPONSABLES ===\n")

pvl <- perdidos[
  perdidos$tipo_celular == "PVL",
]

print(
  head(pvl, 20),
  row.names = FALSE
)

# 4. Diagnostico matriz detectable
# No constituye un nuevo modelo NNLS.

diagnosticar <- function(M, etiqueta) {

  s <- svd(
    M,
    nu = 0,
    nv = 0
  )$d

  data.frame(
    matriz = etiqueta,
    genes = nrow(M),
    tipos = ncol(M),
    rango = qr(M)$rank,
    condicionamiento =
      if (min(s) > 0) {
        max(s) / min(s)
      } else {
        Inf
      }
  )
}

diag <- rbind(
  diagnosticar(A, "original_450"),
  diagnosticar(
    A[aud$mapeado, , drop = FALSE],
    "mapeados"
  ),
  diagnosticar(
    A[aud$detectado_alguna_BASE, ,
      drop = FALSE],
    "detectados_BASE"
  )
)

write.csv(
  diag,
  file.path(
    out,
    "39_diagnostico_NNLS_detectables.csv"
  ),
  row.names = FALSE
)

cat("\n=== DIAGNOSTICO NNLS ===\n")
print(diag, row.names = FALSE)

# 5. Inspeccion de la firma seleccionada

firmas <- readRDS(firma_path)

id <- ref$NNLS$config_id

stopifnot(id %in% names(firmas))

f <- firmas[[id]]

stopifnot(
  setequal(f$genes, genes)
)

cat("\n=== FIRMA ORIGINAL SELECCIONADA ===\n")

str(
  f,
  max.level = 2,
  vec.len = 5
)

A_firma <- f$referencia_escalada

stopifnot(
  setequal(rownames(A_firma), genes),
  setequal(colnames(A_firma), colnames(A))
)

A_firma <- A_firma[
  rownames(A),
  colnames(A),
  drop = FALSE
]

comparacion <- all.equal(
  A,
  A_firma,
  tolerance = 1e-12
)

cat("\nComparacion referencia congelada:\n")
print(comparacion)

writeLines(
  capture.output({

    cat("Configuracion:", id, "\n")
    str(f, max.level = 2, vec.len = 5)

    cat("\nComparacion matriz:\n")
    print(comparacion)

  }),
  file.path(
    out,
    "40_verificacion_firma_NNLS.txt"
  )
)

rm(firmas, f, A_firma)

# 6. Referencia MuSiC

sce <- readRDS(sce_path)

stopifnot(
  inherits(sce, "SingleCellExperiment"),
  "counts" %in% assayNames(sce)
)

genes_sc <- rownames(sce)

sc <- read.csv(
  sc_path,
  check.names = FALSE
)

stopifnot(
  !anyDuplicated(sc$gen_SCE),
  setequal(sc$gen_SCE, genes_sc)
)

sc <- sc[
  match(genes_sc, sc$gen_SCE),
]

stopifnot(
  identical(sc$gen_SCE, genes_sc),
  !anyNA(sc$mapeado),
  !anyNA(sc$detectado_alguna_BASE)
)

donantes <- as.character(
  colData(sce)[[ref$MuSiC$params$samples]]
)

ct <- as.character(
  colData(sce)[[ref$MuSiC$params$clusters]]
)

stopifnot(
  setequal(unique(donantes), ref$train),
  setequal(unique(ct), tipos),
  length(intersect(
    unique(donantes),
    ref$test_reserved
  )) == 0L
)

X <- assay(sce, "counts")

cat("\nClase de matriz SCE:\n")
print(class(X))

# No convertir la matriz completa a densa.

# 7. Agregacion dispersa por donante y tipo

grupo <- interaction(
  donantes,
  ct,
  drop = TRUE,
  lex.order = TRUE
)

G <- Matrix::sparseMatrix(
  i = seq_along(grupo),
  j = as.integer(grupo),
  x = 1,
  dims = c(
    length(grupo),
    nlevels(grupo)
  )
)

colnames(G) <- levels(grupo)

info <- data.frame(
  grupo = as.character(grupo),
  donante = donantes,
  tipo_celular = ct
)

info <- unique(info)

info <- info[
  match(levels(grupo), info$grupo),
]

stopifnot(!anyNA(info$grupo))

cat("\nAgregando conteos por donante y tipo...\n")

if (inherits(X, "sparseMatrix")) {

  P <- X %*% G

} else {

  # Alternativa por grupos para evitar
  # densificar el SCE completo.

  P <- vapply(
    levels(grupo),
    function(g) {

      idx <- which(grupo == g)

      as.numeric(
        rowSums(X[, idx, drop = FALSE])
      )
    },
    numeric(nrow(sce))
  )

  rownames(P) <- genes_sc
}

stopifnot(
  nrow(P) == length(genes_sc),
  ncol(P) == nrow(info)
)

total <- colSums(P)

stopifnot(all(total > 0))

map_mass <- colSums(
  P[sc$mapeado, , drop = FALSE]
)

det_mass <- colSums(
  P[sc$detectado_alguna_BASE, ,
    drop = FALSE]
)

active <- colSums(P > 0)

active_map <- colSums(
  P[sc$mapeado, , drop = FALSE] > 0
)

active_det <- colSums(
  P[sc$detectado_alguna_BASE, ,
    drop = FALSE] > 0
)

ncells <- tabulate(
  as.integer(grupo),
  nbins = nlevels(grupo)
)

stopifnot(all(active > 0))

music_audit <- data.frame(
  donante = info$donante,
  tipo_celular = info$tipo_celular,
  n_celulas = ncells,
  genes_activos = active,
  genes_activos_mapeados = active_map,
  genes_activos_detectables = active_det,
  porcentaje_genes_activos_mapeados =
    100 * active_map / active,
  porcentaje_genes_activos_detectables =
    100 * active_det / active,
  conteos_totales_sc = total,
  porcentaje_conteos_sc_mapeados =
    100 * map_mass / total,
  porcentaje_conteos_sc_detectables =
    100 * det_mass / total
)

write.csv(
  music_audit,
  file.path(
    out,
    "41_cobertura_MuSiC_donante_tipo.csv"
  ),
  row.names = FALSE
)

# 8. Resumen por tipo celular
# Cada donante contribuye una observacion.
# No ponderar por numero de celulas.

music_resumen <- do.call(
  rbind,
  lapply(tipos, function(t) {

    d <- music_audit[
      music_audit$tipo_celular == t,
    ]

    data.frame(
      tipo_celular = t,
      n_donantes = nrow(d),
      n_celulas = sum(d$n_celulas),
      mediana_genes_mapeados =
        median(
          d$porcentaje_genes_activos_mapeados
        ),
      mediana_genes_detectables =
        median(
          d$porcentaje_genes_activos_detectables
        ),
      mediana_senal_mapeada =
        median(
          d$porcentaje_conteos_sc_mapeados
        ),
      mediana_senal_detectable =
        median(
          d$porcentaje_conteos_sc_detectables
        ),
      minima_senal_detectable =
        min(
          d$porcentaje_conteos_sc_detectables
        )
    )
  })
)

write.csv(
  music_resumen,
  file.path(
    out,
    "42_resumen_cobertura_MuSiC_tipo.csv"
  ),
  row.names = FALSE
)

cat("\n=== COBERTURA MUSIC POR TIPO ===\n")

print(
  music_resumen,
  row.names = FALSE
)

# 9. Integridad final

stopifnot(
  identical(
    md5_before,
    tools::md5sum(paths)
  )
)

write.csv(
  data.frame(
    path = paths,
    md5 = unname(md5_before)
  ),
  file.path(
    out,
    "43_integridad_R04e_02.csv"
  ),
  row.names = FALSE
)

writeLines(
  c(
    "# R04e_02: perdida de senal celular",
    "",
    "Diagnostico basado en referencias congeladas.",
    "No se seleccionaron nuevos marcadores.",
    "No se eliminaron tipos celulares.",
    "No se ajustaron modelos.",
    "La contribucion NNLS se calcula por columna.",
    "No representa pertenencia original de marcadores.",
    "La senal MuSiC corresponde a conteos sc retenidos.",
    "No representa ponderaciones internas de music_prop.",
    "Resumen por tipo mediante mediana entre donantes.",
    "Deteccion BASE significa al menos un conteo positivo.",
    "El mapeo heredado de TCGA sigue siendo diagnostico.",
    "La ausencia de deteccion no demuestra ausencia celular."
  ),
  file.path(
    out,
    "44_metodologia_R04e_02.md"
  )
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(
    out,
    "45_sessionInfo.txt"
  )
)

cat("\nIntegridad final MD5: OK\n")

cat("\n[R04e_02] COMPLETADO\n")