# REV05 - Deconvolucion TCGA ampliada.
# Referencias congeladas, sin seleccion retrospectiva.
# Excluye los pacientes del piloto original.

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(MuSiC)
  library(nnls)
})

base <- "data/processed/TCGA_BRCA"

out <- "docs/Revision_Final/REV05_TCGA_ampliado"

local <- file.path(base, "REV05_TCGA_ampliado")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(local, recursive = TRUE, showWarnings = FALSE)

f <- c(
  counts = file.path(
    base,
    "13_armonizacion_genica/01_matriz_bulk_armonizada.rds"
  ),
  metadata = file.path(
    base,
    "REV04c_cobertura_clinica/03_metadata_integrada.rds"
  ),
  piloto = file.path(
    base,
    "15_piloto/01_entradas_piloto_50.rds"
  ),
  nnls = file.path(
    base,
    "14_cobertura_marcadores/02_referencia_NNLS425_TCGA.rds"
  ),
  referencia = paste0(
    "data/processed/GSE176078/B/",
    "06_referencias_definitivas/",
    "01_referencias_congeladas.rds"
  )
)

stopifnot(all(file.exists(f)))

stopifnot(file.exists(
  "docs/Revision_Final/REV04c_cobertura_clinica/REV04c_OK.txt"
))

ref <- readRDS(f[["referencia"]])

f <- c(f, sce = ref$MuSiC$sce_path)

stopifnot(all(file.exists(f)))

md5 <- tools::md5sum(f)

# 1. Integridad referencias congeladas

stopifnot(
  unname(md5[f[["referencia"]]]) ==
    "efc045af80485c84410984012fe35fdc",

  unname(md5[f[["sce"]]]) ==
    ref$MuSiC$md5,

  identical(
    as.character(packageVersion("MuSiC")),
    ref$MuSiC$version
  ),

  identical(
    packageDescription("MuSiC")$RemoteSha,
    ref$MuSiC$commit
  )
)

cat("[REV05] Referencias y version MuSiC: OK\n")

# 2. Recuperar cohorte adicional

meta <- readRDS(f[["metadata"]])
piloto <- readRDS(f[["piloto"]])

Y_total <- readRDS(f[["counts"]])

stopifnot(
  nrow(meta) == 1093L,
  identical(dim(Y_total), c(20288L, 1093L)),
  !anyDuplicated(meta$file_id),
  !anyDuplicated(meta$case_id),
  !anyNA(meta$elegible_adicional),
  setequal(meta$file_id, colnames(Y_total)),
  sum(meta$piloto) == 50L
)

z <- meta[meta$elegible_adicional, , drop = FALSE]

ids <- z$file_id

stopifnot(
  nrow(z) == 1037L,
  !any(z$piloto),
  all(z$mapeo_OK),
  all(z$n_variables_tumorales >= 1L),
  !any(ids %in% piloto$metadata$file_id),
  !any(
    toupper(z$case_id) %in%
      toupper(piloto$metadata$case_id)
  ),
  sum(z$ABSOLUTE_OK) == 970L,
  sum(z$TIL_OK) == 850L,
  sum(z$PAM50_OK) == 806L,
  sum(!z$alerta_QC) == 988L
)

Y <- Y_total[, ids, drop = FALSE]

stopifnot(
  identical(colnames(Y), ids),
  identical(dim(Y), c(20288L, 1037L)),
  !anyDuplicated(rownames(Y)),
  all(is.finite(Y)),
  all(Y >= 0),
  all(Y == floor(Y)),
  all(colSums(Y) > 0),
  all(is.finite(z$biblioteca_completa)),
  all(z$biblioteca_completa > 0),
  all(
    colSums(Y) <= z$biblioteca_completa
  )
)

# Comparar directamente con metadatos armonizados.

stopifnot(
  isTRUE(all.equal(
    unname(colSums(Y)),
    as.numeric(z$biblioteca_compartida),
    tolerance = 1e-8
  ))
)

rm(Y_total, meta, piloto)
invisible(gc())

cat("[REV05] Cohorte adicional: 1037 pacientes OK\n")

# 3. Referencia NNLS425

nn <- readRDS(f[["nnls"]])

tipos <- ref$types

A <- nn$A

stopifnot(
  identical(dim(A), c(425L, 9L)),
  identical(
    A,
    ref$NNLS$A[
      nn$genes_disponibles,
      ,
      drop = FALSE
    ]
  ),
  identical(colnames(A), tipos),
  all(rownames(A) %in% rownames(Y)),
  all(is.finite(A)),
  all(A >= 0),
  qr(A)$rank == 9L
)

validar <- function(P) {

  stopifnot(
    identical(dim(P), c(9L, 1037L)),
    identical(rownames(P), tipos),
    identical(colnames(P), ids),
    all(is.finite(P)),
    all(P >= 0),
    all(abs(colSums(P) - 1) < 1e-6)
  )

  P
}

# 4. NNLS - misma formulacion del piloto

cat("\n=== EJECUTANDO NNLS425 ===\n")

t0 <- Sys.time()

D <- A / 10000

B <- sweep(
  Y[rownames(A), , drop = FALSE],
  2,
  z$biblioteca_completa,
  "/"
)

stopifnot(
  identical(rownames(B), rownames(D)),
  identical(colnames(B), ids),
  all(colSums(B) > 0)
)

P_nnls <- matrix(
  NA_real_,
  nrow = 9,
  ncol = length(ids),
  dimnames = list(tipos, ids)
)

qc_nnls <- data.frame(
  file_id = ids,
  residuo_relativo = NA_real_,
  genes_detectados = colSums(B > 0),
  KKT_primal = FALSE,
  KKT_dual = FALSE,
  KKT_complementariedad = FALSE
)

tol <- 1e-8

for (j in seq_along(ids)) {

  b <- B[, j]

  fit <- nnls::nnls(D, b)

  cf <- as.numeric(coef(fit))

  stopifnot(
    all(is.finite(cf)),
    all(cf >= 0),
    sum(cf) > 0
  )

  P_nnls[, j] <- cf / sum(cf)

  residuo <- as.numeric(D %*% cf - b)

  g <- as.numeric(crossprod(D, residuo))

  escala_dual <- max(
    abs(crossprod(D, b)),
    .Machine$double.eps
  )

  escala_comp <- max(
    sum(abs(cf)) * escala_dual,
    .Machine$double.eps
  )

  qc_nnls$KKT_primal[j] <- all(cf >= 0)

  qc_nnls$KKT_dual[j] <- all(
    g >= -tol * escala_dual
  )

  qc_nnls$KKT_complementariedad[j] <- (
    max(abs(cf * g)) <= tol * escala_comp
  )

  qc_nnls$residuo_relativo[j] <-
    sqrt(sum(residuo^2)) /
    sqrt(sum(b^2))

  if (j %% 100 == 0) {

    cat("NNLS:", j, "/", length(ids), "\n")
    flush.console()
  }
}

P_nnls <- validar(P_nnls)

stopifnot(
  all(qc_nnls$KKT_primal),
  all(qc_nnls$KKT_dual),
  all(qc_nnls$KKT_complementariedad)
)

segundos_nnls <- as.numeric(
  difftime(Sys.time(), t0, units = "secs")
)

saveRDS(
  list(
    P = P_nnls,
    QC = qc_nnls,
    segundos = segundos_nnls
  ),
  file.path(local, "01_resultados_NNLS425.rds")
)

cat("[REV05] NNLS425 completado y guardado\n")

rm(B, D)
invisible(gc())

# 5. Referencia MuSiC original completa

sce <- readRDS(f[["sce"]])

stopifnot(
  identical(dim(sce), c(29733L, 56093L)),
  setequal(sce$Patient, ref$train),
  !any(sce$Patient %in% ref$test_reserved),
  sum(assay(sce, "counts")) == 412051903,
  all(rownames(Y) %in% rownames(sce)),
  length(unique(sce$Patient)) == 18L
)

cat("\n=== EJECUTANDO MUSIC ===\n")

cat("Muestras:", ncol(Y), "\n")
cat("Genes bulk:", nrow(Y), "\n")
cat("Celulas referencia:", ncol(sce), "\n")

flush.console()

t0 <- Sys.time()

advertencias <- character()

# Se procesa toda la cohorte conjuntamente.
# No se divide en lotes ni se modifica la referencia.

archivo_log <- file.path(
  out,
  "01_log_MuSiC.txt"
)

fit_music <- tryCatch({

  resultado <- NULL

  registro <- capture.output({

    resultado <- withCallingHandlers(

      do.call(
        MuSiC::music_prop,
        c(
          list(
            bulk.mtx = Y,
            sc.sce = sce
          ),
          ref$MuSiC$params
        )
      ),

      warning = function(w) {

        advertencias <<- c(
          advertencias,
          conditionMessage(w)
        )

        invokeRestart("muffleWarning")
      }
    )
  })

  writeLines(registro, archivo_log)

  resultado

}, error = function(e) {

  writeLines(
    conditionMessage(e),
    file.path(out, "ERROR_MuSiC.txt")
  )

  stop(
    "MuSiC fallo. NNLS permanece guardado: ",
    conditionMessage(e)
  )
})

segundos_music <- as.numeric(
  difftime(Sys.time(), t0, units = "secs")
)

writeLines(
  advertencias,
  file.path(out, "02_advertencias_MuSiC.txt")
)

stopifnot(
  "Est.prop.weighted" %in% names(fit_music)
)

est <- fit_music$Est.prop.weighted

stopifnot(
  setequal(rownames(est), ids),
  setequal(colnames(est), tipos)
)

P_music <- validar(
  t(as.matrix(est[ids, tipos, drop = FALSE]))
)

saveRDS(
  fit_music,
  file.path(local, "02_resultados_MuSiC_completos.rds")
)

cat("[REV05] MuSiC completado y guardado\n")

# 6. Diagnostico interno MuSiC

r2 <- fit_music$r.squared.full

stopifnot(
  is.numeric(r2),
  length(r2) == length(ids)
)

if (!is.null(names(r2))) {

  stopifnot(setequal(names(r2), ids))

  r2 <- r2[ids]
}

qc_music <- data.frame(
  file_id = ids,
  R2 = as.numeric(r2)
)

# Conservar resultados no finitos si existen,
# sin interpretarlos como valores cero.

writeLines(
  capture.output({
    print(summary(r2))
    cat("R2 no finitos:", sum(!is.finite(r2)), "\n")
    cat("R2 negativos:", sum(r2 < 0, na.rm = TRUE), "\n")
  }),
  file.path(out, "03_diagnostico_MuSiC.txt")
)

rm(sce, fit_music)
invisible(gc())

# 7. Consolidar predicciones

P <- list(
  MuSiC_counts = P_music,
  NNLS425_counts = P_nnls
)

pred <- do.call(
  rbind,
  lapply(names(P), function(k) {

    data.frame(
      model = k,
      file_id = rep(ids, each = 9),
      celltype_major = rep(tipos, length(ids)),
      prediction = as.vector(P[[k]])
    )
  })
)

stopifnot(
  nrow(pred) == 18666L,
  !anyDuplicated(
    pred[, c("model", "file_id", "celltype_major")]
  )
)

saveRDS(
  list(
    dataset = "TCGA-BRCA",
    cohorte = "Adicional_sin_piloto",
    metadata = z,
    P = P,
    pred = pred,
    QC_NNLS = qc_nnls,
    QC_MuSiC = qc_music,
    fuente_md5 = md5
  ),
  file.path(local, "03_resultados_consolidados.rds")
)

# Datos individuales: mantener localmente.

write.csv(
  pred,
  file.path(local, "04_predicciones_18666.csv"),
  row.names = FALSE
)

# 8. Resumen agregado

resumen <- do.call(
  rbind,
  lapply(names(P), function(k) {

    M <- P[[k]]

    data.frame(
      metodo = k,
      tipo_celular = rownames(M),
      n = ncol(M),
      media_pct = 100 * rowMeans(M),
      mediana_pct = 100 * apply(M, 1, median),
      Q1_pct = 100 * apply(
        M, 1, quantile, probs = 0.25
      ),
      Q3_pct = 100 * apply(
        M, 1, quantile, probs = 0.75
      ),
      ceros = rowSums(M <= 1e-8),
      porcentaje_ceros =
        100 * rowMeans(M <= 1e-8)
    )
  })
)

write.csv(
  resumen,
  file.path(out, "04_resumen_proporciones.csv"),
  row.names = FALSE
)

# 9. Concordancia entre metodos

cor_segura <- function(x, y) {

  if (sd(x) == 0 || sd(y) == 0) {
    return(NA_real_)
  }

  cor(x, y, method = "spearman")
}

comparacion <- do.call(
  rbind,
  lapply(tipos, function(ct) {

    x <- P_music[ct, ]
    y <- P_nnls[ct, ]

    data.frame(
      tipo_celular = ct,
      Spearman = cor_segura(x, y),
      diferencia_media_pp = 100 * mean(x - y),
      diferencia_absoluta_media_pp =
        100 * mean(abs(x - y))
    )
  })
)

tv <- colSums(
  abs(P_music - P_nnls)
) / 2

write.csv(
  comparacion,
  file.path(out, "05_concordancia_metodos.csv"),
  row.names = FALSE
)

diagnostico <- data.frame(
  indicador = c(
    "muestras",
    "tipos_celulares",
    "predicciones",
    "mediana_TV",
    "media_TV",
    "mediana_R2_MuSiC",
    "R2_negativos",
    "R2_no_finitos",
    "mediana_residuo_relativo_NNLS",
    "NNLS_KKT_OK",
    "segundos_NNLS",
    "segundos_MuSiC",
    "advertencias_MuSiC"
  ),
  valor = c(
    length(ids),
    length(tipos),
    nrow(pred),
    median(tv),
    mean(tv),
    median(r2[is.finite(r2)]),
    sum(r2 < 0, na.rm = TRUE),
    sum(!is.finite(r2)),
    median(qc_nnls$residuo_relativo),
    sum(
      qc_nnls$KKT_primal &
      qc_nnls$KKT_dual &
      qc_nnls$KKT_complementariedad
    ),
    segundos_nnls,
    segundos_music,
    length(advertencias)
  )
)

write.csv(
  diagnostico,
  file.path(out, "06_diagnostico_global.csv"),
  row.names = FALSE
)

# 10. Integridad y reproducibilidad

stopifnot(
  identical(md5, tools::md5sum(f))
)

write.csv(
  data.frame(
    fuente = names(f),
    path = unname(f),
    md5 = unname(md5)
  ),
  file.path(out, "07_integridad_fuentes.csv"),
  row.names = FALSE
)

resultados <- list.files(
  local,
  full.names = TRUE,
  pattern = "\\.(rds|csv)$"
)

write.csv(
  data.frame(
    path = resultados,
    bytes = file.info(resultados)$size,
    md5 = unname(tools::md5sum(resultados))
  ),
  file.path(out, "08_integridad_resultados.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# REV05 - TCGA ampliado",
    "",
    "1037 pacientes adicionales elegibles.",
    "Se excluyen los 50 pacientes del piloto.",
    "Cohorte definida antes de observar predicciones.",
    "Referencias congeladas en TRAIN.",
    "MuSiC principal y NNLS425 secundario.",
    "Escenarios con conteos.",
    "NNLS: biblioteca completa y referencia /10000.",
    "MuSiC: SCE TRAIN completo, cohorte conjunta.",
    "Genes efectivos MuSiC pueden depender de deteccion.",
    "Sin modificaciones de firmas o parametros.",
    "Alertas QC conservadas.",
    "Cero operativo: proporcion <= 1e-8.",
    "No existe verdad celular en bulk.",
    "R2 y residuos no son errores de proporcion.",
    "Asociaciones clinicas se evaluaran en REV06.",
    "Datos individuales conservados localmente."
  ),
  file.path(out, "09_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "10_sessionInfo.txt")
)

# 11. Resultados en consola

cat("\n=== DIMENSIONES MUSIC ===\n")
print(dim(P_music))

cat("\n=== DIMENSIONES NNLS ===\n")
print(dim(P_nnls))

cat("\n=== RESUMEN PROPORCIONES ===\n")
print(resumen, row.names = FALSE)

cat("\n=== CONCORDANCIA METODOS ===\n")
print(comparacion, row.names = FALSE)

cat("\n=== DIAGNOSTICO GLOBAL ===\n")
print(diagnostico, row.names = FALSE)

cat("\n=== DISTANCIA COMPOSICIONAL ===\n")
print(summary(tv))

cat("\n=== ADVERTENCIAS MUSIC ===\n")
print(advertencias)

cat("\nIntegridad final MD5: OK\n")

writeLines(
  "OK",
  file.path(out, "REV05_OK.txt")
)

cat("\n[REV05] COMPLETADO\n")