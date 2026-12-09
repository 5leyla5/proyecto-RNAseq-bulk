# R07c: verificar equivalencia numerica NNLS.
# No modifica predicciones originales.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(nnls))

out <- "docs/R_Rescate_TCGA/05_integracion_final"

entrada <- paste0(
  "data/processed/GSE255359/",
  "R05_armonizacion/",
  "01_entradas_deconvolucion.rds"
)

resultado <- paste0(
  "data/processed/GSE255359/",
  "R06_deconvolucion/",
  "01_resultados_NNLS.rds"
)

paths <- c(entrada, resultado)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

b <- readRDS(entrada)
r <- readRDS(resultado)

A <- b$NNLS$A
Y <- b$NNLS$Y
L <- b$library_size_original

P_original <- r$proporciones

stopifnot(
  nrow(A) == 436L,
  ncol(A) == 9L,
  ncol(Y) == 76L,
  identical(rownames(A), rownames(Y)),
  identical(colnames(Y), names(L)),
  all(is.finite(L)),
  all(L > 0),
  setequal(rownames(P_original), colnames(Y)),
  setequal(colnames(P_original), colnames(A))
)

P_original <- P_original[
  colnames(Y),
  colnames(A),
  drop = FALSE
]

# Transformaciones originales de C04.

D <- A / 10000

B <- sweep(
  Y, 2, L, "/"
)

P_control <- P_original * NA_real_

qc <- data.frame(
  GSM = colnames(Y),
  diferencia_maxima = NA_real_,
  residuo_relativo = NA_real_,
  KKT_primal_OK = FALSE,
  KKT_dual_OK = FALSE,
  KKT_complementariedad_OK = FALSE
)

tol <- 1e-8

for (i in seq_len(ncol(B))) {

  y <- B[, i]

  fit <- nnls::nnls(D, y)

  z <- as.numeric(coef(fit))

  stopifnot(
    all(is.finite(z)),
    all(z >= 0),
    sum(z) > 0
  )

  P_control[i, ] <- z / sum(z)

  residuo <- as.numeric(D %*% z - y)

  gradiente <- as.numeric(
    crossprod(D, residuo)
  )

  escala_dual <- max(
    abs(crossprod(D, y)),
    .Machine$double.eps
  )

  escala_comp <- max(
    sum(abs(z)) * escala_dual,
    .Machine$double.eps
  )

  qc$KKT_primal_OK[i] <- all(z >= 0)

  qc$KKT_dual_OK[i] <-
    all(gradiente >= -tol * escala_dual)

  qc$KKT_complementariedad_OK[i] <-
    max(abs(z * gradiente)) <=
    tol * escala_comp

  qc$diferencia_maxima[i] <- max(
    abs(P_control[i, ] - P_original[i, ])
  )

  qc$residuo_relativo[i] <-
    sqrt(sum(residuo^2)) /
    sqrt(sum(y^2))
}

dif <- abs(P_control - P_original)

resumen <- data.frame(
  muestras = nrow(P_control),
  tipos = ncol(P_control),
  diferencia_maxima = max(dif),
  diferencia_media = mean(dif),
  tolerancia_proporciones = tol,
  equivalencia_numerica = max(dif) <= tol,
  KKT_primal_OK = sum(qc$KKT_primal_OK),
  KKT_dual_OK = sum(qc$KKT_dual_OK),
  KKT_complementariedad_OK =
    sum(qc$KKT_complementariedad_OK),
  diferencia_maxima_residuo_relativo =
    max(abs(
      qc$residuo_relativo -
      r$QC$residuo_relativo_L2[
        match(qc$GSM, r$QC$GSM)
      ]
    ))
)

write.csv(
  qc,
  file.path(out, "22_equivalencia_NNLS_muestras.csv"),
  row.names = FALSE
)

write.csv(
  resumen,
  file.path(out, "23_equivalencia_NNLS_resumen.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R07c - Equivalencia NNLS",
    "",
    "Comparacion de escalado original y R06.",
    "Normalizacion por biblioteca completa.",
    "Referencia dividida por 10000.",
    "Mismos marcadores y referencia congelada.",
    "Tolerancia numerica de proporciones: 1e-8.",
    "Controles KKT con tolerancia relativa 1e-8.",
    "No se modifican las predicciones originales.",
    "No se demuestra equivalencia biologica."
  ),
  file.path(out, "24_metodologia_R07c.md")
)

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
  file.path(out, "25_integridad_R07c.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "26_sessionInfo_R07c.txt")
)

cat("\n=== EQUIVALENCIA NNLS ===\n")
print(resumen, row.names = FALSE)

cat("\n=== DIFERENCIAS POR MUESTRA ===\n")
print(summary(qc$diferencia_maxima))

cat("\nIntegridad MD5: OK\n")

stopifnot(
  resumen$equivalencia_numerica,
  all(qc$KKT_primal_OK),
  all(qc$KKT_dual_OK),
  all(qc$KKT_complementariedad_OK)
)

cat("\n[R07c] COMPLETADO\n")