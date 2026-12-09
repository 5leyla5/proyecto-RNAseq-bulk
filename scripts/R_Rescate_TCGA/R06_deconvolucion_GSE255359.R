# R06: deconvolucion exploratoria GSE255359.
# Metodo principal: MuSiC.
# Metodo alternativo: NNLS U50_S4_N50.
# Referencias congeladas, sin reentrenamiento.

options(stringsAsFactors = FALSE)

set.seed(2026)

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(MuSiC)
  library(nnls)
})

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

proc <- "data/processed/GSE255359/R06_deconvolucion"

dir.create(
  proc,
  recursive = TRUE,
  showWarnings = FALSE
)

bundle_path <- paste0(
  "data/processed/GSE255359/",
  "R05_armonizacion/",
  "01_entradas_deconvolucion.rds"
)

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

stopifnot(
  file.exists(bundle_path),
  file.exists(ref_path)
)

b <- readRDS(bundle_path)

ref <- readRDS(ref_path)

sce_path <- b$MuSiC$sce_path

paths <- c(
  bundle_path,
  ref_path,
  sce_path
)

stopifnot(all(file.exists(paths)))

md5_before <- tools::md5sum(paths)

stopifnot(
  unname(tools::md5sum(bundle_path)) ==
    "aec228445e4ff9b07cf3bec6a96ae8d2",
  unname(tools::md5sum(ref_path)) ==
    b$reference_md5,
  unname(tools::md5sum(sce_path)) ==
    b$MuSiC$sce_md5
)

cat("[R06] Integridad fuentes: OK\n")

# 1. Verificar version MuSiC

desc <- packageDescription("MuSiC")

stopifnot(
  as.character(packageVersion("MuSiC")) ==
    b$MuSiC$version,
  identical(
    desc$RemoteSha,
    b$MuSiC$commit
  )
)

cat("[R06] Version y commit MuSiC: OK\n")

# 2. Cargar referencia original

sce <- readRDS(sce_path)

tipos <- ref$types

gsm <- b$metadata$GSM

stopifnot(
  nrow(sce) == 29733L,
  ncol(sce) == 56093L,
  length(tipos) == 9L,
  length(gsm) == 76L,
  !anyDuplicated(gsm),
  identical(
    colnames(b$MuSiC$Y),
    gsm
  ),
  identical(
    colnames(b$NNLS$Y),
    gsm
  )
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

# 3. Validar matrices bulk

Y_music <- b$MuSiC$Y

Y_nnls <- b$NNLS$Y

A <- b$NNLS$A

stopifnot(
  nrow(Y_music) == 20835L,
  ncol(Y_music) == 76L,
  nrow(Y_nnls) == 436L,
  ncol(Y_nnls) == 76L,
  identical(
    rownames(A),
    rownames(Y_nnls)
  ),
  identical(colnames(A), tipos),
  all(is.finite(Y_music)),
  all(is.finite(Y_nnls)),
  all(Y_music >= 0),
  all(Y_nnls >= 0),
  all(Y_music == floor(Y_music)),
  all(Y_nnls == floor(Y_nnls)),
  qr(A)$rank == 9L
)

# 4. Aplicacion NNLS
# Conteos crudos.
# Coeficientes normalizados a suma uno.
# Se conserva la escala de la firma.

cat("\n=== EJECUTANDO NNLS ===\n")

coef_nnls <- matrix(
  NA_real_,
  nrow = length(gsm),
  ncol = length(tipos),
  dimnames = list(gsm, tipos)
)

prop_nnls <- coef_nnls

qc_nnls <- data.frame(
  GSM = gsm,
  suma_coeficientes = NA_real_,
  residuo_L2 = NA_real_,
  residuo_relativo_L2 = NA_real_,
  n_coeficientes_cero = NA_integer_,
  modo = NA_integer_
)

for (i in seq_along(gsm)) {

  y <- Y_nnls[, i]

  fit <- nnls::nnls(A, y)

  cf <- as.numeric(coef(fit))

  total <- sum(cf)

  stopifnot(
    length(cf) == 9L,
    all(is.finite(cf)),
    all(cf >= 0),
    total > 0
  )

  coef_nnls[i, ] <- cf

  prop_nnls[i, ] <- cf / total

  pred <- as.numeric(A %*% cf)

  residuo <- sqrt(sum((y - pred)^2))

  qc_nnls$suma_coeficientes[i] <- total

  qc_nnls$residuo_L2[i] <- residuo

  qc_nnls$residuo_relativo_L2[i] <-
    residuo / sqrt(sum(y^2))

  qc_nnls$n_coeficientes_cero[i] <-
    sum(cf == 0)

  if (!is.null(fit$mode)) {
    qc_nnls$modo[i] <- fit$mode
  }
}

stopifnot(
  all(is.finite(prop_nnls)),
  all(prop_nnls >= 0),
  all(abs(rowSums(prop_nnls) - 1) < 1e-8)
)

saveRDS(
  list(
    proporciones = prop_nnls,
    coeficientes = coef_nnls,
    QC = qc_nnls,
    config_id = b$NNLS$config_id,
    genes = rownames(A)
  ),
  file.path(
    proc,
    "01_resultados_NNLS.rds"
  )
)

write.csv(
  data.frame(
    GSM = rownames(prop_nnls),
    prop_nnls,
    check.names = FALSE
  ),
  file.path(out, "76_proporciones_NNLS.csv"),
  row.names = FALSE
)

write.csv(
  qc_nnls,
  file.path(out, "77_QC_NNLS.csv"),
  row.names = FALSE
)

cat("[R06] NNLS completado\n")

# 5. Aplicacion MuSiC
# Mantener todos los parametros congelados.

cat("\n=== EJECUTANDO MUSIC ===\n")

params <- b$MuSiC$params

stopifnot(
  identical(params, ref$MuSiC$params)
)

args_music <- c(
  list(
    bulk.mtx = Y_music,
    sc.sce = sce
  ),
  params
)

stopifnot(
  all(
    names(args_music) %in%
    names(formals(MuSiC::music_prop))
  )
)

advertencias_music <- character(0)

tiempo_inicio <- Sys.time()

resultado_music <- tryCatch(
  withCallingHandlers(
    do.call(
      MuSiC::music_prop,
      args_music
    ),
    warning = function(w) {

      advertencias_music <<- c(
        advertencias_music,
        conditionMessage(w)
      )

      invokeRestart("muffleWarning")
    }
  ),
  error = function(e) {

    writeLines(
      conditionMessage(e),
      file.path(out, "78_error_MuSiC.txt")
    )

    writeLines(
      advertencias_music,
      file.path(out, "79_advertencias_MuSiC.txt")
    )

    stop(e)
  }
)

tiempo_music <- difftime(
  Sys.time(),
  tiempo_inicio,
  units = "secs"
)

saveRDS(
  resultado_music,
  file.path(
    proc,
    "02_resultados_completos_MuSiC.rds"
  )
)

writeLines(
  if (length(advertencias_music)) {
    advertencias_music
  } else {
    "Sin advertencias capturadas."
  },
  file.path(out, "79_advertencias_MuSiC.txt")
)

cat("\nCampos devueltos por MuSiC:\n")

print(names(resultado_music))

stopifnot(
  "Est.prop.weighted" %in%
    names(resultado_music)
)

prop_music <- as.matrix(
  resultado_music$Est.prop.weighted
)

# Verificar correspondencia exacta.
# No asignar nombres por posicion.

stopifnot(
  !is.null(rownames(prop_music)),
  !is.null(colnames(prop_music)),
  !anyDuplicated(rownames(prop_music)),
  !anyDuplicated(colnames(prop_music)),
  setequal(rownames(prop_music), gsm),
  setequal(colnames(prop_music), tipos)
)

prop_music <- prop_music[
  gsm,
  tipos,
  drop = FALSE
]

stopifnot(
  nrow(prop_music) == 76L,
  ncol(prop_music) == 9L,
  all(is.finite(prop_music)),
  all(prop_music >= 0),
  all(abs(rowSums(prop_music) - 1) < 1e-6)
)

write.csv(
  data.frame(
    GSM = rownames(prop_music),
    prop_music,
    check.names = FALSE
  ),
  file.path(out, "80_proporciones_MuSiC.csv"),
  row.names = FALSE
)

cat("[R06] MuSiC completado\n")

# 6. Consolidar resultados

stopifnot(
  identical(
    dimnames(prop_music),
    dimnames(prop_nnls)
  )
)

formato_largo <- function(P, metodo) {

  data.frame(
    GSM = rep(
      rownames(P),
      times = ncol(P)
    ),
    tipo_celular = rep(
      colnames(P),
      each = nrow(P)
    ),
    proporcion = as.vector(P),
    metodo = metodo
  )
}

predicciones <- rbind(
  formato_largo(
    prop_music,
    "MuSiC"
  ),
  formato_largo(
    prop_nnls,
    "NNLS"
  )
)

stopifnot(
  nrow(predicciones) ==
    76L * 9L * 2L
)

write.csv(
  predicciones,
  file.path(out, "81_predicciones_consolidadas.csv"),
  row.names = FALSE
)

# 7. Resumen por metodo y tipo celular

resumen_metodo <- function(P, metodo) {

  do.call(
    rbind,
    lapply(colnames(P), function(t) {

      v <- P[, t]

      data.frame(
        metodo = metodo,
        tipo_celular = t,
        media = mean(v),
        mediana = median(v),
        sd = sd(v),
        Q1 = unname(quantile(v, 0.25)),
        Q3 = unname(quantile(v, 0.75)),
        minimo = min(v),
        maximo = max(v),
        n_ceros = sum(v == 0),
        porcentaje_ceros =
          100 * mean(v == 0)
      )
    })
  )
}

resumen <- rbind(
  resumen_metodo(
    prop_music,
    "MuSiC"
  ),
  resumen_metodo(
    prop_nnls,
    "NNLS"
  )
)

write.csv(
  resumen,
  file.path(out, "82_resumen_proporciones.csv"),
  row.names = FALSE
)

# 8. Comparacion entre metodos
# No equivale a exactitud frente a ground truth.

cor_segura <- function(x, y, metodo) {

  if (
    sd(x) == 0 ||
    sd(y) == 0
  ) {
    return(NA_real_)
  }

  cor(
    x,
    y,
    method = metodo
  )
}

comparacion <- do.call(
  rbind,
  lapply(tipos, function(t) {

    a <- prop_music[, t]

    z <- prop_nnls[, t]

    data.frame(
      tipo_celular = t,
      media_MuSiC = mean(a),
      media_NNLS = mean(z),
      mediana_MuSiC = median(a),
      mediana_NNLS = median(z),
      Pearson = cor_segura(
        a, z, "pearson"
      ),
      Spearman = cor_segura(
        a, z, "spearman"
      ),
      diferencia_absoluta_media =
        mean(abs(a - z)),
      diferencia_media =
        mean(a - z)
    )
  })
)

write.csv(
  comparacion,
  file.path(out, "83_comparacion_metodos.csv"),
  row.names = FALSE
)

# 9. Diferencias composicionales por muestra

distancias <- data.frame(
  GSM = gsm,
  diferencia_L1 = rowSums(
    abs(prop_music - prop_nnls)
  ),
  distancia_variacion_total =
    rowSums(
      abs(prop_music - prop_nnls)
    ) / 2,
  suma_MuSiC = rowSums(prop_music),
  suma_NNLS = rowSums(prop_nnls)
)

write.csv(
  distancias,
  file.path(out, "84_diferencias_por_muestra.csv"),
  row.names = FALSE
)

# 10. Guardar resultado consolidado

saveRDS(
  list(
    dataset = "GSE255359",
    metadata = b$metadata,
    tipos = tipos,
    MuSiC = prop_music,
    NNLS = prop_nnls,
    predicciones = predicciones,
    comparacion = comparacion,
    distancias = distancias,
    resumen = resumen,
    QC_NNLS = qc_nnls
  ),
  file.path(
    proc,
    "03_resultados_consolidados.rds"
  )
)

# 11. Integridad y metodologia

stopifnot(
  identical(
    md5_before,
    tools::md5sum(paths)
  )
)

result_paths <- c(
  paths,
  file.path(
    proc,
    c(
      "01_resultados_NNLS.rds",
      "02_resultados_completos_MuSiC.rds",
      "03_resultados_consolidados.rds"
    )
  )
)

write.csv(
  data.frame(
    path = result_paths,
    md5 = unname(
      tools::md5sum(result_paths)
    )
  ),
  file.path(out, "85_integridad_R06.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R06: deconvolucion exploratoria",
    "",
    "Dataset GSE255359: 76 muestras BASE.",
    "Metodo principal: MuSiC ponderado.",
    "Metodo alternativo: NNLS U50_S4_N50.",
    "Se conservan las referencias TRAIN congeladas.",
    "MuSiC recibe el SCE original y conteos crudos.",
    "NNLS utiliza 436 marcadores y su firma original.",
    "Los coeficientes NNLS se normalizan a suma uno.",
    "No se reentrenan modelos ni seleccionan marcadores.",
    "Se conservan nueve tipos celulares.",
    "No se imputan valores.",
    "Las diferencias entre metodos no son errores",
    "frente a una verdad de referencia.",
    "La concordancia no demuestra exactitud.",
    "La interpretacion de plasmablastos requiere cautela."
  ),
  file.path(out, "86_metodologia_R06.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(out, "87_sessionInfo.txt")
)

# 12. Resultados en consola

cat("\n=== DIMENSIONES MUSIC ===\n")
print(dim(prop_music))

cat("\n=== DIMENSIONES NNLS ===\n")
print(dim(prop_nnls))

cat("\n=== MEDIAS MUSIC (%) ===\n")
print(round(
  colMeans(prop_music) * 100,
  3
))

cat("\n=== MEDIAS NNLS (%) ===\n")
print(round(
  colMeans(prop_nnls) * 100,
  3
))

cat("\n=== MEDIANAS MUSIC (%) ===\n")
print(round(
  apply(prop_music, 2, median) * 100,
  3
))

cat("\n=== MEDIANAS NNLS (%) ===\n")
print(round(
  apply(prop_nnls, 2, median) * 100,
  3
))

cat("\n=== CEROS POR METODO ===\n")

print(rbind(
  MuSiC = colSums(prop_music == 0),
  NNLS = colSums(prop_nnls == 0)
))

cat("\n=== COMPARACION METODOS ===\n")
print(comparacion, row.names = FALSE)

cat("\n=== DISTANCIA VARIACION TOTAL ===\n")
print(summary(
  distancias$distancia_variacion_total
))

cat("\n=== RESIDUO RELATIVO NNLS ===\n")
print(summary(
  qc_nnls$residuo_relativo_L2
))

cat("\n=== TIEMPO MUSIC SEGUNDOS ===\n")
print(as.numeric(tiempo_music))

cat("\n=== ADVERTENCIAS MUSIC ===\n")
print(unique(advertencias_music))

cat("\nIntegridad final MD5: OK\n")
cat("\n[R06] COMPLETADO\n")