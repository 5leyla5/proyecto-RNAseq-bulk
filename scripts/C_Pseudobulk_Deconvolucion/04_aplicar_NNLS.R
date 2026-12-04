# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C04 - Deconvolucion NNLS sobre mezclas TEST
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

if (!requireNamespace("nnls", quietly = TRUE)) {
  stop("Paquete nnls no disponible")
}

cat("\n[C04] Aplicando NNLS congelado\n")

# 1. Rutas --------------------------------------------------

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

c02 <- "docs/C_Pseudobulk_Deconvolucion/02_mezclas_pseudobulk"

docs <- "docs/C_Pseudobulk_Deconvolucion/04_NNLS"

proc <- "data/processed/GSE176078/C/04_NNLS"

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

mix_path <- paste0(
  "data/processed/GSE176078/C/",
  "02_mezclas/01_mezclas_TEST.rds"
)

checks <- c(
  file.path(b06, "B06_OK.txt"),
  file.path(b06, "B06b_OK.txt"),
  file.path(c02, "C02_OK.txt"),
  file.path(c02, "C02b_OK.txt")
)

stopifnot(
  all(file.exists(checks)),
  all(vapply(
    checks,
    function(p) {
      identical(trimws(readLines(p)), "OK")
    },
    logical(1)
  ))
)

if (any(dir.exists(c(docs, proc)))) {
  stop("Existe una salida C04. Revisar antes de repetir.")
}

# 2. Verificar integridad ----------------------------------

m_ref <- read.csv(
  file.path(b06, "05_manifiesto_integridad.csv")
)

m_mix <- read.csv(
  file.path(c02, "06_integridad_mezclas.csv")
)

verificar <- function(m) {

  stopifnot(
    all(file.exists(m$path)),
    identical(
      unname(tools::md5sum(m$path)),
      as.character(m$md5)
    )
  )
}

verificar(m_ref)
verificar(m_mix)

# 3. Recuperar referencia congelada ------------------------

ref <- readRDS(ref_path)

types <- ref$types

genes <- ref$NNLS$genes

A <- ref$NNLS$A

stopifnot(
  ref$NNLS$config_id == "U50_S4_N50",
  length(types) == 9L,
  length(genes) == 450L,
  !anyDuplicated(genes),
  identical(dim(A), c(450L, 9L)),
  identical(rownames(A), genes),
  identical(colnames(A), types),
  all(is.finite(A)),
  all(A >= 0),
  qr(A)$rank == 9L
)

# 4. Recuperar mezclas TEST ---------------------------------
# No utilizar las proporciones reales para ajustar NNLS.

mezclas <- readRDS(mix_path)

Y <- mezclas$counts

info <- mezclas$info

rm(mezclas)

gc()

stopifnot(
  identical(dim(Y), c(29733L, 248L)),
  identical(colnames(Y), info$mix_id),
  nrow(info) == 248L,
  all(genes %in% rownames(Y)),
  setequal(info$Patient, ref$test_reserved),
  !any(info$Patient %in% ref$train),
  all(is.finite(Y)),
  all(Y >= 0),
  all(Y == floor(Y)),
  all(colSums(Y) == info$total_UMI),
  all(info$total_UMI > 0)
)

cat("Referencia: 450 genes x 9 tipos\n")
cat("Mezclas: 248\n")

# 5. Validacion del solucionador ----------------------------

prueba <- nnls::nnls(
  diag(3),
  c(1, 2, 3)
)

stopifnot(
  max(abs(
    coef(prueba) - c(1, 2, 3)
  )) < 1e-10
)

# 6. Transformaciones de B05c -------------------------------
# Normalizacion por biblioteca completa.
# No renormalizar exclusivamente sobre los 450 genes.

B <- sweep(
  Y[genes, , drop = FALSE],
  2,
  info$total_UMI,
  "/"
)

D <- A / 10000

stopifnot(
  identical(dim(B), c(450L, 248L)),
  identical(rownames(B), rownames(D)),
  all(is.finite(B)),
  all(B >= 0),
  all(colSums(B) > 0),
  all(colSums(B) <= 1 + 1e-12)
)

# 7. Aplicar NNLS ------------------------------------------

P <- matrix(
  NA_real_,
  nrow = 9L,
  ncol = 248L,
  dimnames = list(types, info$mix_id)
)

coeficientes <- P

auditoria <- vector("list", ncol(B))

for (j in seq_len(ncol(B))) {

  b <- B[, j]

  fit <- nnls::nnls(D, b)

  z <- as.numeric(coef(fit))

  stopifnot(
    length(z) == 9L,
    all(is.finite(z)),
    all(z >= 0),
    sum(z) > 0
  )

  # Mismo control de optimalidad utilizado en B05c.

  grad <- as.numeric(
    crossprod(
      D,
      D %*% z - b
    )
  )

  tol <- 1e-8 * max(
    1,
    max(abs(crossprod(D, b)))
  )

  stopifnot(
    all(grad >= -tol),
    all(abs(grad[z > 1e-10]) <= tol)
  )

  coeficientes[, j] <- z

  P[, j] <- z / sum(z)

  residuo <- as.numeric(
    b - D %*% z
  )

  auditoria[[j]] <- data.frame(
    mix_id = info$mix_id[j],
    Patient = info$Patient[j],
    scenario = info$scenario[j],
    n_genes = nrow(D),
    n_genes_detected = sum(b > 0),
    fraction_UMI_signature = sum(b),
    coefficient_sum = sum(z),
    proportion_sum = sum(P[, j]),
    residual_L2 = sqrt(sum(residuo^2)),
    kkt_OK = TRUE
  )

  if (j %% 31L == 0L) {
    cat("Mezclas completadas:", j, "/248\n")
  }
}

auditoria <- do.call(rbind, auditoria)

# 8. Validacion de proporciones -----------------------------

stopifnot(
  identical(dim(P), c(9L, 248L)),
  all(is.finite(P)),
  all(P >= 0),
  all(P <= 1),
  all(abs(colSums(P) - 1) < 1e-10),
  all(auditoria$kkt_OK)
)

pred <- data.frame(
  config_id = "U50_S4_N50",
  Patient = rep(info$Patient, each = 9L),
  mix_id = rep(info$mix_id, each = 9L),
  scenario = rep(info$scenario, each = 9L),
  celltype_major = rep(types, nrow(info)),
  prediction = as.vector(P)
)

stopifnot(
  nrow(pred) == 2232L,
  !anyNA(pred),
  !anyDuplicated(
    pred[, c("mix_id", "celltype_major")]
  )
)

# 9. Guardar resultados ------------------------------------

dir.create(docs, recursive = TRUE)
dir.create(proc, recursive = TRUE)

archivo <- file.path(
  proc,
  "01_predicciones_NNLS.rds"
)

saveRDS(
  list(
    proportions = P,
    predictions = pred,
    coefficients = coeficientes,
    audit = auditoria,
    method = "NNLS",
    config_id = "U50_S4_N50"
  ),
  archivo
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  pred,
  "01_predicciones_NNLS.csv"
)

guardar(
  auditoria,
  "02_auditoria_NNLS.csv"
)

guardar(
  data.frame(
    method = "NNLS",
    config_id = "U50_S4_N50",
    n_reference_genes = nrow(A),
    n_celltypes = nrow(P),
    n_mixtures = ncol(P),
    n_predictions = nrow(pred),
    n_successful = sum(auditoria$kkt_OK),
    reference_rank = qr(A)$rank,
    test_truth_used = FALSE,
    reference_modified = FALSE,
    nnls_version = as.character(
      packageVersion("nnls")
    )
  ),
  "03_resumen_NNLS.csv"
)

guardar(
  data.frame(
    path = archivo,
    md5 = unname(tools::md5sum(archivo)),
    bytes = file.info(archivo)$size
  ),
  "04_integridad_predicciones.csv"
)

# 10. Metodologia ------------------------------------------

writeLines(
  c(
    "# C04 - Deconvolucion NNLS TEST",
    "",
    "Se utiliza exclusivamente la referencia B06.",
    "Configuracion U50_S4_N50, 450 genes y nueve tipos.",
    "",
    "La referencia fue construida con 18 donantes TRAIN.",
    "Se aplica a 248 mezclas de ocho donantes TEST.",
    "",
    "Se reproduce la formulacion de B05c.",
    "La mezcla se divide por su biblioteca UMI completa.",
    "Despues se utilizan los 450 genes seleccionados.",
    "No se renormaliza sobre la firma de marcadores.",
    "",
    "La matriz de referencia escalada por UMI por tipo",
    "se divide por la constante numerica 10000.",
    "",
    "Se utiliza NNLS en escala lineal.",
    "Se comprueba optimalidad mediante condiciones KKT.",
    "Los coeficientes se normalizan a suma uno.",
    "",
    "No se utiliza la verdad conocida para ajustar.",
    "No se seleccionan marcadores en TEST.",
    "No se modifica la referencia congelada.",
    "",
    "El residuo L2 mide ajuste de expresion.",
    "No equivale al error de proporciones celulares.",
    "",
    "Las metricas MAE y RMSE se evaluaran en D.",
    "",
    "Fundamento metodologico:",
    "Avila Cobos et al. (2020).",
    "https://doi.org/10.1038/s41467-020-19015-1",
    "",
    "Paquete NNLS:",
    "https://CRAN.R-project.org/package=nnls",
    "",
    "La formulacion especifica de referencia escalada",
    "es una adaptacion experimental definida en B."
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

# 11. Validacion final -------------------------------------

reabierto <- readRDS(archivo)

stopifnot(
  identical(reabierto$proportions, P),
  identical(reabierto$predictions, pred),
  identical(reabierto$coefficients, coeficientes)
)

verificar(m_ref)
verificar(m_mix)

cat("\n=== RESUMEN C04 ===\n")

cat("Configuracion:", ref$NNLS$config_id, "\n")
cat("Genes:", nrow(A), "\n")
cat("Rango referencia:", qr(A)$rank, "\n")
cat("Mezclas:", ncol(P), "\n")
cat("Predicciones:", nrow(pred), "\n")
cat("Soluciones KKT validas:", sum(auditoria$kkt_OK), "\n")

cat("\nGenes detectados por mezcla:\n")
print(summary(auditoria$n_genes_detected))

cat("\nFraccion UMI cubierta por la firma:\n")
print(summary(auditoria$fraction_UMI_signature))

cat("\nSuma de proporciones:\n")
print(range(colSums(P)))

cat("\nReferencias y mezclas intactas: SI\n")

cat(
  "Minutos:",
  as.numeric(difftime(
    Sys.time(),
    inicio,
    units = "mins"
  )),
  "\n"
)

writeLines("OK", file.path(docs, "C04_OK.txt"))

cat("\n[C04] COMPLETADO\n")
