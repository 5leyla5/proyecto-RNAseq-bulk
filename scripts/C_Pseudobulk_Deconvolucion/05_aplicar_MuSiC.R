# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C05 - Deconvolucion MuSiC sobre mezclas TEST
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(MuSiC)
})

cat("\n[C05] Aplicando MuSiC congelado\n")

# 1. Rutas --------------------------------------------------

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

c02 <- "docs/C_Pseudobulk_Deconvolucion/02_mezclas_pseudobulk"

docs <- "docs/C_Pseudobulk_Deconvolucion/05_MuSiC"

proc <- "data/processed/GSE176078/C/05_MuSiC"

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
  stop("Existe una salida C05. Revisar antes de repetir.")
}

# 2. Integridad de entradas --------------------------------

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

# 3. Recuperar configuracion B06 ----------------------------

ref <- readRDS(ref_path)

types <- ref$types

params <- ref$MuSiC$params

stopifnot(
  ref$primary == "MuSiC",
  length(types) == 9L,
  length(ref$train) == 18L,
  length(ref$test_reserved) == 8L,
  !any(ref$train %in% ref$test_reserved),

  identical(
    as.character(packageVersion("MuSiC")),
    ref$MuSiC$version
  ),

  identical(
    packageDescription("MuSiC")$RemoteSha,
    ref$MuSiC$commit
  ),

  identical(
    unname(tools::md5sum(ref$MuSiC$sce_path)),
    ref$MuSiC$md5
  ),

  identical(params$clusters, "celltype_major"),
  identical(params$samples, "Patient"),
  identical(params$select.ct, types),
  is.null(params$markers),
  is.null(params$cell_size),
  identical(params$ct.cov, FALSE),
  params$iter.max == 1000,
  params$nu == 1e-4,
  params$eps == 0.01,
  identical(params$centered, FALSE),
  identical(params$normalize, FALSE)
)

cat("Version y configuracion MuSiC verificadas\n")

# 4. Recuperar referencia single-cell -----------------------

sce <- readRDS(ref$MuSiC$sce_path)

stopifnot(
  validObject(sce),

  identical(
    as.integer(dim(sce)),
    c(29733L, 56093L)
  ),

  setequal(sce$Patient, ref$train),

  !any(sce$Patient %in% ref$test_reserved),

  setequal(sce$celltype_major, types),

  inherits(
    assay(sce, "counts"),
    "dgCMatrix"
  ),

  sum(assay(sce, "counts")) == 412051903,

  !anyDuplicated(rownames(sce))
)

cat("Referencia TRAIN: 18 donantes, 56093 celulas\n")

# 5. Recuperar mezclas TEST --------------------------------
# No utilizar la verdad conocida para estimar proporciones.

mezclas <- readRDS(mix_path)

Y <- mezclas$counts
info <- mezclas$info

rm(mezclas)

gc()

stopifnot(
  identical(dim(Y), c(29733L, 248L)),
  identical(colnames(Y), info$mix_id),
  !anyDuplicated(info$mix_id),
  !anyDuplicated(rownames(Y)),

  setequal(
    info$Patient,
    ref$test_reserved
  ),

  !any(info$Patient %in% ref$train),

  all(table(info$Patient) == 31L),

  all(is.finite(Y)),
  all(Y >= 0),
  all(Y == floor(Y)),
  all(colSums(Y) == info$total_UMI)
)

# 6. Armonizar genes ---------------------------------------

genes <- intersect(
  rownames(sce),
  rownames(Y)
)

stopifnot(length(genes) == 29733L)

Y <- Y[genes, , drop = FALSE]

sce <- sce[genes, ]

stopifnot(
  identical(rownames(Y), rownames(sce))
)

cat("Genes compartidos de entrada:", length(genes), "\n")

# 7. Aplicar MuSiC por donante TEST -------------------------
# Todos los donantes usan la misma referencia TRAIN completa.
# Se conserva el agrupamiento por donante usado en B05f4.

P <- matrix(
  NA_real_,
  nrow = length(types),
  ncol = nrow(info),
  dimnames = list(types, info$mix_id)
)

test <- sort(ref$test_reserved)

auditoria <- vector("list", length(test))

resultados <- vector("list", length(test))

names(resultados) <- test

for (i in seq_along(test)) {

  donor <- test[i]

  ix <- which(info$Patient == donor)

  ids <- info$mix_id[ix]

  bulk <- as.matrix(
    Y[, ids, drop = FALSE]
  )

  stopifnot(
    length(ids) == 31L,
    identical(rownames(bulk), rownames(sce)),
    all(colSums(bulk) > 0),
    !donor %in% sce$Patient
  )

  cat(
    "\nDonante TEST:",
    donor,
    "|", i, "/8\n"
  )

  t0 <- Sys.time()

  argumentos <- c(
    list(
      bulk.mtx = bulk,
      sc.sce = sce
    ),
    params
  )

  resultado <- do.call(
    MuSiC::music_prop,
    argumentos
  )

  est <- resultado$Est.prop.weighted

  stopifnot(
    is.matrix(est) || is.data.frame(est),
    !anyDuplicated(rownames(est)),
    !anyDuplicated(colnames(est)),
    setequal(rownames(est), ids),
    setequal(colnames(est), types)
  )

  est <- as.matrix(
    est[ids, types, drop = FALSE]
  )

  stopifnot(
    identical(dim(est), c(31L, 9L)),
    all(is.finite(est)),
    all(est >= 0),
    all(est <= 1 + 1e-8),
    all(abs(rowSums(est) - 1) < 1e-6)
  )

  P[, ids] <- t(est)

  resultados[[donor]] <- resultado

  auditoria[[i]] <- data.frame(
    Patient = donor,
    n_train_donors = length(ref$train),
    n_train_cells = ncol(sce),
    n_test_donors_in_reference = 0L,
    n_genes_input = length(genes),
    n_mixes = length(ids),
    valid_predictions = nrow(est),
    min_proportion_sum = min(rowSums(est)),
    max_proportion_sum = max(rowSums(est)),
    seconds = as.numeric(difftime(
      Sys.time(),
      t0,
      units = "secs"
    ))
  )

  cat(
    "Donante completado:",
    donor,
    "| 31 mezclas\n"
  )

  rm(resultado, est, bulk, argumentos)

  invisible(gc())
}

auditoria <- do.call(rbind, auditoria)

# 8. Validar proporciones ----------------------------------

stopifnot(
  identical(dim(P), c(9L, 248L)),
  all(is.finite(P)),
  all(P >= 0),
  all(P <= 1 + 1e-8),
  all(abs(colSums(P) - 1) < 1e-6),
  sum(auditoria$valid_predictions) == 248L
)

# 9. Consolidar predicciones -------------------------------

pred <- data.frame(
  config_id = "MuSiC",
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

# 10. Guardar resultados -----------------------------------

dir.create(docs, recursive = TRUE)
dir.create(proc, recursive = TRUE)

archivo <- file.path(
  proc,
  "01_predicciones_MuSiC.rds"
)

saveRDS(
  list(
    proportions = P,
    predictions = pred,
    audit = auditoria,
    method = "MuSiC",
    params = params
  ),
  archivo
)

saveRDS(
  resultados,
  file.path(proc, "02_resultados_completos_MuSiC.rds")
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
  "01_predicciones_MuSiC.csv"
)

guardar(
  auditoria,
  "02_auditoria_MuSiC.csv"
)

guardar(
  data.frame(
    method = "MuSiC",
    version = ref$MuSiC$version,
    commit = ref$MuSiC$commit,
    n_train_donors = length(ref$train),
    n_train_cells = ncol(sce),
    n_genes_input = length(genes),
    n_test_donors = length(test),
    n_mixtures = ncol(P),
    n_predictions = nrow(pred),
    test_truth_used = FALSE,
    reference_modified = FALSE
  ),
  "03_resumen_MuSiC.csv"
)

archivos <- c(
  archivo,
  file.path(proc, "02_resultados_completos_MuSiC.rds")
)

guardar(
  data.frame(
    path = archivos,
    md5 = unname(tools::md5sum(archivos)),
    bytes = file.info(archivos)$size
  ),
  "04_integridad_predicciones.csv"
)

# 11. Metodologia ------------------------------------------

writeLines(
  c(
    "# C05 - Deconvolucion MuSiC TEST",
    "",
    "Se utiliza la referencia completa TRAIN congelada",
    "en B06: 18 donantes y 56093 celulas.",
    "",
    "Se utiliza MuSiC 1.0.0, con el commit registrado",
    "durante la instalacion y validacion interna.",
    "",
    "Todos los parametros se recuperan de B06.",
    "No se ajustan parametros utilizando TEST.",
    "",
    "Se utilizan conteos crudos como entrada.",
    "No se aplica logaritmo, CPM ni TPM previamente.",
    "",
    "Los 29733 genes son compartidos de entrada.",
    "MuSiC realiza internamente sus filtros y seleccion",
    "de genes elegibles durante la estimacion.",
    "",
    "Se procesan 31 mezclas por donante TEST.",
    "Cada grupo utiliza la misma referencia TRAIN.",
    "Este agrupamiento conserva el esquema de B05f4.",
    "",
    "Se extrae Est.prop.weighted del resultado.",
    "No se renormalizan ni corrigen las predicciones",
    "despues de su estimacion.",
    "",
    "Se guardan 2232 proporciones estimadas.",
    "No se utiliza la verdad conocida para ajustar.",
    "",
    "La evaluacion MAE, RMSE y sesgo se realiza en D.",
    "",
    "Referencia bibliografica:",
    "Wang et al. (2019). Nature Communications 10:380.",
    "https://doi.org/10.1038/s41467-018-08023-x",
    "",
    "Documentacion oficial:",
    "https://xuranw.github.io/MuSiC/articles/MuSiC.html",
    "https://xuranw.github.io/MuSiC/reference/music_prop.html"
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

# 12. Validacion final -------------------------------------

reabierto <- readRDS(archivo)

stopifnot(
  identical(reabierto$proportions, P),
  identical(reabierto$predictions, pred),
  identical(reabierto$params, params)
)

verificar(m_ref)
verificar(m_mix)

cat("\n=== RESUMEN C05 ===\n")

cat("MuSiC:", ref$MuSiC$version, "\n")
cat("Donantes TRAIN:", length(ref$train), "\n")
cat("Celulas TRAIN:", ncol(sce), "\n")
cat("Donantes TEST:", length(test), "\n")
cat("Genes de entrada:", length(genes), "\n")
cat("Mezclas:", ncol(P), "\n")
cat("Predicciones:", nrow(pred), "\n")

cat("\n=== AUDITORIA POR DONANTE ===\n")

print(auditoria, row.names = FALSE)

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

writeLines("OK", file.path(docs, "C05_OK.txt"))

cat("\n[C05] COMPLETADO\n")
