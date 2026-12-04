# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C06 - Consolidacion de predicciones TEST
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

cat("\n[C06] Consolidando predicciones TEST\n")

# 1. Rutas --------------------------------------------------

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

c <- "docs/C_Pseudobulk_Deconvolucion"

p <- "data/processed/GSE176078/C"

docs <- file.path(c, "06_predicciones_consolidadas")

proc <- file.path(p, "06_predicciones_consolidadas")

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

mix_path <- file.path(
  p,
  "02_mezclas/01_mezclas_TEST.rds"
)

checks <- c(
  file.path(b06, "B06_OK.txt"),
  file.path(b06, "B06b_OK.txt"),
  file.path(c, "01_preparacion_test/C01_OK.txt"),
  file.path(c, "02_mezclas_pseudobulk/C02_OK.txt"),
  file.path(c, "02_mezclas_pseudobulk/C02b_OK.txt"),
  file.path(c, "03_basal/C03_OK.txt"),
  file.path(c, "04_NNLS/C04_OK.txt"),
  file.path(c, "05_MuSiC/C05_OK.txt")
)

stopifnot(
  all(file.exists(checks)),
  all(vapply(
    checks,
    function(x) {
      identical(trimws(readLines(x)), "OK")
    },
    logical(1)
  ))
)

if (any(dir.exists(c(docs, proc)))) {
  stop("Existe una salida C06. Revisar antes de repetir.")
}

# 2. Verificar integridad de todas las entradas -------------

manifiestos <- c(
  file.path(b06, "05_manifiesto_integridad.csv"),
  file.path(c, "02_mezclas_pseudobulk/06_integridad_mezclas.csv"),
  file.path(c, "03_basal/04_integridad_predicciones.csv"),
  file.path(c, "04_NNLS/04_integridad_predicciones.csv"),
  file.path(c, "05_MuSiC/04_integridad_predicciones.csv")
)

integridad <- do.call(
  rbind,
  lapply(
    manifiestos,
    function(x) {

      z <- read.csv(x)

      z$manifest <- x

      z
    }
  )
)

verificar <- function() {

  stopifnot(
    all(file.exists(integridad$path)),
    identical(
      unname(tools::md5sum(integridad$path)),
      as.character(integridad$md5)
    )
  )
}

verificar()

cat("Integridad de entradas verificada\n")

# 3. Recuperar referencia y verdad conocida ----------------

ref <- readRDS(ref_path)

mezclas <- readRDS(mix_path)

info <- mezclas$info
truth <- mezclas$truth
N <- mezclas$cell_counts

types <- ref$types

ids <- info$mix_id

stopifnot(
  nrow(info) == 248L,
  length(types) == 9L,
  !anyDuplicated(ids),
  identical(dim(truth), c(9L, 248L)),
  identical(dim(N), c(9L, 248L)),
  identical(rownames(truth), types),
  identical(colnames(truth), ids),
  identical(dimnames(N), dimnames(truth)),
  all(is.finite(truth)),
  all(truth >= 0),
  all(truth <= 1),
  all(N >= 0),
  all(N == floor(N)),
  all(colSums(N) == info$n_cells),
  all(abs(colSums(truth) - 1) < 1e-12),
  max(abs(
    truth - sweep(N, 2, info$n_cells, "/")
  )) < 1e-12,
  setequal(info$Patient, ref$test_reserved),
  !any(info$Patient %in% ref$train)
)

rm(mezclas)
invisible(gc())

# 4. Tabla canonica de proporciones reales -----------------

real <- data.frame(
  Patient = rep(info$Patient, each = 9L),
  subtype = rep(info$subtype, each = 9L),
  mix_id = rep(ids, each = 9L),
  scenario = rep(info$scenario, each = 9L),
  celltype_major = rep(types, length(ids)),
  n_cells_total = rep(info$n_cells, each = 9L),
  n_cells_type = as.vector(N),
  total_UMI = rep(info$total_UMI, each = 9L),
  truth = as.vector(truth)
)

key <- function(x) {
  paste(x$mix_id, x$celltype_major, sep = "|||")
}

stopifnot(
  nrow(real) == 2232L,
  !anyDuplicated(key(real))
)

# 5. Recuperar predicciones --------------------------------

archivos <- c(
  BASE = file.path(
    p, "03_basal/01_predicciones_basal.rds"
  ),
  U50_S4_N50 = file.path(
    p, "04_NNLS/01_predicciones_NNLS.rds"
  ),
  MuSiC = file.path(
    p, "05_MuSiC/01_predicciones_MuSiC.rds"
  )
)

metodos <- names(archivos)

resultados <- vector(
  "list",
  length(metodos)
)

names(resultados) <- metodos

auditoria <- resultados

# 6. Alinear y validar cada metodo -------------------------

for (m in metodos) {

  obj <- readRDS(archivos[[m]])

  pred <- obj$predictions

  P <- obj$proportions

  stopifnot(
    nrow(pred) == 2232L,
    !anyDuplicated(key(pred)),
    all(pred$config_id == m),
    setequal(key(pred), key(real)),
    identical(dim(P), c(9L, 248L)),
    identical(rownames(P), types),
    identical(colnames(P), ids)
  )

  j <- match(
    key(real),
    key(pred)
  )

  stopifnot(!anyNA(j))

  pred <- pred[j, , drop = FALSE]

  stopifnot(
    identical(
      as.character(pred$Patient),
      as.character(real$Patient)
    ),
    identical(
      as.character(pred$scenario),
      as.character(real$scenario)
    ),
    identical(
      as.character(pred$mix_id),
      as.character(real$mix_id)
    ),
    identical(
      as.character(pred$celltype_major),
      as.character(real$celltype_major)
    ),
    all(is.finite(pred$prediction)),
    all(pred$prediction >= 0),
    all(pred$prediction <= 1 + 1e-8),
    max(abs(
      pred$prediction - as.vector(P)
    )) < 1e-12,
    all(abs(colSums(P) - 1) < 1e-6)
  )

  z <- real

  z$config_id <- m

  z$prediction <- pred$prediction

  resultados[[m]] <- z

  auditoria[[m]] <- data.frame(
    config_id = m,
    n_donors = length(unique(z$Patient)),
    n_mixtures = length(unique(z$mix_id)),
    n_celltypes = length(unique(z$celltype_major)),
    n_predictions = nrow(z),
    missing_predictions = sum(is.na(z$prediction)),
    min_proportion_sum = min(colSums(P)),
    max_proportion_sum = max(colSums(P)),
    truth_alignment_OK = TRUE,
    predictions_unchanged = TRUE
  )

  cat(
    "Metodo validado:",
    m,
    "|", nrow(z),
    "predicciones\n"
  )
}

# 7. Consolidar ------------------------------------------------

consolidado <- do.call(
  rbind,
  resultados
)

rownames(consolidado) <- NULL

audit <- do.call(
  rbind,
  auditoria
)

rownames(audit) <- NULL

consolidado$evaluation <- ifelse(
  consolidado$scenario == "natural",
  "natural",
  "simulated"
)

stopifnot(
  nrow(consolidado) == 6696L,
  !anyNA(consolidado),
  !anyDuplicated(
    consolidado[
      ,
      c("config_id", "mix_id", "celltype_major")
    ]
  ),
  all(table(consolidado$config_id) == 2232L),
  all(table(
    consolidado$config_id,
    consolidado$Patient
  ) == 279L),
  sum(consolidado$evaluation == "natural") == 216L,
  sum(consolidado$evaluation == "simulated") == 6480L,
  all(audit$truth_alignment_OK),
  all(audit$predictions_unchanged)
)

# 8. Guardar resultados ------------------------------------

dir.create(docs, recursive = TRUE)
dir.create(proc, recursive = TRUE)

archivo <- file.path(
  proc,
  "01_predicciones_TEST_consolidadas.rds"
)

saveRDS(
  consolidado,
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
  consolidado,
  "01_predicciones_TEST_consolidadas.csv"
)

guardar(
  audit,
  "02_auditoria_metodos.csv"
)

guardar(
  as.data.frame(
    table(
      config_id = consolidado$config_id,
      scenario = consolidado$scenario
    )
  ),
  "03_cobertura_metodo_escenario.csv"
)

guardar(
  integridad,
  "04_integridad_entradas.csv"
)

guardar(
  data.frame(
    path = archivo,
    md5 = unname(tools::md5sum(archivo)),
    bytes = file.info(archivo)$size
  ),
  "05_integridad_consolidado.csv"
)

# 9. Metodologia -------------------------------------------

writeLines(
  c(
    "# C06 - Consolidacion de predicciones TEST",
    "",
    "Se consolidan tres conjuntos de predicciones:",
    "BASE, NNLS U50_S4_N50 y MuSiC.",
    "",
    "Cada metodo aporta 2232 predicciones.",
    "248 mezclas por nueve tipos celulares.",
    "6696 registros totales.",
    "",
    "Se utilizan las proporciones reales de C02.",
    "La union se realiza mediante mix_id y celltype_major.",
    "Se verifica coincidencia de donante y escenario.",
    "",
    "Se registran los numeros de celulas reales,",
    "proporciones conocidas y proporciones estimadas.",
    "",
    "No se modifican las predicciones originales.",
    "No se ajustan referencias ni parametros.",
    "No se realiza ninguna correccion posterior.",
    "",
    "La verdad conocida se incorpora exclusivamente",
    "para preparar la evaluacion independiente D.",
    "",
    "No se calculan MAE, RMSE ni sesgo en C06.",
    "",
    "La unidad biologica independiente es el donante.",
    "Las mezclas del mismo donante no son replicas",
    "biologicas independientes.",
    "",
    "Las mezclas naturales se mantienen separadas",
    "de las simuladas para la evaluacion."
  ),
  file.path(docs, "06_metodologia.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "07_sessionInfo.txt")
)

# 10. Validacion final -------------------------------------

stopifnot(
  identical(readRDS(archivo), consolidado)
)

verificar()

cat("\n=== AUDITORIA FINAL C06 ===\n")

print(audit, row.names = FALSE)

cat("\n=== REGISTROS POR METODO ===\n")

print(table(consolidado$config_id))

cat("\n=== REGISTROS POR ESCENARIO ===\n")

print(table(
  consolidado$config_id,
  consolidado$scenario
))

cat("\nTotal registros:", nrow(consolidado), "\n")

cat("Donantes TEST:", length(unique(consolidado$Patient)), "\n")

cat("Mezclas:", length(unique(consolidado$mix_id)), "\n")

cat("Referencias, mezclas y predicciones intactas: SI\n")

cat(
  "Minutos:",
  as.numeric(difftime(
    Sys.time(),
    inicio,
    units = "mins"
  )),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "C06_OK.txt")
)

cat("\n[C06] COMPLETADO\n")
