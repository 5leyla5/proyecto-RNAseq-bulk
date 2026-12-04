# ============================================================
# B/05f.3 - Prueba piloto MuSiC
# GSE176078 - Validacion interna TRAIN
# ============================================================

inicio <- Sys.time()

library(Matrix)
library(SingleCellExperiment)
library(MuSiC)

cat("\n[B05f.3] Iniciando piloto MuSiC\n")

# 1. Rutas --------------------------------------------------

base <- "data/processed/GSE176078/B"

archivo_sce <- file.path(
  base,
  "05f_MuSiC/01_sce_train.rds"
)

archivo_mezclas <- file.path(
  base,
  "05c_LODO/01_mezclas_LODO.rds"
)

archivo_pred <- file.path(
  base,
  "05c_LODO/02_predicciones_LODO.rds"
)

particion <- "docs/B_Referencia_Celular/02_particion"

docs <- "docs/B_Referencia_Celular/05f_MuSiC/03_piloto"

salida <- file.path(
  base,
  "05f_MuSiC/03_piloto"
)

stopifnot(
  file.exists(archivo_sce),
  file.exists(archivo_mezclas),
  file.exists(archivo_pred),
  file.exists(
    "docs/B_Referencia_Celular/05f_MuSiC/02_referencia/B05f2_OK.txt"
  ),
  file.exists(
    "docs/B_Referencia_Celular/05c_validacion_LODO/B05c_OK.txt"
  )
)

if (file.exists(file.path(docs, "B05f3_OK.txt"))) {
  stop("El piloto ya fue completado.")
}

# 2. Validar particion --------------------------------------

train <- sort(readLines(
  file.path(particion, "07_donantes_train.txt")
))

test <- readLines(
  file.path(particion, "08_donantes_test.txt")
)

stopifnot(
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L
)

# Donante elegido sin utilizar resultados predictivos

donante <- train[1]

cat("\nDonante piloto:", donante, "\n")

# 3. Cargar referencia --------------------------------------

sce <- readRDS(archivo_sce)

stopifnot(
  validObject(sce),
  identical(as.integer(dim(sce)), c(29733L, 56093L)),
  setequal(unique(sce$Patient), train),
  !any(sce$Patient %in% test)
)

tipos <- sort(unique(as.character(sce$celltype_major)))

stopifnot(length(tipos) == 9L)

# Excluir donante piloto antes de ajustar MuSiC

sce_fit <- sce[, sce$Patient != donante]

stopifnot(
  length(unique(sce_fit$Patient)) == 17L,
  !any(sce_fit$Patient == donante),
  !any(sce_fit$Patient %in% test),
  setequal(unique(sce_fit$celltype_major), tipos)
)

rm(sce)
gc()

cat("\nReferencia de ajuste:\n")
show(sce_fit)

cat("\nCobertura celular:\n")

print(table(
  sce_fit$Patient,
  sce_fit$celltype_major
))

# 4. Recuperar mezclas de B05c ------------------------------

mezclas <- readRDS(archivo_mezclas)

stopifnot(
  all(c("counts", "truth", "info") %in% names(mezclas)),
  nrow(mezclas$info) == 558L,
  !any(mezclas$info$Patient %in% test)
)

info <- mezclas$info[
  mezclas$info$Patient == donante,
  ,
  drop = FALSE
]

ids <- as.character(info$mix_id)

stopifnot(
  nrow(info) == 31L,
  anyDuplicated(ids) == 0L,
  all(ids %in% colnames(mezclas$counts)),
  all(ids %in% colnames(mezclas$truth)),
  all(tipos %in% rownames(mezclas$truth))
)

bulk <- as.matrix(
  mezclas$counts[, ids, drop = FALSE]
)

verdad <- mezclas$truth[
  tipos,
  ids,
  drop = FALSE
]

stopifnot(
  all(is.finite(bulk)),
  all(bulk >= 0),
  all(bulk == floor(bulk)),
  all(colSums(bulk) > 0),
  max(abs(colSums(verdad) - 1)) < 1e-8,
  identical(colnames(bulk), colnames(verdad)),
  !anyDuplicated(rownames(bulk))
)

rm(mezclas)
gc()

# 5. Genes compartidos --------------------------------------
# No se aplica la firma NNLS de 450 genes

genes <- intersect(
  rownames(sce_fit),
  rownames(bulk)
)

stopifnot(length(genes) > 0)

bulk <- bulk[genes, , drop = FALSE]

sce_fit <- sce_fit[genes, ]

stopifnot(
  identical(rownames(bulk), rownames(sce_fit))
)

cat("\nGenes compartidos:", length(genes), "\n")
cat("Mezclas piloto:", ncol(bulk), "\n")

# 6. Ejecutar MuSiC -----------------------------------------

cat("\n[B05f.3] Ejecutando music_prop\n")

inicio_music <- Sys.time()

resultado <- MuSiC::music_prop(
  bulk.mtx = bulk,
  sc.sce = sce_fit,
  markers = NULL,
  clusters = "celltype_major",
  samples = "Patient",
  select.ct = tipos,
  cell_size = NULL,
  ct.cov = FALSE,
  verbose = TRUE,
  iter.max = 1000,
  nu = 1e-4,
  eps = 0.01,
  centered = FALSE,
  normalize = FALSE
)

minutos_music <- as.numeric(
  difftime(
    Sys.time(),
    inicio_music,
    units = "mins"
  )
)

cat("\nComponentes devueltos por MuSiC:\n")
print(names(resultado))

# 7. Recuperar proporciones estimadas ------------------------

stopifnot(
  "Est.prop.weighted" %in% names(resultado)
)

estimado <- as.matrix(
  resultado$Est.prop.weighted
)

stopifnot(
  all(ids %in% rownames(estimado)),
  all(tipos %in% colnames(estimado))
)

estimado <- estimado[
  ids,
  tipos,
  drop = FALSE
]

stopifnot(
  identical(dim(estimado), c(31L, 9L)),
  all(is.finite(estimado)),
  all(estimado >= -1e-8),
  max(abs(rowSums(estimado) - 1)) < 1e-6
)

# 8. Construir tabla de predicciones -------------------------

pred_music <- data.frame(
  config_id = "MuSiC",
  Patient = donante,
  mix_id = rep(ids, each = length(tipos)),
  celltype_major = rep(tipos, length(ids)),
  scenario = rep(info$scenario, each = length(tipos)),
  truth = as.vector(verdad),
  prediction = as.vector(t(estimado))
)

pred_music$error <-
  pred_music$prediction - pred_music$truth

pred_music$abs_error <-
  abs(pred_music$error)

pred_music$sq_error <-
  pred_music$error^2

# 9. Recuperar comparadores existentes -----------------------

prev <- readRDS(archivo_pred)

columnas <- c(
  "config_id",
  "Patient",
  "mix_id",
  "celltype_major",
  "scenario",
  "truth",
  "prediction"
)

stopifnot(all(columnas %in% names(prev)))

prev <- prev[
  prev$Patient == donante &
  prev$config_id %in% c("BASE", "U50_S4_N50"),
  columnas,
  drop = FALSE
]

stopifnot(
  nrow(prev) == 2L * 31L * 9L
)

# Verificar que las proporciones reales sean identicas

clave <- function(x) {
  paste(x$mix_id, x$celltype_major, sep = "__")
}

stopifnot(
  !anyDuplicated(clave(pred_music))
)

for (modelo in c("BASE", "U50_S4_N50")) {

  z <- prev[prev$config_id == modelo, ]

  idx <- match(clave(z), clave(pred_music))

  stopifnot(
    nrow(z) == 279L,
    !anyDuplicated(clave(z)),
    !anyNA(idx),
    max(abs(z$truth - pred_music$truth[idx])) < 1e-10
  )
}

comparacion <- rbind(
  prev,
  pred_music[, columnas]
)

comparacion$error <-
  comparacion$prediction - comparacion$truth

comparacion$abs_error <-
  abs(comparacion$error)

comparacion$sq_error <-
  comparacion$error^2

comparacion$evaluation <- ifelse(
  comparacion$scenario == "natural",
  "natural",
  "simulated"
)

# 10. Metricas ----------------------------------------------

resumir <- function(datos, formula) {

  r <- aggregate(
    formula,
    datos,
    mean
  )

  r$MAE <- r$abs_error

  r$RMSE <- sqrt(r$sq_error)

  r$bias <- r$error

  r
}

metricas <- resumir(
  comparacion,
  cbind(abs_error, sq_error, error) ~
    config_id + evaluation
)

por_tipo <- resumir(
  comparacion,
  cbind(abs_error, sq_error, error) ~
    config_id + evaluation + celltype_major
)

por_escenario <- resumir(
  comparacion,
  cbind(abs_error, sq_error, error) ~
    config_id + scenario
)

# 11. Guardar resultados ------------------------------------

dir.create(docs, recursive = TRUE, showWarnings = FALSE)

dir.create(salida, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  resultado,
  file.path(salida, "01_resultado_MuSiC.rds")
)

saveRDS(
  comparacion,
  file.path(salida, "02_predicciones_piloto.rds")
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(metricas, "01_metricas_piloto.csv")
guardar(por_tipo, "02_metricas_por_tipo.csv")
guardar(por_escenario, "03_metricas_por_escenario.csv")
guardar(comparacion, "04_predicciones_piloto.csv")

guardar(
  data.frame(
    donante_piloto = donante,
    n_donantes_ajuste = 17L,
    n_celulas_ajuste = ncol(sce_fit),
    n_genes_compartidos = length(genes),
    n_mezclas = length(ids),
    n_tipos = length(tipos),
    minutos_MuSiC = minutos_music,
    version_MuSiC = as.character(packageVersion("MuSiC")),
    donantes_test_incluidos = 0L
  ),
  "05_configuracion_piloto.csv"
)

writeLines(
  c(
    "# B/05f.3 - Piloto MuSiC",
    "",
    "Se utiliza el primer donante TRAIN en orden alfabetico.",
    "La seleccion no depende de su desempeno anterior.",
    "Se excluye completamente de la referencia de ajuste.",
    "",
    "Se reutilizan las 31 mezclas existentes de B05c.",
    "No se crean nuevas mezclas.",
    "Se conservan los nueve tipos celulares.",
    "",
    "MuSiC utiliza markers=NULL y cell_size=NULL.",
    "Se mantienen los parametros predeterminados.",
    "",
    "El piloto verifica factibilidad tecnica.",
    "No permite elegir el mejor metodo de deconvolucion.",
    "",
    "Wang et al. 2019:",
    "https://doi.org/10.1038/s41467-018-08023-x",
    "",
    "Documentacion oficial:",
    "https://xuranw.github.io/MuSiC/reference/music_prop.html"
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

# 12. Mostrar resultados ------------------------------------

cat("\n=== METRICAS PILOTO ===\n")
print(metricas, row.names = FALSE)

cat("\n=== METRICAS POR ESCENARIO ===\n")
print(por_escenario, row.names = FALSE)

cat("\n=== METRICAS POR TIPO ===\n")
print(por_tipo, row.names = FALSE)

cat("\nMinutos MuSiC:", minutos_music, "\n")

cat(
  "\nMinutos totales:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "B05f3_OK.txt")
)

cat("\n[B05f.3] COMPLETADO\n")
