# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C03 - Aplicacion del comparador basal congelado
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n[C03] Aplicando comparador basal\n")

# 1. Rutas --------------------------------------------------

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

c02 <- "docs/C_Pseudobulk_Deconvolucion/02_mezclas_pseudobulk"

docs <- "docs/C_Pseudobulk_Deconvolucion/03_basal"

proc <- "data/processed/GSE176078/C/03_basal"

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

mix_path <- paste0(
  "data/processed/GSE176078/C/",
  "02_mezclas/01_mezclas_TEST.rds"
)

stopifnot(
  identical(
    trimws(readLines(file.path(b06, "B06_OK.txt"))),
    "OK"
  ),
  identical(
    trimws(readLines(file.path(c02, "C02_OK.txt"))),
    "OK"
  ),
  identical(
    trimws(readLines(file.path(c02, "C02b_OK.txt"))),
    "OK"
  )
)

if (any(dir.exists(c(docs, proc)))) {
  stop("Existe una salida C03. Revisar antes de repetir.")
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

# 3. Recuperar referencia y catalogo de mezclas -------------

ref <- readRDS(ref_path)

info <- read.csv(
  file.path(c02, "01_inventario_mezclas.csv"),
  stringsAsFactors = FALSE
)

types <- ref$types

base <- ref$baseline[types]

stopifnot(
  length(types) == 9L,
  length(base) == 9L,
  all(is.finite(base)),
  all(base >= 0),
  abs(sum(base) - 1) < 1e-12,
  nrow(info) == 248L,
  !anyDuplicated(info$mix_id),
  setequal(info$Patient, ref$test_reserved),
  !any(info$Patient %in% ref$train),
  all(table(info$Patient) == 31L)
)

# 4. Aplicar comparador basal -------------------------------
# No se utiliza expresion ni composicion real de TEST.

P <- matrix(
  base,
  nrow = length(types),
  ncol = nrow(info),
  dimnames = list(types, info$mix_id)
)

stopifnot(
  identical(dim(P), c(9L, 248L)),
  all(is.finite(P)),
  all(P >= 0),
  all(P <= 1),
  all(abs(colSums(P) - 1) < 1e-12),
  all(P == base)
)

# 5. Crear tabla de predicciones ----------------------------

pred <- data.frame(
  config_id = "BASE",
  Patient = rep(info$Patient, each = 9L),
  mix_id = rep(info$mix_id, each = 9L),
  scenario = rep(info$scenario, each = 9L),
  celltype_major = rep(types, nrow(info)),
  prediction = as.vector(P)
)

stopifnot(
  nrow(pred) == 2232L,
  !anyDuplicated(
    pred[, c("mix_id", "celltype_major")]
  ),
  !anyNA(pred)
)

# 6. Guardar resultados ------------------------------------

dir.create(docs, recursive = TRUE)
dir.create(proc, recursive = TRUE)

archivo <- file.path(
  proc,
  "01_predicciones_basal.rds"
)

saveRDS(
  list(
    proportions = P,
    predictions = pred,
    method = "BASE"
  ),
  archivo
)

write.csv(
  pred,
  file.path(docs, "01_predicciones_basal.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    celltype_major = types,
    proportion = as.numeric(base)
  ),
  file.path(docs, "02_proporciones_basal.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    method = "BASE",
    n_train_donors = length(ref$train),
    n_test_donors = length(ref$test_reserved),
    n_mixtures = ncol(P),
    n_celltypes = nrow(P),
    n_predictions = nrow(pred),
    test_expression_used = FALSE,
    test_truth_used = FALSE,
    reference_modified = FALSE
  ),
  file.path(docs, "03_resumen_basal.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    path = archivo,
    md5 = unname(tools::md5sum(archivo)),
    bytes = file.info(archivo)$size
  ),
  file.path(docs, "04_integridad_predicciones.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# C03 - Comparador basal",
    "",
    "Se reutiliza el promedio congelado en B06.",
    "Cada uno de los 18 donantes TRAIN tiene igual peso.",
    "Se incluyen ceros para poblaciones ausentes.",
    "",
    "Las 248 mezclas TEST reciben la misma prediccion.",
    "No se utiliza expresion genica TEST.",
    "No se utilizan proporciones reales TEST.",
    "No se recalcula ni ajusta el comparador.",
    "",
    "El comparador basal es una decision experimental",
    "del proyecto, implementada anteriormente en B05c.",
    "No constituye un metodo de deconvolucion.",
    "",
    "La evaluacion de errores se realizara en D."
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

# 7. Validacion final --------------------------------------

stopifnot(
  identical(readRDS(archivo)$proportions, P),
  identical(readRDS(archivo)$predictions, pred)
)

verificar(m_ref)
verificar(m_mix)

cat("\n=== PROPORCIONES BASAL ===\n")
print(base)

cat("\nSuma de proporciones:", sum(base), "\n")
cat("Donantes TRAIN:", length(ref$train), "\n")
cat("Donantes TEST:", length(ref$test_reserved), "\n")
cat("Mezclas:", ncol(P), "\n")
cat("Predicciones:", nrow(pred), "\n")
cat("Referencias y mezclas intactas: SI\n")

writeLines("OK", file.path(docs, "C03_OK.txt"))

cat("\n[C03] COMPLETADO\n")
