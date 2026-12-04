# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/02 - Particion reproducible de donantes
# GSE176078
# ============================================================

inicio <- Sys.time()

cat("\n[B02] Iniciando particion de donantes\n")

options(stringsAsFactors = FALSE)

# 1. Rutas y entradas ---------------------------------------

entrada <- "docs/B_Referencia_Celular/01_cobertura"

salida <- "docs/B_Referencia_Celular/02_particion"

stopifnot(
  file.exists(file.path(entrada, "B01_OK.txt")),
  file.exists(
    file.path(entrada, "01_inventario_26_donantes.csv")
  ),
  file.exists(
    file.path(entrada, "04_elegibilidad_por_donante.csv")
  )
)

if (dir.exists(salida)) {
  stop("Ya existe B02. No sobrescribir la particion.")
}

inv <- read.csv(
  file.path(
    entrada,
    "01_inventario_26_donantes.csv"
  ),
  check.names = FALSE
)

eleg <- read.csv(
  file.path(
    entrada,
    "04_elegibilidad_por_donante.csv"
  ),
  check.names = FALSE
)

# 2. Parametros predefinidos ---------------------------------

semilla <- 20261204L

umbral <- 50L

min_train_por_tipo <- 3L

min_test_por_tipo <- 1L

max_intentos <- 10000L

subtipos <- c("ER+", "HER2+", "TNBC")

n_test <- setNames(
  c(3L, 2L, 3L),
  subtipos
)

tipos <- c(
  "B-cells",
  "CAFs",
  "Cancer Epithelial",
  "Endothelial",
  "Myeloid",
  "Normal Epithelial",
  "Plasmablasts",
  "PVL",
  "T-cells"
)

prioritarios <- c(
  "T-cells",
  "Myeloid",
  "CAFs",
  "Cancer Epithelial"
)

# 3. Validaciones de entrada --------------------------------

stopifnot(
  nrow(inv) == 26L,
  nrow(eleg) == 26L,
  anyDuplicated(inv$Patient) == 0L,
  anyDuplicated(eleg$Patient) == 0L,
  !anyNA(inv),
  setequal(inv$Patient, eleg$Patient),
  all(tipos %in% names(inv)),
  sum(inv$n_cells) == 100064L
)

inv <- inv[order(inv$Patient), ]

eleg <- eleg[
  match(inv$Patient, eleg$Patient),
]

stopifnot(
  identical(inv$Patient, eleg$Patient),
  identical(inv$subtype, eleg$subtype),
  identical(
    as.integer(
      table(
        factor(inv$subtype, levels = subtipos)
      )
    ),
    c(11L, 5L, 10L)
  )
)

mat <- as.matrix(inv[, tipos, drop = FALSE])

rownames(mat) <- inv$Patient

stopifnot(
  all(is.finite(mat)),
  all(mat >= 0),
  all(mat == floor(mat)),
  all(rowSums(mat) == inv$n_cells)
)

# 4. Cobertura para mezclas controladas ----------------------

elegible4 <- rowSums(
  mat[, prioritarios, drop = FALSE] >= umbral
) == length(prioritarios)

names(elegible4) <- inv$Patient

stopifnot(
  sum(elegible4) == 12L,
  all(elegible4 == eleg$cuatro_tipos_ge50)
)

# 5. Funcion de evaluacion de restricciones -----------------

evaluar <- function(train, test) {

  cov_train <- colSums(
    mat[train, , drop = FALSE] >= umbral
  )

  cov_test <- colSums(
    mat[test, , drop = FALSE] >= umbral
  )

  sub_train <- inv$subtype[
    match(train, inv$Patient)
  ]

  sub_test <- inv$subtype[
    match(test, inv$Patient)
  ]

  control_train <- sapply(
    subtipos,
    function(s) {
      sum(elegible4[train] & sub_train == s)
    }
  )

  control_test <- sapply(
    subtipos,
    function(s) {
      sum(elegible4[test] & sub_test == s)
    }
  )

  criterios <- c(
    independencia =
      length(intersect(train, test)) == 0L,

    n_train =
      length(train) == 18L,

    n_test =
      length(test) == 8L,

    cobertura_train =
      all(cov_train >= min_train_por_tipo),

    cobertura_test =
      all(cov_test >= min_test_por_tipo),

    control_train =
      all(control_train >= 1L),

    control_test =
      all(control_test >= 1L)
  )

  list(
    valido = all(criterios),
    criterios = criterios,
    cobertura_train = cov_train,
    cobertura_test = cov_test,
    control_train = control_train,
    control_test = control_test
  )
}

# 6. Muestreo estratificado reproducible ---------------------

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(semilla)

encontrado <- FALSE

auditoria <- vector(
  "list",
  max_intentos
)

for (intento in seq_len(max_intentos)) {

  test <- unlist(
    lapply(
      subtipos,
      function(s) {

        candidatos <- inv$Patient[
          inv$subtype == s
        ]

        sample(
          candidatos,
          size = n_test[[s]],
          replace = FALSE
        )
      }
    ),
    use.names = FALSE
  )

  test <- sort(test)

  train <- sort(
    setdiff(inv$Patient, test)
  )

  resultado <- evaluar(train, test)

  auditoria[[intento]] <- data.frame(
    intento = intento,
    as.list(resultado$criterios),
    valido = resultado$valido
  )

  if (resultado$valido) {

    encontrado <- TRUE

    cat(
      "\nParticion admisible encontrada:",
      intento,
      "\n"
    )

    break
  }
}

if (!encontrado) {
  stop(
    "No se encontro una particion admisible. ",
    "Revisar restricciones sin usar expresion genica."
  )
}

auditoria <- do.call(
  rbind,
  auditoria[seq_len(intento)]
)

# 7. Congelar asignaciones -----------------------------------

asignacion <- data.frame(
  Patient = inv$Patient,
  subtype = inv$subtype,
  conjunto = ifelse(
    inv$Patient %in% train,
    "train",
    "test"
  ),
  n_cells = inv$n_cells,
  elegible_4_tipos_ge50 =
    unname(elegible4[inv$Patient])
)

stopifnot(
  nrow(asignacion) == 26L,
  sum(asignacion$conjunto == "train") == 18L,
  sum(asignacion$conjunto == "test") == 8L,
  sum(asignacion$n_cells) == 100064L,
  length(intersect(train, test)) == 0L,
  setequal(c(train, test), inv$Patient)
)

tab_subtipos <- table(
  subtype = factor(
    asignacion$subtype,
    levels = subtipos
  ),
  conjunto = factor(
    asignacion$conjunto,
    levels = c("train", "test")
  )
)

stopifnot(
  identical(
    as.integer(tab_subtipos[, "train"]),
    c(8L, 3L, 7L)
  ),
  identical(
    as.integer(tab_subtipos[, "test"]),
    c(3L, 2L, 3L)
  )
)

# 8. Resumen de cobertura por conjunto -----------------------

cobertura <- data.frame(
  celltype_major = tipos,

  cells_train = as.integer(
    colSums(mat[train, , drop = FALSE])
  ),

  cells_test = as.integer(
    colSums(mat[test, , drop = FALSE])
  )
)

for (u in c(1L, 25L, 50L, 100L)) {

  cobertura[[paste0("train_ge", u)]] <-
    as.integer(
      colSums(mat[train, , drop = FALSE] >= u)
    )

  cobertura[[paste0("test_ge", u)]] <-
    as.integer(
      colSums(mat[test, , drop = FALSE] >= u)
    )
}

stopifnot(
  all(cobertura$train_ge50 >= min_train_por_tipo),
  all(cobertura$test_ge50 >= min_test_por_tipo),
  sum(cobertura$cells_train) +
    sum(cobertura$cells_test) == 100064L
)

# 9. Resumen por subtipo -------------------------------------

resumen_subtipos <- do.call(
  rbind,
  lapply(
    subtipos,
    function(s) {

      do.call(
        rbind,
        lapply(
          c("train", "test"),
          function(g) {

            a <- asignacion[
              asignacion$subtype == s &
                asignacion$conjunto == g,
            ]

            data.frame(
              subtype = s,
              conjunto = g,
              n_donantes = nrow(a),
              n_cells = sum(a$n_cells),
              elegibles_4_tipos_ge50 =
                sum(a$elegible_4_tipos_ge50)
            )
          }
        )
      )
    }
  )
)

# 10. Resumen general ----------------------------------------

resumen <- data.frame(
  conjunto = c("train", "test"),

  n_donantes = c(
    length(train),
    length(test)
  ),

  n_cells = c(
    sum(mat[train, , drop = FALSE]),
    sum(mat[test, , drop = FALSE])
  ),

  elegibles_4_tipos_ge50 = c(
    sum(elegible4[train]),
    sum(elegible4[test])
  )
)

resumen$pct_donantes <-
  100 * resumen$n_donantes / 26

resumen$pct_celulas <-
  100 * resumen$n_cells / 100064

# 11. Configuracion de particion -----------------------------

configuracion <- data.frame(
  dataset = "GSE176078",
  semilla = semilla,
  algoritmo_rng = paste(RNGkind(), collapse = ";"),
  intento_seleccionado = intento,
  max_intentos = max_intentos,
  n_train = length(train),
  n_test = length(test),
  umbral_celulas = umbral,
  min_donantes_train_por_tipo = min_train_por_tipo,
  min_donantes_test_por_tipo = min_test_por_tipo,
  min_elegibles4_por_subtipo_y_conjunto = 1L,
  criterio = "Primera_particion_admisible",
  expresion_genica_utilizada = FALSE,
  marcadores_utilizados = FALSE,
  desempeno_utilizado = FALSE
)

# 12. Guardar resultados -------------------------------------

dir.create(
  salida,
  recursive = TRUE
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(salida, nombre),
    row.names = FALSE
  )
}

guardar(
  asignacion,
  "01_asignacion_26_donantes.csv"
)

guardar(
  resumen,
  "02_resumen_train_test.csv"
)

guardar(
  resumen_subtipos,
  "03_resumen_por_subtipo.csv"
)

guardar(
  cobertura,
  "04_cobertura_por_tipo_y_conjunto.csv"
)

guardar(
  configuracion,
  "05_configuracion_particion.csv"
)

guardar(
  auditoria,
  "06_auditoria_intentos.csv"
)

writeLines(
  train,
  file.path(salida, "07_donantes_train.txt")
)

writeLines(
  test,
  file.path(salida, "08_donantes_test.txt")
)

# 13. Documentar metodologia --------------------------------

metodologia <- c(
  "# B/02 - Particion de donantes",
  "",
  "Particion aproximada 70/30 por donante.",
  "18 donantes train y 8 donantes test.",
  "",
  "Estratificacion:",
  "- ER+: 8 train / 3 test.",
  "- HER2+: 3 train / 2 test.",
  "- TNBC: 7 train / 3 test.",
  "",
  paste("Semilla:", semilla),
  paste("Intento seleccionado:", intento),
  "",
  "Restricciones de cobertura:",
  "- Train: >=3 donantes con >=50 celulas",
  "  por cada uno de los nueve tipos.",
  "- Test: >=1 donante con >=50 celulas",
  "  por cada uno de los nueve tipos.",
  "- Al menos un donante elegible para",
  "  mezclas de cuatro tipos por subtipo",
  "  y por conjunto.",
  "",
  "Se conserva la primera particion admisible.",
  "Los umbrales son decisiones de diseno.",
  "No constituyen filtros de exclusion de celulas.",
  "",
  "La particion utiliza exclusivamente metadatos",
  "y disponibilidad de tipos celulares.",
  "No utiliza expresion genica, clusters,",
  "HVG, marcadores ni desempeno predictivo.",
  "",
  "No se eliminan donantes ni celulas.",
  "No se exige que cada donante tenga nueve tipos.",
  "",
  "La evaluacion queda condicionada por las",
  "restricciones de cobertura predefinidas.",
  "",
  "La asignacion queda congelada antes",
  "de construir la referencia.",
  "Los donantes test no se utilizaran para",
  "seleccionar genes ni ajustar el modelo.",
  "",
  "La seleccion de parametros posteriores",
  "debera realizarse exclusivamente en train."
)

writeLines(
  metodologia,
  file.path(salida, "09_metodologia_B02.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "10_sessionInfo.txt")
)

# 14. Validacion de archivos guardados -----------------------

validacion <- read.csv(
  file.path(
    salida,
    "01_asignacion_26_donantes.csv"
  )
)

stopifnot(
  identical(
    validacion$Patient,
    asignacion$Patient
  ),

  identical(
    validacion$conjunto,
    asignacion$conjunto
  ),

  length(
    intersect(
      readLines(
        file.path(salida, "07_donantes_train.txt")
      ),
      readLines(
        file.path(salida, "08_donantes_test.txt")
      )
    )
  ) == 0L
)

# 15. Resultados finales -------------------------------------

cat("\n=== CONFIGURACION ===\n")

print(configuracion, row.names = FALSE)

cat("\n=== RESUMEN TRAIN / TEST ===\n")

print(resumen, row.names = FALSE)

cat("\n=== DISTRIBUCION POR SUBTIPO ===\n")

print(tab_subtipos)

cat("\n=== COBERTURA POR TIPO CELULAR ===\n")

print(cobertura, row.names = FALSE)

cat("\n=== DONANTES TRAIN ===\n")

print(
  asignacion[
    asignacion$conjunto == "train",
  ],
  row.names = FALSE
)

cat("\n=== DONANTES TEST ===\n")

print(
  asignacion[
    asignacion$conjunto == "test",
  ],
  row.names = FALSE
)

cat("\n=== COBERTURA MEZCLAS CONTROLADAS ===\n")

print(resumen_subtipos, row.names = FALSE)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(salida, "B02_OK.txt")
)

cat("\n[B02] COMPLETADO\n")
cat("Resultados:", salida, "\n")
