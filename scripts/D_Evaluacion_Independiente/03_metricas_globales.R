# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D03 - Evaluacion cuantitativa global en TEST
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

docs <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "03_metricas_globales"
)

proc <- paste0(
  "data/processed/GSE176078/D/",
  "03_metricas_globales"
)

# 1. Fuentes --------------------------------------------------

d01 <- "docs/D_Evaluacion_Independiente/01_protocolo"

d02 <- "docs/D_Evaluacion_Independiente/02_fraccion_UMI"

fuentes <- c(

  predicciones = paste0(
    "docs/C_Pseudobulk_Deconvolucion/",
    "06_predicciones_consolidadas/",
    "01_predicciones_TEST_consolidadas.csv"
  ),

  protocolo = file.path(
    d01,
    "02_protocolo_congelado.rds"
  ),

  integridad_D01 = file.path(
    d01,
    "04_integridad_fuentes.csv"
  ),

  fracciones = file.path(
    d02,
    "01_fracciones_celular_UMI.csv"
  ),

  controles_D01 = file.path(
    d01,
    "D01_OK.txt"
  ),

  controles_D02 = file.path(
    d02,
    "D02_OK.txt"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  identical(
    trimws(readLines(fuentes["controles_D01"])),
    "OK"
  ),
  identical(
    trimws(readLines(fuentes["controles_D02"])),
    "OK"
  )
)

hash_antes <- unname(tools::md5sum(fuentes))

# 2. Verificar fuentes congeladas -----------------------------

integridad_D01 <- read.csv(
  fuentes["integridad_D01"]
)

stopifnot(
  all(file.exists(integridad_D01$archivo)),
  identical(
    unname(tools::md5sum(integridad_D01$archivo)),
    as.character(integridad_D01$md5)
  )
)

protocolo <- readRDS(fuentes["protocolo"])

predicciones <- read.csv(
  fuentes["predicciones"],
  check.names = FALSE
)

fracciones <- read.csv(
  fuentes["fracciones"],
  check.names = FALSE
)

stopifnot(
  nrow(predicciones) == 6696L,
  nrow(fracciones) == 2232L,
  identical(protocolo$metodo_principal, "MuSiC"),
  identical(protocolo$metrica_primaria, "MAE"),
  identical(protocolo$ajuste_TEST_permitido, FALSE),
  setequal(
    predicciones$Patient,
    protocolo$donantes_test
  ),
  setequal(
    predicciones$config_id,
    protocolo$metodos
  )
)

# 3. Vincular ambas verdades ----------------------------------

clave <- c(
  "Patient",
  "mix_id",
  "scenario",
  "celltype_major"
)

stopifnot(
  !anyDuplicated(fracciones[, clave]),
  !anyDuplicated(
    predicciones[, c(clave, "config_id")]
  )
)

fracciones <- fracciones[
  ,
  c(
    clave,
    "fraction_cells",
    "fraction_UMI",
    "delta_pp"
  )
]

predicciones$orden_original <- seq_len(
  nrow(predicciones)
)

datos <- merge(

  predicciones,

  fracciones,

  by = clave,

  all.x = TRUE,

  sort = FALSE
)

datos <- datos[
  order(datos$orden_original),
  ,
  drop = FALSE
]

datos$orden_original <- NULL

rownames(datos) <- NULL

stopifnot(
  nrow(datos) == 6696L,
  !anyNA(datos$fraction_cells),
  !anyNA(datos$fraction_UMI),
  all(is.finite(datos$prediction)),
  all(is.finite(datos$fraction_cells)),
  all(is.finite(datos$fraction_UMI)),
  all(datos$fraction_cells >= 0),
  all(datos$fraction_cells <= 1),
  all(datos$fraction_UMI >= 0),
  all(datos$fraction_UMI <= 1),
  identical(
    datos$prediction,
    predicciones$prediction
  ),
  all(
    abs(datos$truth - datos$fraction_cells) <
      1e-10
  )
)

# 4. Separar evaluacion primaria y secundaria ----------------

datos$evaluacion <- ifelse(

  datos$scenario == protocolo$escenario_secundario,

  "natural",

  "simulated"
)

stopifnot(
  all(
    datos$scenario %in%
      c(
        protocolo$escenarios_principales,
        protocolo$escenario_secundario
      )
  ),

  all(datos$evaluacion == datos$evaluation),

  sum(datos$evaluacion == "simulated") == 6480L,

  sum(datos$evaluacion == "natural") == 216L
)

# 5. Calcular errores -----------------------------------------

# Error positivo: sobreestimacion.
# Error negativo: subestimacion.
# Todos los errores se expresan en puntos porcentuales.

datos$error_celular_pp <- 100 * (
  datos$prediction - datos$fraction_cells
)

datos$error_UMI_pp <- 100 * (
  datos$prediction - datos$fraction_UMI
)

# Formato largo para evaluar ambas definiciones.

crear_tabla <- function(error, verdad) {

  data.frame(

    Patient = datos$Patient,

    mix_id = datos$mix_id,

    scenario = datos$scenario,

    celltype_major = datos$celltype_major,

    config_id = datos$config_id,

    evaluacion = datos$evaluacion,

    verdad = verdad,

    error_pp = error,

    abs_error_pp = abs(error),

    squared_error_pp = error^2
  )
}

errores <- rbind(

  crear_tabla(
    datos$error_celular_pp,
    "fraccion_celular"
  ),

  crear_tabla(
    datos$error_UMI_pp,
    "fraccion_UMI"
  )
)

stopifnot(
  nrow(errores) == 13392L,
  all(is.finite(errores$error_pp)),
  all(errores$abs_error_pp >= 0)
)

# 6. Metricas por donante -------------------------------------

# Primero se promedian las mezclas y tipos celulares
# dentro de cada donante.

por_donante <- aggregate(

  cbind(
    abs_error_pp,
    squared_error_pp,
    error_pp
  ) ~ Patient + config_id + evaluacion + verdad,

  data = errores,

  FUN = mean
)

names(por_donante)[5:7] <- c(
  "MAE_pp",
  "MSE_pp2",
  "BIAS_pp"
)

por_donante$RMSE_pp <- sqrt(
  por_donante$MSE_pp2
)

stopifnot(
  nrow(por_donante) == 96L
)

# 7. Metricas globales ----------------------------------------

# Cada donante tiene igual peso.
# RMSE global = raiz del MSE promedio entre donantes.
# Se conserva tambien la media de RMSE por donante.

global <- aggregate(

  cbind(
    MAE_pp,
    MSE_pp2,
    BIAS_pp,
    RMSE_pp
  ) ~ config_id + evaluacion + verdad,

  data = por_donante,

  FUN = mean
)

names(global)[7] <- "mean_donor_RMSE_pp"

global$RMSE_pp <- sqrt(
  global$MSE_pp2
)

global$n_donantes <- 8L

global$n_mezclas <- ifelse(
  global$evaluacion == "simulated",
  240L,
  8L
)

global <- global[
  order(
    global$verdad,
    global$evaluacion,
    global$MAE_pp
  ),
  ,
  drop = FALSE
]

stopifnot(
  nrow(global) == 12L,

  all(
    global$RMSE_pp >=
      global$MAE_pp - 1e-8
  ),

  all(global$MAE_pp >= 0),

  all(abs(global$BIAS_pp) < 1e-5)
)

# 8. Contraste descriptivo principal --------------------------

principal <- global[

  global$verdad == "fraccion_celular" &
    global$evaluacion == "simulated",

  ,
  drop = FALSE
]

stopifnot(
  nrow(principal) == 3L,
  setequal(
    principal$config_id,
    protocolo$metodos
  )
)

obtener_MAE <- function(metodo) {

  valor <- principal$MAE_pp[
    principal$config_id == metodo
  ]

  stopifnot(length(valor) == 1L)

  valor
}

mae_basal <- obtener_MAE("BASE")

mae_nnls <- obtener_MAE("U50_S4_N50")

mae_music <- obtener_MAE("MuSiC")

stopifnot(mae_basal > 0)

contrastes <- data.frame(

  metodo = c("MuSiC", "U50_S4_N50"),

  comparador = "BASE",

  MAE_metodo_pp = c(mae_music, mae_nnls),

  MAE_basal_pp = mae_basal,

  delta_MAE_pp = c(
    mae_music - mae_basal,
    mae_nnls - mae_basal
  ),

  mejora_relativa_pct = 100 * c(
    (mae_basal - mae_music) / mae_basal,
    (mae_basal - mae_nnls) / mae_basal
  ),

  analisis = "descriptivo"
)

# 9. Comparacion celular versus UMI ---------------------------

celular <- global[
  global$verdad == "fraccion_celular",
  c(
    "config_id",
    "evaluacion",
    "MAE_pp",
    "RMSE_pp"
  )
]

umi <- global[
  global$verdad == "fraccion_UMI",
  c(
    "config_id",
    "evaluacion",
    "MAE_pp",
    "RMSE_pp"
  )
]

comparacion <- merge(

  celular,

  umi,

  by = c("config_id", "evaluacion"),

  suffixes = c("_celular", "_UMI")
)

comparacion$delta_MAE_UMI_menos_celular <- (

  comparacion$MAE_pp_UMI -
    comparacion$MAE_pp_celular
)

stopifnot(nrow(comparacion) == 6L)

# 10. Guardar resultados --------------------------------------

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  proc,
  recursive = TRUE,
  showWarnings = FALSE
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  global,
  "01_metricas_globales.csv"
)

guardar(
  por_donante,
  "02_metricas_por_donante.csv"
)

guardar(
  contrastes,
  "03_contraste_primario_descriptivo.csv"
)

guardar(
  comparacion,
  "04_comparacion_celular_UMI.csv"
)

guardar(
  datos,
  "05_predicciones_con_errores.csv"
)

saveRDS(
  datos,
  file.path(proc, "01_predicciones_con_errores.rds")
)

# 11. Documentacion -------------------------------------------

writeLines(

  c(

    "# D03 - Evaluacion cuantitativa global TEST",

    "",

    "## Evaluacion primaria",

    "",

    "240 mezclas simuladas de ocho donantes TEST.",

    "La verdad primaria es la fraccion celular.",

    "Las mezclas naturales se analizan separadamente.",

    "Cada donante aporta el mismo peso.",

    "",

    "## Metricas",

    "",

    "MAE: promedio del error absoluto en pp.",

    "RMSE: raiz del promedio del error cuadratico en pp.",

    "BIAS: promedio del error firmado en pp.",

    "",

    paste(
      "El RMSE global es la raiz del MSE",
      "promediado entre donantes."
    ),

    paste(
      "Tambien se informa la media",
      "de los RMSE individuales por donante."
    ),

    "",

    paste(
      "El sesgo global es aproximadamente cero",
      "por la naturaleza composicional de las proporciones."
    ),

    paste(
      "El sesgo por tipo celular se evaluara en D04,",
      "donde resulta informativo."
    ),

    "",

    "## Contraste primario",

    "",

    "Delta MAE = MAE MuSiC menos MAE BASE.",

    "Un delta negativo favorece descriptivamente a MuSiC.",

    "Un delta positivo favorece descriptivamente al basal.",

    "",

    paste(
      "Este paso no establece significacion estadistica.",
      "La incertidumbre se evaluara en D06."
    ),

    "",

    "## Analisis complementario",

    "",

    "Se comparan los errores respecto de la fraccion UMI.",

    paste(
      "La fraccion UMI no sustituye la verdad celular",
      "ni modifica la hipotesis principal."
    ),

    "",

    "## Integridad",

    "",

    "No se reajustan modelos ni se modifican predicciones.",

    "No se eliminan mezclas segun el error observado.",

    "No se modifica la seleccion del metodo principal."
  ),

  file.path(docs, "06_metodologia.md")
)

# 12. Verificar integridad ------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(
  identical(hash_antes, hash_despues)
)

integridad <- data.frame(

  fuente = names(fuentes),

  archivo = unname(fuentes),

  md5_antes = hash_antes,

  md5_despues = hash_despues,

  intacto = hash_antes == hash_despues
)

guardar(
  integridad,
  "07_integridad_fuentes.csv"
)

controles <- data.frame(

  indicador = c(
    "Donantes_TEST",
    "Predicciones_evaluadas",
    "Mezclas_simuladas",
    "Mezclas_naturales",
    "Metodos_evaluados",
    "Definiciones_verdad",
    "Registros_errores",
    "Registros_metricas_donante",
    "Registros_metricas_globales",
    "Fuentes_modificadas"
  ),

  valor = c(
    length(unique(datos$Patient)),
    nrow(datos),
    length(unique(datos$mix_id[
      datos$evaluacion == "simulated"
    ])),
    length(unique(datos$mix_id[
      datos$evaluacion == "natural"
    ])),
    length(unique(datos$config_id)),
    length(unique(errores$verdad)),
    nrow(errores),
    nrow(por_donante),
    nrow(global),
    sum(!integridad$intacto)
  )
)

guardar(
  controles,
  "08_controles_D03.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "09_sessionInfo.txt")
)

# 13. Presentar resultados ------------------------------------

cat("\n========================================\n")
cat("D03 - EVALUACION CUANTITATIVA TEST\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

mostrar <- function(x) {

  numericas <- vapply(
    x,
    is.numeric,
    logical(1)
  )

  x[numericas] <- lapply(
    x[numericas],
    round,
    digits = 4
  )

  print(x, row.names = FALSE)
}

cat("\n--- RESULTADO PRINCIPAL: SIMULADAS ---\n")

mostrar(
  principal[
    ,
    c(
      "config_id",
      "MAE_pp",
      "RMSE_pp",
      "BIAS_pp"
    )
  ]
)

cat("\n--- RESULTADO SECUNDARIO: NATURALES ---\n")

mostrar(

  global[

    global$verdad == "fraccion_celular" &
      global$evaluacion == "natural",

    c(
      "config_id",
      "MAE_pp",
      "RMSE_pp",
      "BIAS_pp"
    )
  ]
)

cat("\n--- CONTRASTE DESCRIPTIVO ---\n")

mostrar(contrastes)

cat("\n--- CELULAR VERSUS UMI ---\n")

mostrar(comparacion)

cat("\nReferencias reajustadas: NO\n")
cat("Predicciones modificadas: NO\n")
cat("Inferencia estadistica realizada: NO\n")

cat(
  "\nTiempo de ejecucion (segundos):",
  round(
    as.numeric(
      difftime(Sys.time(), inicio, units = "secs")
    ),
    2
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "D03_OK.txt")
)

cat("\n[D03] COMPLETADO\n")
