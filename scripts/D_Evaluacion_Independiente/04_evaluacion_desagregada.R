# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D04 - Evaluacion por tipo, donante y escenario
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

docs <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "04_evaluacion_desagregada"
)

d03 <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "03_metricas_globales"
)

d01 <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "01_protocolo"
)

# 1. Fuentes --------------------------------------------------

fuentes <- c(

  datos = file.path(
    d03,
    "05_predicciones_con_errores.csv"
  ),

  metricas_globales = file.path(
    d03,
    "01_metricas_globales.csv"
  ),

  metricas_donante = file.path(
    d03,
    "02_metricas_por_donante.csv"
  ),

  protocolo = file.path(
    d01,
    "02_protocolo_congelado.rds"
  ),

  control_D03 = file.path(
    d03,
    "D03_OK.txt"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  identical(
    trimws(readLines(fuentes["control_D03"])),
    "OK"
  )
)

hash_antes <- unname(tools::md5sum(fuentes))

datos <- read.csv(
  fuentes["datos"],
  check.names = FALSE
)

global_D03 <- read.csv(
  fuentes["metricas_globales"]
)

donante_D03 <- read.csv(
  fuentes["metricas_donante"]
)

protocolo <- readRDS(
  fuentes["protocolo"]
)

# 2. Validaciones ---------------------------------------------

clave <- c(
  "Patient",
  "mix_id",
  "celltype_major",
  "config_id"
)

stopifnot(
  nrow(datos) == 6696L,
  !anyDuplicated(datos[, clave]),
  setequal(
    datos$Patient,
    protocolo$donantes_test
  ),
  setequal(
    datos$config_id,
    protocolo$metodos
  ),
  setequal(
    datos$celltype_major,
    protocolo$tipos_celulares
  ),
  all(is.finite(datos$error_celular_pp)),
  all(is.finite(datos$error_UMI_pp)),
  all(
    abs(
      datos$error_celular_pp -
        100 * (datos$prediction - datos$fraction_cells)
    ) < 1e-8
  ),
  all(
    abs(
      datos$error_UMI_pp -
        100 * (datos$prediction - datos$fraction_UMI)
    ) < 1e-8
  )
)

# 3. Formato largo --------------------------------------------

crear_errores <- function(error, verdad) {

  data.frame(

    Patient = datos$Patient,

    mix_id = datos$mix_id,

    scenario = datos$scenario,

    evaluacion = datos$evaluacion,

    celltype_major = datos$celltype_major,

    config_id = datos$config_id,

    verdad = verdad,

    error_pp = error,

    abs_error_pp = abs(error),

    squared_error_pp = error^2
  )
}

errores <- rbind(

  crear_errores(
    datos$error_celular_pp,
    "fraccion_celular"
  ),

  crear_errores(
    datos$error_UMI_pp,
    "fraccion_UMI"
  )
)

stopifnot(nrow(errores) == 13392L)

# 4. Funcion de agregacion ------------------------------------

# Primero se calculan metricas dentro de cada donante.
# Luego se promedian donantes con igual ponderacion.

metricas <- function(x, grupos) {

  formula <- as.formula(
    paste(
      "cbind(abs_error_pp, squared_error_pp, error_pp) ~",
      paste(grupos, collapse = " + ")
    )
  )

  resultado <- aggregate(
    formula,
    data = x,
    FUN = mean
  )

  names(resultado)[
    names(resultado) == "abs_error_pp"
  ] <- "MAE_pp"

  names(resultado)[
    names(resultado) == "squared_error_pp"
  ] <- "MSE_pp2"

  names(resultado)[
    names(resultado) == "error_pp"
  ] <- "BIAS_pp"

  resultado$RMSE_pp <- sqrt(
    resultado$MSE_pp2
  )

  resultado
}

resumir_donantes <- function(x, grupos) {

  formula <- as.formula(
    paste(
      "cbind(MAE_pp, MSE_pp2, BIAS_pp) ~",
      paste(grupos, collapse = " + ")
    )
  )

  resultado <- aggregate(
    formula,
    data = x,
    FUN = mean
  )

  cantidad <- aggregate(
    as.formula(
      paste(
        "Patient ~",
        paste(grupos, collapse = " + ")
      )
    ),
    data = x,
    FUN = function(z) length(unique(z))
  )

  names(cantidad)[
    names(cantidad) == "Patient"
  ] <- "n_donantes"

  resultado <- merge(
    resultado,
    cantidad,
    by = grupos
  )

  resultado$RMSE_pp <- sqrt(
    resultado$MSE_pp2
  )

  resultado
}

# 5. Evaluacion por tipo celular ------------------------------

tipo_donante <- metricas(

  errores,

  c(
    "Patient",
    "config_id",
    "evaluacion",
    "verdad",
    "celltype_major"
  )
)

tipo_global <- resumir_donantes(

  tipo_donante,

  c(
    "config_id",
    "evaluacion",
    "verdad",
    "celltype_major"
  )
)

stopifnot(
  nrow(tipo_donante) == 864L,
  nrow(tipo_global) == 108L,
  all(tipo_global$n_donantes == 8L)
)

# 6. Evaluacion por escenario ---------------------------------

escenario_donante <- metricas(

  errores,

  c(
    "Patient",
    "config_id",
    "scenario",
    "verdad"
  )
)

escenario_global <- resumir_donantes(

  escenario_donante,

  c(
    "config_id",
    "scenario",
    "verdad"
  )
)

stopifnot(
  nrow(escenario_donante) == 192L,
  nrow(escenario_global) == 24L,
  all(escenario_global$n_donantes == 8L)
)

# 7. Evaluacion tipo celular y escenario ----------------------

tipo_escenario_donante <- metricas(

  errores,

  c(
    "Patient",
    "config_id",
    "scenario",
    "verdad",
    "celltype_major"
  )
)

tipo_escenario_global <- resumir_donantes(

  tipo_escenario_donante,

  c(
    "config_id",
    "scenario",
    "verdad",
    "celltype_major"
  )
)

stopifnot(
  nrow(tipo_escenario_donante) == 1728L,
  nrow(tipo_escenario_global) == 216L,
  all(tipo_escenario_global$n_donantes == 8L)
)

# 8. Comparacion pareada descriptiva por donante --------------

primario <- donante_D03[

  donante_D03$evaluacion == "simulated" &
    donante_D03$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

stopifnot(nrow(primario) == 24L)

basal <- primario[
  primario$config_id == "BASE",
  c("Patient", "MAE_pp")
]

names(basal)[2] <- "MAE_basal_pp"

alternativos <- primario[

  primario$config_id != "BASE",

  c(
    "Patient",
    "config_id",
    "MAE_pp",
    "RMSE_pp"
  )
]

contraste_donante <- merge(

  alternativos,

  basal,

  by = "Patient"
)

contraste_donante$delta_MAE_pp <- (

  contraste_donante$MAE_pp -
    contraste_donante$MAE_basal_pp
)

contraste_donante$menor_MAE_que_basal <- (
  contraste_donante$delta_MAE_pp < 0
)

stopifnot(
  nrow(contraste_donante) == 16L,
  !anyDuplicated(
    contraste_donante[c("Patient", "config_id")]
  )
)

# 9. Errores extremos -----------------------------------------

# Analisis exclusivamente descriptivo.
# Se conservan todas las predicciones.

sim <- datos[

  datos$evaluacion == "simulated",

  ,
  drop = FALSE
]

sim$abs_error_pp <- abs(
  sim$error_celular_pp
)

grupos <- split(
  sim,
  sim$config_id
)

extremos <- do.call(

  rbind,

  lapply(grupos, function(z) {

    z <- z[
      order(
        -z$abs_error_pp,
        z$Patient,
        z$mix_id,
        z$celltype_major
      ),
      ,
      drop = FALSE
    ]

    head(

      z[
        ,
        c(
          "Patient",
          "config_id",
          "mix_id",
          "scenario",
          "celltype_major",
          "fraction_cells",
          "fraction_UMI",
          "prediction",
          "error_celular_pp",
          "abs_error_pp"
        )
      ],

      20L
    )
  })
)

rownames(extremos) <- NULL

stopifnot(nrow(extremos) == 60L)

# Contribucion de cada tipo celular al error cuadratico.

mse_tipo <- tipo_global[

  tipo_global$evaluacion == "simulated" &
    tipo_global$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

totales <- aggregate(
  MSE_pp2 ~ config_id,
  data = mse_tipo,
  FUN = sum
)

names(totales)[2] <- "suma_MSE_pp2"

contribucion <- merge(
  mse_tipo,
  totales,
  by = "config_id"
)

stopifnot(
  all(contribucion$suma_MSE_pp2 > 0)
)

contribucion$contribucion_pct <- 100 * (

  contribucion$MSE_pp2 /
    contribucion$suma_MSE_pp2
)

stopifnot(

  nrow(contribucion) == 27L,

  all(
    abs(
      aggregate(
        contribucion_pct ~ config_id,
        data = contribucion,
        FUN = sum
      )$contribucion_pct - 100
    ) < 1e-8
  )
)

# 10. Reconciliar con D03 -------------------------------------

# El promedio de los nueve tipos debe recuperar
# el MAE, MSE y BIAS globales.

reconstruido <- aggregate(

  cbind(
    MAE_pp,
    MSE_pp2,
    BIAS_pp
  ) ~ config_id + evaluacion + verdad,

  data = tipo_global,

  FUN = mean
)

comparacion <- merge(

  reconstruido,

  global_D03,

  by = c(
    "config_id",
    "evaluacion",
    "verdad"
  ),

  suffixes = c("_D04", "_D03")
)

stopifnot(
  nrow(comparacion) == 12L,
  all(
    abs(
      comparacion$MAE_pp_D04 -
        comparacion$MAE_pp_D03
    ) < 1e-8
  ),
  all(
    abs(
      comparacion$MSE_pp2_D04 -
        comparacion$MSE_pp2_D03
    ) < 1e-8
  ),
  all(
    abs(
      comparacion$BIAS_pp_D04 -
        comparacion$BIAS_pp_D03
    ) < 1e-8
  )
)

# 11. Guardar resultados --------------------------------------

dir.create(
  docs,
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
  tipo_donante,
  "01_metricas_tipo_donante.csv"
)

guardar(
  tipo_global,
  "02_metricas_por_tipo.csv"
)

guardar(
  escenario_donante,
  "03_metricas_escenario_donante.csv"
)

guardar(
  escenario_global,
  "04_metricas_por_escenario.csv"
)

guardar(
  tipo_escenario_donante,
  "05_metricas_tipo_escenario_donante.csv"
)

guardar(
  tipo_escenario_global,
  "06_metricas_tipo_escenario.csv"
)

guardar(
  contraste_donante,
  "07_contraste_pareado_donante.csv"
)

guardar(
  extremos,
  "08_errores_extremos.csv"
)

guardar(
  contribucion,
  "09_contribucion_error_cuadratico.csv"
)

guardar(
  comparacion,
  "10_reconciliacion_D03.csv"
)

# 12. Metodologia ---------------------------------------------

writeLines(

  c(

    "# D04 - Evaluacion desagregada",

    "",

    "Se utilizan las predicciones congeladas evaluadas en D03.",

    "",

    "## Agregacion",

    "",

    "Primero se resumen las mezclas dentro de cada donante.",

    "Los ocho donantes reciben igual peso en el resumen global.",

    "Las mezclas naturales y simuladas se mantienen separadas.",

    "Se evalua cada escenario y cada tipo celular.",

    "",

    "## Metricas",

    "",

    "MAE: promedio del error absoluto, en pp.",

    "RMSE: raiz del MSE promedio entre donantes, en pp.",

    "BIAS: promedio del error firmado, en pp.",

    "",

    "El sesgo positivo indica sobreestimacion.",

    "El sesgo negativo indica subestimacion.",

    "",

    "## Errores extremos",

    "",

    paste(
      "Se documentan las 20 predicciones con mayor",
      "error absoluto de cada metodo en simuladas."
    ),

    "No se eliminan observaciones extremas.",

    paste(
      "La contribucion al MSE permite identificar",
      "los tipos asociados a mayor error cuadratico."
    ),

    "",

    "## Interpretacion",

    "",

    "Los resultados son descriptivos.",

    "No se realizan contrastes inferenciales en D04.",

    "No se reajustan modelos ni predicciones.",

    "No se presupone una causa biologica del error.",

    paste(
      "La evaluacion primaria conserva todos los tipos,",
      "incluidos aquellos ausentes en una mezcla."
    ),

    paste(
      "La evaluacion especifica de ausencias",
      "se realiza en D05."
    )
  ),

  file.path(docs, "11_metodologia.md")
)

# 13. Integridad ----------------------------------------------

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
  "12_integridad_fuentes.csv"
)

controles <- data.frame(

  indicador = c(
    "Predicciones_originales",
    "Registros_errores",
    "Metricas_tipo_donante",
    "Metricas_tipo_global",
    "Metricas_escenario_donante",
    "Metricas_escenario_global",
    "Metricas_tipo_escenario_donante",
    "Metricas_tipo_escenario_global",
    "Contrastes_pareados_donante",
    "Errores_extremos_documentados",
    "Reconciliaciones_D03",
    "Fuentes_modificadas"
  ),

  valor = c(
    nrow(datos),
    nrow(errores),
    nrow(tipo_donante),
    nrow(tipo_global),
    nrow(escenario_donante),
    nrow(escenario_global),
    nrow(tipo_escenario_donante),
    nrow(tipo_escenario_global),
    nrow(contraste_donante),
    nrow(extremos),
    nrow(comparacion),
    sum(!integridad$intacto)
  )
)

guardar(
  controles,
  "13_controles_D04.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "14_sessionInfo.txt")
)

# 14. Resultados en consola -----------------------------------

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

cat("\n========================================\n")
cat("D04 - EVALUACION DESAGREGADA\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- METRICAS POR ESCENARIO ---\n")

mostrar(

  escenario_global[

    escenario_global$verdad == "fraccion_celular",

    c(
      "scenario",
      "config_id",
      "MAE_pp",
      "RMSE_pp"
    )
  ]
)

cat("\n--- METRICAS POR TIPO: SIMULADAS ---\n")

seleccion <- tipo_global[

  tipo_global$evaluacion == "simulated" &
    tipo_global$verdad == "fraccion_celular",

  c(
    "celltype_major",
    "config_id",
    "MAE_pp",
    "RMSE_pp",
    "BIAS_pp"
  )
]

mostrar(

  seleccion[
    order(
      seleccion$celltype_major,
      seleccion$MAE_pp
    ),
    ,
    drop = FALSE
  ]
)

cat("\n--- CONTRASTE POR DONANTE ---\n")

mostrar(contraste_donante)

cat("\n--- DONANTES CON MENOR MAE QUE BASAL ---\n")

print(

  aggregate(
    menor_MAE_que_basal ~ config_id,
    data = contraste_donante,
    FUN = sum
  ),

  row.names = FALSE
)

cat("\n--- PRINCIPALES CONTRIBUCIONES AL MSE ---\n")

for (metodo in protocolo$metodos) {

  z <- contribucion[
    contribucion$config_id == metodo,
    ,
    drop = FALSE
  ]

  z <- z[
    order(
      z$contribucion_pct,
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]

  mostrar(

    head(

      z[
        ,
        c(
          "config_id",
          "celltype_major",
          "RMSE_pp",
          "contribucion_pct"
        )
      ],

      3L
    )
  )
}

cat("\n--- CONTROL FINAL ---\n")

cat("Metricas D03 recuperadas: SI\n")
cat("Referencias reajustadas: NO\n")
cat("Predicciones eliminadas: NO\n")
cat("Inferencia estadistica: NO\n")

cat(
  "Tiempo de ejecucion (segundos):",
  round(
    as.numeric(
      difftime(
        Sys.time(),
        inicio,
        units = "secs"
      )
    ),
    2
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "D04_OK.txt")
)

cat("\n[D04] COMPLETADO\n")
