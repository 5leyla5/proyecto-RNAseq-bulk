# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D05 - Correlaciones y poblaciones celulares ausentes
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

docs <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "05_correlaciones_ausencias"
)

d01 <- "docs/D_Evaluacion_Independiente/01_protocolo"
d03 <- "docs/D_Evaluacion_Independiente/03_metricas_globales"
d04 <- "docs/D_Evaluacion_Independiente/04_evaluacion_desagregada"

# 1. Fuentes --------------------------------------------------

fuentes <- c(
  datos = file.path(
    d03,
    "05_predicciones_con_errores.csv"
  ),
  protocolo = file.path(
    d01,
    "02_protocolo_congelado.rds"
  ),
  control_D04 = file.path(
    d04,
    "D04_OK.txt"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  identical(
    trimws(readLines(fuentes["control_D04"])),
    "OK"
  )
)

hash_antes <- unname(tools::md5sum(fuentes))

datos <- read.csv(
  fuentes["datos"],
  check.names = FALSE
)

protocolo <- readRDS(fuentes["protocolo"])

tipos <- protocolo$tipos_celulares
metodos <- protocolo$metodos
donantes <- protocolo$donantes_test

tol <- protocolo$umbral_numerico_prediccion

umbral <- protocolo$umbral_exploratorio_ausencia

stopifnot(
  nrow(datos) == 6696L,
  setequal(datos$Patient, donantes),
  setequal(datos$celltype_major, tipos),
  setequal(datos$config_id, metodos),
  !anyDuplicated(
    datos[
      c(
        "Patient",
        "mix_id",
        "celltype_major",
        "config_id"
      )
    ]
  ),
  all(is.finite(datos$prediction)),
  all(is.finite(datos$fraction_cells)),
  all(is.finite(datos$fraction_UMI)),
  all(datos$prediction >= -tol),
  all(datos$prediction <= 1 + tol),
  identical(tol, 1e-8),
  identical(umbral, 0.01)
)

# 2. Correlaciones seguras -----------------------------------

cor_segura <- function(x, y, metodo) {

  if (
    length(x) < 3L ||
    any(!is.finite(x)) ||
    any(!is.finite(y)) ||
    diff(range(x)) <= tol ||
    diff(range(y)) <= tol
  ) {
    return(NA_real_)
  }

  cor(x, y, method = metodo)
}

motivo_NA <- function(x, y) {

  if (length(x) < 3L) {
    return("n_menor_3")
  }

  if (diff(range(x)) <= tol) {
    return("verdad_constante")
  }

  if (diff(range(y)) <= tol) {
    return("prediccion_constante")
  }

  "calculable"
}

# 3. Formato largo --------------------------------------------

crear_largo <- function(variable, nombre) {

  data.frame(
    Patient = datos$Patient,
    mix_id = datos$mix_id,
    scenario = datos$scenario,
    evaluacion = datos$evaluacion,
    celltype_major = datos$celltype_major,
    config_id = datos$config_id,
    verdad = nombre,
    observado = datos[[variable]],
    estimado = datos$prediction
  )
}

largo <- rbind(
  crear_largo(
    "fraction_cells",
    "fraccion_celular"
  ),
  crear_largo(
    "fraction_UMI",
    "fraccion_UMI"
  )
)

stopifnot(nrow(largo) == 13392L)

# 4. Funcion general de correlacion --------------------------

calcular_correlaciones <- function(x, grupos) {

  agrupacion <- do.call(
    interaction,
    c(
      unname(as.list(x[, grupos, drop = FALSE])),
      list(drop = TRUE, lex.order = TRUE)
    )
  )

  bloques <- split(x, agrupacion)

  resultados <- lapply(
    bloques,
    function(z) {

      clave <- z[1, grupos, drop = FALSE]

      clave$n_observaciones <- nrow(z)

      clave$n_donantes <- length(unique(z$Patient))

      clave$Pearson <- cor_segura(
        z$observado,
        z$estimado,
        "pearson"
      )

      clave$Spearman <- cor_segura(
        z$observado,
        z$estimado,
        "spearman"
      )

      clave$estado <- motivo_NA(
        z$observado,
        z$estimado
      )

      clave
    }
  )

  salida <- do.call(rbind, resultados)

  rownames(salida) <- NULL

  salida
}

# 5. Correlaciones descriptivas agrupadas ---------------------

# No se calculan p-valores por mezcla.

cor_tipo <- calcular_correlaciones(
  largo,
  c(
    "config_id",
    "evaluacion",
    "verdad",
    "celltype_major"
  )
)

stopifnot(nrow(cor_tipo) == 108L)

# 6. Correlaciones dentro de cada donante ---------------------

# Solo mezclas simuladas: 30 por donante.
# Las naturales tienen una mezcla por donante.

simuladas <- largo[
  largo$evaluacion == "simulated",
  ,
  drop = FALSE
]

cor_donante <- calcular_correlaciones(
  simuladas,
  c(
    "Patient",
    "config_id",
    "verdad",
    "celltype_major"
  )
)

stopifnot(nrow(cor_donante) == 432L)

media_segura <- function(x) {

  if (all(is.na(x))) {
    return(NA_real_)
  }

  mean(x, na.rm = TRUE)
}

grupos_cor <- split(

  cor_donante,

  interaction(
    cor_donante$config_id,
    cor_donante$verdad,
    cor_donante$celltype_major,
    drop = TRUE
  )
)

resumen_cor_donante <- do.call(

  rbind,

  lapply(grupos_cor, function(z) {

    data.frame(
      config_id = z$config_id[1],
      verdad = z$verdad[1],
      celltype_major = z$celltype_major[1],
      Pearson_medio = media_segura(z$Pearson),
      Spearman_medio = media_segura(z$Spearman),
      n_donantes_Pearson = sum(!is.na(z$Pearson)),
      n_donantes_Spearman = sum(!is.na(z$Spearman)),
      n_donantes_totales = nrow(z)
    )
  })
)

rownames(resumen_cor_donante) <- NULL

stopifnot(nrow(resumen_cor_donante) == 54L)

# 7. Correlacion entre donantes -------------------------------

# Se obtiene una composicion media por donante y tipo.
# En naturales corresponde a una sola mezcla por donante.

perfil_donante <- aggregate(

  cbind(observado, estimado) ~
    Patient + config_id + evaluacion +
    verdad + celltype_major,

  data = largo,

  FUN = mean
)

stopifnot(nrow(perfil_donante) == 864L)

cor_entre_donantes <- calcular_correlaciones(

  perfil_donante,

  c(
    "config_id",
    "evaluacion",
    "verdad",
    "celltype_major"
  )
)

stopifnot(
  nrow(cor_entre_donantes) == 108L,
  all(cor_entre_donantes$n_observaciones == 8L),
  all(
    is.na(
      cor_entre_donantes$Pearson[
        cor_entre_donantes$config_id == "BASE"
      ]
    )
  ),
  all(
    is.na(
      cor_entre_donantes$Spearman[
        cor_entre_donantes$config_id == "BASE"
      ]
    )
  )
)

# 8. Identificar poblaciones ausentes -------------------------

datos$ausencia_verdadera <- (
  datos$fraction_cells == 0
)

stopifnot(
  identical(
    datos$ausencia_verdadera,
    datos$n_cells_type == 0
  )
)

ausentes <- datos[
  datos$ausencia_verdadera,
  ,
  drop = FALSE
]

presentes <- datos[
  !datos$ausencia_verdadera,
  ,
  drop = FALSE
]

ausencias_unicas <- unique(
  ausentes[c("mix_id", "celltype_major")]
)

stopifnot(
  nrow(ausencias_unicas) == 253L,
  nrow(ausentes) == 759L,
  nrow(presentes) == 5937L,
  all(ausentes$fraction_UMI == 0)
)

ausentes$prediccion_pp <- (
  100 * ausentes$prediction
)

ausentes$positivo_numerico <- (
  ausentes$prediction > tol
)

ausentes$positivo_1pct <- (
  ausentes$prediction > umbral
)

# 9. Funcion de resumen de ausencias -------------------------

resumir_ausencias <- function(x, grupos) {

  agrupacion <- do.call(

    interaction,

    c(
      unname(as.list(x[, grupos, drop = FALSE])),
      list(drop = TRUE, lex.order = TRUE)
    )
  )

  bloques <- split(x, agrupacion)

  resultados <- lapply(

    bloques,

    function(z) {

      clave <- z[1, grupos, drop = FALSE]

      clave$n_ausencias <- nrow(z)

      clave$n_donantes <- length(unique(z$Patient))

      clave$media_prediccion_pp <- mean(
        z$prediccion_pp
      )

      clave$mediana_prediccion_pp <- median(
        z$prediccion_pp
      )

      clave$max_prediccion_pp <- max(
        z$prediccion_pp
      )

      clave$n_positivos_numericos <- sum(
        z$positivo_numerico
      )

      clave$n_positivos_1pct <- sum(
        z$positivo_1pct
      )

      clave$pct_positivos_numericos <- 100 * mean(
        z$positivo_numerico
      )

      clave$pct_positivos_1pct <- 100 * mean(
        z$positivo_1pct
      )

      clave
    }
  )

  salida <- do.call(rbind, resultados)

  rownames(salida) <- NULL

  salida
}

ausencia_global <- resumir_ausencias(

  ausentes,

  c(
    "config_id",
    "evaluacion"
  )
)

ausencia_tipo <- resumir_ausencias(

  ausentes,

  c(
    "config_id",
    "evaluacion",
    "celltype_major"
  )
)

ausencia_escenario <- resumir_ausencias(

  ausentes,

  c(
    "config_id",
    "scenario"
  )
)

ausencia_donante <- resumir_ausencias(

  ausentes,

  c(
    "Patient",
    "config_id",
    "evaluacion"
  )
)

# Resumen con igual peso entre donantes que presentan
# al menos una ausencia en la evaluacion correspondiente.

ausencia_donante_global <- aggregate(

  cbind(
    media_prediccion_pp,
    pct_positivos_numericos,
    pct_positivos_1pct
  ) ~ config_id + evaluacion,

  data = ausencia_donante,

  FUN = mean
)

n_donantes_ausencia <- aggregate(

  Patient ~ config_id + evaluacion,

  data = ausencia_donante,

  FUN = function(x) length(unique(x))
)

names(n_donantes_ausencia)[3] <- "n_donantes"

ausencia_donante_global <- merge(

  ausencia_donante_global,

  n_donantes_ausencia,

  by = c("config_id", "evaluacion")
)

# 10. Evaluar posibles omisiones -----------------------------

# Se informa una omision numerica cuando una poblacion
# presente recibe una prediccion <= tolerancia.

presentes$omision_numerica <- (
  presentes$prediction <= tol
)

# Para el umbral de 1%, solo se incluyen poblaciones
# cuya proporcion verdadera supera el mismo umbral.

presentes$elegible_1pct <- (
  presentes$fraction_cells > umbral
)

presentes$omision_1pct <- (
  presentes$elegible_1pct &
    presentes$prediction <= umbral
)

grupos_presentes <- split(

  presentes,

  interaction(
    presentes$config_id,
    presentes$evaluacion,
    presentes$celltype_major,
    drop = TRUE
  )
)

omisiones <- do.call(

  rbind,

  lapply(grupos_presentes, function(z) {

    n_elegibles <- sum(z$elegible_1pct)

    data.frame(
      config_id = z$config_id[1],
      evaluacion = z$evaluacion[1],
      celltype_major = z$celltype_major[1],
      n_presentes = nrow(z),
      n_omisiones_numericas = sum(
        z$omision_numerica
      ),
      pct_omisiones_numericas = 100 * mean(
        z$omision_numerica
      ),
      n_elegibles_1pct = n_elegibles,
      n_omisiones_1pct = sum(z$omision_1pct),
      pct_omisiones_1pct = if (
        n_elegibles > 0
      ) {
        100 * sum(z$omision_1pct) / n_elegibles
      } else {
        NA_real_
      }
    )
  })
)

rownames(omisiones) <- NULL

# 11. Controles de consistencia ------------------------------

stopifnot(
  sum(ausencia_global$n_ausencias) == 759L,
  sum(ausencia_tipo$n_ausencias) == 759L,
  sum(ausencia_escenario$n_ausencias) == 759L,
  sum(omisiones$n_presentes) == 5937L,
  all(
    ausencia_global$n_positivos_1pct <=
      ausencia_global$n_positivos_numericos
  ),
  all(
    omisiones$n_omisiones_1pct <=
      omisiones$n_elegibles_1pct
  ),
  all(
    is.na(
      cor_tipo$Pearson[
        cor_tipo$config_id == "BASE"
      ]
    )
  )
)

# 12. Guardar resultados --------------------------------------

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE,
    na = "NA"
  )
}

guardar(
  cor_tipo,
  "01_correlaciones_tipo_global.csv"
)

guardar(
  cor_donante,
  "02_correlaciones_intradonante.csv"
)

guardar(
  resumen_cor_donante,
  "03_resumen_correlaciones_intradonante.csv"
)

guardar(
  cor_entre_donantes,
  "04_correlaciones_entre_donantes.csv"
)

guardar(
  perfil_donante,
  "05_perfiles_medios_donante.csv"
)

guardar(
  ausentes,
  "06_predicciones_tipos_ausentes.csv"
)

guardar(
  ausencia_global,
  "07_resumen_ausencias_global.csv"
)

guardar(
  ausencia_tipo,
  "08_ausencias_por_tipo.csv"
)

guardar(
  ausencia_escenario,
  "09_ausencias_por_escenario.csv"
)

guardar(
  ausencia_donante,
  "10_ausencias_por_donante.csv"
)

guardar(
  ausencia_donante_global,
  "11_ausencias_igual_peso_donante.csv"
)

guardar(
  omisiones,
  "12_omisiones_tipos_presentes.csv"
)

# 13. Documentacion metodologica -----------------------------

writeLines(

  c(
    "# D05 - Correlaciones y poblaciones ausentes",
    "",
    "## Correlaciones",
    "",
    "Se calculan Pearson y Spearman por tipo celular.",
    "",
    paste(
      "Las correlaciones agrupadas por mezcla son",
      "descriptivas y no consideran independencia biologica."
    ),
    paste(
      "Se calculan tambien correlaciones dentro de donante",
      "utilizando las 30 mezclas simuladas."
    ),
    paste(
      "Se informan medias descriptivas de correlaciones",
      "calculables y el numero de donantes que contribuyen."
    ),
    paste(
      "No se interpretan estas medias como estimadores",
      "inferenciales de una correlacion poblacional."
    ),
    paste(
      "Se calculan correlaciones entre ocho perfiles",
      "medios de donante, por tipo celular."
    ),
    paste(
      "Las correlaciones con variables constantes",
      "se informan como NA, no como cero."
    ),
    "No se calculan p-valores de correlacion.",
    "",
    "## Ausencias",
    "",
    "Ausencia verdadera: ninguna celula del tipo en la mezcla.",
    "Se conserva la definicion principal por numero de celulas.",
    "Tolerancia numerica: prediccion superior a 1e-8.",
    "Umbral exploratorio: prediccion superior a 0.01.",
    "",
    paste(
      "El 1% es una decision operativa del estudio,",
      "no un limite biologico validado."
    ),
    "",
    paste(
      "Los resumenes agrupados por ausencia son descriptivos",
      "y pueden ponderar mas a ciertos donantes."
    ),
    paste(
      "Se incluyen resumenes con igual peso por donante",
      "entre aquellos que aportan al menos una ausencia."
    ),
    "",
    "## Omisiones",
    "",
    paste(
      "Se evalua si un tipo presente recibe una prediccion",
      "inferior o igual a la tolerancia numerica."
    ),
    paste(
      "Para el umbral de 1%, el denominador contiene",
      "solo tipos con proporcion verdadera superior al 1%."
    ),
    "",
    "## Integridad",
    "",
    "No se modifican referencias ni predicciones.",
    "No se eliminan mezclas ni tipos celulares.",
    "No se reajustan los umbrales con los resultados.",
    "Los resultados son descriptivos y complementarios."
  ),

  file.path(docs, "13_metodologia.md")
)

# 14. Integridad y controles ---------------------------------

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
  "14_integridad_fuentes.csv"
)

controles <- data.frame(

  indicador = c(
    "Predicciones_evaluadas",
    "Ausencias_verdaderas_unicas",
    "Predicciones_en_ausencias",
    "Predicciones_en_tipos_presentes",
    "Correlaciones_globales_tipo",
    "Correlaciones_intradonante",
    "Resumen_correlaciones_intradonante",
    "Correlaciones_entre_donantes",
    "Fuentes_modificadas"
  ),

  valor = c(
    nrow(datos),
    nrow(ausencias_unicas),
    nrow(ausentes),
    nrow(presentes),
    nrow(cor_tipo),
    nrow(cor_donante),
    nrow(resumen_cor_donante),
    nrow(cor_entre_donantes),
    sum(!integridad$intacto)
  )
)

guardar(
  controles,
  "15_controles_D05.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "16_sessionInfo.txt")
)

# 15. Resultados en consola ----------------------------------

mostrar <- function(x) {

  numericas <- vapply(x, is.numeric, logical(1))

  x[numericas] <- lapply(
    x[numericas],
    round,
    digits = 4
  )

  print(x, row.names = FALSE)
}

cat("\n========================================\n")
cat("D05 - CORRELACIONES Y AUSENCIAS\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- CORRELACIONES SIMULADAS POR TIPO ---\n")

mostrar(

  cor_tipo[
    cor_tipo$evaluacion == "simulated" &
      cor_tipo$verdad == "fraccion_celular",

    c(
      "config_id",
      "celltype_major",
      "Pearson",
      "Spearman",
      "estado"
    )
  ]
)

cat("\n--- CORRELACIONES ENTRE DONANTES ---\n")

mostrar(

  cor_entre_donantes[
    cor_entre_donantes$evaluacion == "simulated" &
      cor_entre_donantes$verdad == "fraccion_celular",

    c(
      "config_id",
      "celltype_major",
      "Pearson",
      "Spearman",
      "estado"
    )
  ]
)

cat("\n--- AUSENCIAS: RESUMEN GLOBAL ---\n")

mostrar(ausencia_global)

cat("\n--- AUSENCIAS: IGUAL PESO POR DONANTE ---\n")

mostrar(ausencia_donante_global)

cat("\n--- AUSENCIAS SIMULADAS: B-CELLS ---\n")

mostrar(

  ausencia_tipo[
    ausencia_tipo$evaluacion == "simulated" &
      ausencia_tipo$celltype_major == "B-cells",

    ,
    drop = FALSE
  ]
)

cat("\n--- OMISIONES SIMULADAS: MUSIC ---\n")

mostrar(

  omisiones[
    omisiones$evaluacion == "simulated" &
      omisiones$config_id == "MuSiC",

    ,
    drop = FALSE
  ]
)

cat("\nReferencias reajustadas: NO\n")
cat("Predicciones modificadas: NO\n")
cat("Inferencia estadistica realizada: NO\n")

cat(
  "Tiempo de ejecucion (segundos):",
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
  file.path(docs, "D05_OK.txt")
)

cat("\n[D05] COMPLETADO\n")
