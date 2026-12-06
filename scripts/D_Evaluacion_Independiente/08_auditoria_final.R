# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D08 - Auditoria y cierre del objetivo D
# ============================================================

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

raiz <- "docs/D_Evaluacion_Independiente"
scripts <- "scripts/D_Evaluacion_Independiente"
figuras <- "figures/D_Evaluacion_Independiente"

salida <- file.path(raiz, "08_auditoria_final")

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

marca_OK <- file.path(salida, "D08_OK.txt")

if (file.exists(marca_OK)) unlink(marca_OK)

# 1. Inventario de etapas ------------------------------------

etapas <- data.frame(

  etapa = sprintf("D%02d", 1:7),

  carpeta = c(
    "01_protocolo",
    "02_fraccion_UMI",
    "03_metricas_globales",
    "04_evaluacion_desagregada",
    "05_correlaciones_ausencias",
    "06_bootstrap_donantes",
    "07_figuras_conclusiones"
  ),

  script = c(
    "01_protocolo_evaluacion.R",
    "02_fraccion_UMI.R",
    "03_metricas_globales.R",
    "04_evaluacion_desagregada.R",
    "05_correlaciones_ausencias.R",
    "06_bootstrap_donantes.R",
    "07_figuras_conclusiones.R"
  ),

  control = c(
    "05_controles_D01.csv",
    "10_controles_D02.csv",
    "08_controles_D03.csv",
    "13_controles_D04.csv",
    "15_controles_D05.csv",
    "08_controles_D06.csv",
    "08_controles_D07.csv"
  ),

  integridad = c(
    "04_integridad_fuentes.csv",
    "09_integridad_fuentes.csv",
    "07_integridad_fuentes.csv",
    "12_integridad_fuentes.csv",
    "14_integridad_fuentes.csv",
    "07_integridad_fuentes.csv",
    "06_integridad_fuentes.csv"
  )
)

etapas$script_path <- file.path(
  scripts,
  etapas$script
)

etapas$control_path <- file.path(
  raiz,
  etapas$carpeta,
  etapas$control
)

etapas$integridad_path <- file.path(
  raiz,
  etapas$carpeta,
  etapas$integridad
)

etapas$marca_OK <- file.path(
  raiz,
  etapas$carpeta,
  paste0(etapas$etapa, "_OK.txt")
)

stopifnot(
  all(file.exists(etapas$script_path)),
  all(file.exists(etapas$control_path)),
  all(file.exists(etapas$integridad_path)),
  all(file.exists(etapas$marca_OK))
)

etapas$OK <- vapply(

  etapas$marca_OK,

  function(x) {
    identical(trimws(readLines(x)), "OK")
  },

  logical(1)
)

stopifnot(all(etapas$OK))

# 2. Validar sintaxis de scripts -----------------------------

etapas$sintaxis_OK <- vapply(

  etapas$script_path,

  function(x) {

    parse(file = x)

    TRUE
  },

  logical(1)
)

stopifnot(all(etapas$sintaxis_OK))

# 3. Verificar hashes de fuentes -----------------------------

auditorias <- lapply(

  seq_len(nrow(etapas)),

  function(i) {

    tabla <- read.csv(
      etapas$integridad_path[i],
      check.names = FALSE
    )

    stopifnot("archivo" %in% names(tabla))

    esperado <- if ("md5" %in% names(tabla)) {

      tabla$md5

    } else {

      stopifnot(
        all(
          tabla$md5_antes == tabla$md5_despues
        )
      )

      tabla$md5_despues
    }

    existe <- file.exists(tabla$archivo)

    stopifnot(all(existe))

    actual <- unname(
      tools::md5sum(tabla$archivo)
    )

    data.frame(

      etapa = etapas$etapa[i],

      archivo = tabla$archivo,

      md5_esperado = esperado,

      md5_actual = actual,

      integridad_OK = actual == esperado
    )
  }
)

integridad <- do.call(
  rbind,
  auditorias
)

stopifnot(
  !anyNA(integridad$integridad_OK),
  all(integridad$integridad_OK)
)

# 4. Verificar resultados cientificos ------------------------

leer <- function(archivo) {

  read.csv(
    file.path(raiz, archivo),
    check.names = FALSE
  )
}

protocolo <- readRDS(
  file.path(
    raiz,
    "01_protocolo/02_protocolo_congelado.rds"
  )
)

global <- leer(
  "03_metricas_globales/01_metricas_globales.csv"
)

predicciones <- leer(
  "03_metricas_globales/05_predicciones_con_errores.csv"
)

fracciones <- leer(
  "02_fraccion_UMI/01_fracciones_celular_UMI.csv"
)

bootstrap <- leer(
  "06_bootstrap_donantes/03_resultado_contraste_primario.csv"
)

distribucion <- leer(
  "06_bootstrap_donantes/02_distribucion_bootstrap.csv"
)

integrado <- leer(
  "07_figuras_conclusiones/02_resultados_globales.csv"
)

stopifnot(
  nrow(global) == 12L,
  nrow(predicciones) == 6696L,
  nrow(fracciones) == 2232L,
  nrow(bootstrap) == 1L,
  nrow(distribucion) == 10000L,
  nrow(integrado) == 6L,
  length(protocolo$donantes_train) == 18L,
  length(protocolo$donantes_test) == 8L,
  length(
    intersect(
      protocolo$donantes_train,
      protocolo$donantes_test
    )
  ) == 0L,
  identical(
    protocolo$ajuste_TEST_permitido,
    FALSE
  )
)

# 5. Comparar predicciones originales ------------------------

archivo_C <- paste0(
  "docs/C_Pseudobulk_Deconvolucion/",
  "06_predicciones_consolidadas/",
  "01_predicciones_TEST_consolidadas.csv"
)

original <- read.csv(
  archivo_C,
  check.names = FALSE
)

clave <- c(
  "Patient",
  "mix_id",
  "celltype_major",
  "config_id"
)

stopifnot(
  nrow(original) == 6696L,
  !anyDuplicated(original[, clave]),
  !anyDuplicated(predicciones[, clave])
)

comparacion <- merge(

  original[, c(clave, "truth", "prediction")],

  predicciones[, c(clave, "truth", "prediction")],

  by = clave,

  suffixes = c("_C", "_D")
)

stopifnot(

  nrow(comparacion) == 6696L,

  all(
    abs(
      comparacion$prediction_C -
        comparacion$prediction_D
    ) < 1e-12
  ),

  all(
    abs(
      comparacion$truth_C -
        comparacion$truth_D
    ) < 1e-12
  )
)

# 6. Reconciliar contraste primario --------------------------

principal <- global[

  global$evaluacion == "simulated" &
    global$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

mae_music <- principal$MAE_pp[
  principal$config_id == "MuSiC"
]

mae_base <- principal$MAE_pp[
  principal$config_id == "BASE"
]

mae_nnls <- principal$MAE_pp[
  principal$config_id == "U50_S4_N50"
]

delta <- mae_music - mae_base

intervalo <- quantile(

  distribucion$delta_MAE_pp,

  probs = c(
    (1 - protocolo$nivel_confianza) / 2,
    1 - (1 - protocolo$nivel_confianza) / 2
  ),

  names = FALSE,

  type = 7
)

stopifnot(
  nrow(principal) == 3L,
  length(mae_music) == 1L,
  length(mae_base) == 1L,
  length(mae_nnls) == 1L,
  abs(delta - bootstrap$delta_MAE_pp) < 1e-8,
  abs(intervalo[1] - bootstrap$IC95_inferior_pp) < 1e-8,
  abs(intervalo[2] - bootstrap$IC95_superior_pp) < 1e-8,
  bootstrap$incluye_cero ==
    (intervalo[1] <= 0 & intervalo[2] >= 0)
)

# 7. Auditar figuras -----------------------------------------

archivos_figuras <- list.files(

  figuras,

  pattern = "\\.(png|pdf)$",

  recursive = TRUE,

  full.names = TRUE
)

inventario_figuras <- data.frame(

  archivo = archivos_figuras,

  formato = tools::file_ext(
    archivos_figuras
  ),

  bytes = file.info(
    archivos_figuras
  )$size,

  md5 = unname(
    tools::md5sum(archivos_figuras)
  )
)

stopifnot(
  nrow(inventario_figuras) == 26L,
  sum(inventario_figuras$formato == "png") == 13L,
  sum(inventario_figuras$formato == "pdf") == 13L,
  all(inventario_figuras$bytes > 0)
)

figuras_D07 <- leer(
  "07_figuras_conclusiones/01_inventario_figuras.csv"
)

stopifnot(
  nrow(figuras_D07) == 10L,
  all(file.exists(figuras_D07$archivo)),
  identical(
    unname(tools::md5sum(figuras_D07$archivo)),
    as.character(figuras_D07$md5)
  )
)

# 8. Inventario de archivos ----------------------------------

archivos_docs <- list.files(
  raiz,
  recursive = TRUE,
  full.names = TRUE
)

archivos_docs <- archivos_docs[
  !startsWith(
    archivos_docs,
    paste0(salida, "/")
  )
]

archivos_scripts <- list.files(

  scripts,

  pattern = "\\.R$",

  full.names = TRUE
)

inventario <- data.frame(

  archivo = sort(unique(c(
    archivos_docs,
    archivos_scripts,
    archivos_figuras
  )))
)

inventario$bytes <- file.info(
  inventario$archivo
)$size

inventario$md5 <- unname(
  tools::md5sum(inventario$archivo)
)

stopifnot(
  !anyNA(inventario$bytes),
  !anyNA(inventario$md5),
  all(inventario$bytes > 0)
)

# 9. Resumen definitivo --------------------------------------

resumen <- data.frame(

  indicador = c(
    "Donantes_TRAIN",
    "Donantes_TEST",
    "Mezclas_totales",
    "Mezclas_simuladas",
    "Mezclas_naturales",
    "Predicciones_evaluadas",
    "MAE_MuSiC_pp",
    "MAE_Basal_pp",
    "MAE_NNLS_pp",
    "Delta_MAE_pp",
    "IC95_inferior_pp",
    "IC95_superior_pp",
    "Donantes_favorables_MuSiC",
    "Remuestreos_bootstrap",
    "Figuras_PNG",
    "Figuras_PDF"
  ),

  valor = c(
    18,
    8,
    248,
    240,
    8,
    nrow(predicciones),
    mae_music,
    mae_base,
    mae_nnls,
    delta,
    intervalo[1],
    intervalo[2],
    bootstrap$donantes_favorables_MuSiC,
    bootstrap$n_bootstrap,
    13,
    13
  )
)

# 10. Guardar auditoria --------------------------------------

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(salida, nombre),
    row.names = FALSE
  )
}

guardar(
  etapas,
  "01_auditoria_etapas.csv"
)

guardar(
  integridad,
  "02_integridad_fuentes.csv"
)

guardar(
  inventario,
  "03_manifiesto_archivos.csv"
)

guardar(
  inventario_figuras,
  "04_inventario_figuras.csv"
)

guardar(
  resumen,
  "05_resumen_objetivo_D.csv"
)

# 11. Documentar alcance -------------------------------------

writeLines(

  c(
    "# D08 - Auditoria final del objetivo D",
    "",
    "Se verificaron los resultados de D01-D07.",
    "Se valido la sintaxis de los siete scripts previos.",
    "Se recalcularon hashes MD5 de las fuentes registradas.",
    "Se conservaron las 6696 predicciones originales de C.",
    "Se reconciliaron las metricas globales y el contraste.",
    "Se recupero el intervalo desde las 10000 replicas bootstrap.",
    "Se verificaron 13 figuras en PNG y sus 13 versiones PDF.",
    "",
    "## Conclusion cientifica",
    "",
    sprintf(
      "Delta MAE: %.4f pp; IC95%% [%.4f, %.4f].",
      delta,
      intervalo[1],
      intervalo[2]
    ),
    "",
    bootstrap$interpretacion,
    "",
    "## Reproduccion",
    "",
    "Ejecutar desde la raiz del repositorio:",
    "",
    "```",
    paste(
      "Rscript --vanilla",
      etapas$script_path
    ),
    paste(
      "Rscript --vanilla",
      file.path(scripts, "08_auditoria_final.R")
    ),
    "```",
    "",
    "D02 requiere los objetos locales generados en C01 y C02.",
    "No se incluyen matrices originales ni procesadas en Git.",
    "",
    "## Limites de esta auditoria",
    "",
    "Se verifica integridad de los resultados locales existentes.",
    "No equivale a una reconstruccion completa desde datos crudos.",
    "No se prueba la restauracion integral de renv.",
    "No se certifica la ejecucion completa en Kutral.",
    "La integridad de las figuras no sustituye la revision visual."
  ),

  file.path(salida, "06_CIERRE_OBJETIVO_D.md")
)

writeLines(

  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),

  file.path(salida, "07_sessionInfo.txt")
)

# 12. Controles finales --------------------------------------

controles <- data.frame(

  indicador = c(
    "Etapas_verificadas",
    "Scripts_sintaxis_OK",
    "Hashes_verificados",
    "Hashes_incorrectos",
    "Predicciones_conservadas",
    "Predicciones_modificadas",
    "Figuras_PNG",
    "Figuras_PDF",
    "Contraste_reconciliado",
    "Intervalo_reconciliado",
    "Referencias_reajustadas"
  ),

  valor = c(
    nrow(etapas),
    sum(etapas$sintaxis_OK),
    nrow(integridad),
    sum(!integridad$integridad_OK),
    nrow(comparacion),
    sum(
      abs(
        comparacion$prediction_C -
          comparacion$prediction_D
      ) >= 1e-12
    ),
    13L,
    13L,
    1L,
    1L,
    0L
  )
)

guardar(
  controles,
  "08_controles_D08.csv"
)

cat("\n========================================\n")
cat("D08 - AUDITORIA FINAL OBJETIVO D\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESULTADO CIENTIFICO ---\n")

print(resumen, row.names = FALSE)

cat("\nConclusion:\n")

cat(
  bootstrap$interpretacion,
  "\n"
)

writeLines(
  "OK",
  marca_OK
)

cat("\n[D08] COMPLETADO\n")
