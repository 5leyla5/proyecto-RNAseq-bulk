# ============================================================
# PROYECTO 2 - BIOINFORMATICA II
# D01 - Protocolo de evaluacion independiente
# ============================================================

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

salida <- "docs/D_Evaluacion_Independiente/01_protocolo"

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Fuentes de informacion ------------------------------------

archivos <- c(

  particion = paste0(
    "docs/B_Referencia_Celular/",
    "02_particion/",
    "01_asignacion_26_donantes.csv"
  ),

  predicciones = paste0(
    "docs/C_Pseudobulk_Deconvolucion/",
    "06_predicciones_consolidadas/",
    "01_predicciones_TEST_consolidadas.csv"
  ),

  auditoria = paste0(
    "docs/C_Pseudobulk_Deconvolucion/",
    "06_predicciones_consolidadas/",
    "02_auditoria_metodos.csv"
  )
)

if (!all(file.exists(archivos))) {

  stop(
    "Archivos faltantes: ",
    paste(
      archivos[!file.exists(archivos)],
      collapse = "; "
    )
  )
}

tablas <- lapply(
  archivos,
  read.csv,
  check.names = FALSE
)

particion <- tablas$particion
predicciones <- tablas$predicciones
auditoria <- tablas$auditoria

# 2. Validar estructura ---------------------------------------

columnas_requeridas <- c(
  "Patient",
  "subtype",
  "mix_id",
  "scenario",
  "celltype_major",
  "n_cells_total",
  "n_cells_type",
  "total_UMI",
  "truth",
  "config_id",
  "prediction",
  "evaluation"
)

stopifnot(
  all(columnas_requeridas %in% names(predicciones))
)

train <- particion$Patient[
  particion$conjunto == "train"
]

test <- particion$Patient[
  particion$conjunto == "test"
]

metodos <- c(
  "BASE",
  "U50_S4_N50",
  "MuSiC"
)

escenarios <- c(
  "natural",
  "uniform",
  "balanced",
  "variable"
)

tipos <- sort(unique(predicciones$celltype_major))

mezclas <- unique(
  predicciones[
    c("Patient", "mix_id", "scenario")
  ]
)

clave <- predicciones[
  c("Patient", "mix_id", "celltype_major", "config_id")
]

stopifnot(
  length(train) == 18L,
  length(test) == 8L,
  !anyDuplicated(particion$Patient),
  length(intersect(train, test)) == 0L,
  setequal(unique(predicciones$Patient), test),
  setequal(unique(predicciones$config_id), metodos),
  setequal(unique(predicciones$scenario), escenarios),
  length(tipos) == 9L,
  nrow(mezclas) == 248L,
  nrow(predicciones) == 6696L,
  !anyDuplicated(clave),
  all(table(mezclas$Patient) == 31L),
  !anyNA(predicciones[, columnas_requeridas]),
  all(is.finite(predicciones$prediction)),
  all(is.finite(predicciones$truth)),
  all(predicciones$prediction >= -1e-10),
  all(predicciones$prediction <= 1 + 1e-8),
  all(predicciones$truth >= 0),
  all(predicciones$truth <= 1)
)

# 3. Verificar composiciones -----------------------------------

verdad <- unique(
  predicciones[
    c(
      "Patient",
      "mix_id",
      "scenario",
      "celltype_major",
      "n_cells_total",
      "n_cells_type",
      "truth"
    )
  ]
)

stopifnot(
  nrow(verdad) == 2232L,
  !anyDuplicated(
    verdad[c("Patient", "mix_id", "celltype_major")]
  ),
  all(verdad$n_cells_total > 0),
  all(verdad$n_cells_type >= 0),
  all(
    abs(
      verdad$truth -
        verdad$n_cells_type / verdad$n_cells_total
    ) < 1e-10
  )
)

suma_verdad <- aggregate(
  truth ~ mix_id,
  data = verdad,
  FUN = sum
)

suma_predicciones <- aggregate(
  prediction ~ mix_id + config_id,
  data = predicciones,
  FUN = sum
)

stopifnot(
  nrow(suma_verdad) == 248L,
  nrow(suma_predicciones) == 744L,
  all(abs(suma_verdad$truth - 1) < 1e-8),
  all(abs(suma_predicciones$prediction - 1) < 1e-6)
)

stopifnot(
  nrow(auditoria) == 3L,
  all(auditoria$n_predictions == 2232L),
  all(auditoria$missing_predictions == 0L),
  all(auditoria$truth_alignment_OK),
  all(auditoria$predictions_unchanged)
)

# 4. Inventario de evaluacion ---------------------------------

inventario <- as.data.frame(
  table(
    Patient = mezclas$Patient,
    Escenario = factor(
      mezclas$scenario,
      levels = escenarios
    )
  )
)

names(inventario)[3] <- "n_mezclas"

stopifnot(
  all(inventario$n_mezclas[
    inventario$Escenario == "natural"
  ] == 1L),

  all(inventario$n_mezclas[
    inventario$Escenario != "natural"
  ] == 10L)
)

write.csv(
  inventario,
  file.path(salida, "01_inventario_evaluacion.csv"),
  row.names = FALSE
)

# 5. Configuracion estadistica congelada -----------------------

protocolo <- list(

  version = "1.0",

  metodo_principal = "MuSiC",

  metodo_alternativo = "U50_S4_N50",

  comparador = "BASE",

  metodos = metodos,

  tipos_celulares = tipos,

  donantes_train = sort(train),

  donantes_test = sort(test),

  unidad_independiente = "Patient",

  verdad_principal = "fraccion_celular",

  verdad_complementaria = "fraccion_UMI",

  escenarios_principales = c(
    "uniform",
    "balanced",
    "variable"
  ),

  escenario_secundario = "natural",

  metrica_primaria = "MAE",

  metricas_secundarias = c(
    "RMSE",
    "BIAS",
    "Pearson",
    "Spearman"
  ),

  contraste_primario = "MAE_MuSiC_menos_MAE_BASE",

  unidad_contraste = "puntos_porcentuales",

  ponderacion = "igual_peso_por_donante",

  ponderacion_tipos = "igual_peso_por_tipo",

  bootstrap_unidad = "donante_pareado",

  bootstrap_B = 10000L,

  bootstrap_seed = 20261206L,

  nivel_confianza = 0.95,

  ausencia_verdadera = 0,

  umbral_numerico_prediccion = 1e-8,

  umbral_exploratorio_ausencia = 0.01,

  ajuste_TEST_permitido = FALSE
)

saveRDS(
  protocolo,
  file.path(salida, "02_protocolo_congelado.rds")
)

# 6. Documentacion metodologica -------------------------------

documento <- c(

  "# D01 - Protocolo de evaluacion independiente",

  "",

  "## Pregunta",

  "",

  paste(
    "Evaluar si la referencia construida exclusivamente",
    "con TRAIN permite estimar proporciones celulares",
    "en donantes TEST independientes."
  ),

  "",

  "## Hipotesis",

  "",

  paste(
    "El metodo principal MuSiC obtiene menor MAE",
    "que el comparador basal en las mezclas simuladas",
    "de los donantes TEST."
  ),

  "",

  "## Poblacion de evaluacion",

  "",

  "- 8 donantes TEST independientes.",
  "- 248 mezclas pseudobulk.",
  "- 240 mezclas simuladas: analisis principal.",
  "- 8 mezclas naturales: analisis secundario.",
  "- 9 tipos celulares.",
  "- 3 metodos congelados.",
  "- 6696 predicciones.",

  "",

  "## Verdad de referencia",

  "",

  "La verdad principal es la fraccion por numero de celulas.",

  paste(
    "La fraccion de UMI por tipo celular se calculara",
    "como analisis complementario, sin sustituir",
    "la verdad principal."
  ),

  paste(
    "Los UMI observados son una aproximacion al contenido",
    "de RNA capturado, no una medida absoluta del RNA celular."
  ),

  "",

  "## Metricas",

  "",

  "- MAE: media de abs(prediccion - verdad).",
  "- RMSE: raiz de la media del error cuadratico.",
  "- BIAS: media de prediccion - verdad.",
  "- Pearson: asociacion lineal.",
  "- Spearman: asociacion monotona.",

  "",

  paste(
    "Los errores se expresaran en puntos porcentuales",
    "multiplicando por 100."
  ),

  paste(
    "Las correlaciones se calcularan por tipo celular.",
    "Si alguna variable es constante, se informara NA."
  ),

  "",

  "## Evaluacion primaria",

  "",

  paste(
    "Calcular MAE por donante utilizando las 30 mezclas",
    "simuladas y nueve tipos celulares."
  ),

  paste(
    "Cada donante aporta el mismo peso al promedio final.",
    "Las mezclas naturales se analizan separadamente."
  ),

  "",

  "## Contraste principal",

  "",

  "Delta MAE = MAE MuSiC - MAE BASE.",

  "",

  "- Delta negativo: menor error de MuSiC.",
  "- Delta positivo: menor error del basal.",
  "- Delta cero: igualdad observada en la metrica.",

  "",

  paste(
    "La igualdad observada no constituye una prueba",
    "estadistica de equivalencia."
  ),

  "",

  "## Incertidumbre",

  "",

  paste(
    "Bootstrap pareado de los ocho donantes,",
    "con reemplazo, 10000 repeticiones, semilla 20261206",
    "e intervalo percentil de confianza del 95%."
  ),

  paste(
    "Se remuestrea el donante completo,",
    "no las mezclas ni las predicciones individuales."
  ),

  paste(
    "Con ocho donantes la incertidumbre es elevada.",
    "El intervalo bootstrap se interpreta como exploratorio."
  ),

  "",

  "## Criterio de interpretacion",

  "",

  paste(
    "Si Delta MAE es negativo, existe una ventaja",
    "descriptiva de MuSiC frente al basal."
  ),

  paste(
    "Si el intervalo permanece bajo cero,",
    "existe evidencia adicional favorable a la hipotesis,",
    "condicionada al diseno y su limitada muestra."
  ),

  paste(
    "Si el intervalo incluye cero, el resultado",
    "se considera inconcluso respecto de la superioridad."
  ),

  paste(
    "Si Delta MAE es positivo, la hipotesis",
    "no recibe apoyo descriptivo en TEST."
  ),

  "",

  "## Analisis secundarios",

  "",

  "- Comparacion por escenario.",
  "- Comparacion por tipo celular.",
  "- Comparacion por donante.",
  "- Comparacion secundaria NNLS.",
  "- Correlaciones observado versus estimado.",
  "- Fraccion celular versus fraccion UMI.",

  "",

  "## Poblaciones ausentes",

  "",

  paste(
    "Ausencia conocida: truth == 0,",
    "segun la membresia de la mezcla."
  ),

  paste(
    "Se informara la proporcion estimada cuando el tipo",
    "esta ausente y la frecuencia de estimaciones",
    "superiores a 1e-8."
  ),

  paste(
    "Como analisis exploratorio se informara la",
    "frecuencia de estimaciones superiores al 1%."
  ),

  paste(
    "El 1% es un umbral operativo propio,",
    "no un limite biologico validado."
  ),

  "",

  "## Reglas de integridad",

  "",

  "- No reajustar las referencias utilizando TEST.",
  "- No eliminar mezclas debido a sus errores.",
  "- No seleccionar metodos retrospectivamente.",
  "- No considerar las 248 mezclas independientes.",
  "- Informar resultados favorables y desfavorables.",
  "- Mantener separadas seleccion interna y evaluacion TEST.",

  "",

  "## Referencias",

  "",

  paste(
    "Wang et al. (2019). Bulk tissue cell type",
    "deconvolution with multi-subject single-cell",
    "expression reference."
  ),

  "https://doi.org/10.1038/s41467-018-08023-x",

  "",

  paste(
    "Avila Cobos et al. (2020). Benchmarking of cell",
    "type deconvolution pipelines for transcriptomics data."
  ),

  "https://doi.org/10.1038/s41467-020-19015-1",

  "",

  paste(
    "Las decisiones concretas de agregacion, bootstrap",
    "y contraste son propias del presente estudio."
  )
)

writeLines(
  documento,
  file.path(salida, "03_protocolo_metodologico.md")
)

# 7. Registrar integridad de las fuentes ----------------------

integridad <- data.frame(

  fuente = names(archivos),

  archivo = unname(archivos),

  bytes = file.info(archivos)$size,

  md5 = unname(tools::md5sum(archivos))
)

write.csv(
  integridad,
  file.path(salida, "04_integridad_fuentes.csv"),
  row.names = FALSE
)

# 8. Registrar controles ---------------------------------------

controles <- data.frame(

  indicador = c(
    "Donantes_TRAIN",
    "Donantes_TEST",
    "Solapamiento_TRAIN_TEST",
    "Tipos_celulares",
    "Mezclas_naturales",
    "Mezclas_simuladas",
    "Mezclas_totales",
    "Predicciones",
    "Proporciones_verdaderas",
    "Metricas_error_calculadas"
  ),

  valor = c(
    length(train),
    length(test),
    length(intersect(train, test)),
    length(tipos),
    sum(mezclas$scenario == "natural"),
    sum(mezclas$scenario != "natural"),
    nrow(mezclas),
    nrow(predicciones),
    nrow(verdad),
    0L
  )
)

write.csv(
  controles,
  file.path(salida, "05_controles_D01.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "06_sessionInfo.txt")
)

writeLines(
  "OK",
  file.path(salida, "D01_OK.txt")
)

cat("\n========================================\n")
cat("D01 - PROTOCOLO DE EVALUACION\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\nMetodo principal: MuSiC\n")
cat("Metrica primaria: MAE\n")
cat("Unidad independiente: donante\n")
cat("Bootstrap: 10000 remuestreos pareados\n")
cat("Metricas de error calculadas: NO\n")
cat("Referencias modificadas: NO\n")
cat("\n[D01] COMPLETADO\n")
