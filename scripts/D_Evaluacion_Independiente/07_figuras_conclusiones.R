# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D07 - Integracion de resultados y conclusiones
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

library(ggplot2)

raiz <- "docs/D_Evaluacion_Independiente"

docs <- file.path(
  raiz,
  "07_figuras_conclusiones"
)

figuras <- paste0(
  "figures/D_Evaluacion_Independiente/",
  "07_figuras_conclusiones"
)

# 1. Fuentes --------------------------------------------------

fuentes <- c(

  protocolo = file.path(
    raiz,
    "01_protocolo/02_protocolo_congelado.rds"
  ),

  umi = file.path(
    raiz,
    "02_fraccion_UMI/05_resumen_simuladas_por_tipo.csv"
  ),

  global = file.path(
    raiz,
    "03_metricas_globales/01_metricas_globales.csv"
  ),

  contraste_descriptivo = file.path(
    raiz,
    "03_metricas_globales/03_contraste_primario_descriptivo.csv"
  ),

  datos = file.path(
    raiz,
    "03_metricas_globales/05_predicciones_con_errores.csv"
  ),

  tipos = file.path(
    raiz,
    "04_evaluacion_desagregada/02_metricas_por_tipo.csv"
  ),

  escenarios = file.path(
    raiz,
    "04_evaluacion_desagregada/04_metricas_por_escenario.csv"
  ),

  mse = file.path(
    raiz,
    "04_evaluacion_desagregada/09_contribucion_error_cuadratico.csv"
  ),

  correlaciones = file.path(
    raiz,
    "05_correlaciones_ausencias/01_correlaciones_tipo_global.csv"
  ),

  correlaciones_donantes = file.path(
    raiz,
    "05_correlaciones_ausencias/04_correlaciones_entre_donantes.csv"
  ),

  ausencias = file.path(
    raiz,
    "05_correlaciones_ausencias/07_resumen_ausencias_global.csv"
  ),

  ausencias_tipo = file.path(
    raiz,
    "05_correlaciones_ausencias/08_ausencias_por_tipo.csv"
  ),

  ausencias_donante = file.path(
    raiz,
    "05_correlaciones_ausencias/11_ausencias_igual_peso_donante.csv"
  ),

  omisiones = file.path(
    raiz,
    "05_correlaciones_ausencias/12_omisiones_tipos_presentes.csv"
  ),

  bootstrap = file.path(
    raiz,
    "06_bootstrap_donantes/03_resultado_contraste_primario.csv"
  ),

  influencia = file.path(
    raiz,
    "06_bootstrap_donantes/04_influencia_donantes.csv"
  )
)

controles_previos <- file.path(

  raiz,

  c(
    "01_protocolo/D01_OK.txt",
    "02_fraccion_UMI/D02_OK.txt",
    "03_metricas_globales/D03_OK.txt",
    "04_evaluacion_desagregada/D04_OK.txt",
    "05_correlaciones_ausencias/D05_OK.txt",
    "06_bootstrap_donantes/D06_OK.txt"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  all(file.exists(controles_previos)),
  all(
    vapply(
      controles_previos,
      function(x) {
        identical(trimws(readLines(x)), "OK")
      },
      logical(1)
    )
  )
)

todas_fuentes <- c(
  unname(fuentes),
  controles_previos
)

hash_antes <- unname(
  tools::md5sum(todas_fuentes)
)

protocolo <- readRDS(fuentes["protocolo"])

tablas <- lapply(
  fuentes[names(fuentes) != "protocolo"],
  read.csv,
  check.names = FALSE
)

# 2. Validar datos --------------------------------------------

stopifnot(
  nrow(tablas$global) == 12L,
  nrow(tablas$datos) == 6696L,
  nrow(tablas$tipos) == 108L,
  nrow(tablas$escenarios) == 24L,
  nrow(tablas$mse) == 27L,
  nrow(tablas$bootstrap) == 1L,
  nrow(tablas$influencia) == 8L,
  tablas$bootstrap$n_donantes == 8L,
  tablas$bootstrap$n_bootstrap == 10000L,
  identical(
    protocolo$ajuste_TEST_permitido,
    FALSE
  )
)

# 3. Preparar directorios -------------------------------------

for (ruta in c(docs, figuras)) {

  dir.create(
    ruta,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

marca_OK <- file.path(docs, "D07_OK.txt")

if (file.exists(marca_OK)) {

  unlink(marca_OK)
}

# 4. Funciones auxiliares -------------------------------------

etiquetas <- c(
  "BASE" = "Basal",
  "U50_S4_N50" = "NNLS",
  "MuSiC" = "MuSiC"
)

colores <- c(
  "Basal" = "#929BA6",
  "NNLS" = "#CB9854",
  "MuSiC" = "#347B91"
)

metodo_factor <- function(x) {

  stopifnot(all(x %in% names(etiquetas)))

  factor(
    unname(etiquetas[x]),
    levels = c("Basal", "NNLS", "MuSiC")
  )
}

tema <- theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    plot.subtitle = element_text(size = 11),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    )
  )

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE,
    na = "NA"
  )
}

# 5. Figura 1: comparacion global -----------------------------

global <- tablas$global[
  tablas$global$verdad == "fraccion_celular",
  ,
  drop = FALSE
]

global$Metodo <- metodo_factor(global$config_id)

global$Evaluacion <- factor(
  global$evaluacion,
  levels = c("simulated", "natural"),
  labels = c("Simuladas", "Naturales")
)

global_largo <- rbind(

  data.frame(
    Metodo = global$Metodo,
    Evaluacion = global$Evaluacion,
    Metrica = "MAE",
    Error_pp = global$MAE_pp
  ),

  data.frame(
    Metodo = global$Metodo,
    Evaluacion = global$Evaluacion,
    Metrica = "RMSE",
    Error_pp = global$RMSE_pp
  )
)

g1 <- ggplot(

  global_largo,

  aes(
    x = Metodo,
    y = Error_pp,
    fill = Metodo
  )

) +

  geom_col(width = 0.65) +

  geom_text(
    aes(label = sprintf("%.2f", Error_pp)),
    vjust = -0.4,
    size = 3.5
  ) +

  facet_grid(
    Metrica ~ Evaluacion
  ) +

  scale_fill_manual(
    values = colores,
    guide = "none"
  ) +

  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +

  labs(
    title = "Evaluacion independiente de deconvolucion",
    subtitle = "240 mezclas simuladas y ocho naturales",
    x = NULL,
    y = "Error (puntos porcentuales)",
    caption = paste(
      "Verdad: fraccion celular.",
      "Igual ponderacion por donante TEST."
    )
  ) +

  tema

# 6. Figura 2: MAE por tipo celular ---------------------------

tipos <- tablas$tipos[

  tablas$tipos$evaluacion == "simulated" &
    tablas$tipos$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

stopifnot(nrow(tipos) == 27L)

tipos$Metodo <- metodo_factor(tipos$config_id)

tipos$celltype_major <- factor(
  tipos$celltype_major,
  levels = rev(protocolo$tipos_celulares)
)

g2 <- ggplot(

  tipos,

  aes(
    x = Metodo,
    y = celltype_major,
    fill = MAE_pp
  )

) +

  geom_tile(
    color = "white",
    linewidth = 0.7
  ) +

  geom_text(
    aes(
      label = sprintf("%.2f", MAE_pp),
      color = MAE_pp > 15
    ),
    size = 4
  ) +

  scale_color_manual(
    values = c(
      "TRUE" = "white",
      "FALSE" = "#233746"
    ),
    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#EDF4F7",
    high = "#8A3546",
    name = "MAE (pp)"
  ) +

  labs(
    title = "Error absoluto por tipo celular",
    subtitle = "240 mezclas simuladas TEST",
    x = NULL,
    y = NULL,
    caption = paste(
      "Menor MAE indica menor error.",
      "Cada donante aporta igual peso."
    )
  ) +

  tema +

  theme(
    panel.grid = element_blank()
  )

# 7. Figura 3: observado versus estimado ----------------------

datos <- tablas$datos[
  tablas$datos$evaluacion == "simulated",
  ,
  drop = FALSE
]

stopifnot(nrow(datos) == 6480L)

datos$Metodo <- metodo_factor(datos$config_id)

datos$Observado_pct <- 100 * datos$fraction_cells

datos$Estimado_pct <- 100 * datos$prediction

correlaciones <- tablas$correlaciones[

  tablas$correlaciones$evaluacion == "simulated" &
    tablas$correlaciones$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

correlaciones$Metodo <- metodo_factor(
  correlaciones$config_id
)

correlaciones$etiqueta <- ifelse(

  is.na(correlaciones$Spearman),

  "rho: NA",

  sprintf(
    "rho: %.2f",
    correlaciones$Spearman
  )
)

g3 <- ggplot(

  datos,

  aes(
    x = Observado_pct,
    y = Estimado_pct
  )

) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "gray45"
  ) +

  geom_point(
    aes(color = Metodo),
    alpha = 0.5,
    size = 0.9
  ) +

  geom_text(
    data = correlaciones,
    aes(
      x = 4,
      y = 94,
      label = etiqueta
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 2.8
  ) +

  facet_grid(
    celltype_major ~ Metodo
  ) +

  coord_equal(
    xlim = c(0, 100),
    ylim = c(0, 100)
  ) +

  scale_color_manual(
    values = colores,
    guide = "none"
  ) +

  labs(
    title = "Proporcion observada versus estimada",
    subtitle = "Correlacion descriptiva de Spearman por tipo",
    x = "Fraccion celular observada (%)",
    y = "Fraccion estimada (%)",
    caption = paste(
      "Las mezclas de un mismo donante no son independientes.",
      "NA: prediccion constante o correlacion indefinida."
    )
  ) +

  tema +

  theme(
    strip.text = element_text(size = 9),
    axis.text = element_text(size = 7)
  )

# 8. Figura 4: sesgo por tipo --------------------------------

g4 <- ggplot(

  tipos,

  aes(
    x = celltype_major,
    y = BIAS_pp,
    fill = Metodo
  )

) +

  geom_hline(
    yintercept = 0,
    color = "gray30"
  ) +

  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.75
  ) +

  coord_flip() +

  scale_fill_manual(
    values = colores,
    name = "Metodo"
  ) +

  labs(
    title = "Sesgo de estimacion por tipo celular",
    subtitle = "240 mezclas simuladas TEST",
    x = NULL,
    y = "Estimado menos observado (pp)",
    caption = paste(
      "Valores positivos indican sobreestimacion;",
      "negativos indican subestimacion."
    )
  ) +

  tema

# 9. Figura 5: poblaciones ausentes ---------------------------

ausencias <- tablas$ausencias_donante

ausencias <- ausencias[
  ausencias$evaluacion == "simulated",
  ,
  drop = FALSE
]

stopifnot(
  nrow(ausencias) == 3L,
  all(ausencias$n_donantes == 6L)
)

ausencias$Metodo <- metodo_factor(
  ausencias$config_id
)

g5 <- ggplot(

  ausencias,

  aes(
    x = Metodo,
    y = pct_positivos_1pct,
    fill = Metodo
  )

) +

  geom_col(width = 0.65) +

  geom_text(
    aes(
      label = sprintf(
        "%.1f%%",
        pct_positivos_1pct
      )
    ),
    vjust = -0.5,
    size = 4
  ) +

  scale_fill_manual(
    values = colores,
    guide = "none"
  ) +

  scale_y_continuous(
    limits = c(0, 115),
    breaks = seq(0, 100, 20)
  ) +

  labs(
    title = "Estimaciones positivas en tipos ausentes",
    subtitle = "Igual peso entre seis donantes con ausencias",
    x = NULL,
    y = "Estimaciones superiores al 1% (%)",
    caption = paste(
      "245 ausencias en mezclas simuladas.",
      "Umbral exploratorio, no limite biologico validado."
    )
  ) +

  tema

# 10. Exportar figuras ----------------------------------------

graficos <- list(
  "01_metricas_globales" = g1,
  "02_heatmap_MAE_tipo" = g2,
  "03_observado_vs_estimado" = g3,
  "04_sesgo_tipo" = g4,
  "05_estimaciones_en_ausencias" = g5
)

dimensiones <- list(
  c(10, 8),
  c(8, 7),
  c(9, 21),
  c(10, 7),
  c(8, 5.5)
)

inventario <- list()

for (i in seq_along(graficos)) {

  nombre <- names(graficos)[i]

  ancho <- dimensiones[[i]][1]

  alto <- dimensiones[[i]][2]

  for (extension in c("png", "pdf")) {

    archivo <- file.path(
      figuras,
      paste0(nombre, ".", extension)
    )

    ggsave(
      filename = archivo,
      plot = graficos[[i]],
      width = ancho,
      height = alto,
      units = "in",
      dpi = 300,
      bg = "white"
    )

    inventario[[length(inventario) + 1L]] <-
      data.frame(
        figura = nombre,
        formato = extension,
        archivo = archivo,
        bytes = file.info(archivo)$size,
        md5 = unname(tools::md5sum(archivo))
      )
  }
}

inventario <- do.call(rbind, inventario)

stopifnot(
  nrow(inventario) == 10L,
  all(inventario$bytes > 0),
  all(file.exists(inventario$archivo))
)

guardar(
  inventario,
  "01_inventario_figuras.csv"
)

# 11. Tabla integrada de resultados ---------------------------

resumen_global <- global[
  ,
  c(
    "config_id",
    "evaluacion",
    "MAE_pp",
    "RMSE_pp",
    "n_donantes",
    "n_mezclas"
  )
]

guardar(
  resumen_global,
  "02_resultados_globales.csv"
)

tabla_tipo <- merge(

  tipos[
    ,
    c(
      "config_id",
      "celltype_major",
      "MAE_pp",
      "RMSE_pp",
      "BIAS_pp"
    )
  ],

  correlaciones[
    ,
    c(
      "config_id",
      "celltype_major",
      "Pearson",
      "Spearman"
    )
  ],

  by = c(
    "config_id",
    "celltype_major"
  )
)

stopifnot(nrow(tabla_tipo) == 27L)

guardar(
  tabla_tipo,
  "03_resultados_por_tipo_integrados.csv"
)

# 12. Recuperar resultados para conclusiones ------------------

boot <- tablas$bootstrap

extraer_global <- function(metodo, evaluacion) {

  z <- global[
    global$config_id == metodo &
      global$evaluacion == evaluacion,
    ,
    drop = FALSE
  ]

  stopifnot(nrow(z) == 1L)

  z
}

extraer_tipo <- function(metodo, tipo) {

  z <- tabla_tipo[
    tabla_tipo$config_id == metodo &
      tabla_tipo$celltype_major == tipo,
    ,
    drop = FALSE
  ]

  stopifnot(nrow(z) == 1L)

  z
}

music <- extraer_global("MuSiC", "simulated")

base <- extraer_global("BASE", "simulated")

nnls <- extraer_global("U50_S4_N50", "simulated")

music_nat <- extraer_global("MuSiC", "natural")

base_nat <- extraer_global("BASE", "natural")

nnls_nat <- extraer_global("U50_S4_N50", "natural")

music_B <- extraer_tipo("MuSiC", "B-cells")

music_T <- extraer_tipo("MuSiC", "T-cells")

music_cancer <- extraer_tipo(
  "MuSiC",
  "Cancer Epithelial"
)

mse_B <- tablas$mse[
  tablas$mse$config_id == "MuSiC" &
    tablas$mse$celltype_major == "B-cells",
  ,
  drop = FALSE
]

ausencia_B <- tablas$ausencias_tipo[
  tablas$ausencias_tipo$config_id == "MuSiC" &
    tablas$ausencias_tipo$evaluacion == "simulated" &
    tablas$ausencias_tipo$celltype_major == "B-cells",
  ,
  drop = FALSE
]

omision_P <- tablas$omisiones[
  tablas$omisiones$config_id == "MuSiC" &
    tablas$omisiones$evaluacion == "simulated" &
    tablas$omisiones$celltype_major == "Plasmablasts",
  ,
  drop = FALSE
]

mejora <- 100 * (
  base$MAE_pp - music$MAE_pp
) / base$MAE_pp

stopifnot(
  nrow(mse_B) == 1L,
  nrow(ausencia_B) == 1L,
  nrow(omision_P) == 1L,
  abs(
    boot$delta_MAE_pp -
      (music$MAE_pp - base$MAE_pp)
  ) < 1e-8
)

# 13. Conclusiones reproducibles ------------------------------

conclusion_hipotesis <- if (boot$incluye_cero) {

  if (boot$delta_MAE_pp < 0) {

    paste(
      "La hipotesis recibe apoyo descriptivo,",
      "pero el resultado es inconcluso respecto",
      "de la superioridad de MuSiC."
    )

  } else {

    paste(
      "La hipotesis no recibe apoyo descriptivo",
      "y el resultado inferencial es inconcluso."
    )
  }

} else if (boot$IC95_superior_pp < 0) {

  "Existe evidencia adicional favorable a MuSiC."

} else {

  "Los resultados favorecen al comparador basal."
}

conclusion_influencia <- if (

  all(
    tablas$influencia$delta_MAE_sin_donante_pp < 0
  )

) {

  paste(
    "La direccion de la diferencia descriptiva",
    "se mantiene favorable a MuSiC al omitir",
    "individualmente cualquiera de los ocho donantes."
  )

} else {

  paste(
    "La direccion de la diferencia descriptiva",
    "depende de los donantes incluidos."
  )
}

documento <- c(

  "# Objetivo D - Evaluacion independiente",

  "",

  "## 1. Diseno",

  "",

  paste(
    "Se evaluaron 248 mezclas pseudobulk de",
    "ocho donantes TEST independientes:",
    "240 simuladas y ocho naturales."
  ),

  paste(
    "Los metodos y referencias se congelaron",
    "antes de calcular los errores TEST."
  ),

  "La verdad primaria fue la fraccion celular.",

  "Se utilizo igual ponderacion por donante.",

  "",

  "## 2. Resultado primario",

  "",

  sprintf(
    "- MAE MuSiC: %.4f pp.",
    music$MAE_pp
  ),

  sprintf(
    "- MAE basal: %.4f pp.",
    base$MAE_pp
  ),

  sprintf(
    "- MAE NNLS: %.4f pp.",
    nnls$MAE_pp
  ),

  sprintf(
    "- Reduccion relativa del MAE MuSiC: %.2f%%.",
    mejora
  ),

  sprintf(
    "- RMSE MuSiC: %.4f pp.",
    music$RMSE_pp
  ),

  sprintf(
    "- RMSE basal: %.4f pp.",
    base$RMSE_pp
  ),

  sprintf(
    "- RMSE NNLS: %.4f pp.",
    nnls$RMSE_pp
  ),

  "",

  paste(
    "MuSiC obtiene menor MAE, aunque el basal",
    "presenta menor RMSE en mezclas simuladas."
  ),

  "",

  "## 3. Contraste de hipotesis",

  "",

  sprintf(
    "Delta MAE MuSiC menos basal: %.4f pp.",
    boot$delta_MAE_pp
  ),

  sprintf(
    "IC95%% bootstrap: [%.4f, %.4f] pp.",
    boot$IC95_inferior_pp,
    boot$IC95_superior_pp
  ),

  sprintf(
    "Donantes favorables a MuSiC: %d de %d.",
    boot$donantes_favorables_MuSiC,
    boot$n_donantes
  ),

  "",

  conclusion_hipotesis,

  "",

  paste(
    "Un intervalo que incluye cero no demuestra",
    "equivalencia entre los metodos."
  ),

  conclusion_influencia,

  "",

  "## 4. Mezclas naturales",

  "",

  sprintf(
    "MAE MuSiC: %.4f pp.",
    music_nat$MAE_pp
  ),

  sprintf(
    "MAE basal: %.4f pp.",
    base_nat$MAE_pp
  ),

  sprintf(
    "MAE NNLS: %.4f pp.",
    nnls_nat$MAE_pp
  ),

  "",

  paste(
    "Las mezclas naturales mantienen la composicion",
    "de las celulas observadas de cada donante."
  ),

  "No corresponden a muestras bulk reales.",

  "",

  "## 5. Desempeno por tipo celular",

  "",

  sprintf(
    "Cancer Epithelial: MAE MuSiC %.2f pp; Spearman %.3f.",
    music_cancer$MAE_pp,
    music_cancer$Spearman
  ),

  sprintf(
    "T-cells: MAE MuSiC %.2f pp; Spearman %.3f.",
    music_T$MAE_pp,
    music_T$Spearman
  ),

  sprintf(
    "B-cells: MAE MuSiC %.2f pp; sesgo %.2f pp.",
    music_B$MAE_pp,
    music_B$BIAS_pp
  ),

  sprintf(
    "B-cells contribuyen con %.2f%% del MSE MuSiC.",
    mse_B$contribucion_pct
  ),

  "",

  "## 6. Poblaciones ausentes y omisiones",

  "",

  sprintf(
    paste(
      "En %d mezclas simuladas de %d donante,",
      "sin B-cells observadas, MuSiC estimo",
      "una proporcion media de %.2f%%."
    ),
    ausencia_B$n_ausencias,
    ausencia_B$n_donantes,
    ausencia_B$media_prediccion_pp
  ),

  sprintf(
    paste(
      "Para Plasmablasts con verdad superior al 1%%,",
      "MuSiC presento %.2f%% de omisiones",
      "segun el umbral exploratorio."
    ),
    omision_P$pct_omisiones_1pct
  ),

  "",

  paste(
    "Estos resultados sugieren dificultades",
    "de discriminacion celular que deben investigarse.",
    "No identifican por si solos una causa."
  ),

  "",

  "## 7. Fraccion celular y UMI",

  "",

  paste(
    "D02 documento diferencias sistematicas entre",
    "abundancia celular y contribucion de UMI."
  ),

  paste(
    "Los UMI representan RNA capturado,",
    "no una medicion absoluta del RNA biologico."
  ),

  paste(
    "D03 mostro menor MAE respecto de la fraccion",
    "celular que respecto de la fraccion UMI",
    "para los tres metodos."
  ),

  "",

  "## 8. Limitaciones",

  "",

  "- Solo ocho donantes TEST independientes.",

  "- Mezclas repetidas y dependientes dentro de donante.",

  "- Intervalo bootstrap aproximado y exploratorio.",

  "- Validacion pseudobulk dentro de la misma plataforma.",

  "- Diferencias entre contenido UMI y abundancia celular.",

  "- Desempeno heterogeneo entre tipos celulares.",

  "- Posible dificultad de discriminacion entre poblaciones.",

  "- Correlaciones descriptivas, no pruebas inferenciales.",

  "",

  "## 9. Implicancias para el objetivo E",

  "",

  "MuSiC conserva su rol de metodo principal predefinido.",

  "NNLS se mantiene como comparador secundario.",

  paste(
    "El comparador basal representa",
    "la composicion promedio TRAIN."
  ),

  paste(
    "La aplicacion a TCGA-BRCA requiere armonizacion",
    "genica y evaluacion de compatibilidad de unidades."
  ),

  paste(
    "Las proporciones de B-cells y Plasmablasts",
    "deben interpretarse con especial cautela."
  ),

  paste(
    "No se asumira que el desempeno pseudobulk",
    "garantiza precision en muestras bulk reales."
  ),

  "",

  "## 10. Conclusion",

  "",

  paste(
    "MuSiC presenta la mejor estimacion global",
    "segun la metrica primaria MAE,",
    "pero no domina todos los escenarios,",
    "tipos celulares ni metricas."
  ),

  conclusion_hipotesis,

  paste(
    "Los resultados justifican continuar con una",
    "aplicacion exploratoria en TCGA-BRCA,",
    "sin reajustar los modelos utilizando TEST."
  )
)

writeLines(
  documento,
  file.path(
    docs,
    "04_conclusiones_objetivo_D.md"
  )
)

# 14. Seleccion de figuras para informe -----------------------

figura_IC <- paste0(
  "figures/D_Evaluacion_Independiente/",
  "06_bootstrap_donantes/03_contraste_IC95.png"
)

stopifnot(file.exists(figura_IC))

seleccion <- data.frame(

  prioridad = c(
    "Principal",
    "Principal",
    "Principal",
    "Complementaria",
    "Complementaria",
    "Complementaria"
  ),

  contenido = c(
    "Comparacion global MAE y RMSE",
    "Contraste primario e IC95",
    "MAE por tipo celular",
    "Observado versus estimado",
    "Sesgo por tipo celular",
    "Estimaciones en ausencias"
  ),

  archivo = c(
    file.path(figuras, "01_metricas_globales.png"),
    figura_IC,
    file.path(figuras, "02_heatmap_MAE_tipo.png"),
    file.path(figuras, "03_observado_vs_estimado.png"),
    file.path(figuras, "04_sesgo_tipo.png"),
    file.path(
      figuras,
      "05_estimaciones_en_ausencias.png"
    )
  )
)

stopifnot(all(file.exists(seleccion$archivo)))

guardar(
  seleccion,
  "05_seleccion_figuras_informe.csv"
)

# 15. Integridad ----------------------------------------------

hash_despues <- unname(
  tools::md5sum(todas_fuentes)
)

stopifnot(
  identical(hash_antes, hash_despues)
)

integridad <- data.frame(
  archivo = todas_fuentes,
  md5_antes = hash_antes,
  md5_despues = hash_despues,
  intacto = hash_antes == hash_despues
)

guardar(
  integridad,
  "06_integridad_fuentes.csv"
)

writeLines(

  c(
    "# D07 - Metodologia de integracion",
    "",
    "Se integran exclusivamente resultados D01-D06.",
    "No se reentrenan modelos.",
    "No se generan nuevas predicciones.",
    "No se modifica el contraste primario.",
    "",
    paste(
      "Se generan cinco figuras nuevas",
      "en formatos PNG y PDF."
    ),
    "",
    paste(
      "La figura de contraste bootstrap se reutiliza",
      "desde D06 sin modificar sus resultados."
    ),
    "",
    paste(
      "Las conclusiones se generan desde las tablas",
      "de resultados mediante un script reproducible."
    ),
    "",
    paste(
      "La seleccion de figuras para el informe",
      "es una decision editorial posterior al analisis."
    )
  ),

  file.path(docs, "07_metodologia.md")
)

controles <- data.frame(

  indicador = c(
    "Etapas_previas_verificadas",
    "Fuentes_verificadas",
    "Resultados_globales_celulares",
    "Resultados_tipo_integrados",
    "Figuras_nuevas_PNG",
    "Figuras_nuevas_PDF",
    "Figuras_seleccionadas_informe",
    "Contrastes_primarios",
    "Fuentes_modificadas",
    "Nuevos_modelos"
  ),

  valor = c(
    length(controles_previos),
    length(todas_fuentes),
    nrow(resumen_global),
    nrow(tabla_tipo),
    sum(inventario$formato == "png"),
    sum(inventario$formato == "pdf"),
    nrow(seleccion),
    nrow(boot),
    sum(!integridad$intacto),
    0L
  )
)

guardar(
  controles,
  "08_controles_D07.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "09_sessionInfo.txt")
)

# 16. Resultados en consola -----------------------------------

cat("\n========================================\n")
cat("D07 - INTEGRACION Y CONCLUSIONES\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESULTADOS PRINCIPALES ---\n")

print(
  resumen_global,
  row.names = FALSE
)

cat("\n--- CONTRASTE PRIMARIO ---\n")

cat(
  sprintf(
    "Delta MAE: %.4f pp\n",
    boot$delta_MAE_pp
  )
)

cat(
  sprintf(
    "IC95%%: [%.4f, %.4f] pp\n",
    boot$IC95_inferior_pp,
    boot$IC95_superior_pp
  )
)

cat(
  "\nConclusion:\n",
  conclusion_hipotesis,
  "\n"
)

cat(
  "\nDocumento generado:\n",
  file.path(
    docs,
    "04_conclusiones_objetivo_D.md"
  ),
  "\n"
)

cat("\n--- FIGURAS ---\n")

print(
  inventario[
    ,
    c("figura", "formato", "bytes")
  ],
  row.names = FALSE
)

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
  marca_OK
)

cat("\n[D07] COMPLETADO\n")
