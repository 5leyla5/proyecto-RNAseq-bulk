# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D02 - Fraccion celular versus fraccion UMI
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

docs <- paste0(
  "docs/D_Evaluacion_Independiente/",
  "02_fraccion_UMI"
)

figuras <- paste0(
  "figures/D_Evaluacion_Independiente/",
  "02_fraccion_UMI"
)

proc <- "data/processed/GSE176078/D/02_fraccion_UMI"

# 1. Fuentes --------------------------------------------------

fuentes <- c(

  metadata = paste0(
    "data/processed/GSE176078/C/",
    "01_test/metadata_test.rds"
  ),

  mezclas = paste0(
    "data/processed/GSE176078/C/",
    "02_mezclas/01_mezclas_TEST.rds"
  ),

  predicciones = paste0(
    "docs/C_Pseudobulk_Deconvolucion/",
    "06_predicciones_consolidadas/",
    "01_predicciones_TEST_consolidadas.csv"
  ),

  protocolo = paste0(
    "docs/D_Evaluacion_Independiente/",
    "01_protocolo/02_protocolo_congelado.rds"
  ),

  controles_D01 = paste0(
    "docs/D_Evaluacion_Independiente/",
    "01_protocolo/D01_OK.txt"
  )
)

if (!all(file.exists(fuentes))) {

  stop(
    "Archivos faltantes: ",
    paste(
      fuentes[!file.exists(fuentes)],
      collapse = "; "
    )
  )
}

stopifnot(
  identical(
    trimws(readLines(fuentes["controles_D01"])),
    "OK"
  )
)

hash_antes <- unname(tools::md5sum(fuentes))

metadata <- readRDS(fuentes["metadata"])

mezclas <- readRDS(fuentes["mezclas"])

protocolo <- readRDS(fuentes["protocolo"])

predicciones <- read.csv(
  fuentes["predicciones"],
  check.names = FALSE
)

tipos <- protocolo$tipos_celulares

donantes <- protocolo$donantes_test

# 2. Validar insumos ------------------------------------------

variables <- c(
  "Patient",
  "celltype_major",
  "library_size_UMI"
)

stopifnot(
  all(variables %in% names(metadata)),
  nrow(metadata) == 43971L,
  !anyDuplicated(rownames(metadata)),
  setequal(metadata$Patient, donantes),
  setequal(metadata$celltype_major, tipos),
  !anyNA(metadata[, variables]),
  all(is.finite(metadata$library_size_UMI)),
  all(metadata$library_size_UMI > 0),
  sum(metadata$library_size_UMI) == 302336350,
  length(mezclas$membership) == 248L,
  nrow(mezclas$info) == 248L,
  !anyDuplicated(mezclas$info$mix_id),
  identical(
    names(mezclas$membership),
    as.character(mezclas$info$mix_id)
  )
)

verdad <- unique(
  predicciones[
    c(
      "Patient",
      "subtype",
      "mix_id",
      "scenario",
      "celltype_major",
      "n_cells_total",
      "n_cells_type",
      "total_UMI",
      "truth"
    )
  ]
)

stopifnot(
  nrow(verdad) == 2232L,
  !anyDuplicated(
    verdad[c("mix_id", "celltype_major")]
  )
)

# No se utilizan las predicciones para ajustar metodos.

rm(predicciones)

# 3. Calcular fracciones desde membresia ----------------------

resultados <- vector(
  "list",
  nrow(mezclas$info)
)

for (i in seq_len(nrow(mezclas$info))) {

  id <- mezclas$info$mix_id[i]

  miembros <- mezclas$membership[[id]]

  idx <- match(miembros, rownames(metadata))

  stopifnot(
    length(miembros) > 0L,
    !anyNA(idx),
    !anyDuplicated(miembros)
  )

  celdas <- metadata[idx, , drop = FALSE]

  stopifnot(
    all(celdas$Patient == mezclas$info$Patient[i]),
    nrow(celdas) == mezclas$info$n_cells[i]
  )

  conteos_tipo <- vapply(

    tipos,

    function(tipo) {

      sum(celdas$celltype_major == tipo)
    },

    numeric(1)
  )

  umi_tipo <- vapply(

    tipos,

    function(tipo) {

      sum(
        celdas$library_size_UMI[
          celdas$celltype_major == tipo
        ]
      )
    },

    numeric(1)
  )

  umi_total <- sum(celdas$library_size_UMI)

  stopifnot(
    sum(conteos_tipo) == nrow(celdas),
    sum(umi_tipo) == umi_total,
    umi_total == mezclas$info$total_UMI[i]
  )

  fraccion_celular <- conteos_tipo / nrow(celdas)

  fraccion_UMI <- umi_tipo / umi_total

  original <- verdad[
    verdad$mix_id == id,
    ,
    drop = FALSE
  ]

  original <- original[
    match(tipos, original$celltype_major),
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(original) == 9L,
    !anyNA(original$celltype_major),
    all(original$Patient == mezclas$info$Patient[i]),
    all(original$n_cells_total == nrow(celdas)),
    all(original$n_cells_type == conteos_tipo),
    all(original$total_UMI == umi_total),
    all(
      abs(original$truth - fraccion_celular) < 1e-10
    ),
    all(
      abs(
        mezclas$truth[tipos, id] -
          fraccion_celular
      ) < 1e-10
    )
  )

  resultados[[i]] <- data.frame(

    Patient = original$Patient,

    subtype = original$subtype,

    mix_id = id,

    scenario = original$scenario,

    celltype_major = tipos,

    n_cells_type = unname(conteos_tipo),

    n_cells_total = nrow(celdas),

    UMI_type = unname(umi_tipo),

    total_UMI = umi_total,

    fraction_cells = unname(fraccion_celular),

    fraction_UMI = unname(fraccion_UMI),

    delta_pp = 100 * unname(
      fraccion_UMI - fraccion_celular
    ),

    abs_delta_pp = 100 * abs(
      unname(fraccion_UMI - fraccion_celular)
    ),

    UMI_per_cell = ifelse(
      conteos_tipo > 0,
      umi_tipo / conteos_tipo,
      NA_real_
    ),

    row.names = NULL
  )
}

resultado <- do.call(rbind, resultados)

rownames(resultado) <- NULL

# 4. Controles finales ----------------------------------------

sumas <- aggregate(
  cbind(fraction_cells, fraction_UMI) ~ mix_id,
  data = resultado,
  FUN = sum
)

ausentes <- resultado$n_cells_type == 0

stopifnot(
  nrow(resultado) == 2232L,
  !anyDuplicated(
    resultado[c("mix_id", "celltype_major")]
  ),
  nrow(sumas) == 248L,
  all(abs(sumas$fraction_cells - 1) < 1e-10),
  all(abs(sumas$fraction_UMI - 1) < 1e-10),
  all(resultado$UMI_type[ausentes] == 0),
  all(resultado$fraction_UMI[ausentes] == 0),
  all(resultado$fraction_cells[ausentes] == 0),
  all(resultado$UMI_type[!ausentes] > 0),
  all(is.na(resultado$UMI_per_cell[ausentes]))
)

# 5. Describir UMI por celula ---------------------------------

# Cada celula TEST se cuenta una sola vez en esta tabla.

grupos <- split(
  metadata,
  list(metadata$Patient, metadata$celltype_major),
  drop = TRUE
)

perfil <- do.call(

  rbind,

  lapply(grupos, function(z) {

    data.frame(
      Patient = z$Patient[1],
      celltype_major = z$celltype_major[1],
      n_cells = nrow(z),
      mean_UMI = mean(z$library_size_UMI),
      median_UMI = median(z$library_size_UMI),
      total_UMI = sum(z$library_size_UMI)
    )
  })
)

rownames(perfil) <- NULL

stopifnot(
  sum(perfil$n_cells) == 43971L,
  sum(perfil$total_UMI) == 302336350
)

# 6. Agregar diferencias por donante --------------------------

# Se mantienen separados los cuatro escenarios.

por_donante <- aggregate(

  cbind(
    fraction_cells,
    fraction_UMI,
    delta_pp,
    abs_delta_pp
  ) ~ Patient + scenario + celltype_major,

  data = resultado,

  FUN = mean
)

# Cada donante contribuye con igual peso.

resumen_tipo <- aggregate(

  cbind(
    fraction_cells,
    fraction_UMI,
    delta_pp,
    abs_delta_pp
  ) ~ scenario + celltype_major,

  data = por_donante,

  FUN = mean
)

# Resumen primario: solo mezclas simuladas.

simuladas <- por_donante[
  por_donante$scenario != "natural",
  ,
  drop = FALSE
]

simuladas_donante <- aggregate(

  cbind(
    fraction_cells,
    fraction_UMI,
    delta_pp,
    abs_delta_pp
  ) ~ Patient + celltype_major,

  data = simuladas,

  FUN = mean
)

resumen_simulado <- aggregate(

  cbind(
    fraction_cells,
    fraction_UMI,
    delta_pp,
    abs_delta_pp
  ) ~ celltype_major,

  data = simuladas_donante,

  FUN = mean
)

resumen_simulado <- resumen_simulado[
  order(
    resumen_simulado$abs_delta_pp,
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]

# 7. Diferencia composicional por mezcla ----------------------

# Distancia de variacion total: entre 0 y 1.

distancias <- aggregate(
  abs_delta_pp ~ Patient + mix_id + scenario,
  data = resultado,
  FUN = sum
)

distancias$TV_distance <- (
  distancias$abs_delta_pp / 200
)

distancias$abs_delta_pp <- NULL

stopifnot(
  nrow(distancias) == 248L,
  all(distancias$TV_distance >= 0),
  all(distancias$TV_distance <= 1 + 1e-10)
)

resumen_distancia <- aggregate(

  TV_distance ~ Patient + scenario,

  data = distancias,

  FUN = mean
)

resumen_escenario <- aggregate(

  TV_distance ~ scenario,

  data = resumen_distancia,

  FUN = mean
)

# 8. Guardar tablas -------------------------------------------

for (ruta in c(docs, figuras, proc)) {

  dir.create(
    ruta,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  resultado,
  "01_fracciones_celular_UMI.csv"
)

guardar(
  perfil,
  "02_perfil_UMI_donante_tipo.csv"
)

guardar(
  por_donante,
  "03_diferencias_por_donante.csv"
)

guardar(
  resumen_tipo,
  "04_resumen_tipo_escenario.csv"
)

guardar(
  resumen_simulado,
  "05_resumen_simuladas_por_tipo.csv"
)

guardar(
  distancias,
  "06_distancia_composicional_mezclas.csv"
)

guardar(
  resumen_escenario,
  "07_distancia_por_escenario.csv"
)

saveRDS(
  resultado,
  file.path(proc, "01_fracciones_celular_UMI.rds")
)

# 9. Figuras --------------------------------------------------

stopifnot(
  requireNamespace("ggplot2", quietly = TRUE)
)

library(ggplot2)

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# Figura 1: contenido UMI por tipo celular.

g1 <- ggplot(
  perfil,
  aes(
    x = reorder(celltype_major, median_UMI),
    y = median_UMI
  )
) +
  geom_boxplot(
    fill = "#C9DCEC",
    outlier.shape = NA
  ) +
  geom_point(
    color = "#28587B",
    position = position_jitter(
      width = 0.12,
      height = 0,
      seed = 20261206
    ),
    size = 2
  ) +
  coord_flip() +
  labs(
    title = "Contenido UMI por tipo celular",
    subtitle = "Cada punto representa un perfil donante-tipo observado",
    x = NULL,
    y = "Mediana de UMI por celula"
  ) +
  tema

# Figura 2: fraccion celular frente a UMI.

g2 <- ggplot(
  resultado,
  aes(
    x = fraction_cells * 100,
    y = fraction_UMI * 100
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "gray45"
  ) +
  geom_point(
    aes(color = scenario),
    alpha = 0.55,
    size = 1.4
  ) +
  facet_wrap(
    ~ celltype_major,
    ncol = 3
  ) +
  coord_equal(
    xlim = c(0, 100),
    ylim = c(0, 100)
  ) +
  labs(
    title = "Fraccion celular versus fraccion UMI",
    subtitle = "248 mezclas TEST de ocho donantes",
    x = "Fraccion celular (%)",
    y = "Fraccion UMI (%)",
    color = "Escenario"
  ) +
  tema

# Figura 3: diferencias sistematicas en simuladas.

g3 <- ggplot(
  resumen_simulado,
  aes(
    x = reorder(celltype_major, delta_pp),
    y = delta_pp,
    fill = delta_pp >= 0
  )
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = 0,
    color = "gray30"
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "TRUE" = "#C78B40",
      "FALSE" = "#497BB4"
    ),
    guide = "none"
  ) +
  labs(
    title = "Diferencia entre fraccion UMI y celular",
    subtitle = "Mezclas simuladas, igual peso por donante",
    x = NULL,
    y = "UMI menos celular (puntos porcentuales)"
  ) +
  tema

# Figura 4: distancia composicional por escenario.

g4 <- ggplot(
  resumen_distancia,
  aes(
    x = scenario,
    y = TV_distance
  )
) +
  geom_boxplot(
    fill = "#C9DCEC",
    outlier.shape = NA
  ) +
  geom_point(
    aes(color = Patient),
    size = 2.4,
    position = position_jitter(
      width = 0.10,
      height = 0,
      seed = 20261206
    )
  ) +
  labs(
    title = "Discrepancia composicional por escenario",
    subtitle = "Cada punto representa un donante",
    x = "Escenario",
    y = "Distancia de variacion total",
    color = "Donante"
  ) +
  tema

graficos <- list(

  "01_UMI_por_tipo_celular" = g1,

  "02_fraccion_celular_vs_UMI" = g2,

  "03_diferencias_por_tipo" = g3,

  "04_distancia_por_escenario" = g4
)

for (nombre in names(graficos)) {

  alto <- if (
    nombre == "02_fraccion_celular_vs_UMI"
  ) 8.5 else 5.5

  ggsave(
    file.path(figuras, paste0(nombre, ".png")),
    graficos[[nombre]],
    width = 10,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figuras, paste0(nombre, ".pdf")),
    graficos[[nombre]],
    width = 10,
    height = alto
  )
}

# 10. Documentar decisiones ----------------------------------

writeLines(

  c(

    "# D02 - Fraccion celular versus fraccion UMI",

    "",

    "## Metodologia",

    "",

    "Se utiliza la membresia original de las 248 mezclas C02.",

    "No se reconstruyen ni se remuestrean las mezclas.",

    "Los UMI celulares se recuperan de metadata_test.rds.",

    "Se valida la composicion celular original en cada mezcla.",

    "",

    "Fraccion celular: numero de celulas del tipo / total.",

    "Fraccion UMI: suma UMI del tipo / suma UMI de la mezcla.",

    "Delta: fraccion UMI menos fraccion celular, en pp.",

    "",

    paste(
      "La distancia de variacion total corresponde",
      "a la mitad de la suma de diferencias absolutas",
      "entre ambas composiciones."
    ),

    "",

    "## Agregacion",

    "",

    "Se resumen las mezclas dentro de cada donante y escenario.",

    "Cada donante contribuye con igual peso.",

    "Las mezclas naturales se analizan separadamente.",

    "",

    "## Interpretacion",

    "",

    paste(
      "Un delta positivo indica mayor contribucion relativa",
      "de UMI que abundancia celular."
    ),

    paste(
      "Un delta negativo indica menor contribucion relativa",
      "de UMI que abundancia celular."
    ),

    paste(
      "Estas diferencias no demuestran por si solas",
      "errores de deconvolucion."
    ),

    "",

    "## Limitaciones",

    "",

    paste(
      "Los UMI representan RNA capturado y dependen",
      "del contenido celular y de factores tecnicos."
    ),

    "No constituyen una medida absoluta del RNA biologico.",

    "La verdad primaria sigue siendo la fraccion celular.",

    "La fraccion UMI es un analisis complementario.",

    "No se ajustan referencias ni predicciones.",

    "No se calculan metricas predictivas en D02."

  ),

  file.path(docs, "08_metodologia.md")
)

# 11. Integridad de insumos -----------------------------------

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
  "09_integridad_fuentes.csv"
)

# 12. Controles y cierre --------------------------------------

controles <- data.frame(

  indicador = c(
    "Donantes_TEST",
    "Celulas_TEST",
    "Mezclas_evaluadas",
    "Registros_fracciones",
    "Mezclas_con_verdad_celular_validada",
    "Mezclas_con_UMI_validado",
    "Registros_tipo_ausente",
    "Fuentes_modificadas",
    "Metricas_predictivas_calculadas"
  ),

  valor = c(
    length(donantes),
    nrow(metadata),
    nrow(sumas),
    nrow(resultado),
    nrow(sumas),
    nrow(sumas),
    sum(ausentes),
    sum(!integridad$intacto),
    0L
  )
)

guardar(
  controles,
  "10_controles_D02.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "11_sessionInfo.txt")
)

cat("\n=======================================\n")
cat("D02 - FRACCION CELULAR Y UMI\n")
cat("=======================================\n\n")

print(controles, row.names = FALSE)

cat("\nDiferencias medias en mezclas simuladas:\n")

mostrar <- resumen_simulado

mostrar[, -1] <- round(mostrar[, -1], 4)

print(mostrar, row.names = FALSE)

cat("\nDistancia composicional por escenario:\n")

print(
  resumen_escenario,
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
  file.path(docs, "D02_OK.txt")
)

cat("\n[D02] COMPLETADO\n")
