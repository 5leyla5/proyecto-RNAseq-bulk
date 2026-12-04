# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C06b - Figuras descriptivas y conclusiones
# ============================================================

options(stringsAsFactors = FALSE)

library(ggplot2)

cat("\n[C06b] Generando figuras descriptivas\n")

# 1. Rutas --------------------------------------------------

c <- "docs/C_Pseudobulk_Deconvolucion"

c02 <- file.path(c, "02_mezclas_pseudobulk")

c04 <- file.path(c, "04_NNLS")

c06 <- file.path(c, "06_predicciones_consolidadas")

docs <- file.path(c, "06b_figuras_conclusiones")

figs <- paste0(
  "figures/C_Pseudobulk_Deconvolucion/",
  "06b_figuras_conclusiones"
)

stopifnot(
  identical(
    trimws(readLines(file.path(c06, "C06_OK.txt"))),
    "OK"
  )
)

if (any(dir.exists(c(docs, figs)))) {
  stop("Ya existe una salida C06b. Revisar antes de repetir.")
}

# 2. Verificar integridad ----------------------------------

manifiesto <- read.csv(
  file.path(c06, "04_integridad_entradas.csv")
)

consolidado <- read.csv(
  file.path(c06, "05_integridad_consolidado.csv")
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

verificar(manifiesto)
verificar(consolidado)

# 3. Recuperar tablas existentes ---------------------------

info <- read.csv(
  file.path(c02, "01_inventario_mezclas.csv")
)

real <- read.csv(
  file.path(c02, "02_proporciones_reales.csv")
)

nnls <- read.csv(
  file.path(c04, "02_auditoria_NNLS.csv")
)

stopifnot(
  nrow(info) == 248L,
  nrow(real) == 2232L,
  nrow(nnls) == 248L,
  setequal(info$mix_id, real$mix_id),
  setequal(info$mix_id, nnls$mix_id),
  !anyDuplicated(info$mix_id),
  !anyDuplicated(nnls$mix_id),
  !anyDuplicated(real[, c("mix_id", "celltype_major")]),
  all(real$truth >= 0),
  all(real$truth <= 1),
  all(abs(tapply(real$truth, real$mix_id, sum) - 1) < 1e-10)
)

# 4. Configuracion visual ----------------------------------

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

colores <- c(
  "B-cells" = "#E6AB02",
  "CAFs" = "#1B9E77",
  "Cancer Epithelial" = "#D95F02",
  "Endothelial" = "#66A61E",
  "Myeloid" = "#7570B3",
  "Normal Epithelial" = "#E7298A",
  "Plasmablasts" = "#A6761D",
  "PVL" = "#666666",
  "T-cells" = "#377EB8"
)

escenarios <- c(
  "natural",
  "uniform",
  "balanced",
  "variable"
)

etiquetas <- c(
  "natural" = "Natural",
  "uniform" = "Uniforme",
  "balanced" = "Equilibrada",
  "variable" = "Variable"
)

real$celltype_major <- factor(
  real$celltype_major,
  levels = tipos
)

real$scenario <- factor(
  real$scenario,
  levels = escenarios
)

info$scenario <- factor(
  info$scenario,
  levels = escenarios
)

nnls$scenario <- factor(
  nnls$scenario,
  levels = escenarios
)

stopifnot(
  !anyNA(real$celltype_major),
  !anyNA(real$scenario),
  !anyNA(info$scenario),
  !anyNA(nnls$scenario)
)

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    plot.subtitle = element_text(
      size = 11,
      colour = "#555555"
    ),
    plot.caption = element_text(
      size = 9,
      colour = "#666666",
      hjust = 0
    ),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(15, 20, 15, 15)
  )

dir.create(docs, recursive = TRUE)
dir.create(figs, recursive = TRUE)

guardar_figura <- function(p, nombre, ancho, alto) {

  ggsave(
    file.path(figs, paste0(nombre, ".png")),
    plot = p,
    width = ancho,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figs, paste0(nombre, ".pdf")),
    plot = p,
    width = ancho,
    height = alto,
    bg = "white"
  )

  cat("Figura guardada:", nombre, "\n")
}

# 5. Figura 01: composicion natural ------------------------

natural <- real[
  real$scenario == "natural",
  ,
  drop = FALSE
]

p1 <- ggplot(
  natural,
  aes(
    x = Patient,
    y = truth * 100,
    fill = celltype_major
  )
) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = colores) +
  scale_y_continuous(
    breaks = seq(0, 100, 20)
  ) +
  labs(
    title = "Composicion celular natural de TEST",
    subtitle = "Ocho donantes independientes de entrenamiento",
    x = "Donante",
    y = "Proporcion celular (%)",
    fill = "Tipo celular",
    caption = "GSE176078 | Todas las celulas disponibles por donante."
  ) +
  tema +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

guardar_figura(
  p1,
  "01_composicion_natural",
  12,
  7
)

# 6. Figura 02: proporciones por escenario ------------------

p2 <- ggplot(
  real,
  aes(
    x = scenario,
    y = truth * 100,
    fill = scenario
  )
) +
  geom_boxplot(
    width = 0.65,
    outlier.size = 0.9
  ) +
  facet_wrap(
    ~ celltype_major,
    ncol = 3,
    scales = "fixed"
  ) +
  scale_x_discrete(labels = etiquetas) +
  scale_fill_manual(
    values = c(
      "#929BA8",
      "#377EB8",
      "#1B9E77",
      "#D95F02"
    )
  ) +
  labs(
    title = "Distribucion de proporciones celulares reales",
    subtitle = "Comparacion descriptiva de los cuatro escenarios",
    x = NULL,
    y = "Proporcion celular (%)",
    caption = paste(
      "Natural: 8 mezclas;",
      "cada escenario simulado: 80.",
      "Las mezclas dentro de donante no son independientes."
    )
  ) +
  tema +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      size = 9
    ),
    strip.text = element_text(face = "bold")
  )

guardar_figura(
  p2,
  "02_proporciones_por_escenario",
  13,
  10
)

# 7. Figura 03: UMI en mezclas simuladas --------------------

sim <- info[
  info$scenario != "natural",
  ,
  drop = FALSE
]

stopifnot(
  nrow(sim) == 240L,
  all(sim$n_cells == 500L)
)

p3 <- ggplot(
  sim,
  aes(
    x = scenario,
    y = total_UMI / 1e6,
    fill = scenario
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  geom_jitter(

    size = 1.5,
    alpha = 0.35,
    position = position_jitter(

      height = 0,
      seed = 42
    )
  ) +
  scale_x_discrete(labels = etiquetas) +
  scale_fill_manual(
    values = c(
      "uniform" = "#377EB8",
      "balanced" = "#1B9E77",
      "variable" = "#D95F02"
    )
  ) +
  labs(
    title = "Variabilidad de bibliotecas pseudobulk",
    subtitle = "Todas las mezclas contienen exactamente 500 celulas",
    x = "Escenario",
    y = "UMI totales (millones)",
    caption = paste(
      "240 mezclas simuladas de ocho donantes.",
      "Comparacion descriptiva, sin pruebas de significacion."
    )
  ) +
  tema +
  theme(
    legend.position = "none"
  )

guardar_figura(
  p3,
  "03_distribucion_UMI",
  10,
  7
)

# 8. Figura 04: mapa de calor ------------------------------

orden <- info[
  order(
    info$scenario,
    info$Patient,
    info$mix_id
  ),
  ,
  drop = FALSE
]

real$mezcla_ordenada <- factor(
  real$mix_id,
  levels = orden$mix_id
)

p4 <- ggplot(
  real,
  aes(
    x = mezcla_ordenada,
    y = celltype_major,
    fill = truth * 100
  )
) +
  geom_tile() +
  facet_grid(
    ~ scenario,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(
      scenario = etiquetas
    )
  ) +
  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#08306B",
    limits = c(0, 100)
  ) +
  labs(
    title = "Composicion real de las 248 mezclas pseudobulk",
    subtitle = "Mezclas ordenadas por escenario y donante",
    x = "Mezclas TEST",
    y = NULL,
    fill = "Proporcion (%)",
    caption = paste(
      "Cada columna representa una mezcla.",
      "Cada fila representa un tipo celular."
    )
  ) +
  tema +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )

guardar_figura(
  p4,
  "04_heatmap_composiciones",
  16,
  7
)

# 9. Figura 05: cobertura NNLS -----------------------------

nnls$cobertura_genes <- (
  nnls$n_genes_detected / 450
) * 100

stopifnot(
  all(nnls$cobertura_genes >= 0),
  all(nnls$cobertura_genes <= 100)
)

p5 <- ggplot(
  nnls,
  aes(
    x = cobertura_genes
  )
) +
  geom_histogram(
    binwidth = 2,
    fill = "#377EB8",
    colour = "white",
    boundary = 0
  ) +
  geom_vline(
    xintercept = median(nnls$cobertura_genes),
    linetype = "dashed",
    colour = "#D95F02",
    linewidth = 1
  ) +
  labs(
    title = "Cobertura de marcadores NNLS en TEST",
    subtitle = paste0(
      "Mediana: ",
      round(median(nnls$cobertura_genes), 2),
      "% de los 450 genes"
    ),
    x = "Genes de referencia detectados (%)",
    y = "Numero de mezclas",
    caption = paste(
      "248 mezclas.",
      "La deteccion genica no demuestra precision predictiva."
    )
  ) +
  tema

guardar_figura(
  p5,
  "05_cobertura_marcadores_NNLS",
  10,
  6
)

# 10. Inventario de figuras --------------------------------

archivos <- list.files(
  figs,
  full.names = TRUE,
  pattern = "\\.(png|pdf)$"
)

stopifnot(
  length(archivos) == 10L,
  all(file.info(archivos)$size > 0)
)

write.csv(
  data.frame(
    archivo = archivos,
    bytes = file.info(archivos)$size,
    md5 = unname(tools::md5sum(archivos))
  ),
  file.path(docs, "01_inventario_figuras.csv"),
  row.names = FALSE
)

# 11. Resultados descriptivos ------------------------------

resumen <- data.frame(
  indicador = c(
    "donantes_TEST",
    "mezclas_totales",
    "mezclas_naturales",
    "mezclas_simuladas",
    "celulas_por_mezcla_simulada",
    "NNLS_mediana_genes_detectados",
    "NNLS_mediana_cobertura_genes_pct",
    "NNLS_mediana_fraccion_UMI_pct"
  ),
  valor = c(
    length(unique(info$Patient)),
    nrow(info),
    sum(info$scenario == "natural"),
    nrow(sim),
    unique(sim$n_cells),
    median(nnls$n_genes_detected),
    median(nnls$cobertura_genes),
    median(nnls$fraction_UMI_signature) * 100
  )
)

write.csv(
  resumen,
  file.path(docs, "02_resumen_descriptivo.csv"),
  row.names = FALSE
)

# 12. Conclusiones del objetivo C --------------------------

writeLines(
  c(
    "# Conclusiones del objetivo C",
    "",
    "Se construyeron 248 mezclas pseudobulk de ocho",
    "donantes TEST independientes del entrenamiento.",
    "Se conservaron conteos UMI crudos y se registraron",
    "las proporciones celulares conocidas y numeros",
    "de celulas por mezcla.",
    "",
    "Las estrategias de muestreo permitieron generar",
    "composiciones heterogeneas, incluyendo poblaciones",
    "ausentes y diferencias de abundancia celular.",
    "",
    paste0(
      "Las mezclas simuladas contienen ",
      unique(sim$n_cells),
      " celulas cada una."
    ),
    "",
    "Se observaron diferencias en las bibliotecas UMI",
    "entre mezclas con igual numero de celulas.",
    "Estas diferencias son compatibles con variaciones",
    "de composicion y tamanos de biblioteca celular,",
    "sin establecer causalidad exclusiva por tipo celular.",
    "",
    paste0(
      "NNLS presento una mediana de ",
      median(nnls$n_genes_detected),
      " genes detectados de 450."
    ),
    "",
    paste0(
      "La mediana de cobertura de marcadores fue ",
      round(median(nnls$cobertura_genes), 2),
      "%."
    ),
    "",
    "NNLS y MuSiC procesaron las 248 mezclas",
    "sin predicciones faltantes y con proporciones",
    "no negativas de suma unitaria.",
    "",
    "NNLS presento menor tiempo de ejecucion",
    "que MuSiC en la implementacion utilizada.",
    "Esta observacion no constituye un benchmark",
    "computacional estandarizado.",
    "",
    "Se conservaron las referencias congeladas",
    "y las mezclas originales sin modificaciones.",
    "",
    "En conclusion, se demuestra la factibilidad",
    "tecnica del procedimiento pseudobulk y de",
    "la aplicacion de ambos metodos de deconvolucion.",
    "",
    "La precision predictiva, MAE, RMSE, sesgo",
    "y generalizacion a donantes independientes",
    "se evaluaran cuantitativamente en D.",
    "",
    "La unidad biologica independiente es el donante.",
    "Las 248 mezclas no son 248 replicas independientes.",
    "",
    "Los resultados no demuestran todavia validez",
    "en muestras bulk reales de TCGA-BRCA."
  ),
  file.path(docs, "03_conclusiones_objetivo_C.md")
)

writeLines(
  c(
    "# Metodologia de figuras",
    "",
    "Figuras descriptivas generadas con ggplot2",
    "a partir de las tablas existentes de C02 y C04.",
    "",
    "No se modifican mezclas ni referencias.",
    "No se recalculan predicciones.",
    "No se realizan pruebas de hipotesis.",
    "No se calculan metricas predictivas.",
    "",
    "Las figuras son una decision de presentacion",
    "del proyecto y no un protocolo bibliografico.",
    "",
    "La figura UMI excluye las mezclas naturales",
    "para comparar mezclas de igual numero de celulas.",
    "",
    "Se exportan cinco figuras en PNG 300 dpi y PDF."
  ),
  file.path(docs, "04_metodologia_figuras.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "05_sessionInfo.txt")
)

# 13. Validacion final -------------------------------------

verificar(manifiesto)
verificar(consolidado)

cat("\n=== RESUMEN C06b ===\n")

print(resumen, row.names = FALSE)

cat("\nFiguras PNG:", sum(grepl("\\.png$", archivos)), "\n")
cat("Figuras PDF:", sum(grepl("\\.pdf$", archivos)), "\n")
cat("Conclusiones guardadas: SI\n")
cat("Referencias y resultados intactos: SI\n")

writeLines(
  "OK",
  file.path(docs, "C06b_OK.txt")
)

cat("\n[C06b] COMPLETADO\n")
