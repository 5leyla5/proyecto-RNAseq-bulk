# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/04b - Mejora de figuras cientificas
# No modifica los resultados de B04
# ============================================================

inicio <- Sys.time()

library(ggplot2)

cat("\n[B04b] Mejorando figuras cientificas\n")

set.seed(42)

# 1. Rutas --------------------------------------------------

entrada <- "docs/B_Referencia_Celular/04_perfiles_donante_tipo"

salida <- "figures/B_Referencia_Celular/04b_figuras_finales"

docs <- "docs/B_Referencia_Celular/04b_figuras_finales"

stopifnot(
  file.exists(file.path(entrada, "B04_OK.txt")),
  file.exists(file.path(entrada, "02_inventario_perfiles.csv")),
  file.exists(file.path(entrada, "03_resumen_por_tipo.csv")),
  file.exists(file.path(entrada, "04_sensibilidad_cobertura.csv"))
)

# 2. Leer resultados existentes ----------------------------

perfiles <- read.csv(
  file.path(entrada, "02_inventario_perfiles.csv")
)

resumen <- read.csv(
  file.path(entrada, "03_resumen_por_tipo.csv")
)

sensibilidad <- read.csv(
  file.path(entrada, "04_sensibilidad_cobertura.csv")
)

stopifnot(
  nrow(perfiles) == 133L,
  length(unique(perfiles$Patient)) == 18L,
  length(unique(perfiles$celltype_major)) == 9L,
  sum(perfiles$n_cells) == 56093L,
  sum(perfiles$total_UMI) == 412051903,
  nrow(resumen) == 9L,
  nrow(sensibilidad) == 36L,
  all(perfiles$mean_UMI_per_cell > 0)
)

dir.create(salida, recursive = TRUE, showWarnings = FALSE)
dir.create(docs, recursive = TRUE, showWarnings = FALSE)

# 3. Formato numerico chileno -------------------------------

formato_cl <- function(x) {
  format(
    x,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

# 4. Paleta celular -----------------------------------------

colores_celulares <- c(
  "B-cells" = "#F87370",
  "CAFs" = "#D29400",
  "Cancer Epithelial" = "#94AF00",
  "Endothelial" = "#00B638",
  "Myeloid" = "#00BFA0",
  "Normal Epithelial" = "#00B7D6",
  "Plasmablasts" = "#6398EF",
  "PVL" = "#CC70ED",
  "T-cells" = "#EB58B5"
)

# 5. Tema cientifico uniforme -------------------------------

tema_bio <- theme_minimal(
  base_size = 12,
  base_family = "sans"
) +
  theme(
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),

    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),

    plot.title = element_text(
      size = 17,
      face = "bold",
      colour = "#172B3A",
      margin = margin(b = 7)
    ),

    plot.subtitle = element_text(
      size = 11,
      colour = "#526575",
      margin = margin(b = 12)
    ),

    plot.title.position = "plot",

    plot.caption = element_text(
      size = 9,
      colour = "#526575",
      hjust = 0,
      lineheight = 1.15,
      margin = margin(t = 12)
    ),

    plot.caption.position = "plot",

    axis.title = element_text(
      size = 12,
      colour = "#263746"
    ),

    axis.title.x = element_text(
      margin = margin(t = 12)
    ),

    axis.text = element_text(
      size = 11,
      colour = "#263746"
    ),

    axis.text.y = element_text(
      margin = margin(r = 9)
    ),

    panel.grid.minor = element_blank(),

    panel.grid.major.y = element_blank(),

    panel.grid.major.x = element_line(
      colour = "#E3E8ED",
      linewidth = 0.35
    ),

    legend.position = "top",

    legend.direction = "horizontal",

    legend.justification = "left",

    legend.title = element_text(
      size = 10,
      face = "bold"
    ),

    legend.text = element_text(size = 10),

    legend.box.margin = margin(b = 8),

    plot.margin = margin(
      t = 20,
      r = 30,
      b = 20,
      l = 20
    )
  )

# 6. Figura 01 - Variabilidad entre donantes ----------------

medianas <- tapply(
  perfiles$mean_UMI_per_cell,
  perfiles$celltype_major,
  median
)

orden_1 <- names(sort(medianas))

perfiles$tipo_ordenado <- factor(
  perfiles$celltype_major,
  levels = orden_1
)

n_perfiles <- table(perfiles$celltype_major)

etiquetas <- setNames(
  paste0(
    names(n_perfiles),
    " (n = ",
    as.integer(n_perfiles),
    ")"
  ),
  names(n_perfiles)
)

p1 <- ggplot(
  perfiles,
  aes(
    x = mean_UMI_per_cell,
    y = tipo_ordenado,
    fill = celltype_major
  )
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.55,
    colour = "#34495E",
    linewidth = 0.45,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0,
    height = 0.12,
    size = 1.8,
    alpha = 0.72,
    colour = "#263746",
    seed = 42
  ) +
  scale_fill_manual(
    values = colores_celulares,
    guide = "none"
  ) +
  scale_y_discrete(
    labels = etiquetas
  ) +
  scale_x_log10(
    breaks = c(
      500, 1000, 2000, 5000,
      10000, 20000, 50000
    ),
    labels = formato_cl,
    expand = expansion(mult = c(0.04, 0.08))
  ) +
  labs(
    title = "Variabilidad transcriptomica entre donantes",
    subtitle = paste(
      "GSE176078 | TRAIN:",
      "18 donantes y 133 perfiles"
    ),
    x = "UMI promedio por celula (escala logaritmica)",
    y = NULL,
    caption = paste0(
      "Cada punto representa un perfil donante-tipo celular.\n",
      "Las cajas muestran la mediana y el rango intercuartil. ",
      "n = donantes con el tipo celular observado."
    )
  ) +
  tema_bio

# 7. Figura 02 - Cobertura por umbral -----------------------

orden_2 <- rev(sort(unique(
  sensibilidad$celltype_major
)))

sensibilidad$tipo_ordenado <- factor(
  sensibilidad$celltype_major,
  levels = orden_2
)

sensibilidad$umbral_factor <- factor(
  sensibilidad$umbral,
  levels = c(1, 25, 50, 100),
  labels = c(
    "1 o mas",
    "25 o mas",
    "50 o mas",
    "100 o mas"
  )
)

colores_umbral <- c(
  "1 o mas" = "#BDD7E7",
  "25 o mas" = "#6BAED6",
  "50 o mas" = "#3182BD",
  "100 o mas" = "#08519C"
)

p2 <- ggplot(
  sensibilidad,
  aes(
    x = n_donantes,
    y = tipo_ordenado,
    fill = umbral_factor
  )
) +
  geom_col(
    position = position_dodge(width = 0.85),
    width = 0.76
  ) +
  geom_text(
    aes(label = n_donantes),
    position = position_dodge(width = 0.85),
    hjust = -0.25,
    size = 3,
    colour = "#263746"
  ) +
  scale_fill_manual(
    values = colores_umbral,
    name = "Minimo de celulas por perfil"
  ) +
  scale_x_continuous(
    breaks = seq(0, 18, by = 3),
    limits = c(0, 20),
    expand = expansion(mult = c(0, 0.01))
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      title.position = "top"
    )
  ) +
  labs(
    title = "Cobertura de perfiles por tipo celular",
    subtitle = paste(
      "GSE176078 | TRAIN:",
      "18 donantes disponibles"
    ),
    x = "Numero de donantes",
    y = NULL,
    caption = paste0(
      "Los umbrales describen la disponibilidad celular. ",
      "No corresponden a exclusiones aplicadas.\n",
      "Cada donante puede contribuir a varios tipos celulares."
    )
  ) +
  tema_bio

# 8. Figura 03 - Comparacion de ponderaciones ---------------

ponderaciones <- rbind(
  data.frame(
    celltype_major = resumen$celltype_major,
    umi_promedio = resumen$mean_UMI_cell_weighted,
    metodo = "Ponderado por celulas"
  ),

  data.frame(
    celltype_major = resumen$celltype_major,
    umi_promedio = resumen$mean_UMI_donor_weighted,
    metodo = "Igual peso por donante"
  )
)

orden_3 <- resumen$celltype_major[
  order(resumen$mean_UMI_cell_weighted)
]

ponderaciones$tipo_ordenado <- factor(
  ponderaciones$celltype_major,
  levels = orden_3
)

ponderaciones$metodo <- factor(
  ponderaciones$metodo,
  levels = c(
    "Ponderado por celulas",
    "Igual peso por donante"
  )
)

colores_ponderacion <- c(
  "Ponderado por celulas" = "#3182BD",
  "Igual peso por donante" = "#E6AB02"
)

p3 <- ggplot(
  ponderaciones,
  aes(
    x = umi_promedio,
    y = tipo_ordenado,
    fill = metodo
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.68
  ) +
  geom_text(
    aes(label = formato_cl(round(umi_promedio))),
    position = position_dodge(width = 0.8),
    hjust = -0.12,
    size = 3.1,
    colour = "#263746"
  ) +
  scale_fill_manual(
    values = colores_ponderacion,
    name = NULL
  ) +
  scale_x_continuous(
    labels = formato_cl,
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    title = "Efecto de la ponderacion entre donantes",
    subtitle = paste(
      "GSE176078 | TRAIN:",
      "56.093 celulas y 18 donantes"
    ),
    x = "UMI promedio por celula",
    y = NULL,
    caption = paste0(
      "Ponderacion por celulas: UMI totales / numero de celulas.\n",
      "Ponderacion por donante: media de los perfiles donante-tipo."
    )
  ) +
  tema_bio

# 9. Exportar figuras ---------------------------------------

graficos <- list(
  "01_umi_por_donante_tipo" = p1,
  "02_cobertura_por_umbral" = p2,
  "03_ponderacion_donante_vs_celula" = p3
)

alturas <- c(7, 8, 7.5)

for (i in seq_along(graficos)) {

  nombre <- names(graficos)[i]

  ggsave(
    filename = file.path(
      salida,
      paste0(nombre, ".png")
    ),
    plot = graficos[[i]],
    width = 11,
    height = alturas[i],
    units = "in",
    dpi = 300,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      salida,
      paste0(nombre, ".pdf")
    ),
    plot = graficos[[i]],
    width = 11,
    height = alturas[i],
    units = "in",
    device = "pdf",
    bg = "white"
  )

  cat("Figura exportada:", nombre, "\n")
}

# 10. Registrar metodologia ---------------------------------

writeLines(
  c(
    "# B/04b - Figuras cientificas finales",
    "",
    "Se reutilizan exclusivamente los CSV de B04.",
    "No se vuelve a procesar la matriz de expresion.",
    "No se modifican perfiles ni resultados.",
    "",
    "Graficos horizontales, leyendas superiores,",
    "tipografia uniforme y fondo blanco.",
    "",
    "Exportacion PNG a 300 dpi y PDF vectorial.",
    "Semilla para jitter: 42.",
    "",
    "Los boxplots mantienen escala logaritmica.",
    "Las figuras originales B04 se conservan.",
    "",
    "Los umbrales de cobertura son descriptivos.",
    "El tamano de biblioteca UMI no constituye",
    "una medicion absoluta del contenido de ARN."
  ),
  file.path(docs, "01_metodologia_figuras.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "02_sessionInfo.txt")
)

# 11. Validar archivos --------------------------------------

archivos <- unlist(
  lapply(
    names(graficos),
    function(n) {
      file.path(
        salida,
        paste0(n, c(".png", ".pdf"))
      )
    }
  )
)

stopifnot(
  length(archivos) == 6L,
  all(file.exists(archivos)),
  all(file.info(archivos)$size > 0)
)

inventario <- data.frame(
  archivo = archivos,
  bytes = file.info(archivos)$size,
  md5 = unname(tools::md5sum(archivos))
)

write.csv(
  inventario,
  file.path(docs, "03_inventario_figuras.csv"),
  row.names = FALSE
)

print(inventario, row.names = FALSE)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "B04b_OK.txt")
)

cat("\n[B04b] COMPLETADO\n")
cat("Figuras:", salida, "\n")
cat("Documentacion:", docs, "\n")
