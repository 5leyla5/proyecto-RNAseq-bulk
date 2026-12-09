# R07a: integracion de resultados y figuras.
# No reentrena ni ejecuta deconvolucion.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(
  library(ggplot2)
)

stopifnot(file.exists("README.md"))

gse <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

d <- "docs/D_Evaluacion_Independiente"

e <- "docs/E_Analisis_Bulk"

out <- "docs/R_Rescate_TCGA/05_integracion_final"

fig <- file.path(out, "figuras")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

# 1. Fuentes de resultados

fuentes <- c(

  GSE_NNLS = file.path(
    gse, "76_proporciones_NNLS.csv"
  ),

  GSE_MuSiC = file.path(
    gse, "80_proporciones_MuSiC.csv"
  ),

  GSE_largo = file.path(
    gse, "81_predicciones_consolidadas.csv"
  ),

  GSE_resumen = file.path(
    gse, "82_resumen_proporciones.csv"
  ),

  GSE_comparacion = file.path(
    gse, "83_comparacion_metodos.csv"
  ),

  GSE_distancias = file.path(
    gse, "84_diferencias_por_muestra.csv"
  ),

  GSE_QC_NNLS = file.path(
    gse, "77_QC_NNLS.csv"
  ),

  GSE_cobertura = file.path(
    gse, "62_cobertura_definitiva.csv"
  ),

  TEST_metricas = file.path(
    d, "03_metricas_globales/01_metricas_globales.csv"
  ),

  TEST_contraste = file.path(
    d, "06_bootstrap_donantes/03_resultado_contraste_primario.csv"
  ),

  TCGA_resumen = file.path(
    e, "15_piloto/02_deconvolucion/01_resumen_proporciones.csv"
  ),

  TCGA_distancias = file.path(
    e, "15_piloto/02_deconvolucion/03_distancia_composicional.csv"
  ),

  TCGA_modelos = file.path(
    e, "15_piloto/02_deconvolucion/04_auditoria_modelos.csv"
  ),

  TCGA_ajuste_MuSiC = file.path(
    e, "15_piloto/03_auditoria/01_ajuste_MuSiC.csv"
  ),

  TCGA_pureza = file.path(
    e, "16a_ABSOLUTE/03_correlaciones.csv"
  ),

  TCGA_TILs = file.path(
    e, "16b_TILs/04_correlaciones.csv"
  ),

  TCGA_PAM50 = file.path(
    e, "17_PAM50/04_pruebas_exploratorias.csv"
  ),

  TCGA_contraste_externo = file.path(
    e, "18b_integracion/02_contraste_externo.csv"
  ),

  TCGA_armonizacion = file.path(
    e, "13_armonizacion_genica/04_resumen_armonizacion.csv"
  ),

  TCGA_cobertura_NNLS = file.path(
    e, "14_cobertura_marcadores/03_cobertura_por_tipo.csv"
  ),

  GSE_MuSiC_RDS = paste0(
    "data/processed/GSE255359/",
    "R06_deconvolucion/",
    "02_resultados_completos_MuSiC.rds"
  ),

  NNLS_original = paste0(
    "scripts/C_Pseudobulk_Deconvolucion/",
    "04_aplicar_NNLS.R"
  ),

  TEST_conclusiones = file.path(
    d, "07_figuras_conclusiones/04_conclusiones_objetivo_D.md"
  )
)

faltantes <- fuentes[!file.exists(fuentes)]

if (length(faltantes)) {
  print(faltantes)
  stop("Faltan fuentes requeridas.")
}

md5_before <- tools::md5sum(fuentes)

# Verificar integridad de R06.

integridad <- read.csv(
  file.path(gse, "85_integridad_R06.csv"),
  colClasses = "character"
)

stopifnot(
  all(file.exists(integridad$path)),
  identical(
    unname(tools::md5sum(integridad$path)),
    integridad$md5
  )
)

cat("[R07a] Integridad R06: OK\n")

# 2. Cargar predicciones GSE255359

leer <- function(path) {
  read.csv(path, check.names = FALSE)
}

music <- leer(fuentes[["GSE_MuSiC"]])
nnls <- leer(fuentes[["GSE_NNLS"]])
largo <- leer(fuentes[["GSE_largo"]])
resumen <- leer(fuentes[["GSE_resumen"]])
comp <- leer(fuentes[["GSE_comparacion"]])
dist <- leer(fuentes[["GSE_distancias"]])
qc <- leer(fuentes[["GSE_QC_NNLS"]])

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

stopifnot(
  nrow(music) == 76L,
  nrow(nnls) == 76L,
  nrow(largo) == 1368L,
  !anyDuplicated(music$GSM),
  !anyDuplicated(nnls$GSM),
  setequal(music$GSM, nnls$GSM),
  setequal(names(music)[-1], tipos),
  setequal(names(nnls)[-1], tipos)
)

nnls <- nnls[
  match(music$GSM, nnls$GSM),
]

stopifnot(
  identical(music$GSM, nnls$GSM)
)

P_music <- as.matrix(music[, tipos])
P_nnls <- as.matrix(nnls[, tipos])

stopifnot(
  all(is.finite(P_music)),
  all(is.finite(P_nnls)),
  all(P_music >= 0),
  all(P_nnls >= 0),
  all(abs(rowSums(P_music) - 1) < 1e-6),
  all(abs(rowSums(P_nnls) - 1) < 1e-6)
)

largo$tipo_celular <- factor(
  largo$tipo_celular,
  levels = tipos
)

resumen$tipo_celular <- factor(
  resumen$tipo_celular,
  levels = tipos
)

largo$metodo <- factor(
  largo$metodo,
  levels = c("MuSiC", "NNLS")
)

resumen$metodo <- factor(
  resumen$metodo,
  levels = c("MuSiC", "NNLS")
)

colores <- c(
  MuSiC = "#7864B3",
  NNLS = "#419B83"
)

tema <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )

inventario <- list()

guardar <- function(p, nombre, ancho, alto) {

  png <- file.path(
    fig, paste0(nombre, ".png")
  )

  pdf <- file.path(
    fig, paste0(nombre, ".pdf")
  )

  ggsave(
    png,
    plot = p,
    width = ancho,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    pdf,
    plot = p,
    width = ancho,
    height = alto,
    device = grDevices::pdf,
    bg = "white"
  )

  inventario[[nombre]] <<- data.frame(
    figura = nombre,
    formato = c("PNG", "PDF"),
    path = c(png, pdf)
  )
}

# 3. Figura 01: composicion media

p1 <- ggplot(
  resumen,
  aes(
    tipo_celular,
    media * 100,
    fill = metodo
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  coord_flip() +
  scale_fill_manual(values = colores) +
  labs(
    title = "Composicion celular media estimada",
    subtitle = "GSE255359 | 76 muestras BASE",
    x = NULL,
    y = "Proporcion estimada (%)",
    fill = "Metodo"
  ) +
  tema

guardar(
  p1, "R07_F01_composicion_media", 9, 6
)

# 4. Figura 02: distribuciones

p2 <- ggplot(
  largo,
  aes(
    metodo,
    proporcion * 100,
    fill = metodo
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.alpha = 0.5
  ) +
  facet_wrap(
    ~tipo_celular,
    ncol = 3
  ) +
  scale_fill_manual(values = colores) +
  labs(
    title = "Distribucion de proporciones celulares",
    subtitle = "GSE255359 | 76 muestras BASE",
    x = NULL,
    y = "Proporcion estimada (%)"
  ) +
  tema +
  theme(legend.position = "none")

guardar(
  p2, "R07_F02_distribuciones", 10, 8
)

# 5. Figura 03: estimaciones nulas

p3 <- ggplot(
  resumen,
  aes(
    tipo_celular,
    porcentaje_ceros,
    fill = metodo
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  coord_flip() +
  scale_fill_manual(values = colores) +
  scale_y_continuous(
    limits = c(0, 100)
  ) +
  labs(
    title = "Frecuencia de estimaciones iguales a cero",
    subtitle = "Un cero estimado no demuestra ausencia biologica",
    x = NULL,
    y = "Muestras (%)",
    fill = "Metodo"
  ) +
  tema

guardar(
  p3, "R07_F03_estimaciones_cero", 9, 6
)

# 6. Figura 04: concordancia

pares <- do.call(
  rbind,
  lapply(tipos, function(t) {

    data.frame(
      GSM = music$GSM,
      tipo_celular = t,
      MuSiC = music[[t]] * 100,
      NNLS = nnls[[t]] * 100
    )
  })
)

pares$tipo_celular <- factor(
  pares$tipo_celular,
  levels = tipos
)

p4 <- ggplot(
  pares,
  aes(NNLS, MuSiC)
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    colour = "grey45"
  ) +
  geom_point(
    colour = "#7864B3",
    alpha = 0.65,
    size = 1.6
  ) +
  facet_wrap(
    ~tipo_celular,
    ncol = 3
  ) +
  coord_fixed(
    xlim = c(0, 100),
    ylim = c(0, 100)
  ) +
  labs(
    title = "Concordancia entre MuSiC y NNLS",
    subtitle = "Linea discontinua: identidad entre metodos",
    x = "NNLS (%)",
    y = "MuSiC (%)"
  ) +
  tema

guardar(
  p4, "R07_F04_concordancia", 10, 9
)

# 7. Figura 05: distancia composicional

mediana_tv <- median(
  dist$distancia_variacion_total
)

p5 <- ggplot(
  dist,
  aes(distancia_variacion_total)
) +
  geom_histogram(
    binwidth = 0.05,
    boundary = 0,
    fill = "#7864B3",
    colour = "white"
  ) +
  geom_vline(
    xintercept = mediana_tv,
    linetype = 2,
    colour = "#B45309",
    linewidth = 1
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.1)
  ) +
  labs(
    title = "Diferencia composicional entre metodos",
    subtitle = paste(
      "Mediana:",
      round(mediana_tv, 3)
    ),
    x = "Distancia de variacion total",
    y = "Numero de muestras"
  ) +
  tema

guardar(
  p5, "R07_F05_distancia_composicional", 8, 5
)

# 8. Figura adicional: correlacion Spearman

comp$tipo_celular <- factor(
  comp$tipo_celular,
  levels = tipos
)

p6 <- ggplot(
  comp,
  aes(
    tipo_celular,
    Spearman
  )
) +
  geom_col(
    fill = "#7864B3",
    width = 0.65
  ) +
  coord_flip() +
  scale_y_continuous(
    limits = c(-1, 1)
  ) +
  labs(
    title = "Correlacion de Spearman entre metodos",
    subtitle = "Correlacion no equivale a acuerdo absoluto",
    x = NULL,
    y = "Rho de Spearman"
  ) +
  tema

guardar(
  p6, "R07_F05b_correlaciones", 9, 6
)

# 9. Diagnostico interno MuSiC

resultado_music <- readRDS(
  fuentes[["GSE_MuSiC_RDS"]]
)

stopifnot(
  "r.squared.full" %in%
    names(resultado_music)
)

writeLines(
  capture.output({
    str(resultado_music$r.squared.full)
    print(summary(resultado_music$r.squared.full))
  }),
  file.path(out, "01_diagnostico_ajuste_MuSiC.txt")
)

# 10. Sintesis descriptiva GSE255359

sintesis <- data.frame(
  indicador = c(
    "muestras",
    "tipos_celulares",
    "mediana_distancia_TV",
    "media_distancia_TV",
    "mediana_residuo_relativo_NNLS",
    "estimaciones_cero_MuSiC",
    "estimaciones_cero_NNLS",
    "media_endotelial_MuSiC",
    "media_endotelial_NNLS",
    "media_CAFs_MuSiC",
    "media_CAFs_NNLS"
  ),
  valor = c(
    nrow(music),
    length(tipos),
    mediana_tv,
    mean(dist$distancia_variacion_total),
    median(qc$residuo_relativo_L2),
    mean(P_music == 0),
    mean(P_nnls == 0),
    mean(music$Endothelial),
    mean(nnls$Endothelial),
    mean(music$CAFs),
    mean(nnls$CAFs)
  )
)

write.csv(
  sintesis,
  file.path(out, "02_sintesis_GSE255359.csv"),
  row.names = FALSE
)

# 11. Recuperar resultados anteriores
# Sin cambiar ni reinterpretar sus unidades.

seleccion <- c(
  "TEST_metricas",
  "TEST_contraste",
  "TCGA_resumen",
  "TCGA_distancias",
  "TCGA_modelos",
  "TCGA_ajuste_MuSiC",
  "TCGA_pureza",
  "TCGA_TILs",
  "TCGA_PAM50",
  "TCGA_contraste_externo",
  "TCGA_armonizacion",
  "TCGA_cobertura_NNLS"
)

evidencias <- capture.output({

  for (nm in seleccion) {

    tabla <- leer(fuentes[[nm]])

    cat("\n====================================\n")
    cat(nm, "\n")
    cat(fuentes[[nm]], "\n")
    cat("====================================\n")

    cat("Dimensiones:\n")
    print(dim(tabla))

    cat("Columnas:\n")
    print(names(tabla))

    cat("Resultados:\n")

    print(
      head(tabla, 30),
      row.names = FALSE
    )
  }

  cat("\n=== CONCLUSIONES ORIGINALES TEST ===\n")

  cat(
    readLines(
      fuentes[["TEST_conclusiones"]],
      warn = FALSE
    ),
    sep = "\n"
  )
})

writeLines(
  evidencias,
  file.path(out, "03_evidencias_TEST_TCGA.txt")
)

# 12. Recuperar implementacion NNLS original

codigo_nnls <- readLines(
  fuentes[["NNLS_original"]],
  warn = FALSE
)

writeLines(
  codigo_nnls,
  file.path(out, "04_implementacion_NNLS_original.txt")
)

# 13. Inventario e integridad

inv <- do.call(
  rbind,
  inventario
)

rownames(inv) <- NULL

stopifnot(
  nrow(inv) == 12L,
  all(file.exists(inv$path))
)

inv$bytes <- file.info(inv$path)$size

inv$md5 <- unname(
  tools::md5sum(inv$path)
)

write.csv(
  inv,
  file.path(out, "05_inventario_figuras.csv"),
  row.names = FALSE
)

stopifnot(
  identical(
    md5_before,
    tools::md5sum(fuentes)
  )
)

write.csv(
  data.frame(
    fuente = names(fuentes),
    path = unname(fuentes),
    md5 = unname(md5_before)
  ),
  file.path(out, "06_integridad_fuentes.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R07a: integracion descriptiva",
    "",
    "No se modifican predicciones ni referencias.",
    "GSE255359: 76 muestras BASE.",
    "TCGA: distinguir piloto de cohorte disponible.",
    "Los resultados TEST conservan sus unidades.",
    "La concordancia no demuestra exactitud.",
    "La distancia TV mide diferencia entre composiciones.",
    "El residuo NNLS no es un error de proporcion.",
    "Las comparaciones entre datasets requieren verificar",
    "unidades, escenarios y procedimientos equivalentes.",
    "Se conserva el metodo principal definido en TRAIN."
  ),
  file.path(out, "07_metodologia_R07a.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "08_sessionInfo.txt")
)

# 14. Salida

cat("\n=== SINTESIS GSE255359 ===\n")
print(sintesis, row.names = FALSE)

cat("\n=== AJUSTE MUSIC ===\n")

cat(
  readLines(
    file.path(
      out,
      "01_diagnostico_ajuste_MuSiC.txt"
    )
  ),
  sep = "\n"
)

cat("\n=== FIGURAS GENERADAS ===\n")

print(
  inv[, c("figura", "formato", "bytes")],
  row.names = FALSE
)

cat("\n=== EVIDENCIAS TEST Y TCGA ===\n")
cat(evidencias, sep = "\n")

cat("\nIntegridad MD5: OK\n")
cat("\n[R07a] COMPLETADO\n")