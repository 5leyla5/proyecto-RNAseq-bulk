# R07b - Comparacion definitiva e integracion.
# No modifica referencias ni predicciones.
# No selecciona modelos retrospectivamente.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(ggplot2))

stopifnot(file.exists("README.md"))

gse <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"
d <- "docs/D_Evaluacion_Independiente"
e <- "docs/E_Analisis_Bulk"

out <- "docs/R_Rescate_TCGA/05_integracion_final"

fig <- file.path(out, "figuras")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)

# 1. Fuentes

fuentes <- c(
  TEST = file.path(
    d, "03_metricas_globales/01_metricas_globales.csv"
  ),
  bootstrap = file.path(
    d, "06_bootstrap_donantes/03_resultado_contraste_primario.csv"
  ),
  TCGA_resumen = file.path(
    e, "15_piloto/02_deconvolucion/01_resumen_proporciones.csv"
  ),
  TCGA_modelos = file.path(
    e, "15_piloto/02_deconvolucion/04_auditoria_modelos.csv"
  ),
  TCGA_armonizacion = file.path(
    e, "13_armonizacion_genica/04_resumen_armonizacion.csv"
  ),
  TCGA_ajuste = file.path(
    e, "15_piloto/03_auditoria/01_ajuste_MuSiC.csv"
  ),
  TCGA_clinica = file.path(
    e, "18b_integracion/02_contraste_externo.csv"
  ),
  TCGA_PAM50 = file.path(
    e, "17_PAM50/04_pruebas_exploratorias.csv"
  ),
  GSE_resumen = file.path(
    gse, "82_resumen_proporciones.csv"
  ),
  GSE_cobertura = file.path(
    gse, "62_cobertura_definitiva.csv"
  ),
  GSE_comparacion = file.path(
    gse, "83_comparacion_metodos.csv"
  ),
  GSE_distancia = file.path(
    gse, "84_diferencias_por_muestra.csv"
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
  NNLS_GSE = paste0(
    "scripts/R_Rescate_TCGA/",
    "R06_deconvolucion_GSE255359.R"
  )
)

stopifnot(all(file.exists(fuentes)))

md5_before <- tools::md5sum(fuentes)

leer <- function(nm) {
  read.csv(
    fuentes[[nm]],
    check.names = FALSE
  )
}

# 2. Verificar integridad de R07a

integridad <- read.csv(
  file.path(out, "06_integridad_fuentes.csv"),
  colClasses = "character"
)

stopifnot(
  all(file.exists(integridad$path)),
  identical(
    unname(tools::md5sum(integridad$path)),
    integridad$md5
  )
)

cat("[R07b] Integridad R07a: OK\n")

# 3. Cargar resultados

test <- leer("TEST")
boot <- leer("bootstrap")

tcga <- leer("TCGA_resumen")
modelos <- leer("TCGA_modelos")
armon <- leer("TCGA_armonizacion")
ajuste_tcga <- leer("TCGA_ajuste")
clinica <- leer("TCGA_clinica")
pam50 <- leer("TCGA_PAM50")

geo <- leer("GSE_resumen")
cob_geo <- leer("GSE_cobertura")
dist_geo <- leer("GSE_distancia")

music_geo <- readRDS(
  fuentes[["GSE_MuSiC_RDS"]]
)

tipos <- c(
  "B-cells", "CAFs", "Cancer Epithelial",
  "Endothelial", "Myeloid",
  "Normal Epithelial", "Plasmablasts",
  "PVL", "T-cells"
)

stopifnot(
  nrow(boot) == 1L,
  boot$n_donantes == 8L,
  boot$n_bootstrap == 10000L,
  nrow(tcga) == 36L,
  nrow(geo) == 18L,
  nrow(dist_geo) == 76L
)

# 4. Preparacion de figuras

tema <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )

col_dataset <- c(
  "TCGA-BRCA" = "#83A5C4",
  "GSE255359" = "#7864B3"
)

col_metodo <- c(
  "MuSiC" = "#7864B3",
  "Basal" = "#94A3B8",
  "NNLS" = "#419B83"
)

inventario <- list()

guardar <- function(p, nombre, ancho, alto) {

  paths <- file.path(
    fig,
    paste0(nombre, c(".png", ".pdf"))
  )

  ggsave(
    paths[1],
    plot = p,
    width = ancho,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    paths[2],
    plot = p,
    width = ancho,
    height = alto,
    device = grDevices::pdf,
    bg = "white"
  )

  inventario[[nombre]] <<- data.frame(
    figura = nombre,
    formato = c("PNG", "PDF"),
    path = paths
  )
}

# 5. Comparacion composicion celular
# Solo escenarios con conteos.
# Firmas NNLS restringidas a genes
# disponibles en cada dataset.

tc <- tcga[
  tcga$model %in%
    c("MuSiC_counts", "NNLS425_counts"),
]

n_music <- modelos$n[
  modelos$model == "MuSiC_counts"
]

n_nnls <- modelos$n[
  modelos$model == "NNLS425_counts"
]

stopifnot(
  identical(as.integer(n_music), 50L),
  identical(as.integer(n_nnls), 50L),
  nrow(tc) == 18L
)

tab_tcga <- data.frame(
  dataset = "TCGA-BRCA",
  metodo = ifelse(
    tc$model == "MuSiC_counts",
    "MuSiC", "NNLS"
  ),
  tipo_celular = tc$celltype_major,
  n = 50L,
  media = tc$mean,
  mediana = tc$median,
  minimo = tc$min,
  maximo = tc$max,
  n_ceros = tc$zero
)

tab_geo <- data.frame(
  dataset = "GSE255359",
  metodo = geo$metodo,
  tipo_celular = geo$tipo_celular,
  n = 76L,
  media = geo$media,
  mediana = geo$mediana,
  minimo = geo$minimo,
  maximo = geo$maximo,
  n_ceros = geo$n_ceros
)

composicion <- rbind(
  tab_tcga, tab_geo
)

composicion$porcentaje_ceros <-
  100 * composicion$n_ceros /
  composicion$n

composicion$tipo_celular <- factor(
  composicion$tipo_celular,
  levels = tipos
)

stopifnot(
  nrow(composicion) == 36L,
  !anyNA(composicion$tipo_celular)
)

sumas <- aggregate(
  media ~ dataset + metodo,
  composicion,
  sum
)

stopifnot(
  all(abs(sumas$media - 1) < 1e-6)
)

write.csv(
  composicion,
  file.path(out, "09_composicion_comparativa.csv"),
  row.names = FALSE
)

p6 <- ggplot(
  composicion,
  aes(
    tipo_celular,
    media * 100,
    fill = dataset
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  coord_flip() +
  facet_wrap(~metodo, nrow = 1) +
  scale_fill_manual(values = col_dataset) +
  labs(
    title = "Composicion celular entre datasets",
    subtitle = paste(
      "TCGA-BRCA: 50 muestras.",
      "GSE255359: 76 muestras BASE.",
      "Escenarios con conteos."
    ),
    x = NULL,
    y = "Proporcion media estimada (%)",
    fill = "Dataset"
  ) +
  tema

guardar(
  p6, "R07_F06_comparacion_composicion", 12, 6
)

# 6. Cobertura genica
# Comparacion descriptiva: los mapas
# no tienen exactamente las mismas reglas.

valor_tcga <- function(ind) {

  v <- armon$valor[
    armon$indicador == ind
  ]

  stopifnot(length(v) == 1L)

  as.numeric(v)
}

cobertura <- rbind(

  data.frame(
    dataset = "TCGA-BRCA",
    referencia = "NNLS450",
    genes_originales =
      valor_tcga("Marcadores_NNLS_totales"),
    genes_mapeados =
      valor_tcga("Marcadores_NNLS_mapeados")
  ),

  data.frame(
    dataset = "TCGA-BRCA",
    referencia = "SCE_MuSiC",
    genes_originales =
      valor_tcga("Genes_single_cell"),
    genes_mapeados =
      valor_tcga("Genes_compartidos_univocos")
  ),

  data.frame(
    dataset = "GSE255359",
    referencia = cob_geo$referencia,
    genes_originales = cob_geo$genes_originales,
    genes_mapeados = cob_geo$genes_mapeados
  )
)

cobertura$porcentaje <-
  100 * cobertura$genes_mapeados /
  cobertura$genes_originales

write.csv(
  cobertura,
  file.path(out, "10_cobertura_comparativa.csv"),
  row.names = FALSE
)

p7 <- ggplot(
  cobertura,
  aes(
    referencia,
    porcentaje,
    fill = dataset
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  geom_text(
    aes(
      label = sprintf("%.2f%%", porcentaje)
    ),
    position = position_dodge(width = 0.8),
    vjust = -0.4,
    size = 4
  ) +
  scale_fill_manual(values = col_dataset) +
  scale_y_continuous(limits = c(0, 110)) +
  labs(
    title = "Cobertura genica de las referencias",
    subtitle = paste(
      "Comparacion descriptiva:",
      "procedimientos de armonizacion diferentes."
    ),
    x = NULL,
    y = "Genes compartidos (%)",
    fill = "Dataset"
  ) +
  tema

guardar(
  p7, "R07_F07_cobertura_comparativa", 8, 5
)

# 7. Ajuste interno MuSiC

r2 <- music_geo$r.squared.full

stopifnot(
  is.numeric(r2),
  length(r2) == 76L,
  all(is.finite(r2))
)

ajuste <- rbind(

  data.frame(
    escenario = paste(
      "TCGA", ajuste_tcga$unit
    ),
    n = ajuste_tcga$n,
    minimo = ajuste_tcga$R2_min,
    mediana = ajuste_tcga$R2_median,
    maximo = ajuste_tcga$R2_max,
    negativos = ajuste_tcga$R2_negative
  ),

  data.frame(
    escenario = "GSE255359 counts",
    n = length(r2),
    minimo = min(r2),
    mediana = median(r2),
    maximo = max(r2),
    negativos = sum(r2 < 0)
  )
)

ajuste$escenario <- factor(
  ajuste$escenario,
  levels = c(
    "TCGA counts",
    "TCGA tpm",
    "GSE255359 counts"
  )
)

write.csv(
  ajuste,
  file.path(out, "11_ajuste_MuSiC_comparativo.csv"),
  row.names = FALSE
)

p8 <- ggplot(
  ajuste,
  aes(escenario, mediana)
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey50"
  ) +
  geom_linerange(
    aes(
      ymin = minimo,
      ymax = maximo
    ),
    linewidth = 1,
    colour = "#7864B3"
  ) +
  geom_point(
    size = 4,
    colour = "#7864B3"
  ) +
  geom_text(
    aes(label = sprintf("%.3f", mediana)),
    nudge_x = 0.17,
    size = 3.5
  ) +
  coord_flip() +
  labs(
    title = "Ajuste interno de MuSiC",
    subtitle = paste(
      "Punto: mediana.",
      "Linea: minimo-maximo, no IC95%."
    ),
    x = NULL,
    y = "R2 reportado por MuSiC"
  ) +
  tema

guardar(
  p8, "R07_F08_ajuste_MuSiC", 9, 5
)

# 8. Precisiones en TEST
# Verdad primaria: fraccion celular.

test_cel <- test[
  test$verdad == "fraccion_celular",
]

test_cel$metodo <- ifelse(
  test_cel$config_id == "BASE",
  "Basal",
  ifelse(
    test_cel$config_id == "U50_S4_N50",
    "NNLS",
    test_cel$config_id
  )
)

stopifnot(
  nrow(test_cel) == 6L,
  setequal(
    unique(test_cel$metodo),
    c("MuSiC", "Basal", "NNLS")
  ),
  all(test_cel$n_donantes == 8L)
)

test_plot <- rbind(
  data.frame(
    metodo = test_cel$metodo,
    escenario = test_cel$evaluacion,
    metrica = "MAE",
    valor_pp = test_cel$MAE_pp
  ),
  data.frame(
    metodo = test_cel$metodo,
    escenario = test_cel$evaluacion,
    metrica = "RMSE",
    valor_pp = test_cel$RMSE_pp
  )
)

write.csv(
  test_cel,
  file.path(out, "12_precision_TEST.csv"),
  row.names = FALSE
)

p9 <- ggplot(
  test_plot,
  aes(
    metodo,
    valor_pp,
    fill = metodo
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.2f", valor_pp)),
    vjust = -0.4,
    size = 3.5
  ) +
  facet_grid(metrica ~ escenario) +
  scale_fill_manual(values = col_metodo) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    title = "Evaluacion independiente de la precision",
    subtitle = paste(
      "8 donantes TEST.",
      "Verdad: fraccion celular.",
      "Menor error es mejor."
    ),
    x = NULL,
    y = "Error (puntos porcentuales)"
  ) +
  tema +
  theme(legend.position = "none")

guardar(
  p9, "R07_F09_precision_TEST", 9, 7
)

# 9. Contraste de hipotesis original

stopifnot(
  boot$metodo_principal == "MuSiC",
  boot$comparador == "BASE",
  boot$evaluacion == "simulated",
  boot$verdad == "fraccion_celular"
)

boot$reduccion_relativa_pct <-
  -100 * boot$delta_MAE_pp /
  boot$MAE_basal_pp

write.csv(
  boot,
  file.path(out, "13_contraste_hipotesis.csv"),
  row.names = FALSE
)

p10 <- ggplot(
  boot,
  aes(
    x = "MuSiC menos basal",
    y = delta_MAE_pp
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey45"
  ) +
  geom_errorbar(
    aes(
      ymin = IC95_inferior_pp,
      ymax = IC95_superior_pp
    ),
    width = 0.12,
    linewidth = 1,
    colour = "#7864B3"
  ) +
  geom_point(
    size = 4,
    colour = "#7864B3"
  ) +
  coord_flip() +
  labs(
    title = "Contraste primario de hipotesis",
    subtitle = paste(
      "IC95% bootstrap por donante.",
      "8 donantes; 10000 remuestreos."
    ),
    x = NULL,
    y = "Diferencia de MAE (pp)"
  ) +
  tema

guardar(
  p10, "R07_F10_contraste_hipotesis", 8, 4
)

# 10. Contrastes externos TCGA

externo <- rbind(

  data.frame(
    modelo = clinica$model,
    variable = "Pureza ABSOLUTE",
    n = clinica$n_ABSOLUTE,
    rho = clinica$rho_ABSOLUTE,
    IC95_inferior = clinica$low_ABSOLUTE,
    IC95_superior = clinica$high_ABSOLUTE
  ),

  data.frame(
    modelo = clinica$model,
    variable = "TILs",
    n = clinica$n_TIL,
    rho = clinica$rho_TIL,
    IC95_inferior = clinica$low_TIL,
    IC95_superior = clinica$high_TIL
  )
)

write.csv(
  externo,
  file.path(out, "14_asociaciones_externas_TCGA.csv"),
  row.names = FALSE
)

p11 <- ggplot(
  externo,
  aes(modelo, rho)
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    colour = "grey45"
  ) +
  geom_errorbar(
    aes(
      ymin = IC95_inferior,
      ymax = IC95_superior
    ),
    width = 0.15,
    colour = "#7864B3"
  ) +
  geom_point(
    size = 3,
    colour = "#7864B3"
  ) +
  coord_flip() +
  facet_wrap(~variable, ncol = 1) +
  scale_y_continuous(
    limits = c(-1, 1)
  ) +
  labs(
    title = "Asociaciones externas en TCGA-BRCA",
    subtitle = paste(
      "Pureza: n=48; TILs: n=42.",
      "Correlaciones exploratorias e IC95%."
    ),
    x = NULL,
    y = "Rho de Spearman"
  ) +
  tema

guardar(
  p11, "R07_F11_asociaciones_externas", 9, 7
)

# 11. Registrar PAM50

write.csv(
  pam50,
  file.path(out, "15_resultados_PAM50.csv"),
  row.names = FALSE
)

# 12. Comparabilidad NNLS
# Extraer evidencia del procedimiento original.
# No declarar equivalencia automaticamente.

codigo <- readLines(
  fuentes[["NNLS_original"]],
  warn = FALSE
)

idx <- grep(
  paste(
    "nnls\\(",
    "library_size",
    "colSums",
    "sum\\(",
    "relative",
    "normaliz",
    "coef\\(",
    "CPM",
    sep = "|"
  ),
  codigo,
  ignore.case = TRUE
)

idx_contexto <- sort(unique(
  unlist(lapply(idx, function(i) {
    seq(
      max(1L, i - 3L),
      min(length(codigo), i + 3L)
    )
  }))
))

writeLines(
  sprintf(
    "%04d | %s",
    idx_contexto,
    codigo[idx_contexto]
  ),
  file.path(out, "16_revision_equivalencia_NNLS.txt")
)

# 13. Resumen para responder la investigacion

respuesta <- data.frame(
  componente = c(
    "Precision TEST",
    "Hipotesis original",
    "Factibilidad TCGA",
    "Factibilidad GSE255359",
    "Contraste clinico",
    "Transferibilidad cuantitativa",
    "Superioridad dataset alternativo"
  ),
  resultado = c(
    sprintf(
      "MAE MuSiC %.4f pp; basal %.4f pp",
      boot$MAE_MuSiC_pp,
      boot$MAE_basal_pp
    ),
    sprintf(
      "Delta %.4f pp; IC95%% [%.4f, %.4f]",
      boot$delta_MAE_pp,
      boot$IC95_inferior_pp,
      boot$IC95_superior_pp
    ),
    "Deconvolucion realizada en 50 muestras",
    "Deconvolucion realizada en 76 muestras BASE",
    "Asociaciones exploratorias con ABSOLUTE y TILs",
    "Discrepancias entre metodos y unidades",
    "No demostrada"
  ),
  interpretacion = c(
    "Precision cuantificada en pseudobulk independiente",
    "Apoyo descriptivo; superioridad inconclusa",
    "Factibilidad computacional",
    "Factibilidad computacional",
    "Coherencia externa parcial, no validacion clinica",
    "Robustez de proporciones reales no demostrada",
    "Mayor ajuste interno no demuestra mayor exactitud"
  )
)

write.csv(
  respuesta,
  file.path(out, "17_respuesta_investigacion.csv"),
  row.names = FALSE
)

# 14. Inventario de figuras

inv <- do.call(rbind, inventario)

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
  file.path(out, "18_inventario_figuras_R07b.csv"),
  row.names = FALSE
)

# 15. Integridad y metodologia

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
  file.path(out, "19_integridad_R07b.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# R07b - Integracion definitiva",
    "",
    "Precision: objetivo D y verdad celular conocida.",
    "Hipotesis: contraste original por bootstrap.",
    "TCGA: 1093 muestras disponibles; piloto de 50.",
    "GSE255359: 76 muestras BASE.",
    "Comparacion composicional con conteos.",
    "TPM de TCGA conservado como sensibilidad.",
    "Mapas genicos obtenidos con reglas diferentes.",
    "R2 representa ajuste interno, no precision celular.",
    "No comparar TV entre unidades con TV entre metodos.",
    "Cohortes diferentes: no atribuir efectos solo a tecnologia.",
    "Contrastes clinicos exploratorios.",
    "Equivalencia NNLS pendiente de revision de codigo.",
    "No se selecciona un dataset por resultados favorables.",
    "No se modifican referencias ni predicciones."
  ),
  file.path(out, "20_metodologia_R07b.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "21_sessionInfo_R07b.txt")
)

# 16. Resultados

cat("\n=== PRECISION TEST ===\n")

print(
  test_cel[, c(
    "metodo", "evaluacion",
    "MAE_pp", "RMSE_pp", "n_donantes"
  )],
  row.names = FALSE
)

cat("\n=== CONTRASTE HIPOTESIS ===\n")

print(
  boot[, c(
    "delta_MAE_pp",
    "IC95_inferior_pp",
    "IC95_superior_pp",
    "reduccion_relativa_pct",
    "interpretacion"
  )],
  row.names = FALSE
)

cat("\n=== COBERTURA COMPARATIVA ===\n")
print(cobertura, row.names = FALSE)

cat("\n=== AJUSTE MUSIC ===\n")
print(ajuste, row.names = FALSE)

cat("\n=== ASOCIACIONES CLINICAS ===\n")
print(externo, row.names = FALSE)

cat("\n=== ESTIMACIONES CERO ===\n")

print(
  aggregate(
    n_ceros ~ dataset + metodo,
    composicion,
    sum
  ),
  row.names = FALSE
)

cat("\n=== REVISION NNLS ORIGINAL ===\n")

cat(
  readLines(
    file.path(
      out,
      "16_revision_equivalencia_NNLS.txt"
    )
  ),
  sep = "\n"
)

cat("\n=== RESPUESTA INVESTIGACION ===\n")
print(respuesta, row.names = FALSE)

cat("\n=== FIGURAS GENERADAS ===\n")

print(
  inv[, c("figura", "formato", "bytes")],
  row.names = FALSE
)

cat("\nIntegridad final MD5: OK\n")
cat("\n[R07b] COMPLETADO\n")