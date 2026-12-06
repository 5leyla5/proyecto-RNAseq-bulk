# ============================================================
# Bioinformatica II
# E13 - Armonizacion genica GSE176078 y TCGA-BRCA
# Windows | Referencia TRAIN congelada
# ============================================================

options(stringsAsFactors = FALSE, warn = 1)

inicio <- Sys.time()

cat("[E13] Iniciando armonizacion genica\n")

# 1. Rutas ---------------------------------------------------

base_bulk <- "data/processed/TCGA_BRCA"

base_sc <- "data/processed/GSE176078/B"

docs <- "docs/E_Analisis_Bulk/13_armonizacion_genica"

local <- file.path(base_bulk, "13_armonizacion_genica")

figs <- "figures/E_Analisis_Bulk/13_armonizacion_genica"

fuentes <- c(

  bulk = file.path(
    base_bulk,
    "10_qc_completo/matriz_unstranded_1093.rds"
  ),

  anotacion = file.path(
    base_bulk,
    "10_qc_completo/anotacion_genes_GDC.csv"
  ),

  qc = file.path(
    base_bulk,
    "10_qc_completo/metricas_por_muestra.csv"
  ),

  flags = file.path(
    base_bulk,
    "12_auditoria_preservacion",
    "01_flags_preservacion_por_muestra.csv"
  ),

  train = file.path(
    base_sc,
    "04_perfiles/01_conteos_agregados.rds"
  ),

  metadata = file.path(
    base_sc,
    "04_perfiles/04_metadata_perfiles.rds"
  ),

  referencia = file.path(
    base_sc,
    "06_referencias_definitivas",
    "01_referencias_congeladas.rds"
  ),

  cohorte = paste0(
    "docs/E_Analisis_Bulk/06_cohorte_completa/",
    "cohorte_1093_seleccionada.csv"
  )
)

stopifnot(all(file.exists(fuentes)))

hash_antes <- unname(tools::md5sum(fuentes))

for (d in c(docs, local, figs)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

marca <- file.path(docs, "E13_OK.txt")

if (file.exists(marca)) {
  stop("E13 ya fue completado.")
}

# 2. Cargar datos --------------------------------------------

cat("[E13] Cargando referencia TRAIN\n")

train <- readRDS(fuentes["train"])
ref <- readRDS(fuentes["referencia"])
meta <- readRDS(fuentes["metadata"])

stopifnot(
  nrow(train) == 29733L,
  ncol(train) == 133L,
  nrow(meta) == 133L,
  all(meta$Patient %in% ref$train),
  !any(meta$Patient %in% ref$test_reserved),
  length(ref$train) == 18L,
  length(ref$test_reserved) == 8L
)

genes_sc <- rownames(train)

stopifnot(
  length(genes_sc) == 29733L,
  !anyNA(genes_sc),
  all(nzchar(genes_sc)),
  !anyDuplicated(genes_sc)
)

# 3. Cargar expresion bulk -----------------------------------

cat("[E13] Cargando matriz bulk\n")
flush.console()

bulk <- readRDS(fuentes["bulk"])

anot <- read.csv(
  fuentes["anotacion"],
  check.names = FALSE
)

qc <- read.csv(
  fuentes["qc"],
  check.names = FALSE
)

flags <- read.csv(
  fuentes["flags"],
  check.names = FALSE
)

cohorte <- read.csv(
  fuentes["cohorte"],
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

stopifnot(
  identical(as.integer(dim(bulk)), c(60660L, 1093L)),
  nrow(anot) == 60660L,
  nrow(qc) == 1093L,
  nrow(flags) == 1093L,
  nrow(cohorte) == 1093L,
  !anyDuplicated(anot$gene_id),
  !anyDuplicated(colnames(bulk)),
  !anyDuplicated(qc$file_id),
  !anyDuplicated(flags$file_id),
  !anyDuplicated(cohorte[["Case ID"]]),
  identical(rownames(bulk), anot$gene_id),
  setequal(colnames(bulk), qc$file_id),
  setequal(colnames(bulk), flags$file_id),
  setequal(colnames(bulk), cohorte[["File ID"]])
)

stopifnot(
  all(is.finite(bulk)),
  all(bulk >= 0),
  all(bulk == floor(bulk))
)

# 4. Identificadores genicos ---------------------------------

cat("[E13] Auditando simbolos genicos\n")

simbolos <- as.character(anot$gene_name)

validos <- !is.na(simbolos) & nzchar(simbolos)

duplicados <- validos & (
  duplicated(simbolos) |
  duplicated(simbolos, fromLast = TRUE)
)

unicos <- validos & !duplicados

anot$simbolo_ambiguo <- duplicados

anot$simbolo_valido <- validos

anot$presente_en_sc <- simbolos %in% genes_sc

anot$elegible_mapeo <- unicos & anot$presente_en_sc

anot$estado_mapeo <- ifelse(
  !validos,
  "Simbolo ausente",
  ifelse(
    duplicados,
    "Simbolo ambiguo",
    ifelse(
      anot$presente_en_sc,
      "Compartido univoco",
      "No presente en single-cell"
    )
  )
)

# 5. Correspondencia exacta ----------------------------------

genes_comunes <- genes_sc[
  genes_sc %in% simbolos[unicos]
]

idx_bulk <- match(genes_comunes, simbolos)

idx_sc <- match(genes_comunes, genes_sc)

stopifnot(
  length(genes_comunes) > 0,
  !anyNA(idx_bulk),
  !anyNA(idx_sc),
  !anyDuplicated(genes_comunes),
  all(unicos[idx_bulk]),
  identical(simbolos[idx_bulk], genes_comunes)
)

mapeo <- data.frame(

  gene_symbol = genes_comunes,

  gene_id_GDC = anot$gene_id[idx_bulk],

  gene_type_GDC = anot$gene_type[idx_bulk],

  indice_single_cell = idx_sc,

  indice_bulk_original = idx_bulk,

  marcador_NNLS450 =
    genes_comunes %in% ref$NNLS$genes
)

cat("Genes compartidos:", nrow(mapeo), "\n")

# 6. Construir matriz armonizada -----------------------------

cat("[E13] Construyendo matriz de conteos armonizada\n")

biblioteca_completa <- colSums(bulk)

stopifnot(
  all(biblioteca_completa > 0),
  all(
    biblioteca_completa ==
      qc$total_conteos_genicos[
        match(colnames(bulk), qc$file_id)
      ]
  )
)

armonizada <- bulk[idx_bulk, , drop = FALSE]

rownames(armonizada) <- genes_comunes

biblioteca_compartida <- colSums(armonizada)

stopifnot(
  ncol(armonizada) == 1093L,
  identical(rownames(armonizada), mapeo$gene_symbol),
  identical(colnames(armonizada), colnames(bulk)),
  all(biblioteca_compartida > 0),
  all(biblioteca_compartida <= biblioteca_completa),
  identical(
    unname(armonizada),
    unname(bulk[idx_bulk, , drop = FALSE])
  )
)

# 7. Deteccion y cobertura -----------------------------------

cat("[E13] Calculando cobertura genica\n")

mapeo$n_muestras_detectado <-
  rowSums(armonizada > 0)

mapeo$porcentaje_muestras_detectado <-
  100 * mapeo$n_muestras_detectado / ncol(armonizada)

train_elegible <- meta$n_cells >= 50

stopifnot(
  identical(colnames(train), meta$profile_id),
  sum(train_elegible) == 103L
)

mapeo$activo_TRAIN_elegible <-
  rowSums(
    train[idx_sc, train_elegible, drop = FALSE]
  ) > 0

mapeo$activo_en_bulk <-
  mapeo$n_muestras_detectado > 0

# 8. Genes single-cell no mapeados ----------------------------

auditoria_sc <- data.frame(

  gene_symbol = genes_sc,

  presente_en_bulk = genes_sc %in% simbolos[validos],

  ambiguo_en_bulk = genes_sc %in% simbolos[duplicados],

  mapeado = genes_sc %in% genes_comunes,

  marcador_NNLS450 =
    genes_sc %in% ref$NNLS$genes
)

auditoria_sc$estado <- ifelse(
  auditoria_sc$mapeado,
  "Compartido univoco",
  ifelse(
    auditoria_sc$ambiguo_en_bulk,
    "Simbolo ambiguo en bulk",
    "Ausente en anotacion bulk"
  )
)

stopifnot(
  length(ref$NNLS$genes) == 450L,
  !anyDuplicated(ref$NNLS$genes),
  all(ref$NNLS$genes %in% genes_sc)
)

# 9. Metadata y bibliotecas ----------------------------------

pos <- match(colnames(armonizada), flags$file_id)

metadatos <- flags[pos, , drop = FALSE]

metadatos$biblioteca_completa <- biblioteca_completa

metadatos$biblioteca_compartida <- biblioteca_compartida

metadatos$porcentaje_conteos_retenidos <-
  100 * biblioteca_compartida / biblioteca_completa

flag_global <- as.logical(metadatos$atipica_exploratoria)

stopifnot(
  identical(colnames(armonizada), metadatos$file_id),
  !anyNA(flag_global),
  sum(flag_global) == 55L,
  sum(!flag_global) == 1038L
)

# 10. Guardar resultados locales -----------------------------

cat("[E13] Guardando matriz y metadata local\n")

saveRDS(
  armonizada,
  file.path(local, "01_matriz_bulk_armonizada.rds"),
  compress = "gzip"
)

write.csv(
  metadatos,
  file.path(local, "02_metadata_bulk_armonizada.csv"),
  row.names = FALSE
)

# 11. Resultados publicables ---------------------------------

guardar <- function(z, nombre) {
  write.csv(
    z,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(mapeo, "01_mapeo_genes_compartidos.csv")

guardar(auditoria_sc, "02_auditoria_genes_single_cell.csv")

guardar(anot, "03_auditoria_anotacion_bulk.csv")

resumen <- data.frame(

  indicador = c(
    "Genes_single_cell",
    "Genes_bulk",
    "Filas_bulk_simbolo_ambiguo",
    "Simbolos_bulk_unicos_no_ambiguos",
    "Genes_compartidos_univocos",
    "Genes_single_cell_no_mapeados",
    "Genes_compartidos_activos_TRAIN",
    "Genes_compartidos_activos_bulk",
    "Genes_compartidos_activos_ambos",
    "Genes_compartidos_detectados_todas_muestras",
    "Marcadores_NNLS_totales",
    "Marcadores_NNLS_mapeados",
    "Marcadores_NNLS_no_mapeados",
    "Muestras_bulk",
    "Muestras_con_alertas_QC",
    "Muestras_sin_alertas_QC"
  ),

  valor = c(
    length(genes_sc),
    nrow(anot),
    sum(duplicados),
    sum(unicos),
    nrow(mapeo),
    sum(!auditoria_sc$mapeado),
    sum(mapeo$activo_TRAIN_elegible),
    sum(mapeo$activo_en_bulk),
    sum(
      mapeo$activo_TRAIN_elegible &
      mapeo$activo_en_bulk
    ),
    sum(mapeo$n_muestras_detectado == 1093L),
    length(ref$NNLS$genes),
    sum(mapeo$marcador_NNLS450),
    sum(
      auditoria_sc$marcador_NNLS450 &
      !auditoria_sc$mapeado
    ),
    ncol(armonizada),
    sum(flag_global),
    sum(!flag_global)
  )
)

guardar(resumen, "04_resumen_armonizacion.csv")

# 12. Cobertura de conteos -----------------------------------

resumir_cobertura <- function(x, grupo) {

  data.frame(
    grupo = grupo,
    n = length(x),
    minimo = min(x),
    p25 = unname(quantile(x, 0.25)),
    mediana = median(x),
    media = mean(x),
    p75 = unname(quantile(x, 0.75)),
    maximo = max(x)
  )
}

cobertura <- rbind(

  resumir_cobertura(
    metadatos$porcentaje_conteos_retenidos,
    "Todas"
  ),

  resumir_cobertura(
    metadatos$porcentaje_conteos_retenidos[!flag_global],
    "Sin_alertas"
  ),

  resumir_cobertura(
    metadatos$porcentaje_conteos_retenidos[flag_global],
    "Con_alertas"
  )
)

guardar(cobertura, "05_cobertura_conteos.csv")

# 13. Figuras ------------------------------------------------

library(ggplot2)

tema <- theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

datos_fig <- data.frame(
  conjunto = c("Single-cell", "Bulk"),
  compartidos = rep(length(genes_comunes), 2),
  no_compartidos = c(
    length(genes_sc) - length(genes_comunes),
    nrow(anot) - length(genes_comunes)
  )
)

fig1 <- rbind(
  data.frame(
    conjunto = datos_fig$conjunto,
    estado = "Compartidos",
    genes = datos_fig$compartidos
  ),
  data.frame(
    conjunto = datos_fig$conjunto,
    estado = "No mapeados",
    genes = datos_fig$no_compartidos
  )
)

p1 <- ggplot(
  fig1,
  aes(conjunto, genes, fill = estado)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = genes),
    position = position_stack(vjust = 0.5),
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Compartidos" = "#347B91",
      "No mapeados" = "#D1D5DB"
    )
  ) +
  labs(
    title = "Armonizacion genica single-cell y bulk",
    subtitle = "Correspondencia exacta no ambigua",
    x = NULL,
    y = "Numero de genes",
    fill = NULL
  ) +
  tema

datos_cob <- data.frame(
  porcentaje = metadatos$porcentaje_conteos_retenidos,
  QC = ifelse(flag_global, "Con alertas", "Sin alertas")
)

p2 <- ggplot(
  datos_cob,
  aes(QC, porcentaje, fill = QC)
) +
  geom_boxplot(width = 0.5) +
  scale_fill_manual(
    values = c(
      "Con alertas" = "#C98D47",
      "Sin alertas" = "#347B91"
    ),
    guide = "none"
  ) +
  labs(
    title = "Cobertura de conteos tras armonizacion",
    subtitle = "TCGA-BRCA | 1093 muestras",
    x = NULL,
    y = "Porcentaje de conteos retenidos"
  ) +
  tema

p3 <- ggplot(
  mapeo,
  aes(porcentaje_muestras_detectado)
) +
  geom_histogram(
    binwidth = 5,
    fill = "#347B91",
    color = "white"
  ) +
  labs(
    title = "Deteccion de genes compartidos en TCGA",
    x = "Porcentaje de muestras con conteo positivo",
    y = "Numero de genes"
  ) +
  tema

graficos <- list(
  "01_genes_compartidos" = p1,
  "02_cobertura_conteos_QC" = p2,
  "03_deteccion_genes_compartidos" = p3
)

for (nm in names(graficos)) {
  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nm, ".", ext)),
      graficos[[nm]],
      width = 10,
      height = 6,
      dpi = 300,
      bg = "white"
    )
  }
}

# 14. Controles de integridad --------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(identical(hash_antes, hash_despues))

guardar(
  data.frame(
    archivo = unname(fuentes),
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "06_integridad_fuentes.csv"
)

archivos_fig <- list.files(
  figs,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

stopifnot(
  length(archivos_fig) == 6L,
  all(file.info(archivos_fig)$size > 0)
)

guardar(
  data.frame(
    archivo = archivos_fig,
    bytes = file.info(archivos_fig)$size,
    md5 = unname(tools::md5sum(archivos_fig))
  ),
  "07_inventario_figuras.csv"
)

controles <- data.frame(

  indicador = c(
    "Muestras_conservadas",
    "Muestras_eliminadas",
    "Genes_compartidos",
    "Simbolos_duplicados_matriz_final",
    "Genes_ambiguos_mapeados",
    "Conteos_modificados",
    "Donantes_TEST_utilizados",
    "Fuentes_modificadas",
    "Figuras"
  ),

  valor = c(
    ncol(armonizada),
    1093L - ncol(armonizada),
    nrow(armonizada),
    sum(duplicated(rownames(armonizada))),
    sum(duplicados[idx_bulk]),
    0L,
    sum(meta$Patient %in% ref$test_reserved),
    sum(hash_antes != hash_despues),
    length(archivos_fig)
  )
)

guardar(controles, "08_controles_E13.csv")

# 15. Documentacion ------------------------------------------

writeLines(
  c(
    "# E13 - Armonizacion genica GSE176078 y TCGA-BRCA",
    "",
    "Referencia single-cell TRAIN congelada de B06.",
    "Bulk STAR Counts unstranded, GENCODE v36.",
    "Cohorte de 1093 tumores primarios.",
    "",
    "Correspondencia exacta por simbolo genico.",
    "Se excluyen simbolos ambiguos del mapeo.",
    "No se agregan genes duplicados ni se imputan sinonimos.",
    "Se conserva el identificador Ensembl original.",
    "Se mantiene el orden de genes single-cell.",
    "Los conteos originales no se transforman.",
    "",
    "Se conserva el tamano de biblioteca completo.",
    "No se normaliza ni realiza deconvolucion.",
    "No se filtran muestras por las alertas exploratorias.",
    "No se utilizan donantes TEST para armonizar.",
    "No se modifica la firma NNLS ni la referencia MuSiC.",
    "",
    "La correspondencia por simbolo no garantiza identidad",
    "genomica absoluta entre versiones de anotacion.",
    "La compatibilidad de unidades sera evaluada en E15.",
    "",
    "Matrices y metadata individual fuera de Git.",
    "Tablas genicas, controles y figuras publicables."
  ),
  file.path(docs, "09_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "10_sessionInfo.txt")
)

# 16. Cierre -------------------------------------------------

cat("\n=== E13 - ARMONIZACION GENICA ===\n")

print(resumen, row.names = FALSE)

cat("\n--- COBERTURA DE CONTEOS ---\n")

print(cobertura, row.names = FALSE)

cat("\n--- CONTROLES ---\n")

print(controles, row.names = FALSE)

cat(
  "\nTiempo en segundos:",
  round(as.numeric(
    difftime(Sys.time(), inicio, units = "secs")
  ), 2),
  "\n"
)

writeLines("OK", marca)

cat("\n[E13] COMPLETADO\n")
