# ============================================================
# Bioinformatica II
# E14 - Cobertura de marcadores NNLS en TCGA-BRCA
# Windows | Auditoria de transferencia entre plataformas
# ============================================================

options(stringsAsFactors = FALSE, warn = 1)

inicio <- Sys.time()

library(ggplot2)

cat("[E14] Iniciando auditoria de marcadores\n")

# 1. Rutas ---------------------------------------------------

base <- "data/processed/TCGA_BRCA/13_armonizacion_genica"

docs_E13 <- "docs/E_Analisis_Bulk/13_armonizacion_genica"

docs <- "docs/E_Analisis_Bulk/14_cobertura_marcadores"

local <- "data/processed/TCGA_BRCA/14_cobertura_marcadores"

figs <- "figures/E_Analisis_Bulk/14_cobertura_marcadores"

fuentes <- c(

  bulk = file.path(
    base, "01_matriz_bulk_armonizada.rds"
  ),

  metadata = file.path(
    base, "02_metadata_bulk_armonizada.csv"
  ),

  mapeo = file.path(
    docs_E13, "01_mapeo_genes_compartidos.csv"
  ),

  auditoria = file.path(
    docs_E13, "02_auditoria_genes_single_cell.csv"
  ),

  referencia = paste0(
    "data/processed/GSE176078/B/",
    "06_referencias_definitivas/",
    "01_referencias_congeladas.rds"
  ),

  marcadores = paste0(
    "docs/B_Referencia_Celular/",
    "06_referencias_definitivas/",
    "03_marcadores_NNLS.csv"
  ),

  DESeq2 = paste0(
    "docs/B_Referencia_Celular/",
    "08_DESeq2/03_respaldo_marcadores/",
    "01_detalle_marcador_comparador.csv"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  file.exists(file.path(docs_E13, "E13_OK.txt"))
)

hash_antes <- unname(tools::md5sum(fuentes))

for (d in c(docs, local, figs)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

marca <- file.path(docs, "E14_OK.txt")

if (file.exists(marca)) {
  stop("E14 ya fue completado.")
}

# 2. Cargar fuentes -----------------------------------------

cat("[E14] Cargando fuentes\n")

bulk <- readRDS(fuentes["bulk"])

meta <- read.csv(fuentes["metadata"])

map <- read.csv(fuentes["mapeo"])

aud <- read.csv(fuentes["auditoria"])

ref <- readRDS(fuentes["referencia"])

mar <- read.csv(fuentes["marcadores"])

de <- read.csv(fuentes["DESeq2"])

genes <- ref$NNLS$genes

stopifnot(
  nrow(bulk) == 20288L,
  ncol(bulk) == 1093L,
  nrow(mar) == 450L,
  length(genes) == 450L,
  !anyDuplicated(genes),
  !anyDuplicated(mar$gene),
  setequal(genes, mar$gene),
  identical(rownames(bulk), map$gene_symbol),
  identical(colnames(bulk), meta$file_id),
  all(meta$biblioteca_completa > 0),
  length(unique(mar$celltype_major)) == 9L,
  all(table(mar$celltype_major) == 50L)
)

mar <- mar[match(genes, mar$gene), , drop = FALSE]

stopifnot(identical(mar$gene, genes))

# 3. Estado de cada marcador --------------------------------

cat("[E14] Identificando marcadores recuperados\n")

j <- match(mar$gene, aud$gene_symbol)

stopifnot(!anyNA(j))

mar$estado_mapeo <- aud$estado[j]

mar$mapeado <- as.logical(aud$mapeado[j])

mar$n_muestras_detectado <- NA_integer_

mar$porcentaje_muestras_detectado <- NA_real_

mar$CPM_mediana <- NA_real_

mar$CPM_media <- NA_real_

mar$CPM_maximo <- NA_real_

idx <- which(mar$mapeado)

genes_TCG <- mar$gene[idx]

stopifnot(
  length(genes_TCG) == 425L,
  all(genes_TCG %in% rownames(bulk))
)

# 4. Expresion de marcadores en bulk -------------------------

cat("[E14] Calculando expresion y deteccion\n")

x <- bulk[genes_TCG, , drop = FALSE]

# CPM de biblioteca completa, solo para auditoria.
# No constituye aun la entrada definitiva de MuSiC.

cpm <- sweep(
  x,
  2L,
  meta$biblioteca_completa,
  "/"
) * 1e6

mar$n_muestras_detectado[idx] <- rowSums(x > 0)

mar$porcentaje_muestras_detectado[idx] <-
  100 * rowMeans(x > 0)

mar$CPM_mediana[idx] <- apply(cpm, 1L, median)

mar$CPM_media[idx] <- rowMeans(cpm)

mar$CPM_maximo[idx] <- apply(cpm, 1L, max)

# 5. Respaldo previo DESeq2 ----------------------------------

cat("[E14] Integrando evidencia B08c\n")

mar$n_contrastes_evaluables <- integer(nrow(mar))
mar$n_contrastes_respaldo <- integer(nrow(mar))
mar$n_contrastes_contrarios <- integer(nrow(mar))

for (i in seq_len(nrow(mar))) {

  z <- de[
    de$gene == mar$gene[i] &
    de$celltype_major == mar$celltype_major[i],
    ,
    drop = FALSE
  ]

  stopifnot(nrow(z) == 8L)

  mar$n_contrastes_evaluables[i] <-
    sum(z$estado_DESeq2 != "No evaluable")

  mar$n_contrastes_respaldo[i] <-
    sum(z$estado_DESeq2 == "Respaldo")

  mar$n_contrastes_contrarios[i] <-
    sum(z$estado_DESeq2 == "Direccion contraria")
}

# 6. Resumen por tipo celular -------------------------------

tipos <- sort(unique(mar$celltype_major))

resumen_tipo <- do.call(
  rbind,
  lapply(tipos, function(tipo) {

    z <- mar[mar$celltype_major == tipo, ]

    ok <- z[z$mapeado, , drop = FALSE]

    data.frame(

      celltype_major = tipo,

      marcadores_originales = nrow(z),

      marcadores_mapeados = sum(z$mapeado),

      marcadores_no_mapeados = sum(!z$mapeado),

      cobertura_pct = 100 * mean(z$mapeado),

      marcadores_detectados_alguna_muestra =
        sum(ok$n_muestras_detectado > 0),

      marcadores_detectados_todas_muestras =
        sum(ok$n_muestras_detectado == 1093L),

      marcadores_detectados_90pct =
        sum(ok$porcentaje_muestras_detectado >= 90),

      marcadores_detectados_menos_50pct =
        sum(ok$porcentaje_muestras_detectado < 50),

      mediana_deteccion_pct =
        median(ok$porcentaje_muestras_detectado)
    )
  })
)

# 7. Cobertura por muestra ----------------------------------

flag <- as.logical(meta$atipica_exploratoria)

stopifnot(
  !anyNA(flag),
  sum(flag) == 55L
)

muestras <- data.frame(
  file_id = meta$file_id,
  alerta_QC = flag,
  marcadores_detectados = colSums(x > 0),
  cobertura_firma_original_pct =
    100 * colSums(x > 0) / 450,
  cobertura_firma_mapeada_pct =
    100 * colSums(x > 0) / 425,
  porcentaje_conteos_marcadores =
    100 * colSums(x) / meta$biblioteca_completa
)

resumir <- function(v, grupo, metrica) {

  data.frame(
    grupo = grupo,
    metrica = metrica,
    n = length(v),
    minimo = min(v),
    p25 = unname(quantile(v, 0.25)),
    mediana = median(v),
    media = mean(v),
    p75 = unname(quantile(v, 0.75)),
    maximo = max(v)
  )
}

grupos <- list(
  Todas = rep(TRUE, nrow(muestras)),
  Sin_alertas = !flag,
  Con_alertas = flag
)

resumen_muestras <- do.call(
  rbind,
  lapply(names(grupos), function(g) {

    campos <- c(
      "marcadores_detectados",
      "cobertura_firma_original_pct",
      "cobertura_firma_mapeada_pct",
      "porcentaje_conteos_marcadores"
    )

    do.call(
      rbind,
      lapply(campos, function(campo) {

        resumir(
          muestras[[campo]][grupos[[g]]],
          g,
          campo
        )
      })
    )
  })
)

# 8. Identificabilidad de la matriz NNLS ---------------------

cat("[E14] Evaluando estructura de la firma\n")

A_original <- as.matrix(ref$NNLS$A)

stopifnot(
  nrow(A_original) == 450L,
  ncol(A_original) == 9L,
  setequal(rownames(A_original), genes),
  setequal(colnames(A_original), tipos),
  all(is.finite(A_original)),
  all(A_original >= 0)
)

A_original <- A_original[genes, , drop = FALSE]

A_TCGA <- A_original[genes_TCG, , drop = FALSE]

stopifnot(
  identical(rownames(A_TCGA), rownames(x)),
  all(colSums(A_TCGA) > 0)
)

diagnosticar <- function(A, nombre) {

  s <- svd(A, nu = 0, nv = 0)$d

  normas <- sqrt(colSums(A^2))

  stopifnot(all(normas > 0))

  An <- sweep(A, 2L, normas, "/")

  sn <- svd(An, nu = 0, nv = 0)$d

  data.frame(
    firma = nombre,
    genes = nrow(A),
    tipos = ncol(A),
    rango = qr(A)$rank,
    singular_max = max(s),
    singular_min = min(s),
    condicion_2 = max(s) / min(s),
    condicion_columnas_unitarias =
      max(sn) / min(sn)
  )
}

estructura <- rbind(
  diagnosticar(A_original, "NNLS450_original"),
  diagnosticar(A_TCGA, "NNLS425_TCGA")
)

# El escalado unitario se utiliza solo para diagnostico.
# No modifica la matriz que posteriormente usara NNLS.

# 9. Similitud entre columnas de la referencia ---------------

similitud <- function(A, nombre) {

  An <- sweep(
    A,
    2L,
    sqrt(colSums(A^2)),
    "/"
  )

  S <- crossprod(An)

  z <- as.data.frame(as.table(S))

  names(z) <- c("tipo_A", "tipo_B", "coseno")

  z$firma <- nombre

  z
}

sim <- rbind(
  similitud(A_original, "NNLS450"),
  similitud(A_TCGA, "NNLS425-TCGA")
)

# 10. Genes de interes biologico ----------------------------

especiales <- mar[
  mar$gene %in% c(
    "CD79A", "S100A8", "S100A9",
    "MS4A1", "CD37"
  ),
  ,
  drop = FALSE
]

perdidos <- mar[!mar$mapeado, , drop = FALSE]

# 11. Guardar resultados ------------------------------------

guardar <- function(z, nombre) {

  write.csv(
    z,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(mar, "01_auditoria_450_marcadores.csv")

guardar(perdidos, "02_marcadores_no_mapeados.csv")

guardar(resumen_tipo, "03_cobertura_por_tipo.csv")

guardar(resumen_muestras, "04_cobertura_por_muestra_resumen.csv")

guardar(estructura, "05_estructura_matrices_NNLS.csv")

guardar(sim, "06_similitud_columnas_referencia.csv")

guardar(especiales, "07_marcadores_interes_biologico.csv")

write.csv(
  muestras,
  file.path(local, "01_cobertura_por_muestra.csv"),
  row.names = FALSE
)

# Guardar una copia restringida sin modificar B06.
# Todavia no se autoriza como entrada de modelado.

saveRDS(
  list(
    origen = "U50_S4_N50",
    nombre = "NNLS425-TCGA",
    genes_originales = genes,
    genes_disponibles = genes_TCG,
    genes_no_mapeados = perdidos$gene,
    A = A_TCGA,
    estado = "Pendiente validacion E15"
  ),
  file.path(local, "02_referencia_NNLS425_TCGA.rds")
)

# 12. Figuras ------------------------------------------------

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold")
  )

p1 <- ggplot(
  resumen_tipo,
  aes(
    reorder(celltype_major, cobertura_pct),
    cobertura_pct
  )
) +
  geom_col(fill = "#347B91", width = 0.65) +
  geom_text(
    aes(
      label = paste0(marcadores_mapeados, "/50")
    ),
    hjust = 1.15,
    color = "white"
  ) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 100)) +
  labs(
    title = "Cobertura de marcadores NNLS en TCGA",
    subtitle = "Mapeo exacto no ambiguo",
    x = NULL,
    y = "Marcadores recuperados (%)"
  ) +
  tema

p2 <- ggplot(
  mar[mar$mapeado, ],
  aes(
    celltype_major,
    porcentaje_muestras_detectado
  )
) +
  geom_boxplot(
    fill = "#8CB9C5",
    width = 0.6
  ) +
  coord_flip() +
  labs(
    title = "Deteccion de marcadores en TCGA",
    subtitle = "425 marcadores mapeados",
    x = NULL,
    y = "Muestras con conteos positivos (%)"
  ) +
  tema

p3 <- ggplot(
  sim,
  aes(tipo_A, tipo_B, fill = coseno)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = sprintf("%.2f", coseno)),
    size = 3
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#347B91",
    limits = c(0, 1)
  ) +
  facet_wrap(~firma, nrow = 1) +
  coord_equal() +
  labs(
    title = "Similitud entre columnas de referencia",
    subtitle = "Firma original frente a firma restringida",
    x = NULL,
    y = NULL,
    fill = "Coseno"
  ) +
  tema +
  theme(
    axis.text.x = element_text(
      angle = 55,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

p4 <- ggplot(
  muestras,
  aes(marcadores_detectados)
) +
  geom_histogram(
    binwidth = 2,
    fill = "#347B91",
    color = "white"
  ) +
  facet_wrap(
    ~alerta_QC,
    scales = "free_y",
    labeller = as_labeller(
      c(
        "TRUE" = "Con alertas",
        "FALSE" = "Sin alertas"
      )
    )
  ) +
  labs(
    title = "Marcadores detectados por muestra",
    x = "Marcadores detectados de los 425 disponibles",
    y = "Numero de muestras"
  ) +
  tema

graficos <- list(
  "01_cobertura_por_tipo" = p1,
  "02_deteccion_por_tipo" = p2,
  "03_similitud_referencias" = p3,
  "04_cobertura_por_muestra" = p4
)

for (nm in names(graficos)) {

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nm, ".", ext)),
      graficos[[nm]],
      width = ifelse(
        nm == "03_similitud_referencias",
        17, 10
      ),
      height = 7,
      dpi = 300,
      bg = "white"
    )
  }
}

# 13. Integridad ---------------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(identical(hash_antes, hash_despues))

guardar(
  data.frame(
    archivo = unname(fuentes),
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "08_integridad_fuentes.csv"
)

archivos <- list.files(
  figs,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

stopifnot(
  length(archivos) == 8L,
  all(file.info(archivos)$size > 0),
  sum(mar$mapeado) == 425L,
  nrow(perdidos) == 25L
)

guardar(
  data.frame(
    archivo = archivos,
    bytes = file.info(archivos)$size,
    md5 = unname(tools::md5sum(archivos))
  ),
  "09_inventario_figuras.csv"
)

controles <- data.frame(
  indicador = c(
    "Marcadores_originales",
    "Marcadores_mapeados",
    "Marcadores_no_mapeados",
    "Tipos_celulares",
    "Rango_original",
    "Rango_restringida",
    "Muestras",
    "Fuentes_modificadas",
    "Figuras"
  ),
  valor = c(
    nrow(mar),
    sum(mar$mapeado),
    nrow(perdidos),
    length(tipos),
    estructura$rango[1],
    estructura$rango[2],
    nrow(muestras),
    sum(hash_antes != hash_despues),
    length(archivos)
  )
)

guardar(controles, "10_controles_E14.csv")

# 14. Metodologia -------------------------------------------

writeLines(
  c(
    "# E14 - Cobertura de marcadores NNLS en TCGA",
    "",
    "Firma original congelada: U50_S4_N50, 450 genes.",
    "Se conserva la referencia original sin modificaciones.",
    "Se restringe una copia a 425 genes mapeados en E13.",
    "No se sustituyen ni imputan los genes no mapeados.",
    "",
    "Se evalua deteccion y CPM de biblioteca completa.",
    "Se integra evidencia descriptiva previa de DESeq2.",
    "Los genes no mapeados conservan NA en expresion.",
    "",
    "Se calcula rango, valores singulares y condicion.",
    "Tambien se evalua la similitud entre columnas.",
    "Rango completo no garantiza separacion biologica.",
    "El condicionamiento no demuestra exactitud predictiva.",
    "",
    "No se ajusta ningun modelo ni se usan datos TEST.",
    "La firma restringida no hereda las metricas de NNLS450.",
    "La compatibilidad de unidades se evaluara en E15."
  ),
  file.path(docs, "11_metodologia.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "12_sessionInfo.txt")
)

# 15. Cierre -------------------------------------------------

cat("\n=== E14 - COBERTURA DE MARCADORES ===\n")

print(controles, row.names = FALSE)

cat("\n--- COBERTURA POR TIPO CELULAR ---\n")

print(resumen_tipo, row.names = FALSE)

cat("\n--- MARCADORES NO MAPEADOS ---\n")

print(
  perdidos[, c(
    "gene", "celltype_major",
    "rank", "estado_mapeo"
  )],
  row.names = FALSE
)

cat("\n--- ESTRUCTURA DE MATRICES ---\n")

print(estructura, row.names = FALSE)

cat("\n--- COBERTURA POR MUESTRA ---\n")

print(resumen_muestras, row.names = FALSE)

cat("\n--- GENES DE INTERES ---\n")

print(
  especiales[, c(
    "gene",
    "celltype_major",
    "estado_mapeo",
    "porcentaje_muestras_detectado",
    "CPM_mediana",
    "n_contrastes_respaldo",
    "n_contrastes_contrarios"
  )],
  row.names = FALSE
)

cat(
  "\nTiempo en segundos:",
  round(as.numeric(
    difftime(Sys.time(), inicio, units = "secs")
  ), 2),
  "\n"
)

writeLines("OK", marca)

cat("\n[E14] COMPLETADO\n")
