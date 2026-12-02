# Bioinformatica II | A/05-A/06 | Reexportacion de figuras mas legibles
# Fuente: objetos YA CALCULADOS de GSE176078, sin recalcular normalizacion/PCA/UMAP.
# Uso: Rscript --vanilla scripts/A_Analisis_SingleCell/06b_reexportar_figuras_legibles.R A05
#      Rscript --vanilla scripts/A_Analisis_SingleCell/06b_reexportar_figuras_legibles.R 2000
#      Rscript --vanilla scripts/A_Analisis_SingleCell/06b_reexportar_figuras_legibles.R 3000
# No altera objetos, conteos, coordenadas ni tablas anteriores.
options(stringsAsFactors = FALSE, bitmapType = 'cairo', scipen = 999)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !(args[[1]] %in% c('A05', '2000', '3000'))) {
  stop('Uso: 06b_reexportar_figuras_legibles.R A05|2000|3000')
}
if (!file.exists('README.md')) stop('Ejecutar desde la raiz del repositorio')
paquetes <- c('Seurat', 'SeuratObject', 'ggplot2')
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop('Paquetes requeridos: ', paste(faltan, collapse = ', '))

raiz <- Sys.getenv('RNASEQ_DATA_DIR', unset = '')
if (!nzchar(raiz)) raiz <- file.path('data', 'processed')
raiz <- file.path(raiz, 'GSE176078')
modo <- args[[1]]

formato <- function(p, titulo = NULL) {
  p +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = 'white', color = NA),
      panel.background = ggplot2::element_rect(fill = 'white', color = NA),
      plot.title = ggplot2::element_text(face = 'bold', size = 15, margin = ggplot2::margin(b = 10)),
      axis.title = ggplot2::element_text(size = 13),
      axis.text = ggplot2::element_text(size = 11),
      legend.title = ggplot2::element_text(face = 'bold', size = 13),
      legend.text = ggplot2::element_text(size = 11),
      legend.key = ggplot2::element_rect(fill = 'white', color = NA),
      legend.key.height = grid::unit(0.57, 'cm'),
      legend.key.width = grid::unit(0.65, 'cm'),
      legend.spacing.y = grid::unit(0.04, 'cm')
    )
}

guardar <- function(p, archivo, ancho, alto, dpi = 170) {
  ggplot2::ggsave(filename = archivo, plot = p, width = ancho,
                  height = alto, units = 'in', dpi = dpi, bg = 'white', limitsize = FALSE)
  cat('[A06b] Figura: ', archivo, '\n', sep = '')
}

if (modo == 'A05') {
  entrada <- file.path(raiz, 'seurat_normalizado_hvg_2000_3000.rds')
  if (!file.exists(entrada)) stop('Falta objeto A05: ', entrada)
  salida <- 'figures/A_Analisis_SingleCell/05_comparacion_hvg_mejorados'
  dir.create(salida, recursive = TRUE, showWarnings = FALSE)
  cat('[A06b] Abriendo objeto A05, SOLO para regenerar figuras de HVG\n')
  obj <- readRDS(entrada)
  tabla <- c('docs/A_Analisis_SingleCell/05_comparacion_hvg/01_hvg_2000.csv',
             'docs/A_Analisis_SingleCell/05_comparacion_hvg/02_hvg_3000.csv')
  if (!all(file.exists(tabla))) stop('Faltan los listados HVG A05')
  for (k in seq_along(tabla)) {
    n <- c(2000L, 3000L)[[k]]
    genes <- read.csv(tabla[[k]], stringsAsFactors = FALSE)$gene
    if (length(genes) != n || anyDuplicated(genes) || !all(genes %in% rownames(obj))) {
      stop('Listado HVG ', n, ' incompatible con objeto A05')
    }
    SeuratObject::VariableFeatures(obj) <- genes
    p <- Seurat::VariableFeaturePlot(obj) +
      ggplot2::ggtitle(paste0('GSE176078 | ', n, ' genes variables (HVG)'))
    p <- formato(p)
    guardar(p, file.path(salida, sprintf('variable_features_%d_legible.png', n)), 11, 7)
  }
  cat('[A06b] COMPLETADO A05, sin modificar los datos ni las HVG\n')
  quit(save = 'no', status = 0)
}

n <- as.integer(modo)
entrada <- file.path(raiz, sprintf('seurat_a06_hvg%d.rds', n))
if (!file.exists(entrada)) stop('Falta objeto A06: ', entrada)
figs <- sprintf('figures/A_Analisis_SingleCell/06_pca_umap_comparacion_mejorados/hvg%d', n)
docs <- sprintf('docs/A_Analisis_SingleCell/06_pca_umap_comparacion/hvg%d', n)
dir.create(figs, recursive = TRUE, showWarnings = FALSE)
dir.create(docs, recursive = TRUE, showWarnings = FALSE)
cat('[A06b] Abriendo objeto A06, HVG ', n, '\n', sep = '')
obj <- readRDS(entrada)
dimensiones <- as.integer(dim(obj))
if (length(dimensiones) != 2L || !all(dimensiones == c(29733L, 100064L))) {
  stop('Dimensiones distintas a las esperadas: ', paste(dimensiones, collapse = ' x '))
}
if (!all(c('pca', 'umap') %in% SeuratObject::Reductions(obj))) {
  stop('El objeto no contiene las reducciones PCA y UMAP de A06')
}

elbow <- Seurat::ElbowPlot(obj, ndims = 30) +
  ggplot2::ggtitle(paste0('GSE176078 | PCA: 30 componentes | ', n, ' HVG'))
guardar(formato(elbow), file.path(figs, '01_elbow_pca_legible.png'), 10, 6)

emb <- SeuratObject::Embeddings(obj, reduction = 'umap')
if (ncol(emb) < 2L || nrow(emb) != ncol(obj)) stop('UMAP tiene dimensiones invalidas')
md <- obj[[]]
if (!all(rownames(emb) %in% rownames(md))) stop('Las celulas UMAP no coinciden con metadata')
md <- md[rownames(emb), , drop = FALSE]
req_md <- c('celltype_major', 'Patient', 'subtype')
if (!all(req_md %in% names(md))) stop('Faltan columnas de metadata: ', paste(setdiff(req_md, names(md)), collapse=', '))
ids <- as.character(SeuratObject::Idents(obj)[rownames(emb)])
if (anyNA(ids)) stop('No se pudieron asignar los clusters a todas las celulas')
if (anyNA(md[, req_md])) stop('Existen grupos NA: revisar anotaciones antes de graficar')

umap <- data.frame(
  UMAP_1 = as.numeric(emb[, 1]),
  UMAP_2 = as.numeric(emb[, 2]),
  celltype_major = as.character(md$celltype_major),
  Patient = as.character(md$Patient),
  subtype = as.character(md$subtype),
  cluster = ids,
  check.names = FALSE
)

# Identical categorical colors between the 2000 and 3000 analyses.
pal_tipos <- c(
  'B-cells' = '#0072B2', 'CAFs' = '#E69F00',
  'Cancer Epithelial' = '#D55E00', 'Endothelial' = '#009E73',
  'Myeloid' = '#56B4E9', 'Normal Epithelial' = '#CC79A7',
  'Plasmablasts' = '#6A3D9A', 'PVL' = '#999933', 'T-cells' = '#E31A1C'
)
pal_subtipo <- c('ER+' = '#E76F51', 'HER2+' = '#009E73', 'TNBC' = '#3C78D8')
# The 26 donors and up to 34 clusters require more colors than short qualitative palettes.
donantes <- sort(unique(umap$Patient))
pal_donante <- stats::setNames(grDevices::hcl.colors(length(donantes), 'Dynamic'), donantes)
pal_clusters <- stats::setNames(grDevices::hcl.colors(34, 'Dynamic'), as.character(0:33))

hacer_umap <- function(columna, titulo, nombre, colores, dos_cols = FALSE) {
  niveles <- if (columna == 'cluster') {
    as.character(sort(unique(as.integer(umap$cluster))))
  } else {
    sort(unique(as.character(umap[[columna]])))
  }
  if (!all(niveles %in% names(colores))) {
    stop('La paleta no cubre todas las categorias de ', columna,
         ': ', paste(setdiff(niveles, names(colores)), collapse = ', '))
  }
  df <- umap
  df$grupo <- factor(df[[columna]], levels = niveles)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP_1, y = UMAP_2, colour = grupo)) +
    ggplot2::geom_point(size = 0.14, alpha = 0.55, shape = 16, stroke = 0) +
    ggplot2::scale_color_manual(values = colores, breaks = niveles, drop = FALSE) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = paste0('GSE176078 | ', n, ' HVG | ', titulo),
                  color = titulo, x = 'UMAP 1', y = 'UMAP 2') +
    ggplot2::guides(colour = ggplot2::guide_legend(
      ncol = if (dos_cols) 2L else 1L,
      byrow = TRUE,
      override.aes = list(size = 4.2, alpha = 1, shape = 16)
    )) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = 'white', color = NA),
      panel.background = ggplot2::element_rect(fill = 'white', color = NA),
      plot.title = ggplot2::element_text(face = 'bold', size = 15),
      legend.title = ggplot2::element_text(face = 'bold', size = 13),
      legend.text = ggplot2::element_text(size = 11),
      legend.key = ggplot2::element_rect(fill = 'white', color = NA),
      legend.key.height = grid::unit(0.63, 'cm'),
      legend.key.width = grid::unit(0.78, 'cm'),
      legend.spacing.y = grid::unit(0.02, 'cm'),
      legend.box.margin = ggplot2::margin(l = 13)
    )
  guardar(p, file.path(figs, nombre),
          ancho = if (dos_cols) 16 else 13, alto = if (dos_cols) 10 else 8)
}

hacer_umap('celltype_major', 'Tipo celular', '02_umap_tipo_celular_legible.png', pal_tipos)
hacer_umap('cluster', 'Cluster Seurat', '03_umap_clusters_legible.png', pal_clusters, dos_cols = TRUE)
hacer_umap('Patient', 'Donante', '04_umap_donante_legible.png', pal_donante, dos_cols = TRUE)
hacer_umap('subtype', 'Subtipo tumoral', '05_umap_subtipo_legible.png', pal_subtipo)

# Reproducir el diagnostico exploratorio de Normal Epithelial, antes solo en terminal.
tabla <- as.data.frame(table(Cluster = umap$cluster, Tipo = umap$celltype_major),
                       stringsAsFactors = FALSE)
conteos <- xtabs(Freq ~ Cluster + Tipo, data = tabla)
dominante <- apply(conteos, 1, function(v) names(which.max(v)))
filas_normales <- tabla[tabla$Tipo == 'Normal Epithelial' & tabla$Freq > 0, , drop = FALSE]
filas_normales$tipo_dominante <- unname(dominante[filas_normales$Cluster])
filas_normales$coincide_dominante <- filas_normales$tipo_dominante == 'Normal Epithelial'
filas_normales <- filas_normales[order(-filas_normales$Freq, filas_normales$Cluster), , drop = FALSE]
write.csv(filas_normales, file.path(docs, '06_normal_epithelial_por_cluster.csv'), row.names = FALSE)

writeLines(c(
  sprintf('# A06b: mejoras de visualizacion, %d HVG', n),
  '- Solo reexporta los PCA/UMAP ya calculados en A06, sin recalcular estadisticas.',
  '- Se mantuvieron las coordenadas UMAP, asignacion de cluster y anotaciones.',
  '- Leyendas con simbolos grandes, texto legible, dos columnas para 26 donantes/34 clusters.',
  '- Paletas fijas entre 2000 y 3000 HVG para categorias equivalentes.',
  '- Todas las figuras se guardan en PNG con fondo blanco, sin alterar los originales.',
  '- 06_normal_epithelial_por_cluster.csv reproduce el diagnostico exploratorio.',
  '- Interpretacion: predominio en un cluster no equivale a malignidad ni error de etiqueta.'
), file.path(docs, '07_metodologia_figuras_mejoradas.md'))
writeLines(capture.output(sessionInfo()), file.path(docs, '08_sessionInfo_figuras_mejoradas.txt'))
cat('[A06b] COMPLETADO HVG ', n, '; figuras y diagnostico guardados\n', sep = '')
