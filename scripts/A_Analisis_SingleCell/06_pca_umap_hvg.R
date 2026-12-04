# Bioinformatica II - A/06 - PCA/Clusters/UMAP; dos comparaciones independientes.
# Uso: Rscript scripts/A_Analisis_SingleCell/06_pca_umap_hvg.R 2000
#      Rscript scripts/A_Analisis_SingleCell/06_pca_umap_hvg.R 3000
# Cada ejecucion empieza del mismo objeto NORMALIZADO. Solo cambian las HVG.
# Exploracion descriptiva: NO optimiza los genes del modelo de referencia B.

options(stringsAsFactors = FALSE, scipen = 999, bitmapType = 'cairo')
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c('2000', '3000'))
  stop('Uso: Rscript .../06_pca_umap_hvg.R 2000|3000')
n <- as.integer(args[1]); set.seed(42)
local_pca <- Sys.getenv('A06_LOCAL') == '1'
if (local_pca && n != 2000L) stop('PCA local solo para 2000 HVG')
stopifnot(file.exists('README.md'))
req <- c('Seurat', 'SeuratObject', 'BPCells', 'ggplot2')
missing <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop('Faltan: ', paste(missing, collapse = ', '))
root <- Sys.getenv('RNASEQ_DATA_DIR', unset = '')
if (!nzchar(root)) root <- file.path('data', 'processed')
root <- file.path(root, 'GSE176078')
input <- if (local_pca) {
  file.path(root, 'contingencia_local', 'seurat_a06a_pca_local.rds')
} else {
  file.path(root, 'seurat_normalizado_hvg_2000_3000.rds')
}
list_file <- sprintf('docs/A_Analisis_SingleCell/05_comparacion_hvg/%02d_hvg_%d.csv',
                     if (n == 2000) 1 else 2, n)
if (!file.exists(input) || !file.exists(list_file))
  stop('Primero completar A/05: faltan objeto normalizado o tabla de genes.')
docs <- sprintf('docs/A_Analisis_SingleCell/06_pca_umap_comparacion/hvg%d', n)
figs <- sprintf('figures/A_Analisis_SingleCell/06_pca_umap_comparacion/hvg%d', n)
if (local_pca) {
  docs <- 'docs/A_Analisis_SingleCell/contingencia_local/06_pca_umap'
  figs <- 'figures/A_Analisis_SingleCell/contingencia_local/06_pca_umap'
  stopifnot(!file.exists(file.path(root, 'contingencia_local', 'seurat_a06_hvg2000_local.rds')))
}
for (p in c(docs, figs)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

cat('[A06] Leyendo objeto normalizado. HVG = ', n, '\n', sep = '')
obj <- readRDS(input)
stopifnot(inherits(obj, 'Seurat'))
dim_reales <- as.integer(dim(obj))
cat('[A06] Dimensiones: ',
    paste(dim_reales, collapse = ' x '), '\n', sep = '')
stopifnot(
  length(dim_reales) == 2L,
  all(dim_reales == c(29733L, 100064L))
)
SeuratObject::DefaultAssay(obj) <- 'RNA'
stopifnot('data' %in% SeuratObject::Layers(obj[['RNA']]))
hvg <- read.csv(list_file, stringsAsFactors = FALSE)$gene
stopifnot(length(hvg) == n, anyDuplicated(hvg) == 0L, all(hvg %in% rownames(obj)))
SeuratObject::VariableFeatures(obj) <- hvg

# Se escalan SOLO las HVG; no se densifica toda la matriz gen x celula.
cat('[A06] ScaleData / RunPCA\n')
if (!local_pca) {
obj <- Seurat::ScaleData(obj, features = hvg, verbose = TRUE)
obj <- Seurat::RunPCA(obj, features = hvg, npcs = 30, approx = TRUE,
                      seed.use = 42, verbose = FALSE)
} else {
  stopifnot('pca' %in% SeuratObject::Reductions(obj))
  pca_local <- SeuratObject::Embeddings(obj, 'pca')
  stopifnot(identical(as.integer(dim(pca_local)), c(100064L, 30L)))
  stopifnot(all(is.finite(pca_local)))
  cat('[A06] Reutilizando PCA local previamente calculado\n')
}
p <- Seurat::ElbowPlot(obj, ndims = 30) + ggplot2::ggtitle(paste0('Elbow PCA, HVG=', n))
ggplot2::ggsave(file.path(figs, '01_elbow_pca.png'), plot = p, width = 8, height = 5, dpi = 150)

cat('[A06] FindNeighbors / FindClusters / RunUMAP\n')
obj <- Seurat::FindNeighbors(obj, dims = 1:20, verbose = FALSE)
obj <- Seurat::FindClusters(obj, resolution = 0.5, random.seed = 42, verbose = FALSE)
obj <- Seurat::RunUMAP(obj, dims = 1:20, n.neighbors = 30,
                       min.dist = 0.3, seed.use = 42, verbose = FALSE)

umap <- as.data.frame(Seurat::Embeddings(obj, reduction = 'umap'))
stopifnot(ncol(umap) >= 2L, nrow(umap) == ncol(obj))
colnames(umap)[1:2] <- c('UMAP_1', 'UMAP_2')
md <- obj[[]]
umap$celltype_major <- as.factor(md$celltype_major)
umap$Patient <- as.factor(md$Patient)
umap$cluster <- as.factor(as.character(SeuratObject::Idents(obj)))
if ('subtype' %in% names(md)) umap$subtype <- as.factor(md$subtype)

plot_umap <- function(group, name, legend = TRUE) {
  p <- ggplot2::ggplot(umap, ggplot2::aes(x = UMAP_1, y = UMAP_2,
                           color = .data[[group]])) +
    ggplot2::geom_point(alpha = 0.55, size = 0.11) +
    ggplot2::coord_equal() + ggplot2::theme_classic(base_size = 11) +
    ggplot2::labs(title = sprintf('GSE176078 - HVG %d - %s', n, group), color = group)
  if (!legend) p <- p + ggplot2::theme(legend.position = 'none')
  ggplot2::ggsave(file.path(figs, name), plot = p, width = 11, height = 7, dpi = 160)
}
plot_umap('celltype_major', '02_umap_tipo_celular.png')
plot_umap('cluster', '03_umap_clusters.png')
plot_umap('Patient', '04_umap_donante.png')
if ('subtype' %in% names(umap)) plot_umap('subtype', '05_umap_subtipo.png')

write.csv(as.data.frame(table(Cluster = umap$cluster, Tipo = umap$celltype_major)),
          file.path(docs, '01_clusters_por_tipo.csv'), row.names = FALSE)
write.csv(as.data.frame(table(Donante = umap$Patient, Cluster = umap$cluster)),
          file.path(docs, '02_clusters_por_donante.csv'), row.names = FALSE)
write.csv(data.frame(n_hvg = n, n_pcs = 30, pcs_usadas = '1:20',
                     resolution = 0.5, umap_n_neighbors = 30,
                     umap_min_dist = 0.3, semilla = 42, n_clusters =
                     length(unique(umap$cluster)), n_celulas = nrow(umap)),
          file.path(docs, '03_parametros_resumen.csv'), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs, '04_sessionInfo.txt'))
writeLines(c(
  sprintf('# A/06 PCA, clustering y UMAP: %d HVG', n), '',
  '- Se parte del mismo objeto A/05 normalizado y de conteos crudos preservados.',
  sprintf('- Diferencia frente a la otra ejecucion: %d HVG.', n),
  '- ScaleData solo sobre HVG; RunPCA(30 PCs, aprox=TRUE).',
  '- Vecinos y UMAP PCs 1:20, resolution 0.5, n.neighbors 30, min.dist 0.3.',
  '- Se revisan el tipo celular original, clúster, donante y subtipo.',
  '- El UMAP es descriptivo; no se elige el numero HVG solo por estetica.',
  '- Las tablas en docs son agregadas; las coordenadas y objeto grande quedan locales.'
), file.path(docs, '05_metodologia.md'))

# Guardar solo objeto final por alternativa en data/processed. No subir a Git.
path <- if (local_pca) {
  file.path(root, 'contingencia_local', 'seurat_a06_hvg2000_local.rds')
} else {
  file.path(root, sprintf('seurat_a06_hvg%d.rds', n))
}
tmp <- paste0(path, '.tmp')
if (file.exists(tmp)) file.remove(tmp)
cat('[A06] Guardando objeto ', n, '\n')
saveRDS(obj, tmp, compress = 'gzip')
if (!file.rename(tmp, path)) stop('No se pudo guardar: ', path)
cat('[A06] COMPLETADO HVG ', n, ' - ', path, '\n', sep = '')
if (local_pca) {
  writeLines(c('Windows: PCA recuperado desde A06a local.',
    'No se recalcularon ScaleData ni PCA en esta ejecucion.'),
    file.path(docs, '06_nota_contingencia_local.txt'))
}
