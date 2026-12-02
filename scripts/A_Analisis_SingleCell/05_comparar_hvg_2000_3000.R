# Bioinformatica II - A/05 - Normalizacion y comparacion HVG 2000 / 3000
# Basado en el flujo docente de Noemi Gomez, adaptado a 100064 celulas y BPCells.
# IMPORTANTISIMO: NO filtra celulas, NO sobrescribe el objeto QC ni los conteos.
# Elige 2000 y 3000 HVG usando UN MISMO ranking (vst) de 3000.
# Esto es exploratorio para A. Los genes del modelo B se escogeran solo con train.

options(stringsAsFactors = FALSE, scipen = 999, bitmapType = 'cairo')
set.seed(42)
stopifnot(file.exists('README.md'))
req <- c('Seurat', 'SeuratObject', 'BPCells', 'ggplot2')
missing <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop('Faltan paquetes: ', paste(missing, collapse = ', '))

data_root <- Sys.getenv('RNASEQ_DATA_DIR', unset = '')
if (!nzchar(data_root)) data_root <- file.path('data', 'processed')
base <- file.path(data_root, 'GSE176078')
input <- file.path(base, 'seurat_qc_inicial.rds')
output <- file.path(base, 'seurat_normalizado_hvg_2000_3000.rds')
docs <- 'docs/A_Analisis_SingleCell/05_comparacion_hvg'
figs <- 'figures/A_Analisis_SingleCell/05_comparacion_hvg'
for (d in c(base, docs, figs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(input)) stop('Falta A/02: ', input)

cat('[A05] Leyendo Seurat QC\n')
obj <- readRDS(input)
stopifnot(inherits(obj, 'Seurat'))

dimensiones <- as.integer(dim(obj))
esperadas <- c(29733L, 100064L)

cat('[A05] Dimensiones reales:',
    paste(dimensiones, collapse = ' x '), '\\n')

if (length(dimensiones) != 2L ||
    !all(dimensiones == esperadas)) {
  stop('Dimensiones inesperadas. Esperadas: ',
       paste(esperadas, collapse = ' x '))
}

cat('[A05] Dimensiones verificadas correctamente\n')
SeuratObject::DefaultAssay(obj) <- 'RNA'
md <- obj[[]]
stopifnot(all(c('Patient', 'celltype_major') %in% names(md)))
stopifnot(length(unique(as.character(md$Patient))) == 26L)
stopifnot(length(unique(as.character(md$celltype_major))) == 9L)
stopifnot('counts' %in% SeuratObject::Layers(obj[['RNA']]))

# Solo comprobar acceso a una pequenisima muestra de la capa original.
raw <- SeuratObject::LayerData(obj, assay = 'RNA', layer = 'counts')
stopifnot(all(is.finite(as.matrix(raw[seq_len(3), seq_len(3), drop = FALSE]))))
rm(raw)

cat('[A05] NormalizeData(LogNormalize, 10000) UNA sola vez\n')
obj <- Seurat::NormalizeData(obj, assay = 'RNA',
  normalization.method = 'LogNormalize', scale.factor = 10000, verbose = TRUE)
stopifnot(all(c('counts', 'data') %in% SeuratObject::Layers(obj[['RNA']])))

cat('[A05] Ranking HVG (vst, maximo 3000) UNA sola vez\n')
obj <- Seurat::FindVariableFeatures(obj, assay = 'RNA',
  selection.method = 'vst', nfeatures = 3000, verbose = FALSE)
hvg3000 <- SeuratObject::VariableFeatures(obj)
stopifnot(length(hvg3000) == 3000L, anyDuplicated(hvg3000) == 0L)
hvg2000 <- head(hvg3000, 2000L)
stopifnot(length(setdiff(hvg2000, hvg3000)) == 0L)

write.csv(data.frame(gene = hvg2000, rank = seq_along(hvg2000)),
  file.path(docs, '01_hvg_2000.csv'), row.names = FALSE)
write.csv(data.frame(gene = hvg3000, rank = seq_along(hvg3000)),
  file.path(docs, '02_hvg_3000.csv'), row.names = FALSE)
write.csv(data.frame(gene = hvg3000[2001:3000], rank = 2001:3000),
  file.path(docs, '03_genes_adicionales_3000.csv'), row.names = FALSE)
write.csv(data.frame(
  alternativa = c('HVG_2000', 'HVG_3000'), n_genes = c(2000L, 3000L),
  n_celulas = rep(ncol(obj), 2), n_donantes = 26L,
  normalizacion = 'LogNormalize', factor_escala = 10000L,
  seleccion = 'vst', semilla = 42L),
  file.path(docs, '04_comparacion_configuraciones.csv'), row.names = FALSE)

# Producir figuras de inmediato: se pueden bajar mientras termina de guardarse RDS.
cat('[A05] Generando PNG comparativos\n')
set.seed(42)
cells <- sample(colnames(obj), 200L)
genes <- head(hvg3000, 100L)
crudos <- SeuratObject::LayerData(obj, assay = 'RNA', layer = 'counts', features = genes, cells = cells)
normal <- SeuratObject::LayerData(obj, assay = 'RNA', layer = 'data', features = genes, cells = cells)
x <- as.numeric(as.matrix(crudos)); y <- as.numeric(as.matrix(normal))
rm(crudos, normal)
# Valores positivos: los ceros se conservan en los datos pero se ocultan en histogramas.
x <- x[x > 0]; y <- y[y > 0]
png(file.path(figs, '01_antes_despues_mismos_100_genes_200_celulas.png'),
    width = 1450, height = 680, res = 135)
par(mfrow = c(1, 2), mar = c(4, 4, 4, 1))
hist(log1p(x), breaks = 60, main = 'Antes: log1p(UMI crudos)',
     xlab = 'log1p(UMI), conteos positivos', col = 'grey70', border = 'white')
hist(y, breaks = 60, main = 'Despues: LogNormalize',
     xlab = 'Expresion normalizada, valores positivos', col = 'steelblue', border = 'white')
dev.off()

SeuratObject::VariableFeatures(obj) <- hvg2000
p2000 <- Seurat::VariableFeaturePlot(obj) + ggplot2::ggtitle('HVG exploratorios: 2000')
ggplot2::ggsave(file.path(figs, '02_variable_features_2000.png'),
                p2000, width = 9, height = 6, dpi = 150)
SeuratObject::VariableFeatures(obj) <- hvg3000
p3000 <- Seurat::VariableFeaturePlot(obj) + ggplot2::ggtitle('HVG exploratorios: 3000')
ggplot2::ggsave(file.path(figs, '03_variable_features_3000.png'),
                p3000, width = 9, height = 6, dpi = 150)

writeLines(c(
  '# A/05: comparacion de 2000 vs 3000 HVG', '',
  '- Fuente: GSE176078, conteos UMI originales, objeto Seurat A/02.',
  '- Se aplico LogNormalize(scale.factor=10000) una sola vez.',
  '- Se genero un ranking de 3000 genes variables con vst.',
  '- Alternativa 2000 = los primeros 2000 del mismo ranking.',
  '- Alternativa 3000 = los 3000 del ranking.',
  '- Solo la representacion exploratoria del objetivo A utiliza estas listas.',
  '- No se borraron celulas, genes ni la capa counts.',
  '- La comparacion de utilidad biologica se completara en A/06 con PCA/UMAP,',
  '  anotaciones, relacion con donantes y coherencia de grupos.',
  '- Los genes de la referencia B se seleccionaran de nuevo SOLO con train.',
  '- Histogramas: muestra aleatoria de 200 celulas x 100 HVG, valores positivos;',
  '  no representan necesariamente la distribucion de todo el dataset.',
  '- El objeto normalizado grande queda en data/processed y no se sube a Git.'
), file.path(docs, '05_metodologia_A05.md'))
writeLines(capture.output(sessionInfo()), file.path(docs, '06_sessionInfo.txt'))

cat('[A05] Guardando objeto (puede tomar un tiempo)\n')
tmp <- paste0(output, '.tmp')
if (file.exists(tmp)) file.remove(tmp)
saveRDS(obj, tmp, compress = 'gzip')
if (!file.rename(tmp, output)) stop('No se pudo guardar: ', output)
cat('[A05] COMPLETADO. Objeto: ', output, '\n', sep = '')
