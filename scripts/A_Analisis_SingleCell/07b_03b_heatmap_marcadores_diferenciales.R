# Bioinformatica II | A/07b03b | Heatmap exploratorio de marcadores DE por cluster
# Fuente: A/07b02 FindAllMarkers (top 3 positivos por cluster) + objeto A07b01.
# Uso desde raiz: Rscript --vanilla scripts/A_Analisis_SingleCell/07b_03b_heatmap_marcadores_diferenciales.R
# NO recalcula DE, normalizacion, PCA, UMAP ni clustering; NO modifica el objeto original.
options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")
set.seed(42)
stopifnot(file.exists("README.md"))
paquetes <- c("Seurat", "SeuratObject", "BPCells", "ggplot2")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))

base <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(base)) base <- file.path("data", "processed")
entrada <- file.path(base, "GSE176078", "seurat_a07b_rowmajor_hvg2000.rds")
top_file <- "docs/A_Analisis_SingleCell/07b_marcadores_diferenciales/06_top3_por_cluster.csv"
docs <- "docs/A_Analisis_SingleCell/07b_heatmap_diferenciales"
figs <- "figures/A_Analisis_SingleCell/07b_heatmap_diferenciales"
fig_cel <- file.path(figs, "01_heatmap_top3_32_clusters.png")
fig_prom <- file.path(figs, "02_heatmap_promedio_muestra_por_cluster.png")
if (!file.exists(entrada) || !file.exists(top_file)) {
  stop("Faltan los resultados A07b01/A07b02: ", entrada, " o ", top_file)
}
# Proteccion ante sobrescritura parcial: inspeccionar antes de reejecutar.
if (file.exists(fig_cel) || file.exists(fig_prom)) {
  stop("Alguna figura de salida ya existe. Revisar ejecucion anterior antes de repetir")
}
for (p in c(docs, figs)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

top <- utils::read.csv(top_file, stringsAsFactors = FALSE, check.names = FALSE)
requeridas <- c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "delta_pct")
if (!all(requeridas %in% names(top))) {
  stop("Columnas inesperadas en top3: ", paste(setdiff(requeridas, names(top)), collapse = ", "))
}
top$cluster <- as.character(top$cluster)
top$gene <- as.character(top$gene)
niveles <- as.character(0:31)
conteo <- table(factor(top$cluster, levels = niveles))
if (nrow(top) != 96L || any(conteo != 3L) || anyNA(top$cluster) ||
    anyNA(top$gene) || any(top$gene == "") || anyDuplicated(paste(top$cluster, top$gene))) {
  stop("Se esperaban exactamente 3 genes distintos por cada uno de los 32 clusters")
}
if (any(!is.finite(top$avg_log2FC) | top$avg_log2FC < 0.5 |
        !is.finite(top$delta_pct) | top$delta_pct < 0.1 |
        !is.finite(top$p_val_adj) | top$p_val_adj >= 0.05)) {
  stop("El archivo top3 no cumple los filtros documentados A07b02")
}
# Conservar orden del archivo, que agrupa por cluster en A07b02.
top <- top[order(match(top$cluster, niveles)), , drop = FALSE]
genes <- unique(top$gene)
cat("[A07b03b] Filas top3:", nrow(top), " | genes unicos:", length(genes), "\n")

obj <- readRDS(entrada)
stopifnot(inherits(obj, "Seurat"), identical(as.integer(dim(obj)), c(29733L, 100064L)))
SeuratObject::DefaultAssay(obj) <- "RNA"
if (!all(genes %in% rownames(obj))) {
  stop("Genes top3 ausentes en Seurat: ", paste(setdiff(genes, rownames(obj)), collapse = ", "))
}
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(mat, "IterableMatrix") ||
    !identical(as.character(BPCells::storage_order(mat)), "row")) {
  stop("RNA/data no es BPCells row-major: revisar A07b01")
}
identidades <- SeuratObject::Idents(obj)
ident_chr <- as.character(identidades)
names(ident_chr) <- colnames(obj)
if (!setequal(unique(ident_chr), niveles)) stop("No se encuentran los 32 clusters")
por_cluster <- split(names(ident_chr), factor(ident_chr, levels = niveles))
set.seed(42)
seleccion <- unlist(lapply(por_cluster, function(ids) {
  sample(ids, size = min(50L, length(ids)))
}), use.names = FALSE)
if (anyDuplicated(seleccion) || !all(seleccion %in% colnames(obj))) {
  stop("Muestreo de celulas invalido")
}
cat("[A07b03b] Celulas seleccionadas para graficar:", length(seleccion), "\n")

# Subconjunto pequeno; ScaleData se aplica SOLO a genes seleccionados y celulas muestreadas.
pequeno <- subset(obj, cells = seleccion)
rm(obj, mat)
invisible(gc(verbose = FALSE))
SeuratObject::DefaultAssay(pequeno) <- "RNA"
SeuratObject::Idents(pequeno) <- factor(
  as.character(SeuratObject::Idents(pequeno)), levels = niveles)
pequeno <- Seurat::ScaleData(pequeno, assay = "RNA", features = genes,
                             do.center = TRUE, do.scale = TRUE,
                             scale.max = 10, verbose = FALSE)
mat_z <- SeuratObject::LayerData(pequeno, assay = "RNA", layer = "scale.data")
if (!all(genes %in% rownames(mat_z))) stop("Faltan genes escalados")
# Solo se densifica <= 96 x 1572; NUNCA la matriz original de 29733 x 100064.
z <- as.matrix(mat_z[genes, , drop = FALSE])
if (!all(is.finite(z))) stop("Valores escalados faltantes o no finitos")
if (!setequal(colnames(z), seleccion)) stop("Muestra y matriz escalada no coinciden")

p <- Seurat::DoHeatmap(pequeno, features = genes, assay = "RNA",
                       slot = "scale.data", group.by = "ident",
                       raster = FALSE, label = TRUE, size = 4,
                       disp.min = -2.5, disp.max = 2.5) +
  ggplot2::labs(
    title = "GSE176078 | Top 3 marcadores por cluster (A/07b02)",
    subtitle = paste0(length(genes), " genes unicos de 96 asociaciones; <=50 celulas/cluster; z-scores")) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(size = 18, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 11),
    axis.text.y = ggplot2::element_text(size = 9),
    plot.margin = ggplot2::margin(12, 16, 12, 12)
  )
ggplot2::ggsave(fig_cel, plot = p, width = 25, height = 23,
                units = "in", dpi = 170, bg = "white", limitsize = FALSE)
cat("[A07b03b] Heatmap individual guardado:", fig_cel, "\n")

# Matriz resumida: promedio de z-score entre SOLO las celulas MUESTREADAS del cluster.
# No es pseudobulk ni expresion media del conjunto completo.
cl <- as.character(SeuratObject::Idents(pequeno)[colnames(z)])
if (anyNA(cl) || !setequal(unique(cl), niveles)) stop("Identidades de submuestra invalidas")
promedios <- vapply(niveles, function(k) {
  rowMeans(z[, cl == k, drop = FALSE])
}, numeric(length(genes)))
rownames(promedios) <- genes
colnames(promedios) <- niveles
df <- expand.grid(gene = genes, cluster = niveles, stringsAsFactors = FALSE)
df$mean_z <- as.vector(promedios)
df$gene <- factor(df$gene, levels = rev(genes))
df$cluster <- factor(df$cluster, levels = niveles)

p_prom <- ggplot2::ggplot(df, ggplot2::aes(x = cluster, y = gene, fill = mean_z)) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_gradient2(low = "#a50f15", mid = "#f7f7f7",
                                high = "#006d2c", midpoint = 0,
                                name = "z-score medio") +
  ggplot2::labs(
    title = "GSE176078 | Perfil de los marcadores diferenciales por cluster",
    subtitle = "Media de z-scores en la submuestra (hasta 50 celulas/cluster), NO pseudobulk",
    x = "Cluster Seurat", y = "Gen marcador"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 17),
    axis.text.x = ggplot2::element_text(angle = 0, size = 8),
    axis.text.y = ggplot2::element_text(size = 8),
    panel.grid = ggplot2::element_blank()
  )
ggplot2::ggsave(fig_prom, plot = p_prom, width = 17, height = 23,
                units = "in", dpi = 180, bg = "white", limitsize = FALSE)
cat("[A07b03b] Heatmap promedios guardado:", fig_prom, "\n")

utils::write.csv(top, file.path(docs, "01_top3_por_cluster_utilizados.csv"), row.names = FALSE)
utils::write.csv(data.frame(gene = genes, orden = seq_along(genes)),
                 file.path(docs, "02_genes_unicos.csv"), row.names = FALSE)
utils::write.csv(data.frame(celula = seleccion, cluster = ident_chr[seleccion]),
                 file.path(docs, "03_celulas_visualizadas.csv"), row.names = FALSE)
utils::write.csv(data.frame(
  n_clusters = 32L, n_asociaciones = nrow(top), n_genes_unicos = length(genes),
  n_celulas_graficadas = length(seleccion), max_por_cluster = 50L,
  semilla = 42L, min_pct_DE = 0.10, logfc_threshold_DE = 0.25,
  max_cells_per_ident_DE = 1500L, p_adj_top3_max = 0.05,
  log2FC_top3_min = 0.5, delta_pct_top3_min = 0.1,
  comparacion = "cluster vs resto; sin ajuste por donante",
  expresion_heatmap = "z-score en submuestra, no conteos UMI ni pseudobulk",
  stringsAsFactors = FALSE), file.path(docs, "04_parametros_resumen.csv"), row.names = FALSE)
utils::write.csv(data.frame(gene = rownames(promedios), promedios,
                            check.names = FALSE),
                 file.path(docs, "05_promedio_zscore_submuestra.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs, "06_sessionInfo.txt"))
writeLines(c(
  "# Objetivo A/07b03b - heatmap de marcadores diferenciales", "",
  "- Fuente: 06_top3_por_cluster.csv (A07b02; FindAllMarkers exploratorio)",
  "- El resultado diferencial usa only.pos=TRUE, min.pct=0.10, logfc.threshold=0.25,",
  "  test.use=wilcox, max.cells.per.ident=1500, semilla 42, RNA/data BPCells row.",
  "- Para el top3 se aplico Bonferroni p_val_adj<0.05, avg_log2FC>=0.5 y delta_pct>=0.10.",
  "- Se esperan 3 filas por cluster (96 asociaciones); los genes repetidos se muestran una vez.",
  "- Se eligen hasta 50 celulas por cluster con semilla 42, sin modificar datos originales.",
  "- Solo la submuestra y los genes del heatmap se escalan (ScaleData).",
  "- Grafico 01 = celulas individuales; grafico 02 = media de z-scores en muestra.",
  "- Promedio de z-scores NO es pseudobulk ni estima la expresion media de todas las celulas.",
  "- Exploratorio; no validacion por donante; no identifica malignidad por si solo.",
  "- No utiliza donantes de prueba para seleccionar marcadores del futuro modelo B.",
  "  La referencia B se desarrollara por separado SOLO con donantes train."
), file.path(docs, "07_metodologia.md"))
cat("[A07b03b] COMPLETADO. Figuras en", figs, "; tablas en", docs, "\n")
