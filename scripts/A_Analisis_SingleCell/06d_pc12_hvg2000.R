# BIOINFORMATICA II | GSE176078 | A/06d: 2.000 HVG, PC 1-12
# No recalcula normalizacion, HVG, ScaleData ni PCA.
# Recalcula unicamente vecinos, clusters y UMAP desde PCA ya existente.
# No modifica los objetos de 20 PC ni los conteos originales (BPCells).
# Ejecutar unicamente en nodo de computo de Kutral via Slurm.

options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")
for (p in c("Seurat", "SeuratObject", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Falta paquete: ", p)
}

raiz_datos <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(raiz_datos)) raiz_datos <- file.path("data", "processed")
raiz_datos <- file.path(raiz_datos, "GSE176078")
entrada <- file.path(raiz_datos, "seurat_a06_hvg2000.rds")
salida_obj <- file.path(raiz_datos, "seurat_a06_hvg2000_pc12.rds")
salida_docs <- "docs/A_Analisis_SingleCell/06d_pc12_hvg2000"
salida_fig <- "figures/A_Analisis_SingleCell/06d_pc12_hvg2000"
for (p in c(salida_docs, salida_fig)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(entrada)) stop("Falta el objeto A/06 con 2.000 HVG: ", entrada)

cat("[A06d] Leyendo objeto A/06, HVG 2000, PC 1-20 (sin modificarlo)\n")
obj <- readRDS(entrada)
if (!inherits(obj, "Seurat")) stop("La entrada no es un objeto Seurat")
SeuratObject::DefaultAssay(obj) <- "RNA"
if (!identical(as.integer(dim(obj)), c(29733L, 100064L))) {
  stop("Dimensiones inesperadas: ", paste(dim(obj), collapse = " x "))
}
md <- obj[[]]
campos <- c("celltype_major", "Patient", "subtype")
if (!all(campos %in% names(md))) stop("Faltan metadatos: ", paste(setdiff(campos, names(md)), collapse = ", "))
if (anyNA(md[, campos, drop = FALSE])) stop("Hay metadatos faltantes en las variables de agrupacion")
pca <- SeuratObject::Embeddings(obj[["pca"]])
if (ncol(pca) < 30L || !identical(rownames(pca), colnames(obj))) {
  stop("El PCA anterior no contiene 30 PC o no coincide con el orden de las celulas")
}
if (length(SeuratObject::VariableFeatures(obj)) != 2000L) {
  stop("El objeto no tiene exactamente 2000 genes variables")
}
if (is.null(obj[["umap"]])) stop("Falta UMAP previo de 20 PC para la auditoria")

# Capturar agrupaciones anteriores para compararlas con PC12 (sin entrenar ni optimizar marcadores).
clusters20 <- as.character(SeuratObject::Idents(obj))
tipo <- as.character(md$celltype_major)
donante <- as.character(md$Patient)
subtipo <- as.character(md$subtype)

cat("[A06d] Recalculando FindNeighbors (PC 1-12)\n")
obj <- Seurat::FindNeighbors(obj, reduction = "pca", dims = 1:12, verbose = FALSE)
cat("[A06d] Recalculando FindClusters (resolution 0.5; seed 42)\n")
obj <- Seurat::FindClusters(obj, resolution = 0.5, random.seed = 42, verbose = FALSE)
cat("[A06d] Recalculando RunUMAP (PC 1-12; vecinos 30; min.dist 0.3)\n")
obj <- Seurat::RunUMAP(obj, reduction = "pca", dims = 1:12,
                       n.neighbors = 30L, min.dist = 0.3,
                       seed.use = 42, verbose = FALSE)
clusters12 <- as.character(SeuratObject::Idents(obj))
umap <- SeuratObject::Embeddings(obj[["umap"]])
if (!identical(rownames(umap), colnames(obj)) || ncol(umap) < 2L) {
  stop("El nuevo UMAP no coincide con el orden de las celulas")
}
if (anyNA(clusters12) || any(!is.finite(umap[,1:2]))) stop("Grupos o coordenadas UMAP invalidos")

# Resumen cuantitativo identico para PC20 y PC12.
resumir <- function(etiqueta, clusters) {
  tab_tipo <- table(Cluster = clusters, Tipo = tipo)
  tab_donante <- table(Cluster = clusters, Donante = donante)
  max_tipo <- apply(tab_tipo, 1, max)
  max_donante <- apply(tab_donante, 1, max)
  n_clu <- rowSums(tab_tipo)
  dominantes_tipo <- colnames(tab_tipo)[max.col(tab_tipo, ties.method = "first")]
  normales_en_cancer <- if ("Normal Epithelial" %in% colnames(tab_tipo)) {
    sum(tab_tipo[dominantes_tipo == "Cancer Epithelial", "Normal Epithelial", drop = FALSE])
  } else NA_integer_
  data.frame(
    configuracion = etiqueta, n_celulas = length(clusters), n_clusters = nrow(tab_tipo),
    concordancia_dominante_tipo_pct = round(100 * sum(max_tipo) / length(clusters), 3),
    concordancia_dominante_donante_pct = round(100 * sum(max_donante) / length(clusters), 3),
    clusters_100cel_80pct_un_donante = sum(n_clu >= 100 & max_donante / n_clu >= 0.8),
    normal_en_clusters_dominados_cancer = normales_en_cancer,
    stringsAsFactors = FALSE)
}
resumen <- rbind(resumir("HVG2000_PC20_original", clusters20),
                 resumir("HVG2000_PC12_nuevo", clusters12))
write.csv(resumen, file.path(salida_docs, "01_comparacion_pc12_vs_pc20.csv"), row.names = FALSE)
write.csv(as.data.frame(table(Cluster = clusters12, Tipo = tipo)),
          file.path(salida_docs, "02_clusters_por_tipo_pc12.csv"), row.names = FALSE)
write.csv(as.data.frame(table(Cluster = clusters12, Donante = donante)),
          file.path(salida_docs, "03_clusters_por_donante_pc12.csv"), row.names = FALSE)
tamanos <- as.data.frame(table(Cluster = clusters12), stringsAsFactors = FALSE)
names(tamanos) <- c("Cluster", "Celulas")
write.csv(tamanos, file.path(salida_docs, "04_tamanos_clusters_pc12.csv"), row.names = FALSE)
param <- data.frame(
  parametro = c("fuente", "genes_variables", "pca_calculadas", "pca_usadas",
                "resolution", "umap_n_neighbors", "umap_min_dist", "semilla",
                "n_celulas", "n_clusters", "recalculo_NormalizeData",
                "recalculo_ScaleData", "recalculo_RunPCA"),
  valor = c(entrada, "2000", as.character(ncol(pca)), "1:12", "0.5", "30", "0.3",
            "42", as.character(ncol(obj)), as.character(length(unique(clusters12))),
            "NO", "NO", "NO"))
write.csv(param, file.path(salida_docs, "05_parametros_pc12.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(salida_docs, "06_sessionInfo.txt"))

# Figuras: distribucion de puntos con orden aleatorio, colores consistentes y leyendas visibles.
df <- data.frame(
  PC1 = pca[,1], PC2 = pca[,2], UMAP_1 = umap[,1], UMAP_2 = umap[,2],
  celltype_major = tipo, Patient = donante, subtype = subtipo,
  cluster = clusters12, stringsAsFactors = FALSE)
df <- df[sample.int(nrow(df)), , drop = FALSE]

pal_tipos <- c("B-cells"="#0072B2", "CAFs"="#E69F00", "Cancer Epithelial"="#D55E00",
               "Endothelial"="#009E73", "Myeloid"="#56B4E9",
               "Normal Epithelial"="#CC79A7", "Plasmablasts"="#6A3D9A",
               "PVL"="#999933", "T-cells"="#E31A1C")
pal_subtipo <- c("ER+"="#D55E00", "HER2+"="#009E73", "TNBC"="#2166AC")
# Paleta de donantes ordenada alfabeticamente.
pal_donantes <- stats::setNames(grDevices::hcl.colors(length(sort(unique(donante))), "Dark 3"),
                               sort(unique(donante)))
numeros_clusters <- sort(unique(as.integer(clusters12)))
if (anyNA(numeros_clusters)) stop("Identificadores de cluster no numericos")
niveles_clusters <- as.character(numeros_clusters)
pal_clusters <- stats::setNames(grDevices::hcl.colors(length(niveles_clusters), "Dynamic"), niveles_clusters)

estilo <- function() {
 ggplot2::theme_classic(base_size = 15) +
 ggplot2::theme(plot.title = ggplot2::element_text(size = 18, face = "bold"),
                axis.title = ggplot2::element_text(size = 14),
                axis.text = ggplot2::element_text(size = 11),
                legend.title = ggplot2::element_text(size = 13, face = "bold"),
                legend.text = ggplot2::element_text(size = 11),
                legend.key.height = grid::unit(0.64,"cm"),
                legend.key.width = grid::unit(0.75,"cm"),
                plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                panel.background = ggplot2::element_rect(fill = "white", colour = NA))
}
guardar <- function(p, nombre, w = 14, h = 9) {
  ff <- file.path(salida_fig, nombre)
  ggplot2::ggsave(filename = ff, plot = p, width = w, height = h,
                  units = "in", dpi = 190, bg = "white", limitsize = FALSE)
  cat("[A06d] Figura: ", ff, "\n", sep = "")
}
plot_puntos <- function(x, y, campo, paleta, titulo, archivo, dos_col = FALSE, igual = FALSE) {
  d <- df
  niveles <- if (campo == "cluster") niveles_clusters else names(paleta)
  d$grupo <- factor(d[[campo]], levels = niveles)
  if (anyNA(d$grupo)) stop("Faltan categorias o colores para: ", campo)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], colour = grupo)) +
    ggplot2::geom_point(size = 0.44, alpha = 0.9, shape = 16, stroke = 0) +
    ggplot2::scale_colour_manual(values = paleta, breaks = niveles, drop = TRUE) +
    ggplot2::labs(title = titulo, x = x, y = y, colour = campo) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = if(dos_col)2 else 1,
                        byrow = TRUE, override.aes = list(size=4.5,alpha=1))) + estilo()
  if (igual) p <- p + ggplot2::coord_equal()
  guardar(p, archivo, w = if(dos_col)17 else 14, h = if(dos_col)11 else 9)
}

cat("[A06d] Exportando PCA y figuras UMAP de PC12\n")
plot_puntos("PC1", "PC2", "celltype_major", pal_tipos,
 "GSE176078 | PCA (PC1 vs PC2) | HVG 2000, PC 1-12 para UMAP",
 "01_pca_pc1_pc2_tipos.png")
elbow <- Seurat::ElbowPlot(obj, ndims = 30) +
  ggplot2::geom_vline(xintercept = 12, colour = "#C0392B", linetype = "dashed") +
  ggplot2::labs(title = "GSE176078 | Elbow PCA | 2.000 HVG",
    subtitle = "Linea roja: PC12 elegido para vecinos, clusters y UMAP") + estilo()
guardar(elbow, "02_elbow_pc12_marcado.png", 11, 7)
plot_puntos("UMAP_1", "UMAP_2", "cluster", pal_clusters,
  sprintf("GSE176078 | Clustering (%d grupos) | 2.000 HVG | PC 1-12", length(niveles_clusters)),
  "03_umap_clusters_pc12.png", dos_col = TRUE, igual = TRUE)

centros <- do.call(rbind, lapply(split(df, df$cluster), function(g) {
  data.frame(cluster = g$cluster[[1]], UMAP_1 = stats::median(g$UMAP_1),
             UMAP_2 = stats::median(g$UMAP_2))
}))
centros$cluster <- factor(centros$cluster, levels = niveles_clusters)
df$cluster_f <- factor(df$cluster, levels = niveles_clusters)
pcl <- ggplot2::ggplot(df, ggplot2::aes(UMAP_1, UMAP_2, colour = cluster_f)) +
    ggplot2::geom_point(size = 0.44, alpha = 0.9, shape = 16, stroke = 0) +
    ggplot2::scale_colour_manual(values = pal_clusters) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE,
                  override.aes = list(size = 4.5, alpha = 1))) +
    ggplot2::coord_equal() +
    ggplot2::labs(title = "GSE176078 | Clusters numerados | 2.000 HVG | PC 1-12",
                  x = "UMAP 1", y = "UMAP 2", colour = "Cluster") + estilo()
if (requireNamespace("ggrepel", quietly = TRUE)) {
 pcl <- pcl + ggrepel::geom_label_repel(
   data = centros, ggplot2::aes(x = UMAP_1, y = UMAP_2, label = cluster),
   inherit.aes = FALSE, size = 3.4, fontface = "bold", fill = "white",
   color = "black", max.overlaps = Inf, seed = 42)
} else {
 pcl <- pcl + ggplot2::geom_label(
   data = centros, ggplot2::aes(x = UMAP_1, y = UMAP_2, label = cluster),
   inherit.aes = FALSE, size = 3.1, fontface = "bold", fill = "white", color = "black")
}
guardar(pcl, "04_umap_clusters_etiquetas_pc12.png",17,11)
plot_puntos("UMAP_1", "UMAP_2", "celltype_major", pal_tipos,
 "GSE176078 | UMAP por tipo celular | 2.000 HVG | PC 1-12",
 "05_umap_tipos_pc12.png", igual = TRUE)
plot_puntos("UMAP_1", "UMAP_2", "subtype", pal_subtipo,
 "GSE176078 | UMAP por subtipo | 2.000 HVG | PC 1-12",
 "06_umap_subtipo_pc12.png", igual = TRUE)
plot_puntos("UMAP_1", "UMAP_2", "Patient", pal_donantes,
 "GSE176078 | UMAP por donante | 2.000 HVG | PC 1-12",
 "07_umap_donante_pc12.png", dos_col = TRUE, igual = TRUE)

orden <- tamanos[order(tamanos$Celulas, decreasing=TRUE), , drop=FALSE]
orden$Cluster <- factor(orden$Cluster, levels=rev(as.character(orden$Cluster)))
pbar <- ggplot2::ggplot(orden, ggplot2::aes(x=Cluster,y=Celulas)) +
  ggplot2::geom_col(fill="#286E9D",width=.75) + ggplot2::coord_flip() +
  ggplot2::labs(title="GSE176078 | Tamano de los clusters | 2.000 HVG | PC 1-12",
                x="Cluster",y="Numero de celulas") + estilo()
guardar(pbar, "08_tamano_clusters_pc12.png",12,11)

writeLines(c(
 "# A/06d | PCA existente y clustering/UMAP con 12 PC", "",
 "- Entrada: seurat_a06_hvg2000.rds (calculado con 2000 HVG y PCA de 30 componentes).",
 "- No se repiten NormalizeData, FindVariableFeatures, ScaleData ni RunPCA.",
 "- Se recalculan FindNeighbors, FindClusters (resolution=0.5) y RunUMAP con PC1-12.",
 "- Se mantienen vecinos UMAP=30, min.dist=0.3 y semilla=42.",
 "- Se preserva el objeto anterior de PC1-20; se genera un objeto separado de PC1-12.",
 "- El PCA PC1/PC2 es identico al previo, pues cambiar PCs para UMAP no modifica PCA.",
 "- Las figuras y tablas son exploratorias; alta pureza de clusters no equivale a exactitud de deconvolucion.",
 "- Se comparan pureza descriptiva y concentracion por donante para PC12 y PC20.",
 "- Se prefiere PC12 por criterio exploratorio del Elbow, sujeto a revisar las nuevas metricas.",
 "- NO se seleccionan aqui marcadores para el objetivo B; B utilizara solo donantes de entrenamiento."
), file.path(salida_docs, "07_metodologia_pc12.md"))

cat("[A06d] Guardando Seurat PC12 sin sobrescribir PC20\n")
tmp <- paste0(salida_obj, ".tmp")
if (file.exists(tmp)) unlink(tmp)
saveRDS(obj, tmp, compress="gzip")
if (!file.rename(tmp, salida_obj)) stop("No se pudo finalizar el RDS ", salida_obj)
cat("[A06d] COMPLETADO. Nuevo objeto: ", salida_obj, "\n", sep="")
