# Bioinformatica II | Objetivo A/06c | Figuras finales, 2.000 HVG.
# Fuente: objeto Seurat YA normalizado, escalado, con PCA, clustering y UMAP.
# No calcula de nuevo PCA/UMAP ni modifica el objeto o los conteos UMI.
# Uso: desde la raiz del repositorio:
# Rscript --vanilla scripts/A_Analisis_SingleCell/06c_figuras_finales_hvg2000.R

options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")
req <- c("Seurat", "SeuratObject", "ggplot2")
faltan <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))

raiz <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(raiz)) raiz <- file.path("data", "processed")
entrada <- file.path(raiz, "GSE176078", "seurat_a06_hvg2000.rds")
if (!file.exists(entrada)) stop("No existe el objeto A/06: ", entrada)

figuras <- "figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000"
documentos <- "docs/A_Analisis_SingleCell/06c_figuras_finales_hvg2000"
for (d in c(figuras, documentos)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

cat("[A06c] Leyendo objeto A/06 (2.000 HVG): ", entrada, "\n", sep = "")
obj <- readRDS(entrada)
if (!inherits(obj, "Seurat")) stop("El archivo no contiene un objeto Seurat")
if (!all(as.integer(dim(obj)) == c(29733L, 100064L))) {
  stop("Dimensiones inesperadas: ", paste(dim(obj), collapse = " x "))
}
if (!all(c("pca", "umap") %in% SeuratObject::Reductions(obj))) {
  stop("El objeto no tiene ambas reducciones PCA y UMAP")
}

# Solo usamos embeddings y metadatos, no extraemos la matriz completa BPCells.
pca <- SeuratObject::Embeddings(obj, reduction = "pca")
umap <- SeuratObject::Embeddings(obj, reduction = "umap")
if (ncol(pca) < 2L || ncol(umap) < 2L ||
    nrow(pca) != ncol(obj) || nrow(umap) != ncol(obj)) {
  stop("Coordenadas PCA/UMAP incompatibles con el numero de celulas")
}
if (!setequal(rownames(pca), rownames(umap))) {
  stop("PCA y UMAP no contienen el mismo conjunto de celulas")
}
pca <- pca[rownames(umap), , drop = FALSE]
md <- obj[[]]
if (!all(rownames(umap) %in% rownames(md))) {
  stop("No coinciden las celulas de UMAP y metadata")
}
md <- md[rownames(umap), , drop = FALSE]
cols <- c("celltype_major", "Patient", "subtype")
if (!all(cols %in% colnames(md))) {
  stop("Faltan metadatos: ", paste(setdiff(cols, colnames(md)), collapse = ", "))
}
cluster <- as.character(SeuratObject::Idents(obj)[rownames(umap)])
if (anyNA(cluster) || anyNA(md[, cols, drop = FALSE])) {
  stop("Hay agrupaciones sin anotacion; revisar antes de graficar")
}
cluster_numeros <- suppressWarnings(as.integer(cluster))
if (anyNA(cluster_numeros)) stop("Los clústeres no tienen etiquetas numericas")
levels_cluster <- as.character(sort(unique(cluster_numeros)))

df <- data.frame(
  PC1 = as.numeric(pca[, 1]),
  PC2 = as.numeric(pca[, 2]),
  UMAP_1 = as.numeric(umap[, 1]),
  UMAP_2 = as.numeric(umap[, 2]),
  celltype_major = as.character(md$celltype_major),
  Patient = as.character(md$Patient),
  subtype = as.character(md$subtype),
  cluster = cluster,
  stringsAsFactors = FALSE
)
stopifnot(nrow(df) == 100064L, all(is.finite(df$PC1)), all(is.finite(df$PC2)),
          all(is.finite(df$UMAP_1)), all(is.finite(df$UMAP_2)))

# Orden aleatorio reproducible para evitar que un grupo siempre quede dibujado encima.
df <- df[sample.int(nrow(df)), , drop = FALSE]

# Paleta consistente con el analisis A06b anterior.
pal_tipos <- c(
  "B-cells" = "#0072B2", "CAFs" = "#E69F00",
  "Cancer Epithelial" = "#D55E00", "Endothelial" = "#009E73",
  "Myeloid" = "#56B4E9", "Normal Epithelial" = "#CC79A7",
  "Plasmablasts" = "#6A3D9A", "PVL" = "#999933", "T-cells" = "#E31A1C"
)
pal_subtipos <- c("ER+" = "#D55E00", "HER2+" = "#009E73", "TNBC" = "#2166AC")
donantes <- sort(unique(df$Patient))
pal_donantes <- stats::setNames(grDevices::hcl.colors(length(donantes), "Dark 3"), donantes)
pal_clusters <- stats::setNames(grDevices::hcl.colors(length(levels_cluster), "Dynamic"),
                                levels_cluster)

formato <- function() {
  ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 18, margin = ggplot2::margin(b = 12)),
      axis.title = ggplot2::element_text(size = 14),
      axis.text = ggplot2::element_text(size = 12),
      legend.title = ggplot2::element_text(face = "bold", size = 13),
      legend.text = ggplot2::element_text(size = 11),
      legend.key.height = grid::unit(0.62, "cm"),
      legend.key.width = grid::unit(0.76, "cm"),
      legend.spacing.y = grid::unit(0.04, "cm"),
      legend.box.margin = ggplot2::margin(l = 12),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

guardar <- function(p, nombre, ancho = 14, alto = 9) {
  destino <- file.path(figuras, nombre)
  ggplot2::ggsave(destino, plot = p, width = ancho, height = alto,
                  units = "in", dpi = 200, bg = "white", limitsize = FALSE)
  cat("[A06c] Guardado: ", destino, "\n", sep = "")
}

dispersion <- function(x, y, campo, paleta, titulo, eje_x, eje_y,
                       archivo, dos_columnas = FALSE, igual_escala = FALSE) {
  niveles <- if (campo == "cluster") levels_cluster else {
    if (campo == "subtype") names(pal_subtipos) else sort(unique(df[[campo]]))
  }
  presentes <- unique(df[[campo]])
  if (!all(presentes %in% names(paleta))) {
    stop("Faltan colores para: ", paste(setdiff(presentes, names(paleta)), collapse = ", "))
  }
  d <- df
  d$grupo <- factor(d[[campo]], levels = niveles)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]], colour = grupo)) +
    ggplot2::geom_point(size = 0.44, alpha = 0.92, shape = 16, stroke = 0) +
    ggplot2::scale_colour_manual(values = paleta, breaks = niveles, drop = TRUE) +
    ggplot2::labs(title = titulo, x = eje_x, y = eje_y, colour = campo) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      ncol = if (dos_columnas) 2 else 1, byrow = TRUE,
      override.aes = list(size = 4.5, alpha = 1, shape = 16))) +
    formato()
  if (igual_escala) p <- p + ggplot2::coord_equal()
  guardar(p, archivo, ancho = if (dos_columnas) 17 else 14,
          alto = if (dos_columnas) 11 else 9)
}

cat("[A06c] Generando PCA, Elbow, Clustering y UMAP; sin recalcular reducciones\n")
if (length(levels_cluster) != 32L) stop("A06c esperaba 32 clusters; encontrados: ", length(levels_cluster))

# FIGURA 01: PCA independiente (PC1 vs PC2).
dispersion("PC1", "PC2", "celltype_major", pal_tipos,
           "GSE176078 | PCA (PC1 vs PC2) | 2.000 HVG",
           "Componente principal 1", "Componente principal 2",
           "01_pca_pc1_pc2_tipos.png")

# FIGURA 02: Elbow Plot a partir de PCA ya calculado.
elbow <- Seurat::ElbowPlot(obj, ndims = 30) +
  ggplot2::labs(title = "GSE176078 | Elbow Plot | 2.000 HVG",
                subtitle = "Se utilizaron PC 1-20 en clustering y UMAP") +
  formato()
guardar(elbow, "02_elbow_pca.png", 11, 7)

# FIGURA 03: clústeres sobre UMAP con sus números, no solo colores.
dispersion("UMAP_1", "UMAP_2", "cluster", pal_clusters,
           "GSE176078 | Clustering Seurat (32 grupos) | 2.000 HVG",
           "UMAP 1", "UMAP 2", "03_clusters_umap_colores.png",
           dos_columnas = TRUE, igual_escala = TRUE)

# Segunda versión con números grandes superpuestos para ubicar las agrupaciones.
centros <- do.call(rbind, lapply(split(df, df$cluster), function(g) {
  data.frame(cluster = g$cluster[[1]],
             UMAP_1 = stats::median(g$UMAP_1),
             UMAP_2 = stats::median(g$UMAP_2))
}))
centros$cluster <- factor(centros$cluster, levels = levels_cluster)
df$grupo_cluster <- factor(df$cluster, levels = levels_cluster)
p_cluster <- ggplot2::ggplot(df, ggplot2::aes(UMAP_1, UMAP_2, colour = grupo_cluster)) +
  ggplot2::geom_point(size = 0.44, alpha = 0.92, shape = 16, stroke = 0) +
  ggplot2::scale_colour_manual(values = pal_clusters, breaks = levels_cluster) +
  ggplot2::coord_equal() +
  ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE,
                       override.aes = list(size = 4.5, alpha = 1))) +
  ggplot2::labs(title = "GSE176078 | Clústeres identificados | 2.000 HVG",
                x = "UMAP 1", y = "UMAP 2", colour = "Clúster") +
  formato()
if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_cluster <- p_cluster + ggrepel::geom_label_repel(
    data = centros, ggplot2::aes(x = UMAP_1, y = UMAP_2, label = cluster),
    inherit.aes = FALSE, size = 3.4, fontface = "bold", fill = "white",
    color = "black", max.overlaps = Inf, min.segment.length = 0,
    seed = 42, box.padding = 0.2, point.padding = 0.1)
} else {
  p_cluster <- p_cluster + ggplot2::geom_label(
    data = centros, ggplot2::aes(x = UMAP_1, y = UMAP_2, label = cluster),
    inherit.aes = FALSE, size = 3.1, fontface = "bold", fill = "white", alpha = 0.95)
}
guardar(p_cluster, "04_clusters_umap_etiquetas.png", 17, 11)

# FIGURA 05: número de células por clúster.
tab <- as.data.frame(table(Cluster = factor(df$cluster, levels = levels_cluster)),
                     stringsAsFactors = FALSE)
names(tab) <- c("Cluster", "Celulas")
write.csv(tab, file.path(documentos, "01_celulas_por_cluster.csv"), row.names = FALSE)
tab_orden <- tab[order(tab$Celulas, decreasing = TRUE), , drop = FALSE]
tab_orden$Cluster <- factor(tab_orden$Cluster, levels = rev(as.character(tab_orden$Cluster)))
p_barras <- ggplot2::ggplot(tab_orden, ggplot2::aes(x = Cluster, y = Celulas)) +
  ggplot2::geom_col(fill = "#286E9D", width = 0.75) +
  ggplot2::coord_flip() +
  ggplot2::labs(title = "GSE176078 | Tamaño de los clústeres | 2.000 HVG",
                x = "Clúster Seurat", y = "Número de células") +
  formato()
p_barras <- p_barras + ggplot2::scale_y_continuous(labels = function(x) format(x, big.mark = ".", scientific = FALSE))
guardar(p_barras, "05_tamano_clusters.png", 12, 11)

# FIGURA 06: UMAP anotado con las nueve categorías del atlas.
dispersion("UMAP_1", "UMAP_2", "celltype_major", pal_tipos,
           "GSE176078 | UMAP por tipo celular | 2.000 HVG",
           "UMAP 1", "UMAP 2", "06_umap_tipos_celulares.png", igual_escala = TRUE)

# FIGURA 07: UMAP por subtipo tumoral.
dispersion("UMAP_1", "UMAP_2", "subtype", pal_subtipos,
           "GSE176078 | UMAP por subtipo | 2.000 HVG",
           "UMAP 1", "UMAP 2", "07_umap_subtipo.png", igual_escala = TRUE)

# FIGURA 08: UMAP por donante, con leyenda en dos columnas.
dispersion("UMAP_1", "UMAP_2", "Patient", pal_donantes,
           "GSE176078 | UMAP por donante | 2.000 HVG",
           "UMAP 1", "UMAP 2", "08_umap_donante.png",
           dos_columnas = TRUE, igual_escala = TRUE)

# Documentación de los parámetros heredados de A/06.
parametros <- data.frame(
  nombre = c("objeto_entrada", "genes_variables", "pca_calculadas",
             "pca_usadas_umap", "resolucion_clusters", "semilla_original",
             "numero_celulas", "numero_clusters", "recalcula_pca", "recalcula_umap"),
  valor = c(entrada, "2000", ncol(pca), "1:20", "0.5", "42", nrow(df),
            length(levels_cluster), "NO", "NO"))
write.csv(parametros, file.path(documentos, "02_parametros_figuras.csv"), row.names = FALSE)
writeLines(capture.output(utils::sessionInfo()),
           file.path(documentos, "03_sessionInfo.txt"))
writeLines(c(
  "# A/06c - Figuras finales y legibles, 2.000 HVG", "",
  "- Entrada: objeto Seurat A/06 previamente calculado.",
  "- Solo se leen embeddings PCA/UMAP y metadatos; no se recalculan normalizacion, escala, PCA ni clustering.",
  "- Los 2.000 HVG son la configuracion exploratoria principal; los 3.000 HVG quedan como sensibilidad.",
  "- UMAP y clústeres: mismos resultados anteriores, con simbolos mas visibles, buena opacidad y leyendas grandes.",
  "- Los números de clústeres se muestran tambien sobre el UMAP; no son tipos celulares.",
  "- Para evitar sobreinterpretaciones, se revisaran marcadores y posible efecto de donante.",
  "- La selección de marcadores de referencia para deconvolucion se hara SOLO en entrenamiento (objetivo B)."
), file.path(documentos, "04_metodologia.md"))
cat("[A06c] COMPLETADO: ", length(list.files(figuras, pattern = "[.]png$")),
    " figuras PNG en ", figuras, "\n", sep = "")
