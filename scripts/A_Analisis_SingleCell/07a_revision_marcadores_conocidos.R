# =============================================================================
# Bioinformatica II | GSE176078 | A/07a - Revision de marcadores conocidos
# Entrada: objeto Seurat A/06 (2000 HVG, PC1:20, 32 clusters, 100064 celulas).
# Objetivo: exploratorio; NO selecciona genes para referencia deconvolucion B.
# Todas las salidas quedan dentro del repositorio; los .rds no se modifican.
# Uso: Rscript --vanilla scripts/A_Analisis_SingleCell/07a_revision_marcadores_conocidos.R
# =============================================================================
options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del proyecto")
req <- c("Seurat", "SeuratObject", "ggplot2", "BPCells")
faltan <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Paquetes faltantes: ", paste(faltan, collapse = ", "))

raiz <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(raiz)) raiz <- file.path("data", "processed")
entrada <- file.path(raiz, "GSE176078", "seurat_a06_hvg2000.rds")
if (!file.exists(entrada)) stop("No existe objeto A/06: ", entrada)
docs <- "docs/A_Analisis_SingleCell/07a_revision_marcadores"
figs <- "figures/A_Analisis_SingleCell/07a_revision_marcadores"
for (p in c(docs, figs)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

cat("[A07a] Abriendo objeto: ", entrada, "\n", sep = "")
obj <- readRDS(entrada)
if (!inherits(obj, "Seurat")) stop("Entrada no es objeto Seurat")
if (!identical(as.integer(dim(obj)), c(29733L, 100064L))) {
  # as.integer() es imprescindible: dim() puede tener nombres o atributos.
  stop("Dimensiones incompatibles: ", paste(dim(obj), collapse = " x "))
}
if (!all(c("pca", "umap") %in% SeuratObject::Reductions(obj)))
  stop("Faltan reducciones PCA/UMAP")
if (length(levels(SeuratObject::Idents(obj))) != 32L)
  stop("Se esperaban 32 clusters del analisis 2.000 HVG + 20 PC")
SeuratObject::DefaultAssay(obj) <- "RNA"
capas <- SeuratObject::Layers(obj[["RNA"]])
if (!all(c("counts", "data") %in% capas))
  stop("Faltan capas counts/data; no recalcular silenciosamente")
metadatos <- obj[[]]
if (!all(c("Patient", "celltype_major", "subtype") %in% colnames(metadatos)))
  stop("Faltan metadatos originales")
if (length(unique(metadatos$Patient)) != 26L ||
    length(unique(metadatos$celltype_major)) != 9L)
  stop("Numero inesperado de donantes o tipos celulares")
# Comprobar el acceso a la capa original (solamente 4 UMI).
umi <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
stopifnot(all(is.finite(as.matrix(umi[1:2, 1:2, drop = FALSE]))))
rm(umi)

# Panel de marcadores candidatos conocidos (no descubiertos por este dataset).
marcadores <- list(
  "B-cells" = c("MS4A1", "CD79A", "CD79B"),
  "Plasmablasts" = c("MZB1", "JCHAIN", "XBP1"),
  "T-cells" = c("CD3D", "CD3E", "TRAC"),
  "Myeloid" = c("LYZ", "LST1", "FCER1G"),
  "CAFs" = c("COL1A1", "DCN", "LUM"),
  "Endothelial" = c("PECAM1", "VWF", "KDR"),
  "PVL" = c("RGS5", "CSPG4", "PDGFRB"),
  "Epithelial (compartidos normal/tumoral)" = c("EPCAM", "KRT8", "KRT18"),
  "Epithelial (heterogeneidad, no malignidad)" = c("KRT19", "KRT17", "MKI67")
)
registro <- do.call(rbind, lapply(names(marcadores), function(grupo)
  data.frame(grupo_biologico = grupo, gen = marcadores[[grupo]],
             presente = marcadores[[grupo]] %in% rownames(obj),
             stringsAsFactors = FALSE)))
utils::write.csv(registro, file.path(docs, "01_panel_marcadores_disponibilidad.csv"),
                 row.names = FALSE)
presentes <- unique(registro$gen[registro$presente])
ausentes <- unique(registro$gen[!registro$presente])
cat("[A07a] Genes presentes: ", length(presentes), " / ", nrow(registro), "\n", sep="")
if (length(ausentes)) cat("[A07a] Genes ausentes: ", paste(ausentes, collapse = ", "), "\n")
if (length(presentes) < 10L)
  stop("Menos de 10 genes marcadores presentes: revisar formato de identificadores de genes")

# DotPlot usa la capa data LogNormalize y TODAS las celulas; guarda tabla base.
cat("[A07a] DotPlot por anotacion original: 9 grupos\n")
p_tipo <- Seurat::DotPlot(obj, features = presentes, group.by = "celltype_major",
                           dot.scale = 6, scale = TRUE)
utils::write.csv(p_tipo$data, file.path(docs, "02_expresion_marcadores_por_tipo.csv"),
                 row.names = FALSE)
p_tipo <- p_tipo + ggplot2::ggtitle("GSE176078 | Marcadores conocidos por tipo celular") +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1),
                 plot.title = ggplot2::element_text(face = "bold"))
ggplot2::ggsave(file.path(figs, "01_dotplot_tipos_celulares.png"), p_tipo,
                width = 18, height = 9, units = "in", dpi = 180, bg = "white")

# DotPlot de los 32 clusters; asume identidades de A/06, NO reasigna anotaciones.
cat("[A07a] DotPlot por clusters Seurat: 32 grupos\n")
p_cluster <- Seurat::DotPlot(obj, features = presentes, dot.scale = 6, scale = TRUE)
utils::write.csv(p_cluster$data, file.path(docs, "03_expresion_marcadores_por_cluster.csv"),
                 row.names = FALSE)
p_cluster <- p_cluster + ggplot2::ggtitle("GSE176078 | Marcadores por cluster (20 PC)") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1),
                 plot.title = ggplot2::element_text(face = "bold"))
ggplot2::ggsave(file.path(figs, "02_dotplot_32_clusters.png"), p_cluster,
                width = 19, height = 13, units = "in", dpi = 180, bg = "white")

# FeaturePlot: submuestra VISUAL reproducible para que 8 paneles sean legibles.
# DotPlot y VlnPlot SI utilizan la totalidad de las 100064 celulas.
set.seed(42)
celulas_visuales <- sample(colnames(obj), size = min(30000L, ncol(obj)), replace = FALSE)
utils::write.csv(data.frame(celula = celulas_visuales),
                 file.path(docs, "04_celulas_muestra_featureplot.csv"), row.names = FALSE)
seleccion <- intersect(c("MS4A1", "CD79A", "CD3D", "CD3E",
                         "LYZ", "MZB1", "EPCAM", "KRT18"), presentes)
cat("[A07a] FeaturePlot sobre submuestra n=", length(celulas_visuales), "\n", sep="")
if (length(seleccion)) {
  p_feature <- Seurat::FeaturePlot(obj, features = seleccion, reduction = "umap",
                                  cells = celulas_visuales, ncol = 4,
                                  cols = c("grey92", "#125DA8"),
                                  pt.size = 0.22, order = TRUE,
                                  raster = FALSE)
  ggplot2::ggsave(file.path(figs, "03_featureplot_ocho_marcadores.png"),
                  plot = p_feature, width = 19, height = 10, units = "in",
                  dpi = 170, bg = "white", limitsize = FALSE)
}

cat("[A07a] Generando violines (puntos individuales ocultos)\n")
for (g in intersect(c("MS4A1", "CD3D", "EPCAM", "KRT18"), presentes)) {
  p <- Seurat::VlnPlot(obj, features = g, group.by = "celltype_major",
                      pt.size = 0, combine = TRUE) +
       ggplot2::ggtitle(paste("Expresion normalizada:", g)) +
       ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1))
  ggplot2::ggsave(file.path(figs, paste0("04_violin_", g, ".png")), p,
                  width = 13, height = 7, units = "in", dpi = 170, bg = "white")
}

writeLines(c(
  "# A/07a - Revision exploratoria de marcadores conocidos", "",
  "- Entrada: seurat_a06_hvg2000.rds (2000 HVG, PC 1:20, res=0.5, 32 clusters).",
  "- Se revisan genes marcadores predefinidos, por tipo anotado y por cluster.",
  "- DotPlot y VlnPlot usan todas las 100064 celulas y la capa `data` LogNormalize.",
  "- FeaturePlot usa una submuestra aleatoria de hasta 30000 celulas, semilla 42,",
  "  exclusivamente para visualizacion; los identificadores quedan en CSV.",
  "- EPCAM, KRT8 y KRT18 son marcadores epiteliales compartidos y no demuestran malignidad.",
  "- Las anotaciones de referencia no equivalen a etiquetas confirmadas independientemente.",
  "- NO se hace FindAllMarkers todavia; sera la etapa A/07b tras revisar expresion.",
  "- Los HVG y marcadores del futuro modelo B deben seleccionarse SOLO en donantes train.",
  "- No se alteran conteos UMI ni se sobrescriben objetos Seurat.",
  "- Revisar los genes ausentes en 01_panel_marcadores_disponibilidad.csv."
), file.path(docs, "05_metodologia_A07a.md"))
writeLines(capture.output(sessionInfo()), file.path(docs, "06_sessionInfo.txt"))
cat("[A07a] COMPLETADO: tablas y figuras en docs/ y figures/\n")
