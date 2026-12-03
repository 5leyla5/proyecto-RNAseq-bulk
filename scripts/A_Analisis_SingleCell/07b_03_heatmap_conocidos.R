# Bioinformatica II | A/07b03a | Heatmap de 27 marcadores conocidos
# Puede ejecutarse ANTES de FindAllMarkers: genes definidos en A07a, no resultados DE.
# Solo submuestreo PARA VISUALIZACION, equilibrado por los 32 clusters.
options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del proyecto")
paquetes <- c("Seurat", "SeuratObject", "BPCells", "ggplot2")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))
base <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(base)) base <- file.path("data", "processed")
entrada <- file.path(base, "GSE176078", "seurat_a07b_rowmajor_hvg2000.rds")
panel_file <- "docs/A_Analisis_SingleCell/07a_revision_marcadores/01_panel_marcadores_disponibilidad.csv"
docs <- "docs/A_Analisis_SingleCell/07b_heatmap_conocidos"
figs <- "figures/A_Analisis_SingleCell/07b_heatmap_conocidos"
for (d in c(docs, figs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(entrada) || !file.exists(panel_file)) stop("Falta A07b01 o panel A07a")
png_file <- file.path(figs, "01_heatmap_27_marcadores_32_clusters.png")
if (file.exists(png_file)) stop("Ya existe figura, no se sobrescribe: ", png_file)
obj <- readRDS(entrada)
stopifnot(inherits(obj, "Seurat"), identical(as.integer(dim(obj)), c(29733L, 100064L)))
SeuratObject::DefaultAssay(obj) <- "RNA"
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(mat, "IterableMatrix") || !identical(as.character(BPCells::storage_order(mat)), "row")) stop("La capa RNA/data no es BPCells row-major")
panel <- utils::read.csv(panel_file, stringsAsFactors = FALSE)
if (!all(c("gen", "presente") %in% names(panel))) stop("Panel A07a con columnas inesperadas")
genes <- unique(panel$gen[panel$presente %in% TRUE & panel$gen %in% rownames(obj)])
if (length(genes) != 27L) stop("Se esperaban 27 genes, encontrados: ", length(genes))
idents <- as.character(SeuratObject::Idents(obj))
names(idents) <- colnames(obj)
niveles <- as.character(0:31)
if (!setequal(unique(idents), niveles)) stop("Se esperaban 32 clusters")
por_cluster <- split(names(idents), factor(idents, levels = niveles))
set.seed(42)
seleccion <- unlist(lapply(por_cluster, function(ids) sample(ids, size = min(50L, length(ids)))), use.names = FALSE)
if (!all(seleccion %in% colnames(obj)) || anyDuplicated(seleccion)) stop("Muestra invalida")
cat("[A07b03a] ", length(seleccion), " celulas de 32 clusters; 27 genes. Submuestra solo grafica.\n", sep = "")
# Solamente se construye un objeto pequenio para escalar los genes conocidos.
# NO escala 29733 genes ni 100064 celulas; no altera el objeto original.
pequeno <- subset(obj, cells = seleccion)
rm(obj, mat)
gc(verbose = FALSE)
SeuratObject::DefaultAssay(pequeno) <- "RNA"
SeuratObject::Idents(pequeno) <- factor(as.character(SeuratObject::Idents(pequeno)), levels = niveles)
pequeno <- Seurat::ScaleData(pequeno, assay = "RNA", features = genes,
                             do.center = TRUE, do.scale = TRUE, scale.max = 10,
                             verbose = FALSE)
mat_scaled <- SeuratObject::LayerData(pequeno, assay = "RNA", layer = "scale.data")
faltan_escalados <- setdiff(genes, rownames(mat_scaled))
if (length(faltan_escalados)) stop("Genes sin escala: ", paste(faltan_escalados, collapse = ", "))
p <- Seurat::DoHeatmap(pequeno, features = genes, assay = "RNA", slot = "scale.data",
                       group.by = "ident", raster = FALSE, label = TRUE,
                       size = 4.2, disp.min = -2.5, disp.max = 2.5) +
  ggplot2::labs(title = "GSE176078 | 27 marcadores conocidos | 32 clusters",
                subtitle = "50 celulas por cluster como maximo; expresion escalada solo para visualizacion") +
  ggplot2::theme(plot.title = ggplot2::element_text(size = 17, face = "bold"),
                 plot.subtitle = ggplot2::element_text(size = 11),
                 axis.text.y = ggplot2::element_text(size = 10),
                 plot.margin = ggplot2::margin(12, 14, 12, 12))
ggplot2::ggsave(png_file, plot = p, width = 22, height = 11,
                units = "in", dpi = 180, bg = "white", limitsize = FALSE)
utils::write.csv(data.frame(celula = seleccion, cluster = idents[seleccion]),
                 file.path(docs, "01_celulas_visualizadas.csv"), row.names = FALSE)
utils::write.csv(data.frame(gene = genes, orden = seq_along(genes)),
                 file.path(docs, "02_genes_mostrados.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs, "03_sessionInfo.txt"))
writeLines(c(
  "# A/07b03a - Heatmap de 27 marcadores conocidos (A07a)", "",
  "- Entrada: objeto derivado row-major A07b01 (A06 inalterado).",
  "- Genes: panel de 27 predefinidos en A07a (no seleccion de FindAllMarkers).",
  "- Se muestran hasta 50 celulas por cluster; muestra con semilla 42 guardada en CSV.",
  "- ScaleData solo sobre la submuestra y los 27 genes; se grafican z-scores (no UMI crudos).",
  "- DoHeatmap agrupado por los 32 clusters; raster FALSE para evitar dependencias opcionales.",
  "- Figura EXPLORATORIA, no inferencia y no validacion de anotaciones de tumor."
), file.path(docs, "04_metodologia.md"))
cat("[A07b03a] COMPLETADO: ", png_file, "\n", sep = "")
