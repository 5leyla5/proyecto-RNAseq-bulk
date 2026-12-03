# Bioinformatica II | GSE176078 | Objetivo A/07c - Volcano plots bidireccionales
# Ejecutar desde la raiz del repositorio via Slurm (archivo .sbatch adjunto).
# Entrada: copia derivada A07b01, RNA/data BPCells row-major.
# NO recalcula normalizacion, PCA, UMAP ni clusters; no modifica el RDS.
# 5 contrastes exploratorios: cluster 9, 11, 19, 23 y 26 frente al resto.

options(stringsAsFactors = FALSE, scipen = 0, bitmapType = "cairo")
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio")
paquetes <- c("Seurat", "SeuratObject", "BPCells", "ggplot2")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))

raiz <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(raiz)) raiz <- file.path("data", "processed")
entrada <- file.path(raiz, "GSE176078", "seurat_a07b_rowmajor_hvg2000.rds")
if (!file.exists(entrada)) stop("Falta objeto A07b01: ", entrada)

docs <- "docs/A_Analisis_SingleCell/07c_volcano_plots"
figs <- "figures/A_Analisis_SingleCell/07c_volcano_plots"
for (d in c(docs, figs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
clusters <- c("9", "11", "19", "23", "26")

# No sobrescribir resultados existentes: evita mezclar ejecuciones con parametros diferentes.
files_csv <- file.path(docs, sprintf("01_diferencial_cluster_%02d.csv", as.integer(clusters)))
files_png <- file.path(figs, sprintf("01_volcano_cluster_%02d.png", as.integer(clusters)))
resumen_path <- file.path(docs, "02_resumen_volcanes.csv")
param_path <- file.path(docs, "03_parametros_volcanes.csv")
session_path <- file.path(docs, "04_sessionInfo.txt")
method_path <- file.path(docs, "05_metodologia_A07c.md")
previos <- c(files_csv, files_png, resumen_path, param_path, session_path, method_path)
if (any(file.exists(previos))) {
  stop("Existen salidas de A07c: no se sobrescribe ni se mezclan ejecuciones.\n",
       paste(previos[file.exists(previos)], collapse = "\n"),
       "\nRevisar los archivos y respaldarlos antes de una reejecucion.")
}

cat("[A07c] Leyendo objeto derivado: ", entrada, "\n", sep = "")
obj <- readRDS(entrada)
stopifnot(inherits(obj, "Seurat"),
          identical(as.integer(dim(obj)), c(29733L, 100064L)))
SeuratObject::DefaultAssay(obj) <- "RNA"
if (!all(c("counts", "data") %in% SeuratObject::Layers(obj[["RNA"]]))) {
  stop("Faltan capas counts/data del ensayo RNA")
}
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(mat, "IterableMatrix") ||
    !identical(as.character(BPCells::storage_order(mat)), "row")) {
  stop("RNA/data no es BPCells row-major: revisar A07b01")
}
rm(mat)
ids <- as.character(SeuratObject::Idents(obj))
if (!setequal(unique(ids), as.character(0:31))) stop("Esperabamos los 32 clusters de A06")
conteos <- table(factor(ids, levels = as.character(0:31)))
cat("[A07c] 100064 celulas / 32 clusters. Contrastes: ",
    paste(clusters, collapse = ", "), "\n", sep = "")

# Los umbrales de clasificacion se aplican DESPUES del test, para que el volcano
# no pierda los genes cerca del centro antes de graficar.
fc_umbral <- 0.25
p_umbral <- 0.05
p_piso <- 1e-300 # evita -log10(0) infinito por underflow numerico
altura_max <- 50 # limite VISUAL; datos crudos no se recortan en CSV
max_celulas <- 1500L
semilla <- 42L

registrar <- function(cluster, x, segundos) {
  data.frame(
    cluster = cluster,
    n_celulas_cluster_originales = as.integer(conteos[[cluster]]),
    n_celulas_resto_originales = ncol(obj) - as.integer(conteos[[cluster]]),
    max_celulas_por_grupo = max_celulas,
    n_genes_reportados = nrow(x),
    significativos_positivos = sum(x$clasificacion == "Aumentado", na.rm = TRUE),
    significativos_negativos = sum(x$clasificacion == "Disminuido", na.rm = TRUE),
    no_significativos_segun_umbrales = sum(x$clasificacion == "No significativo", na.rm = TRUE),
    p_adj_igual_cero = sum(x$p_val_adj == 0, na.rm = TRUE),
    segundos = round(segundos, 1), check.names = FALSE
  )
}

resumen <- vector("list", length(clusters))

for (i in seq_along(clusters)) {
  cl <- clusters[[i]]
  cat("[A07c] FindMarkers: cluster ", cl, " vs resto, inicio ",
      format(Sys.time(), "%F %T"), "\n", sep = "")
  t0 <- Sys.time()
  de <- Seurat::FindMarkers(
    object = obj,
    ident.1 = cl,
    ident.2 = NULL,  # NULL = todas las identidades restantes
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    only.pos = FALSE,
    min.pct = 0,
    logfc.threshold = 0,
    max.cells.per.ident = max_celulas,
    random.seed = semilla,
    densify = FALSE,
    verbose = FALSE
  )
  duracion <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!is.data.frame(de) || nrow(de) == 0L) {
    stop("FindMarkers no devolvio resultados para cluster ", cl)
  }
  columnas <- c("p_val", "p_val_adj", "pct.1", "pct.2")
  if (!all(columnas %in% names(de))) stop("Esquema inesperado de FindMarkers cluster ", cl)
  col_fc <- intersect(c("avg_log2FC", "avg_logFC", "avg_diff"), names(de))
  if (length(col_fc) != 1L) stop("No se identifico una unica columna logFC en cluster ", cl)
  de$gene <- rownames(de)
  de$cluster <- cl
  de$delta_pct <- as.numeric(de$pct.1) - as.numeric(de$pct.2)
  de$log2FC_grafico <- as.numeric(de[[col_fc]])
  es_sig <- is.finite(de$p_val_adj) & de$p_val_adj < p_umbral &
    is.finite(de$log2FC_grafico) & abs(de$log2FC_grafico) >= fc_umbral
  de$clasificacion <- "No significativo"
  de$clasificacion[es_sig & de$log2FC_grafico > 0] <- "Aumentado"
  de$clasificacion[es_sig & de$log2FC_grafico < 0] <- "Disminuido"
  de$clasificacion <- factor(de$clasificacion,
                             levels = c("Aumentado", "Disminuido", "No significativo"))
  de$neg_log10_p_adj_grafico <- NA_real_
  valido <- is.finite(de$p_val_adj) & de$p_val_adj >= 0
  de$neg_log10_p_adj_grafico[valido] <- pmin(
    -log10(pmax(de$p_val_adj[valido], p_piso)), altura_max
  )
  # Etiquetar candidatos estadisticamente fuertes con deteccion diferencial.
  # Evita etiquetar genes con p pequeno pero cambios triviales de expresion.
  es_candidato <- es_sig & abs(de$log2FC_grafico) >= 0.5 &
    is.finite(de$delta_pct) & abs(de$delta_pct) >= 0.10
  candidatos <- de[which(es_candidato), , drop = FALSE]
  top_side <- function(tipo) {
    tmp <- candidatos[as.character(candidatos$clasificacion) == tipo, , drop = FALSE]
    if (nrow(tmp) == 0L) return(tmp)
    ord <- order(-abs(tmp$delta_pct), -abs(tmp$log2FC_grafico),
                 tmp$p_val_adj, tmp$gene)
    utils::head(tmp[ord, , drop = FALSE], 5L)
  }
  etiquetas <- rbind(top_side("Aumentado"), top_side("Disminuido"))
  if (nrow(etiquetas) > 0L) etiquetas <- etiquetas[!duplicated(etiquetas$gene), , drop = FALSE]

  # CSV SIN truncar valores p o coordenadas. Volcano es representacion visual.
  datos_exportar <- de[, c("gene", "cluster", "p_val", col_fc,
                           "pct.1", "pct.2", "p_val_adj", "delta_pct",
                           "clasificacion", "neg_log10_p_adj_grafico")]
  utils::write.csv(datos_exportar, files_csv[[i]], row.names = FALSE)

  colores <- c("Aumentado" = "#c23b3b", "Disminuido" = "#286db0",
               "No significativo" = "#a5a5a5")
  datos_figura <- de[is.finite(de$log2FC_grafico) &
                       is.finite(de$neg_log10_p_adj_grafico), , drop = FALSE]
  # Dibujar primero grises, luego azules/rojos para visibilidad.
  datos_figura <- datos_figura[order(datos_figura$clasificacion == "No significativo",
                                   decreasing = TRUE), , drop = FALSE]
  plot <- ggplot2::ggplot(datos_figura,
      ggplot2::aes(x = log2FC_grafico, y = neg_log10_p_adj_grafico,
                   colour = clasificacion)) +
    ggplot2::geom_point(size = 0.75, alpha = 0.65) +
    ggplot2::geom_hline(yintercept = -log10(p_umbral), linetype = "dashed",
                        colour = "#444444", linewidth = 0.4) +
    ggplot2::geom_vline(xintercept = c(-fc_umbral, fc_umbral),
                        linetype = "dashed", colour = "#444444", linewidth = 0.4) +
    ggplot2::scale_colour_manual(values = colores, drop = FALSE) +
    ggplot2::labs(
      title = paste0("GSE176078 | Volcano Plot | Clúster ", cl, " vs resto"),
      subtitle = paste0(
        "Wilcoxon exploratorio · ", as.integer(conteos[[cl]]),
        " células originales en clúster · hasta 1.500 células por grupo en el test"),
      x = "Cambio de expresión promedio (avg_log2FC)",
      y = "−log10(p ajustado, Bonferroni)", colour = "Resultado",
      caption = paste0("Umbrales: p_adj < 0,05 y |log2FC| ≥ 0,25. ",
                       "Eje Y limitado visualmente a 50 para p extremadamente pequeños. ",
                       "No ajustado por donante.")) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 17),
                   plot.subtitle = ggplot2::element_text(size = 11),
                   plot.caption = ggplot2::element_text(size = 9),
                   legend.position = "bottom",
                   legend.title = ggplot2::element_text(face = "bold"))
  if (nrow(etiquetas) > 0L) {
    plot <- plot + ggplot2::geom_text(
      data = etiquetas,
      mapping = ggplot2::aes(label = gene),
      size = 3.1, check_overlap = TRUE, show.legend = FALSE,
      vjust = -0.7
    )
  }
  ggplot2::ggsave(filename = files_png[[i]], plot = plot,
                  width = 12, height = 8, units = "in", dpi = 180,
                  bg = "white", limitsize = FALSE)
  resumen[[i]] <- registrar(cl, de, duracion)
  cat("[A07c] Clúster ", cl, ": ", nrow(de), " genes reportados; ",
      sum(de$clasificacion == "Aumentado"), " aumentados; ",
      sum(de$clasificacion == "Disminuido"), " disminuidos. ",
      "Duración: ", round(duracion, 1), " s\n", sep = "")
  cat("[A07c] Figura: ", files_png[[i]], "\n", sep = "")
}

res <- do.call(rbind, resumen)
utils::write.csv(res, resumen_path, row.names = FALSE)
params <- data.frame(
  objeto = entrada,
  contrastes = paste(clusters, collapse = ";"),
  ensayo = "RNA", capa = "data", formato_data = "BPCells row-major",
  test = "wilcox", only_pos = FALSE, min_pct = 0,
  logfc_threshold_test = 0, max_cells_per_ident = max_celulas,
  random_seed = semilla, densify = FALSE,
  ajuste_p = "Bonferroni de Seurat",
  umbral_p_ajustado_grafico = p_umbral,
  umbral_abs_log2FC_grafico = fc_umbral,
  limite_visual_menos_log10_p = altura_max,
  correccion_por_donante = FALSE,
  stringsAsFactors = FALSE
)
utils::write.csv(params, param_path, row.names = FALSE)
writeLines(capture.output(sessionInfo()), session_path)
writeLines(c(
  "# Bioinformática II — Objetivo A/07c: Volcano Plots", "",
  "- Contrastes: clústeres 9, 11, 19, 23 y 26, cada uno contra todos los demás.",
  "- Entrada: objeto A/07b01, capa RNA/data almacenada en BPCells row-major.",
  "- Función: Seurat::FindMarkers, test.use='wilcox', only.pos=FALSE,",
  "  min.pct=0, logfc.threshold=0, max.cells.per.ident=1500, random.seed=42,",
  "  densify=FALSE. Otros mínimos internos de Seurat pueden excluir genes.",
  "- Estas comparaciones no son equivalentes al A/07b02, que evaluó solo genes positivos.",
  "- Colores del volcano: p_val_adj (Bonferroni)<0.05 y |avg_log2FC|>=0.25.",
  "- Para etiquetas: también |avg_log2FC|>=0.5 y |pct.1-pct.2|>=0.10.",
  "- En el eje Y, los p=0 por underflow se representan usando piso 1e-300,",
  "  y valores -log10(p)>50 se muestran a 50. Valores sin truncar en los CSV.",
  "- El muestreo del test se limita a 1500 células por identidad (clúster y resto).",
  "- Por lo tanto se trata de resultados exploratorios, sin independencia por donante.",
  "- NO concluye malignidad, ni validación de 32 clústeres, ni DE paciente-nivel.",
  "- La selección de genes del objetivo B requiere donantes TRAIN separados previamente.",
  "- No se modifican los conteos UMI ni los objetos A/06 o A/07b01."
), method_path)
cat("[A07c] COMPLETADO: cinco volcano plots, CSV por clúster, resumen y sesión R.\n")
print(res, row.names = FALSE)
