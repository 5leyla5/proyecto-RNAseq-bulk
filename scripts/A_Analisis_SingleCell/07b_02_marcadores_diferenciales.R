# Bioinformatica II | A/07b02 | Marcadores diferenciales exploratorios por cluster
# Desde raiz del repositorio: Rscript --vanilla scripts/A_Analisis_SingleCell/07b_02_marcadores_diferenciales.R piloto|completo
# Entradas: Seurat A06 derivado con capa RNA/data BPCells en orden row, creado en A07b01
# No modifica RNA/counts ni el objeto original A06. No es entrenamiento/validacion B.
options(stringsAsFactors = FALSE, scipen = 999)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[[1L]] %in% c("piloto", "completo")) {
  stop("Uso: Rscript --vanilla .../07b_02_marcadores_diferenciales.R piloto|completo")
}
modo <- args[[1L]]
set.seed(42)
if (!file.exists("README.md")) stop("Ejecutar desde raiz del proyecto")
paquetes <- c("Seurat", "SeuratObject", "BPCells")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan)) stop("Faltan paquetes: ", paste(faltan, collapse = ", "))
base <- Sys.getenv("RNASEQ_DATA_DIR", unset = "")
if (!nzchar(base)) base <- file.path("data", "processed")
entrada <- file.path(base, "GSE176078", "seurat_a07b_rowmajor_hvg2000.rds")
docs <- "docs/A_Analisis_SingleCell/07b_marcadores_diferenciales"
dir.create(docs, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(entrada)) stop("Falta A07b01: ", entrada)
archivo <- file.path(docs, if (modo == "piloto") "01_piloto_27_genes.csv" else "02_marcadores_completos.csv")
if (file.exists(archivo)) stop("Ya existe el resultado, no se sobrescribe: ", archivo)
cat("[A07b02] Modo: ", modo, " | Objeto: ", entrada, "\n", sep = "")
obj <- readRDS(entrada)
stopifnot(inherits(obj, "Seurat"), identical(as.integer(dim(obj)), c(29733L, 100064L)))
SeuratObject::DefaultAssay(obj) <- "RNA"
identidades <- as.character(SeuratObject::Idents(obj))
niveles <- as.character(0:31)
if (!setequal(unique(identidades), niveles)) stop("No coinciden los 32 clusters del objetivo A06")
if (!all(c("Patient", "celltype_major") %in% colnames(obj[[]]))) stop("Faltan metadatos")
capas <- SeuratObject::Layers(obj[["RNA"]])
if (!all(c("counts", "data") %in% capas)) stop("Faltan counts o data")
mat <- SeuratObject::LayerData(obj, assay = "RNA", layer = "data")
if (!inherits(mat, "IterableMatrix") ||
    !identical(as.character(BPCells::storage_order(mat)), "row")) {
  stop("RNA/data no esta en BPCells row-major. Revisar A07b01")
}
stopifnot(identical(as.integer(dim(mat)), c(29733L, 100064L)))
conteos_cl <- table(factor(identidades, levels = niveles))
print(conteos_cl)

if (modo == "piloto") {
  panel_file <- "docs/A_Analisis_SingleCell/07a_revision_marcadores/01_panel_marcadores_disponibilidad.csv"
  if (!file.exists(panel_file)) stop("Falta lista reproducible de A07a: ", panel_file)
  panel <- utils::read.csv(panel_file, stringsAsFactors = FALSE)
  if (!all(c("gen", "presente") %in% colnames(panel))) stop("Esquema inesperado en el panel A07a")
  genes <- unique(panel$gen[panel$presente %in% TRUE & panel$gen %in% rownames(obj)])
  if (length(genes) != 27L) stop("Se esperaban 27 genes disponibles, encontrados: ", length(genes))
  max_celulas <- 500L
  minimo_pct <- 0
  umbral_logfc <- 0
  positivos <- FALSE
  cat("[A07b02] PILOTO: 27 genes, 32 clusters, hasta 500 celulas por identidad en el test\n")
} else {
  genes <- NULL # todos los genes del ensayo RNA, no solo los 2.000 HVG de PCA
  max_celulas <- 1500L
  minimo_pct <- 0.10
  umbral_logfc <- 0.25
  positivos <- TRUE
  cat("[A07b02] COMPLETO EXPLORATORIO: genes de RNA, 32 clusters, ",
      "hasta 1500 celulas por identidad en el test\n", sep = "")
}
cat("[A07b02] Wilcoxon, RNA/data, densify=FALSE, semilla 42; sin efectos de donante modelados\n")
inicio <- Sys.time()
resultado <- Seurat::FindAllMarkers(
  object = obj,
  assay = "RNA",
  features = genes,
  slot = "data",
  test.use = "wilcox",
  only.pos = positivos,
  min.pct = minimo_pct,
  logfc.threshold = umbral_logfc,
  max.cells.per.ident = max_celulas,
  random.seed = 42,
  return.thresh = 1,
  densify = FALSE,
  verbose = TRUE
)
segundos <- as.numeric(difftime(Sys.time(), inicio, units = "secs"))
if (!is.data.frame(resultado) || nrow(resultado) == 0L) {
  stop("FindAllMarkers no devolvio genes. Revisar warnings/log de Seurat antes de continuar")
}
if (!"gene" %in% colnames(resultado)) resultado$gene <- rownames(resultado)
if (!all(c("gene", "cluster", "p_val", "p_val_adj", "pct.1", "pct.2") %in%
         colnames(resultado))) stop("Esquema inesperado de FindAllMarkers: ", paste(colnames(resultado), collapse = ", "))
fc <- intersect(c("avg_log2FC", "avg_logFC", "avg_diff"), colnames(resultado))
if (length(fc) != 1L) stop("No se encontro una columna inequívoca de cambio de expresion")
resultado$cluster <- as.character(resultado$cluster)
resultado$delta_pct <- as.numeric(resultado$pct.1) - as.numeric(resultado$pct.2)
resultado$significativo_bonferroni <- !is.na(resultado$p_val_adj) & resultado$p_val_adj < 0.05
resultado <- resultado[order(match(resultado$cluster, niveles),
                             -as.numeric(resultado[[fc]]), resultado$p_val_adj,
                             resultado$gene), , drop = FALSE]
utils::write.csv(resultado, archivo, row.names = FALSE)
cat("[A07b02] Resultado guardado: ", archivo, " | filas ", nrow(resultado), "\n", sep = "")

resumen <- data.frame(
  cluster = niveles,
  n_celulas_originales = as.integer(conteos_cl),
  n_genes_reportados = vapply(niveles, function(k) sum(resultado$cluster == k), integer(1)),
  n_bonferroni_005 = vapply(niveles, function(k) sum(resultado$cluster == k & resultado$significativo_bonferroni), integer(1)),
  stringsAsFactors = FALSE
)
utils::write.csv(resumen, file.path(docs, if (modo == "piloto") "01b_resumen_piloto.csv" else "03_resumen_por_cluster.csv"), row.names = FALSE)
parametros <- data.frame(
  modo = modo, muestra = "muestreo aleatorio por identidad dentro del test; 100064 celulas originales conservadas",
  n_genes_entrada = if (modo == "piloto") length(genes) else nrow(obj),
  n_clusters = length(niveles), n_celulas_originales = ncol(obj),
  min_pct = minimo_pct, logfc_threshold = umbral_logfc, only_pos = positivos,
  max_cells_per_ident = max_celulas, semilla = 42,
  prueba = "wilcox", capa = "RNA/data", almacenamiento = "row", densify = FALSE,
  return_thresh = 1, comparacion = "cluster vs resto; no ajuste por donante",
  segundos = round(segundos, 1), stringsAsFactors = FALSE
)
utils::write.csv(parametros, file.path(docs, if (modo == "piloto") "01c_parametros_piloto.csv" else "04_parametros_completo.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs, if (modo == "piloto") "01d_sessionInfo_piloto.txt" else "05_sessionInfo_completo.txt"))
if (modo == "completo") {
  # Top 3 por cluster: filtro de cambio y porcentaje de deteccion.
  # Seurat reporta p_val_adj corregido por Bonferroni sobre los genes analizados.
  candidatos <- resultado[
    resultado$significativo_bonferroni &
      is.finite(resultado[[fc]]) & resultado[[fc]] >= 0.50 &
      is.finite(resultado$delta_pct) & resultado$delta_pct >= 0.10,
    , drop = FALSE
  ]
  if (nrow(candidatos) > 0L) {
    candidatos <- candidatos[order(match(candidatos$cluster, niveles),
                                   -candidatos$delta_pct, -candidatos[[fc]],
                                   candidatos$p_val_adj, candidatos$gene), , drop = FALSE]
    candidatos <- do.call(rbind, lapply(niveles, function(k) utils::head(candidatos[candidatos$cluster == k, , drop = FALSE], 3L)))
  }
  if (is.null(candidatos) || nrow(candidatos) == 0L) {
    warning("No hubo candidatos con los filtros top3; no se crea heatmap diferencial aun")
  } else {
    utils::write.csv(candidatos, file.path(docs, "06_top3_por_cluster.csv"), row.names = FALSE)
    cat("[A07b02] Top3: ", nrow(candidatos), " filas de ",
        length(unique(candidatos$cluster)), " clusters; revisar cobertura\n", sep = "")
  }
  writeLines(c(
    "# A/07b02 - DE exploratorio de marcadores por cluster", "",
    "- Objeto derivado A07b01 con RNA/data BPCells row-major. A06 intacto.",
    "- Seurat::FindAllMarkers, Wilcoxon, 32 clusters, comparacion uno contra resto.",
    "- Se prueban genes disponibles en RNA (no restringido a 2000 HVG).",
    "- min.pct=0.10, logfc.threshold=0.25, only.pos=TRUE, return.thresh=1.",
    "- max.cells.per.ident=1500 y semilla 42: resultados EXPLORATORIOS SUBMUESTREADOS.",
    "- p_val_adj de Seurat corresponde a ajuste Bonferroni; no llamarlo FDR.",
    "- Los valores p a nivel celular no constituyen inferencia independiente por paciente.",
    "- 06_top3_por_cluster filtra Bonferroni<0.05, avg_log2FC>=0.5 y delta pct>=0.10.",
    "- La seleccion para firma predictiva en objetivo B se hara SOLO con donantes TRAIN.",
    "- No se sustituye evidencia de malignidad ni se reclasifican automaticamente celulas."
  ), file.path(docs, "07_metodologia_A07b02.md"))
}
cat("[A07b02] COMPLETADO ", modo, "; tiempo de DE: ", round(segundos, 1), " s\n", sep = "")
print(resumen, row.names = FALSE)
