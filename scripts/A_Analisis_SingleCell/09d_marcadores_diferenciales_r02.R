# ============================================================
# BIOINFORMATICA II
# A09d - Marcadores diferenciales de clusters definitivos
# Resolucion 0.2 | Windows | BPCells
# ============================================================

options(stringsAsFactors = FALSE, scipen = 999)

inicio <- Sys.time()

library(Seurat)
library(BPCells)

set.seed(42)

stopifnot(file.exists("README.md"))

# 1. Rutas ----------------------------------------------------

entrada <- paste0(
  "data/processed/GSE176078/A09/",
  "seurat_a09_rowmajor_r02.rds"
)

control_previo <- paste0(
  "docs/A_Analisis_SingleCell/",
  "09_marcadores_r02/02_rowmajor/A09c_OK.txt"
)

docs <- paste0(
  "docs/A_Analisis_SingleCell/",
  "09_marcadores_r02/03_marcadores_diferenciales"
)

stopifnot(
  file.exists(entrada),
  file.exists(control_previo),
  identical(trimws(readLines(control_previo)), "OK")
)

dir.create(
  docs,
  recursive = TRUE,
  showWarnings = FALSE
)

marca <- file.path(docs, "A09d_OK.txt")

if (file.exists(marca)) {
  stop("A09d ya completado. No se sobrescriben resultados.")
}

hash_antes <- unname(tools::md5sum(entrada))

# 2. Abrir objeto definitivo --------------------------------

cat("\n[A09d] Abriendo objeto Seurat\n")

obj <- readRDS(entrada)

DefaultAssay(obj) <- "RNA"

stopifnot(
  inherits(obj, "Seurat"),
  nrow(obj) == 29733L,
  ncol(obj) == 100064L,
  length(unique(Idents(obj))) == 24L,
  "Patient" %in% colnames(obj[[]]),
  "celltype_major" %in% colnames(obj[[]]),
  "cluster_A_final" %in% colnames(obj[[]])
)

stopifnot(
  identical(
    as.character(Idents(obj)),
    as.character(obj$cluster_A_final)
  )
)

mat <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

stopifnot(
  inherits(mat, "IterableMatrix"),
  as.character(
    BPCells::storage_order(mat)
  ) == "row"
)

# 3. Composicion por cluster ---------------------------------

md <- obj[[]]

md$cluster <- as.character(Idents(obj))

tipos <- table(
  md$cluster,
  md$celltype_major
)

donantes <- table(
  md$cluster,
  md$Patient
)

composicion <- data.frame(

  cluster = rownames(tipos),

  n_cells = as.integer(
    rowSums(tipos)
  ),

  n_donantes = rowSums(
    donantes > 0
  ),

  tipo_dominante = colnames(tipos)[
    max.col(tipos, ties.method = "first")
  ],

  pureza = apply(tipos, 1, max) /
    rowSums(tipos),

  fraccion_donante_dominante =
    apply(donantes, 1, max) /
    rowSums(donantes)
)

composicion$cluster_pequeno <-
  composicion$n_cells < 50

composicion <- composicion[
  order(as.integer(composicion$cluster)),
]

write.csv(
  composicion,
  file.path(docs, "01_composicion_clusters.csv"),
  row.names = FALSE
)

cat("\nComposicion de clusters:\n")

print(composicion, row.names = FALSE)

# 4. Parametros estadisticos ---------------------------------

parametros <- data.frame(

  parametro = c(
    "resolution",
    "n_clusters",
    "assay",
    "slot",
    "test.use",
    "min.pct",
    "logfc.threshold",
    "only.pos",
    "return.thresh",
    "max.cells.per.ident",
    "densify",
    "random.seed",
    "ajuste_p",
    "unidad_prueba"
  ),

  valor = c(
    "0.2",
    "24",
    "RNA",
    "data",
    "wilcox",
    "0.10",
    "0.25",
    "TRUE",
    "1",
    "1500",
    "FALSE",
    "42",
    "Bonferroni",
    "celula_exploratoria"
  )
)

write.csv(
  parametros,
  file.path(docs, "02_parametros.csv"),
  row.names = FALSE
)

# 5. FindAllMarkers ------------------------------------------

cat("\n========================================\n")
cat("A09d - FINDALLMARKERS RESOLUCION 0.2\n")
cat("========================================\n")

cat("\nPrueba: Wilcoxon\n")
cat("Comparacion: cluster contra resto\n")
cat("Maximo de celulas por identidad: 1500\n")
cat("Inicio:", format(Sys.time()), "\n\n")

marcadores <- Seurat::FindAllMarkers(

  object = obj,

  assay = "RNA",

  slot = "data",

  test.use = "wilcox",

  min.pct = 0.10,

  logfc.threshold = 0.25,

  only.pos = TRUE,

  return.thresh = 1,

  max.cells.per.ident = 1500,

  random.seed = 42,

  densify = FALSE,

  verbose = TRUE
)

stopifnot(
  is.data.frame(marcadores),
  nrow(marcadores) > 0,
  all(
    c(
      "gene",
      "cluster",
      "avg_log2FC",
      "p_val",
      "p_val_adj",
      "pct.1",
      "pct.2"
    ) %in% names(marcadores)
  )
)

# 6. Calcular diferencia de deteccion -------------------------

marcadores$cluster <- as.character(
  marcadores$cluster
)

marcadores$delta_pct <-
  marcadores$pct.1 -
  marcadores$pct.2

marcadores$significativo_bonferroni <-
  !is.na(marcadores$p_val_adj) &
  marcadores$p_val_adj < 0.05

marcadores$marcador_prioritario <-
  marcadores$significativo_bonferroni &
  is.finite(marcadores$avg_log2FC) &
  marcadores$avg_log2FC >= 0.5 &
  marcadores$delta_pct >= 0.10

idx <- match(
  marcadores$cluster,
  composicion$cluster
)

stopifnot(!anyNA(idx))

marcadores$n_cells_cluster <-
  composicion$n_cells[idx]

marcadores$n_donantes_cluster <-
  composicion$n_donantes[idx]

marcadores$tipo_dominante <-
  composicion$tipo_dominante[idx]

marcadores$cluster_pequeno <-
  composicion$cluster_pequeno[idx]

marcadores <- marcadores[
  order(
    as.integer(marcadores$cluster),
    -marcadores$delta_pct,
    -marcadores$avg_log2FC,
    marcadores$p_val_adj,
    marcadores$gene
  ),
]

write.csv(
  marcadores,
  file.path(docs, "03_marcadores_completos.csv"),
  row.names = FALSE
)

# 7. Marcadores prioritarios ---------------------------------

prioritarios <- marcadores[
  marcadores$marcador_prioritario,
  ,
  drop = FALSE
]

write.csv(
  prioritarios,
  file.path(docs, "04_marcadores_prioritarios.csv"),
  row.names = FALSE
)

# 8. Seleccionar top 5 por cluster ----------------------------

top5 <- do.call(
  rbind,
  lapply(
    composicion$cluster,
    function(k) {

      x <- prioritarios[
        prioritarios$cluster == k,
        ,
        drop = FALSE
      ]

      x <- head(x, 5)

      x$rank <- seq_len(nrow(x))

      x
    }
  )
)

write.csv(
  top5,
  file.path(docs, "05_top5_por_cluster.csv"),
  row.names = FALSE
)

# 9. Resumen por cluster -------------------------------------

resumen <- composicion

resumen$n_marcadores <- vapply(
  resumen$cluster,
  function(k) {
    sum(marcadores$cluster == k)
  },
  integer(1)
)

resumen$n_significativos <- vapply(
  resumen$cluster,
  function(k) {
    sum(
      marcadores$cluster == k &
        marcadores$significativo_bonferroni
    )
  },
  integer(1)
)

resumen$n_prioritarios <- vapply(
  resumen$cluster,
  function(k) {
    sum(prioritarios$cluster == k)
  },
  integer(1)
)

resumen$n_top5 <- vapply(
  resumen$cluster,
  function(k) {
    sum(top5$cluster == k)
  },
  integer(1)
)

write.csv(
  resumen,
  file.path(docs, "06_resumen_por_cluster.csv"),
  row.names = FALSE
)

# 10. Verificar integridad -----------------------------------

hash_despues <- unname(
  tools::md5sum(entrada)
)

stopifnot(
  identical(hash_antes, hash_despues)
)

write.csv(
  data.frame(
    archivo = entrada,
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  file.path(docs, "07_integridad_fuentes.csv"),
  row.names = FALSE
)

# 11. Documentar metodologia --------------------------------

writeLines(
  c(
    "# A09d - Marcadores de la resolucion definitiva",
    "",
    "Resolucion 0.2: 24 clusters.",
    "Se conserva el objeto original A08.",
    "No se recalcula normalizacion ni clustering.",
    "Se utiliza RNA/data con BPCells row-major.",
    "FindAllMarkers: Wilcoxon, cluster contra resto.",
    "min.pct=0.10 y logfc.threshold=0.25.",
    "only.pos=TRUE y return.thresh=1.",
    "max.cells.per.ident=1500, semilla 42.",
    "",
    "El analisis es exploratorio a nivel celular.",
    "No se modela la dependencia entre celulas",
    "procedentes de un mismo donante.",
    "",
    "El ajuste de Seurat es Bonferroni, no FDR.",
    "Marcadores prioritarios: p ajustado <0.05,",
    "log2FC >=0.5 y delta de deteccion >=0.10.",
    "",
    "Se senalan clusters con menos de 50 celulas.",
    "La pureza se calcula respecto de etiquetas originales.",
    "No representa confianza de transferencia de etiquetas.",
    "",
    "Se utilizan los 26 donantes exclusivamente",
    "para caracterizacion descriptiva del atlas.",
    "Estos marcadores NO modifican la firma NNLS",
    "ni las referencias congeladas en B.",
    "No se modifica ninguna prediccion TEST.",
    "",
    "Se complementara con un analisis pseudobulk",
    "considerando al donante y utilizando TRAIN."
  ),
  file.path(docs, "08_metodologia.md")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(docs, "09_sessionInfo.txt")
)

# 12. Controles finales --------------------------------------

controles <- data.frame(

  indicador = c(
    "Genes_disponibles",
    "Celulas_disponibles",
    "Clusters_evaluados",
    "Clusters_con_resultados",
    "Clusters_con_prioritarios",
    "Clusters_sin_prioritarios",
    "Clusters_menos_50_celulas",
    "Marcadores_totales",
    "Marcadores_significativos",
    "Marcadores_prioritarios",
    "Marcadores_top5",
    "Objeto_original_modificado",
    "Referencias_reajustadas"
  ),

  valor = c(
    nrow(obj),
    ncol(obj),
    nrow(resumen),
    sum(resumen$n_marcadores > 0),
    sum(resumen$n_prioritarios > 0),
    sum(resumen$n_prioritarios == 0),
    sum(resumen$cluster_pequeno),
    nrow(marcadores),
    sum(marcadores$significativo_bonferroni),
    nrow(prioritarios),
    nrow(top5),
    0L,
    0L
  )
)

write.csv(
  controles,
  file.path(docs, "10_controles_A09d.csv"),
  row.names = FALSE
)

cat("\n========================================\n")
cat("A09d - RESULTADOS FINALES\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESUMEN POR CLUSTER ---\n")

print(
  resumen[
    ,
    c(
      "cluster",
      "tipo_dominante",
      "n_cells",
      "n_donantes",
      "pureza",
      "n_marcadores",
      "n_prioritarios"
    )
  ],
  row.names = FALSE
)

cat("\n--- TOP 5 MARCADORES POR CLUSTER ---\n")

print(
  top5[
    ,
    c(
      "cluster",
      "gene",
      "tipo_dominante",
      "avg_log2FC",
      "delta_pct",
      "p_val_adj"
    )
  ],
  row.names = FALSE
)

cat(
  "\nTiempo en minutos:",
  round(
    as.numeric(
      difftime(Sys.time(), inicio, units = "mins")
    ),
    2
  ),
  "\n"
)

if (any(resumen$n_marcadores == 0)) {
  stop("Uno o mas clusters sin resultados. Revisar advertencias.")
}

writeLines("OK", marca)

cat("\n[A09d] COMPLETADO\n")
