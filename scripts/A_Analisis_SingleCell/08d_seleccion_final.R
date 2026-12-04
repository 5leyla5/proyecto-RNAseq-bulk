
# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# A/08d - Seleccion final de resolucion y cierre del objetivo A
# GSE176078
# ============================================================

source("scripts/A_Analisis_SingleCell/08_comun.R")

inicio <- Sys.time()

cat("\n[A08d] Iniciando cierre del objetivo A\n")

# 1. Validar etapas anteriores -------------------------------

etapas <- c(
  "08a_OK.txt",
  "08b_OK.txt",
  "08c_OK.txt"
)

stopifnot(
  all(file.exists(file.path(docs, etapas)))
)

salida <- file.path(docs, "09_seleccion_final")

if (dir.exists(salida)) {
  stop("Ya existe el directorio de cierre. Revisar.")
}

archivo_final <- file.path(
  localdir, "seurat_a08_final_r02.rds"
)

stopifnot(!file.exists(archivo_final))

dir.create(salida, recursive = TRUE)

# 2. Recuperar resultados existentes ------------------------

a <- read_assign()

clusters <- read.csv(
  file.path(docs, "08b_clusters.csv")
)

resumen <- read.csv(
  file.path(docs, "08b_resumen.csv")
)

marcadores <- read.csv(
  file.path(docs, "08c_marcadores.csv")
)

semillas <- read.csv(
  file.path(docs, "08c_ARI_semillas.csv")
)

composicion <- read.csv(
  file.path(docs, "08b_composicion.csv")
)

transiciones <- read.csv(
  file.path(docs, "08c_transiciones.csv")
)

stopifnot(
  nrow(a) == 100064L,
  anyDuplicated(a$cell) == 0L,
  !anyNA(a$r0.2),
  length(unique(a$r0.2)) == 24L
)

# 3. Configuracion seleccionada -----------------------------

resolucion_final <- 0.2

final <- clusters[
  clusters$resolution == resolucion_final,
]

final <- final[order(as.integer(final$cluster)), ]

stopifnot(
  nrow(final) == 24L,
  sum(final$n_cells) == 100064L,
  all(
    final$n_cells ==
      as.integer(table(a$r0.2)[as.character(final$cluster)])
  )
)

# 4. Agregar indicadores de revision ------------------------

final$revisar_pureza_lt80 <- final$purity < 0.80

final$revisar_donante_gt80 <-
  final$dominant_donor_fraction > 0.80

final$revisar_donante_unico <-
  final$n_donors == 1

final$revisar_tamano_lt50 <-
  final$n_cells < 50

final$revisar_cluster <-
  final$revisar_pureza_lt80 |
  final$revisar_donante_gt80 |
  final$revisar_tamano_lt50

# No se eliminan ni reclasifican celulas.
# Las banderas son exclusivamente descriptivas.

write.csv(
  final,
  file.path(salida, "01_caracterizacion_24_clusters.csv"),
  row.names = FALSE
)

# 5. Recuperar panel completo de marcadores -----------------

marker_final <- marcadores[
  marcadores$resolution == resolucion_final,
]

marker_final <- marker_final[
  order(
    as.integer(marker_final$cluster),
    -marker_final$mean_log
  ),
]

write.csv(
  marker_final,
  file.path(salida, "02_marcadores_por_cluster.csv"),
  row.names = FALSE
)

# Resumen descriptivo de los cinco genes del panel
# con mayor media log-normalizada por cluster.
# No corresponde a un analisis de expresion diferencial.

top5 <- do.call(
  rbind,
  lapply(
    split(marker_final, marker_final$cluster),
    function(x) {
      x <- x[order(-x$mean_log), ]
      head(x, 5)
    }
  )
)

top5 <- top5[
  order(as.integer(top5$cluster), -top5$mean_log),
]

write.csv(
  top5,
  file.path(salida, "03_top5_expresion_panel.csv"),
  row.names = FALSE
)

# 6. Composicion final --------------------------------------

comp_final <- composicion[
  composicion$resolution == resolucion_final,
]

write.csv(
  comp_final,
  file.path(salida, "04_composicion_final.csv"),
  row.names = FALSE
)

# Transicion entre la resolucion elegida y la alternativa

trans_final <- transiciones[
  transiciones$res1 == 0.2 &
  transiciones$res2 == 0.3,
]

write.csv(
  trans_final,
  file.path(salida, "05_transicion_02_03.csv"),
  row.names = FALSE
)

# 7. Resumen comparativo de estabilidad ---------------------

estabilidad <- do.call(
  rbind,
  lapply(
    split(semillas, semillas$resolution),
    function(x) {
      data.frame(
        resolution = unique(x$resolution),
        ARI_mean = mean(x$ARI),
        ARI_min = min(x$ARI),
        ARI_max = max(x$ARI),
        n_comparaciones = nrow(x)
      )
    }
  )
)

comparacion <- merge(
  resumen,
  estabilidad,
  by = "resolution"
)

comparacion <- comparacion[
  order(comparacion$resolution),
]

comparacion$decision <- c(
  "Seleccionada",
  "Alternativa_sensibilidad",
  "Configuracion_historica",
  "Exploratoria"
)[match(comparacion$resolution, c(0.2, 0.3, 0.5, 0.8))]

write.csv(
  comparacion,
  file.path(salida, "06_comparacion_decision.csv"),
  row.names = FALSE
)

# 8. Recuperar objeto A08 -----------------------------------

entrada <- file.path(
  localdir, "seurat_a08_resoluciones.rds"
)

stopifnot(file.exists(entrada))

cat("\n[A08d] Recuperando objeto Seurat A08\n")

obj <- readRDS(entrada)

stopifnot(
  identical(as.integer(dim(obj)), c(29733L, 100064L)),
  identical(colnames(obj), as.character(a$cell)),
  length(SeuratObject::VariableFeatures(obj)) == 2000L,
  all(
    c("counts", "data") %in%
      SeuratObject::Layers(obj[["RNA"]])
  ),
  "RNA_snn" %in% names(obj@graphs),
  all(c("pca", "umap") %in% names(obj@reductions))
)

stopifnot(
  identical(
    as.character(obj[[]][["A08_r0.2"]]),
    as.character(a$r0.2)
  )
)

# Comprobar acceso a las matrices respaldadas en disco

for (capa in c("counts", "data")) {
  mat <- SeuratObject::LayerData(
    obj, assay = "RNA", layer = capa
  )
  muestra <- as.matrix(mat[1:500, 1:10])

  stopifnot(
    all(is.finite(muestra)),
    any(muestra > 0)
  )
}

rm(mat, muestra)

# 9. Registrar particion seleccionada -----------------------

obj$cluster_A06_original <- as.character(a$original)

obj$cluster_A_final <- factor(
  as.character(a$r0.2),
  levels = as.character(0:23)
)

obj$resolution_A_final <- resolucion_final

SeuratObject::Idents(obj) <- obj$cluster_A_final

obj$seurat_clusters <- SeuratObject::Idents(obj)

stopifnot(
  length(unique(SeuratObject::Idents(obj))) == 24L,
  identical(
    as.character(obj$celltype_major),
    as.character(a$celltype_major)
  )
)

# Las anotaciones originales celltype_major se conservan.
# Las identidades activas corresponden al clustering final.
# No confundir ambas variables en el objetivo B.

# 10. Guardar objeto final ----------------------------------

cat("\n[A08d] Guardando objeto final\n")

temporal <- paste0(archivo_final, ".tmp")

saveRDS(obj, temporal)

stopifnot(
  file.rename(temporal, archivo_final)
)

rm(obj)
gc()

verificacion <- readRDS(archivo_final)

stopifnot(
  identical(as.integer(dim(verificacion)),
            c(29733L, 100064L)),
  identical(
    as.character(SeuratObject::Idents(verificacion)),
    as.character(a$r0.2)
  )
)

rm(verificacion)
gc()

# 11. Registrar parametros definitivos ----------------------

sel <- comparacion[
  comparacion$resolution == resolucion_final,
]

configuracion <- data.frame(
  dataset = "GSE176078",
  run_id = run,
  n_genes = 29733L,
  n_cells = 100064L,
  n_donors = 26L,
  n_celltypes = 9L,
  n_hvg = 2000L,
  pcs_calculados = 30L,
  pcs_utilizados = 20L,
  resolution = resolucion_final,
  n_clusters = sel$n_clusters,
  algorithm = 1L,
  seed = 42L,
  graph = "RNA_snn",
  weighted_purity = sel$weighted_purity,
  ARI_mean = sel$ARI_mean,
  ARI_min = sel$ARI_min,
  etiqueta_biologica = "celltype_major",
  uso_clusters = "Caracterizacion_exploratoria_A",
  seleccion_marcadores_B = "Solo_donantes_train",
  objeto_final = archivo_final
)

write.csv(
  configuracion,
  file.path(salida, "07_configuracion_final_A.csv"),
  row.names = FALSE
)

# 12. Documentacion cientifica ------------------------------

informe <- c(
  "# Cierre del objetivo A - GSE176078",
  "",
  "## Decision metodologica",
  "",
  "Se selecciona la resolucion 0.2 para la",
  "caracterizacion exploratoria final del atlas.",
  "",
  paste("- RUN_ID:", run),
  paste("- Celulas:", 100064),
  paste("- Genes:", 29733),
  paste("- Donantes:", 26),
  paste("- HVG:", 2000),
  paste("- PC utilizadas:", 20),
  paste("- Clusters:", sel$n_clusters),
  paste("- Pureza ponderada (%):",
        round(100 * sel$weighted_purity, 4)),
  paste("- ARI medio:",
        round(sel$ARI_mean, 6)),
  paste("- ARI minimo:",
        round(sel$ARI_min, 6)),
  "",
  "## Fundamento",
  "",
  "- Mayor estabilidad algoritmica observada.",
  "- Menor complejidad del agrupamiento.",
  "- Conservacion de los principales linajes.",
  "- Ausencia de mejora relevante de pureza",
  "  al incrementar la resolucion.",
  "- Coherencia con el objetivo de deconvolucion",
  "  de tipos celulares principales.",
  "",
  "## Resoluciones alternativas",
  "",
  "- 0.3: alternativa de sensibilidad.",
  "- 0.5: configuracion historica A06 y A07.",
  "- 0.8: exploracion de mayor granularidad.",
  "",
  "## Limitaciones",
  "",
  "- Solo tres semillas sobre un grafo fijo.",
  "- Pureza relativa a anotaciones originales.",
  "- Especificidad de clusters por donante.",
  "- DotPlots descriptivos, no pruebas DE.",
  "- Diferencias de software entre plataformas.",
  "- No se demuestra superioridad predictiva",
  "  de la resolucion seleccionada.",
  "",
  "## Implicaciones para el objetivo B",
  "",
  "- Conservar celltype_major como etiqueta original.",
  "- No utilizar los 24 clusters como clases",
  "  automaticas de deconvolucion.",
  "- Seleccionar firmas solo con donantes train.",
  "- No utilizar resultados globales de A",
  "  para seleccionar marcadores predictivos.",
  "- Validar mediante pseudobulk independiente.",
  "- Las banderas de revision no implican",
  "  eliminacion o reclasificacion de celulas.",
  "",
  "## Referencias",
  "",
  "- Wu et al. (2021). Nature Genetics.",
  "  https://doi.org/10.1038/s41588-021-00911-1",
  "- Wang et al. (2019). Nature Communications.",
  "  https://doi.org/10.1038/s41467-018-08023-x",
  "- Luecken y Theis (2019).",
  "  https://doi.org/10.15252/msb.20188746"
)

writeLines(
  informe,
  file.path(salida, "08_decision_metodologica.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(salida, "09_sessionInfo.txt")
)

# 13. Finalizacion ------------------------------------------

fin <- Sys.time()

print(configuracion)

cat("\nClusters para revision descriptiva:\n")

print(
  final[
    final$revisar_cluster,
    c(
      "cluster", "n_cells", "dominant_type",
      "purity", "n_donors",
      "dominant_donor",
      "dominant_donor_fraction"
    )
  ],
  row.names = FALSE
)

cat(
  "\nMinutos:",
  as.numeric(difftime(fin, inicio, units = "mins")),
  "\n"
)

finish("08d")

cat("\n[A08d] COMPLETADO\n")
cat("Objeto final:", archivo_final, "\n")
cat("Documentacion:", salida, "\n")
