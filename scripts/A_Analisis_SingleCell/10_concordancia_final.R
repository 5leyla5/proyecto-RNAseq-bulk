# ============================================================
# BIOINFORMATICA II
# A10 - Figuras definitivas y concordancia biologica
# Resolucion 0.2 | Windows
# ============================================================

options(stringsAsFactors = FALSE, scipen = 0)

library(Seurat)
library(BPCells)
library(ggplot2)

set.seed(42)

inicio <- Sys.time()

# 1. Rutas ----------------------------------------------------

entrada <- paste0(
  "data/processed/GSE176078/A09/",
  "seurat_a09_rowmajor_r02.rds"
)

previo <- paste0(
  "docs/A_Analisis_SingleCell/",
  "09_marcadores_r02/03_marcadores_diferenciales"
)

docs <- paste0(
  "docs/A_Analisis_SingleCell/",
  "10_concordancia_final"
)

figs <- paste0(
  "figures/A_Analisis_SingleCell/",
  "10_concordancia_final"
)

stopifnot(
  file.exists(entrada),
  file.exists(file.path(previo, "A09d_OK.txt"))
)

for (p in c(docs, figs)) {

  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

marca <- file.path(docs, "A10_OK.txt")

if (file.exists(marca)) {
  stop("A10 ya completado.")
}

fuentes <- c(
  entrada,
  file.path(previo, "03_marcadores_completos.csv"),
  file.path(previo, "05_top5_por_cluster.csv"),
  file.path(previo, "06_resumen_por_cluster.csv")
)

stopifnot(all(file.exists(fuentes)))

hash_antes <- unname(tools::md5sum(fuentes))

# 2. Recuperar datos -----------------------------------------

obj <- readRDS(entrada)

md <- obj[[]]

md$cluster <- factor(
  as.character(Idents(obj)),
  levels = as.character(0:23)
)

marcadores <- read.csv(
  fuentes[2],
  colClasses = c(cluster = "character")
)

top5 <- read.csv(
  fuentes[3],
  colClasses = c(cluster = "character")
)

resumen <- read.csv(
  fuentes[4],
  colClasses = c(cluster = "character")
)

stopifnot(
  nrow(obj) == 29733L,
  ncol(obj) == 100064L,
  length(unique(md$cluster)) == 24L,
  nrow(marcadores) == 69162L,
  nrow(top5) == 120L,
  nrow(resumen) == 24L
)

# 3. Tema y exportacion --------------------------------------

tema <- theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    )
  )

guardar <- function(p, nombre, ancho, alto) {

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nombre, ".", ext)),
      plot = p,
      width = ancho,
      height = alto,
      units = "in",
      dpi = 300,
      bg = "white"
    )
  }
}

tabla <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

# 4. UMAP definitivos ----------------------------------------

cat("\n[A10] Generando UMAP\n")

xy <- Embeddings(obj, "umap")

stopifnot(
  identical(rownames(xy), rownames(md))
)

u <- data.frame(
  UMAP1 = xy[, 1],
  UMAP2 = xy[, 2],
  cluster = md$cluster,
  tipo = md$celltype_major
)

u <- u[sample.int(nrow(u)), ]

p1 <- ggplot(
  u,
  aes(UMAP1, UMAP2, color = cluster)
) +

  geom_point(size = 0.22, alpha = 0.8) +

  coord_equal() +

  guides(
    color = guide_legend(
      ncol = 2,
      override.aes = list(size = 3)
    )
  ) +

  labs(
    title = "Clustering definitivo: resolucion 0.2",
    subtitle = "100064 celulas | 24 clusters | 26 donantes",
    color = "Cluster"
  ) +

  tema

guardar(p1, "01_UMAP_clusters_r02", 13, 9)

p2 <- ggplot(
  u,
  aes(UMAP1, UMAP2, color = tipo)
) +

  geom_point(size = 0.22, alpha = 0.8) +

  coord_equal() +

  guides(
    color = guide_legend(
      override.aes = list(size = 3)
    )
  ) +

  labs(
    title = "UMAP con anotaciones originales",
    subtitle = "Nueve tipos celulares de GSE176078",
    color = "Tipo celular"
  ) +

  tema

guardar(p2, "02_UMAP_tipos_originales", 13, 9)

# 5. Concordancia cluster-tipo -------------------------------

cat("\n[A10] Concordancia celular\n")

conteos <- table(
  md$cluster,
  md$celltype_major
)

concordancia <- as.data.frame(conteos)

names(concordancia) <- c(
  "cluster", "tipo", "n_cells"
)

concordancia$porcentaje <- 100 *
  concordancia$n_cells /
  as.numeric(
    rowSums(conteos)[
      as.character(concordancia$cluster)
    ]
  )

pureza_global <- sum(
  apply(conteos, 1, max)
) / sum(conteos)

stopifnot(
  sum(concordancia$n_cells) == 100064L,
  abs(pureza_global - 0.967891) < 0.0001
)

tabla(
  concordancia,
  "01_concordancia_cluster_tipo.csv"
)

p3 <- ggplot(
  concordancia,
  aes(tipo, cluster, fill = porcentaje)
) +

  geom_tile(color = "white") +

  geom_text(
    aes(
      label = ifelse(
        porcentaje >= 5,
        sprintf("%.0f", porcentaje),
        ""
      ),
      color = porcentaje >= 60
    ),
    size = 3
  ) +

  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +

  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#21618C",
    limits = c(0, 100)
  ) +

  scale_y_discrete(limits = rev) +

  labs(
    title = "Concordancia cluster y tipo celular",
    subtitle = sprintf(
      "Pureza ponderada global: %.2f%%",
      100 * pureza_global
    ),
    x = "Anotacion original",
    y = "Cluster",
    fill = "% de celulas"
  ) +

  tema +

  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

guardar(p3, "03_concordancia_heatmap", 13, 11)

# 6. Panel biologico de marcadores ----------------------------

panel <- list(
  "T-cells" = c("CD3D", "CD3E", "CD7"),
  "B-cells" = c("MS4A1", "CD79A", "CD37"),
  "Myeloid" = c("LYZ", "TYROBP", "AIF1"),
  "Endothelial" = c("VWF", "PECAM1", "PLVAP"),
  "CAFs" = c("DCN", "LUM", "COL1A2"),
  "PVL" = c("RGS5", "PDGFRB", "MYL9", "TAGLN"),
  "Plasmablasts" = c("MZB1", "JCHAIN", "IGHG1"),
  "Epithelial" = c("EPCAM", "KRT8", "KRT18", "KRT19"),
  "Basal_epithelial" = c("KRT5", "KRT14", "KRT17"),
  "Proliferation" = c("MKI67", "TYMS", "STMN1")
)

panel_tab <- do.call(
  rbind,
  lapply(names(panel), function(k) {

    data.frame(
      grupo = k,
      gene = panel[[k]]
    )
  })
)

panel_tab$disponible <- panel_tab$gene %in% rownames(obj)

tabla(
  panel_tab,
  "02_disponibilidad_panel_biologico.csv"
)

genes <- unique(
  panel_tab$gene[panel_tab$disponible]
)

stopifnot(length(genes) > 0)

# 7. Expresion descriptiva por grupos -------------------------

mat <- LayerData(
  obj,
  assay = "RNA",
  layer = "data"
)

resumir_expresion <- function(genes, grupos) {

  genes <- unique(genes)

  stopifnot(
    all(genes %in% rownames(mat)),
    length(grupos) == ncol(mat)
  )

  indices <- split(
    seq_along(grupos),
    grupos,
    drop = TRUE
  )

  resultado <- lapply(
    names(indices),
    function(k) {

      idx <- indices[[k]]

      bloques <- split(
        idx,
        ceiling(seq_along(idx) / 2000)
      )

      suma <- numeric(length(genes))

      detectados <- numeric(length(genes))

      for (b in bloques) {

        z <- as.matrix(
          mat[genes, b, drop = FALSE]
        )

        suma <- suma + rowSums(expm1(z))

        detectados <- detectados + rowSums(z > 0)
      }

      data.frame(
        grupo = k,
        gene = genes,
        n_cells = length(idx),
        expresion_media = suma / length(idx),
        pct_expresion = 100 * detectados / length(idx)
      )
    }
  )

  resultado <- do.call(rbind, resultado)

  resultado$log_media <- log1p(
    resultado$expresion_media
  )

  resultado$z_score <- ave(
    resultado$log_media,
    resultado$gene,
    FUN = function(x) {

      s <- sd(x)

      if (is.na(s) || s == 0) {
        return(rep(0, length(x)))
      }

      (x - mean(x)) / s
    }
  )

  resultado
}

cat("\n[A10] Calculando DotPlot biologico\n")

dot <- resumir_expresion(
  genes,
  md$celltype_major
)

tabla(
  dot,
  "03_expresion_panel_por_tipo.csv"
)

dot$gene <- factor(
  dot$gene,
  levels = genes
)

dot$z_visual <- pmax(
  -2,
  pmin(2, dot$z_score)
)

p4 <- ggplot(
  dot,
  aes(
    gene,
    grupo,
    size = pct_expresion,
    color = z_visual
  )
) +

  geom_point() +

  scale_size_area(
    max_size = 8,
    limits = c(0, 100)
  ) +

  scale_color_gradient2(
    low = "#2166AC",
    mid = "#F3F3F3",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2, 2)
  ) +

  labs(
    title = "Marcadores biologicos por tipo celular",
    subtitle = "Anotaciones originales del atlas",
    x = NULL,
    y = NULL,
    size = "% deteccion",
    color = "Z-score",
    caption = paste(
      "Color: expresion media estandarizada por gen.",
      "Analisis descriptivo, no inferencia por paciente."
    )
  ) +

  tema +

  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

guardar(p4, "04_DotPlot_marcadores_biologicos", 16, 7)

# 8. Heatmap de marcadores diferenciales ----------------------

cat("\n[A10] Heatmap de marcadores diferenciales\n")

# Tres marcadores prioritarios de cada cluster.
# Un gen puede aparecer en varios clusters.

seleccion <- top5[top5$rank <= 3, ]

genes_heat <- unique(seleccion$gene)

heat <- resumir_expresion(
  genes_heat,
  md$cluster
)

tabla(
  heat,
  "04_expresion_marcadores_por_cluster.csv"
)

heat$grupo <- factor(
  heat$grupo,
  levels = as.character(0:23)
)

heat$gene <- factor(
  heat$gene,
  levels = rev(genes_heat)
)

heat$z_visual <- pmax(
  -2,
  pmin(2, heat$z_score)
)

p5 <- ggplot(
  heat,
  aes(grupo, gene, fill = z_visual)
) +

  geom_tile() +

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-2, 2)
  ) +

  labs(
    title = "Marcadores diferenciales de los 24 clusters",
    subtitle = "Hasta tres marcadores prioritarios por cluster",
    x = "Cluster",
    y = "Gen",
    fill = "Z-score",
    caption = paste(
      "Expresion media estandarizada por gen.",
      "Genes repetidos representados una sola vez."
    )
  ) +

  tema +

  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 7)
  )

guardar(
  p5,
  "05_heatmap_marcadores_diferenciales",
  13,
  max(10, length(genes_heat) * 0.23 + 3)
)

# 9. Magnitud y significancia --------------------------------

cat("\n[A10] Fold Change y significancia\n")

de <- marcadores

de$cluster <- factor(
  de$cluster,
  levels = as.character(0:23)
)

de$neglog10 <- -log10(
  pmax(de$p_val_adj, .Machine$double.xmin)
)

de$neglog10_visual <- pmin(de$neglog10, 80)

de$estado <- ifelse(
  de$marcador_prioritario,
  "Prioritario",
  "Otros"
)

p6 <- ggplot(
  de,
  aes(
    avg_log2FC,
    neglog10_visual,
    color = estado
  )
) +

  geom_point(
    size = 0.35,
    alpha = 0.4
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  geom_vline(
    xintercept = 0.5,
    linetype = "dashed"
  ) +

  facet_wrap(~cluster, ncol = 4) +

  scale_color_manual(
    values = c(
      "Prioritario" = "#B2182B",
      "Otros" = "#9CA3AF"
    )
  ) +

  labs(
    title = "Magnitud y significancia por cluster",
    subtitle = "Wilcoxon exploratorio | Ajuste Bonferroni",
    x = "Log2 Fold Change",
    y = "-log10(p ajustado), limitado a 80",
    color = NULL,
    caption = paste(
      "Solo marcadores positivos: no es un volcano bilateral.",
      "El recorte del eje Y es exclusivamente visual."
    )
  ) +

  tema

guardar(p6, "06_FC_significancia", 15, 18)

# 10. Pureza y concentracion por donante ----------------------

cat("\n[A10] Heterogeneidad por donante\n")

resumen$alerta <- with(
  resumen,
  pureza < 0.80 |
    fraccion_donante_dominante > 0.80 |
    n_cells < 50
)

resumen$cluster <- factor(
  resumen$cluster,
  levels = as.character(0:23)
)

tabla(
  resumen,
  "05_auditoria_biologica_clusters.csv"
)

largos <- rbind(

  data.frame(
    cluster = resumen$cluster,
    indicador = "Pureza celular",
    porcentaje = 100 * resumen$pureza
  ),

  data.frame(
    cluster = resumen$cluster,
    indicador = "Donante dominante",
    porcentaje = 100 *
      resumen$fraccion_donante_dominante
  )
)

p7 <- ggplot(
  largos,
  aes(cluster, porcentaje, fill = indicador)
) +

  geom_col() +

  facet_wrap(
    ~indicador,
    ncol = 1
  ) +

  geom_hline(
    yintercept = 80,
    linetype = "dashed"
  ) +

  scale_fill_manual(
    values = c(
      "Pureza celular" = "#347B91",
      "Donante dominante" = "#C98D47"
    ),
    guide = "none"
  ) +

  labs(
    title = "Pureza y concentracion por donante",
    subtitle = "Los clusters no son replicas biologicas",
    x = "Cluster",
    y = "Porcentaje",
    caption = "Linea de referencia exploratoria: 80%."
  ) +

  tema

guardar(p7, "07_pureza_dependencia_donante", 13, 9)

# 11. Auditoria de integridad --------------------------------

hash_despues <- unname(
  tools::md5sum(fuentes)
)

stopifnot(
  identical(hash_antes, hash_despues)
)

tabla(
  data.frame(
    archivo = fuentes,
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "06_integridad_fuentes.csv"
)

archivos <- list.files(
  figs,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

stopifnot(
  length(archivos) == 14L,
  all(file.info(archivos)$size > 0)
)

tabla(
  data.frame(
    archivo = archivos,
    bytes = file.info(archivos)$size,
    md5 = unname(tools::md5sum(archivos))
  ),
  "07_inventario_figuras.csv"
)

# 12. Conclusiones -------------------------------------------

writeLines(
  c(
    "# A10 - Concordancia biologica definitiva",
    "",
    "Se conservan las nueve etiquetas originales del atlas.",
    "La resolucion definitiva es 0.2 con 24 clusters.",
    sprintf(
      "Pureza ponderada: %.4f%%.",
      100 * pureza_global
    ),
    "",
    "Los marcadores diferenciales muestran coherencia",
    "con diversos linajes celulares originales.",
    "CD3D y CD3E caracterizan el cluster 0.",
    "LYZ, AIF1 y TYROBP caracterizan el cluster 1.",
    "VWF y PECAM1 caracterizan el cluster 2.",
    "DCN y LUM caracterizan el cluster 3.",
    "MZB1 y JCHAIN caracterizan el cluster 9.",
    "MS4A1 y CD79A caracterizan el cluster 10.",
    "",
    "CD79A aparece en B-cells y Plasmablasts.",
    "Esto no demuestra una causa del error de MuSiC.",
    "",
    "El cluster 17 presenta marcadores proliferativos.",
    "El cluster 8 presenta menor pureza.",
    "Los clusters 16 y 23 contienen un solo donante.",
    "",
    "El analisis es descriptivo y exploratorio.",
    "No se realiza transferencia de etiquetas.",
    "No se demuestra malignidad mediante marcadores aislados.",
    "Los p-valores celulares no constituyen evidencia",
    "independiente por paciente.",
    "",
    "El panel biologico es complementario.",
    "La expresion se resume sobre las celulas observadas.",
    "No se modifica el conjunto de marcadores NNLS.",
    "No se modifica MuSiC ni las predicciones TEST."
  ),
  file.path(docs, "08_interpretacion_A10.md")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(docs, "09_sessionInfo.txt")
)

controles <- data.frame(

  indicador = c(
    "Celulas",
    "Clusters",
    "Tipos_celulares",
    "Pureza_ponderada_pct",
    "Marcadores_panel_disponibles",
    "Marcadores_heatmap_unicos",
    "Clusters_pureza_lt80",
    "Clusters_un_solo_donante",
    "Clusters_donante_dominante_gt80",
    "Clusters_menos_50_celulas",
    "Figuras_PNG",
    "Figuras_PDF",
    "Fuentes_modificadas"
  ),

  valor = c(
    ncol(obj),
    length(unique(md$cluster)),
    length(unique(md$celltype_major)),
    100 * pureza_global,
    length(genes),
    length(genes_heat),
    sum(resumen$pureza < 0.80),
    sum(resumen$n_donantes == 1),
    sum(resumen$fraccion_donante_dominante > 0.80),
    sum(resumen$n_cells < 50),
    sum(tools::file_ext(archivos) == "png"),
    sum(tools::file_ext(archivos) == "pdf"),
    sum(hash_antes != hash_despues)
  )
)

tabla(
  controles,
  "10_controles_A10.csv"
)

cat("\n====================================\n")
cat("A10 - CONCORDANCIA FINAL\n")
cat("====================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- CLUSTERS CON ALERTAS ---\n")

print(
  resumen[
    resumen$alerta,
    c(
      "cluster",
      "tipo_dominante",
      "n_cells",
      "n_donantes",
      "pureza",
      "fraccion_donante_dominante"
    )
  ],
  row.names = FALSE
)

cat("\n--- FIGURAS ---\n")

print(
  data.frame(
    archivo = basename(archivos),
    bytes = file.info(archivos)$size
  ),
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

writeLines("OK", marca)

cat("\n[A10] COMPLETADO\n")
