# BIOINFORMATICA II | A/07c | Reexportar Volcano Plots con eje Y ampliado
# Lee SOLO los CSV de FindMarkers ya guardados (NO calcula DE ni abre el RDS).
# Mantiene p_val, p_val_adj, avg_log2FC, clasificacion y umbrales.
# Y se limita VISUALMENTE a 80 (antes 50), con margen superior hasta 96.
# Reproduce 5 graficos con etiquetas en banda superior de lectura.
# Ejecutar desde la raiz del repositorio: Rscript --vanilla scripts/A_Analisis_SingleCell/07c_02_reexportar_volcanes_y80.R

options(stringsAsFactors = FALSE, scipen = 0, bitmapType = "cairo")
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Falta ggplot2")

clusters <- c("09", "11", "19", "23", "26")
entrada_dir <- "docs/A_Analisis_SingleCell/07c_volcano_plots"
salida_dir <- "figures/A_Analisis_SingleCell/07c_volcano_plots_mejorados_y80"
docs_dir <- "docs/A_Analisis_SingleCell/07c_volcano_plots_mejorados_y80"
archivos_entrada <- file.path(entrada_dir, paste0("01_diferencial_cluster_", clusters, ".csv"))
if (!all(file.exists(archivos_entrada))) {
  stop("Faltan CSV originales de A07c: ", paste(archivos_entrada[!file.exists(archivos_entrada)], collapse = "; "))
}
for (dir in c(salida_dir, docs_dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

p_umbral <- 0.05
fc_umbral <- 0.25
altura_tope <- 80  # ANTES: 50. Maximo de los puntos, NO modifica p-valor
limite_eje <- 96   # Margen entre los puntos a Y=80 y el borde; etiquetas en Y=88
p_piso <- 1e-300  # Solo para representar p=0 por underflow en R
colores <- c("Aumentado" = "#c23b3b", "Disminuido" = "#286db0", "No significativo" = "#a5a5a5")

# Comprobacion adicional: NO sobreescribir archivos de ejecuciones previas.
salidas <- file.path(salida_dir, paste0("01_volcano_cluster_", clusters, "_y80.png"))
if (any(file.exists(salidas))) {
  stop("Ya existen figuras mejoradas. No se sobrescriben. Revisa: ",
       paste(salidas[file.exists(salidas)], collapse = "; "))
}

resumen <- vector("list", length(clusters))
for (i in seq_along(clusters)) {
  cluster <- clusters[i]
  ruta <- archivos_entrada[i]
  d <- utils::read.csv(ruta, stringsAsFactors = FALSE, check.names = FALSE)
  campos <- c("gene", "cluster", "p_val_adj", "avg_log2FC", "delta_pct", "clasificacion")
  if (!all(campos %in% names(d))) {
    stop("Columnas faltantes en ", ruta, ": ", paste(setdiff(campos, names(d)), collapse = ", "))
  }
  if (nrow(d) < 1L || !all(as.character(d$cluster) == as.character(as.integer(cluster)))) {
    stop("Identidad de cluster o numero de filas inesperado en ", ruta)
  }
  if (anyDuplicated(d$gene)) stop("Genes duplicados en ", ruta)

  d$log2FC_grafico <- suppressWarnings(as.numeric(d$avg_log2FC))
  pval <- suppressWarnings(as.numeric(d$p_val_adj))
  d$y_plot <- NA_real_
  validos <- is.finite(pval) & pval >= 0
  d$y_plot[validos] <- pmin(-log10(pmax(pval[validos], p_piso)), altura_tope)

  # Volvemos a calcular SOLO las categorias de COLORES, con los mismos umbrales originales.
  sig <- validos & pval < p_umbral & is.finite(d$log2FC_grafico) &
    abs(d$log2FC_grafico) >= fc_umbral
  tipo <- rep("No significativo", nrow(d))
  tipo[sig & d$log2FC_grafico > 0] <- "Aumentado"
  tipo[sig & d$log2FC_grafico < 0] <- "Disminuido"
  if (!identical(tipo, as.character(d$clasificacion))) {
    stop("La clasificacion recalculada difiere del CSV original para cluster ", cluster)
  }
  d$tipo <- factor(tipo, levels = names(colores))
  d <- d[is.finite(d$log2FC_grafico) & is.finite(d$y_plot), , drop = FALSE]

  # Etiquetas: maximo 3 por lado; se ubican ARRIBA de los puntos (Y=88),
  # unidas al dato por segmentos, para evitar solapamientos en Y=80.
  es_candidato <- d$tipo != "No significativo" & abs(d$log2FC_grafico) >= 0.5 &
    is.finite(d$delta_pct) & abs(d$delta_pct) >= 0.10
  candidatos <- d[es_candidato, , drop = FALSE]
  elegir <- function(tipo) {
    z <- candidatos[as.character(candidatos$tipo) == tipo, , drop = FALSE]
    if (!nrow(z)) return(z)
    z <- z[order(-abs(z$delta_pct), -abs(z$log2FC_grafico), z$p_val_adj, z$gene), , drop = FALSE]
    head(z, 3L)
  }
  etiquetas <- rbind(elegir("Disminuido"), elegir("Aumentado"))
  # Escala X simetrica en todos los genes de este contraste.
  max_x <- max(9.5, ceiling(max(abs(d$log2FC_grafico), na.rm = TRUE)) + 0.5)
  etiquetas$x_etiqueta <- NA_real_
  for (lado in c("Disminuido", "Aumentado")) {
    ix <- which(as.character(etiquetas$tipo) == lado)
    if (!length(ix)) next
    if (lado == "Disminuido") {
      etiquetas$x_etiqueta[ix] <- seq(-max_x + 1.5, -2.0, length.out = length(ix))
    } else {
      etiquetas$x_etiqueta[ix] <- seq(2.0, max_x - 1.5, length.out = length(ix))
    }
  }
  etiquetas$y_etiqueta <- 88
  # Dibujar primero grises para que no oculten los puntos significativos.
  d <- d[order(d$tipo != "No significativo"), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = log2FC_grafico, y = y_plot, color = tipo)) +
    ggplot2::geom_point(size = 0.65, alpha = 0.60) +
    ggplot2::geom_hline(yintercept = -log10(p_umbral), linetype = "dashed",
                        colour = "#555555", linewidth = 0.45) +
    ggplot2::geom_vline(xintercept = c(-fc_umbral, fc_umbral), linetype = "dashed",
                        colour = "#555555", linewidth = 0.45) +
    ggplot2::scale_colour_manual(values = colores, breaks = names(colores), drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-max_x, max_x), breaks = scales::breaks_pretty(n = 7)) +
    ggplot2::scale_y_continuous(limits = c(0, limite_eje), breaks = c(0, 10, 20, 40, 60, 80),
                                expand = ggplot2::expansion(mult = c(0.01, 0))) +
    ggplot2::labs(
      title = paste0("GSE176078 | Volcano Plot | Clúster ", as.integer(cluster), " vs resto"),
      subtitle = "FindMarkers (Wilcoxon exploratorio) | mismos resultados A/07c | solo cambia visualizacion",
      x = "Cambio de expresion promedio (avg_log2FC)",
      y = "−log10(p ajustado, Bonferroni)", color = "Resultado",
      caption = paste0("Umbrales: p_adj < 0,05 y |log2FC| >= 0,25. ",
        "Valores de −log10(p_adj) > 80 representados en 80; banda superior para etiquetas. ",
        "No ajustado por donante.")) +
    ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 19),
      plot.subtitle = ggplot2::element_text(size = 12),
      plot.caption = ggplot2::element_text(size = 11),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold", size = 13),
      legend.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      axis.text = ggplot2::element_text(size = 12),
      plot.margin = ggplot2::margin(12, 20, 12, 20)
    )
  if (nrow(etiquetas)) {
    p <- p +
      ggplot2::geom_segment(data = etiquetas, inherit.aes = FALSE,
        ggplot2::aes(x = log2FC_grafico, y = y_plot, xend = x_etiqueta, yend = 84),
        color = "#7a7a7a", alpha = 0.7, linewidth = 0.45) +
      ggplot2::geom_text(data = etiquetas, inherit.aes = FALSE,
        ggplot2::aes(x = x_etiqueta, y = y_etiqueta, label = gene, color = tipo),
        size = 4, fontface = "bold", show.legend = FALSE)
  }
  ggplot2::ggsave(salidas[i], plot = p, width = 14, height = 9.5,
                  units = "in", dpi = 200, bg = "white", limitsize = FALSE)
  resumen[[i]] <- data.frame(cluster = as.integer(cluster), genes_graficados = nrow(d),
    aumentados = sum(d$tipo == "Aumentado"),
    disminuidos = sum(d$tipo == "Disminuido"),
    no_significativos = sum(d$tipo == "No significativo"),
    genes_con_y_mayor_a_80 = sum(validos & -log10(pmax(pval, p_piso)) > altura_tope, na.rm = TRUE),
    archivo = salidas[i])
  cat("[A07c-Y80] Cluster ", cluster, ": figura guardada en ", salidas[i], "\n", sep = "")
}
utils::write.csv(do.call(rbind, resumen), file.path(docs_dir, "01_resumen_figuras_y80.csv"), row.names = FALSE)
utils::write.csv(data.frame(
  limite_puntos_y = altura_tope, limite_eje_y = limite_eje,
  umbral_p_ajustado = p_umbral, umbral_abs_log2FC = fc_umbral,
  origen = "CSV A07c preexistentes; sin recalcular FindMarkers",
  ajuste_por_donante = FALSE),
  file.path(docs_dir, "02_parametros_y80.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(docs_dir, "03_sessionInfo.txt"))
writeLines(c(
  "# A/07c - Segunda exportacion de Volcano Plots (Y80)", "",
  "- Se leen los CSV originales de cinco contrastes: 9, 11, 19, 23, 26 vs resto.",
  "- NO se vuelve a ejecutar FindMarkers ni se modifica el objeto Seurat.",
  "- Clasificacion inalterada: p_adj < 0.05 y |avg_log2FC| >= 0.25.",
  "- Se cambia exclusivamente el limite VISUAL de -log10(p_adj) de 50 a 80.",
  "- Valores >80 se dibujan a 80; el eje se extiende a 96 para crear margen superior y etiquetas.",
  "- La linea horizontal de puntos en 80 puede persistir: es un efecto esperado del recorte visual.",
  "- Valores p originales, coeficientes y estadisticas permanecen en los CSV originales.",
  "- El analisis es exploratorio, por celula y NO ajustado por donante."
), file.path(docs_dir, "04_metodologia_y80.md"))
cat("[A07c-Y80] COMPLETADO: 5 figuras; no se recalculo expresion diferencial.\n")
