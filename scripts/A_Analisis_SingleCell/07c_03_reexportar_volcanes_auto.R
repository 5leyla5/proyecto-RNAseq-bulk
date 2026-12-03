# Bioinformatica II | GSE176078 | A/07c03 | Volcano plots sin techo artificial
# Solo LEE los cinco CSV generados en A/07c. No corre FindMarkers, no abre Seurat.
# No se alteran p_val, p_val_adj ni avg_log2FC: cambios SOLO visuales.
# El eje vertical usa valores REALES de -log10(p_val_adj) y escala pseudologaritmica
# para visualizar tanto la zona cercana a cero como los extremos significativos.
# p_val_adj == 0 (underflow numerico) NO tiene un valor Y finito conocido:
# estos puntos se indican como triangulos a una altura de censura documentada.
# Uso: desde raiz del proyecto:
# Rscript --vanilla scripts/A_Analisis_SingleCell/07c_03_reexportar_volcanes_auto.R

options(stringsAsFactors = FALSE, scipen = 0, bitmapType = "cairo")
if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")
requeridos <- c("ggplot2", "scales")
faltantes <- requeridos[!vapply(requeridos, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) stop("Faltan paquetes: ", paste(faltantes, collapse = ", "))

clusters <- c("09", "11", "19", "23", "26")
dir_csv <- "docs/A_Analisis_SingleCell/07c_volcano_plots"
dir_png <- "figures/A_Analisis_SingleCell/07c_volcano_plots_auto"
dir_docs <- "docs/A_Analisis_SingleCell/07c_volcano_plots_auto"
entradas <- file.path(dir_csv, paste0("01_diferencial_cluster_", clusters, ".csv"))
salidas <- file.path(dir_png, paste0("01_volcano_cluster_", clusters, "_auto.png"))
if (!all(file.exists(entradas))) {
  stop("Faltan CSV originales: ", paste(entradas[!file.exists(entradas)], collapse = "; "))
}
# Impedir sobrescrituras accidentalmente.
if (any(file.exists(salidas))) stop("Ya existen graficos AUTO; no se sobreescriben: ",
                                   paste(salidas[file.exists(salidas)], collapse = "; "))
for (ruta in c(dir_png, dir_docs)) dir.create(ruta, recursive = TRUE, showWarnings = FALSE)

p_lim <- 0.05
fc_lim <- 0.25
sigma_pseudolog <- 6  # solo regula distribucion VISUAL de los valores Y
colores <- c(Aumentado = "#c23b3b", Disminuido = "#286db0", `No significativo` = "#a5a5a5")

datos <- vector("list", length(clusters))
max_no_cero <- 0
for (i in seq_along(clusters)) {
  d <- utils::read.csv(entradas[i], stringsAsFactors = FALSE, check.names = FALSE)
  columnas <- c("gene", "cluster", "p_val_adj", "avg_log2FC", "delta_pct", "clasificacion")
  if (!all(columnas %in% names(d))) {
    stop("Columnas no encontradas en ", entradas[i], ": ",
         paste(setdiff(columnas, names(d)), collapse = ", "))
  }
  if (nrow(d) != 29733L || anyDuplicated(d$gene) ||
      !all(as.character(d$cluster) == as.character(as.integer(clusters[i])))) {
    stop("Identidades/genes/filas incorrectos en: ", entradas[i])
  }
  d$log2FC <- suppressWarnings(as.numeric(d$avg_log2FC))
  d$padj <- suppressWarnings(as.numeric(d$p_val_adj))
  d$es_cero <- is.finite(d$padj) & d$padj == 0
  d$valido <- is.finite(d$padj) & d$padj >= 0 & d$padj <= 1 & is.finite(d$log2FC)
  # No realizar pmin() ni pmax() sobre p>0: mostrar valores verdaderos.
  d$y <- NA_real_
  pos <- d$valido & d$padj > 0
  d$y[pos] <- -log10(d$padj[pos])
  if (any(pos)) max_no_cero <- max(max_no_cero, d$y[pos], na.rm = TRUE)
  sig <- d$valido & d$padj < p_lim & abs(d$log2FC) >= fc_lim
  clase <- rep("No significativo", nrow(d))
  clase[sig & d$log2FC > 0] <- "Aumentado"
  clase[sig & d$log2FC < 0] <- "Disminuido"
  if (!identical(as.character(d$clasificacion), clase)) {
    stop("La categoria de significancia difiere del original: ", entradas[i])
  }
  d$tipo <- factor(clase, levels = names(colores))
  datos[[i]] <- d
}
if (!is.finite(max_no_cero) || max_no_cero < 1) stop("Valores p positivos inesperados")

# La escala se calcula AUTOMATICAMENTE a partir de los cinco archivos CSV.
# p_adj=0 es un valor subdesbordado: NO adjudicarle un p ficticio.
# Su posicion superior es esquematica, identificada con triangulos.
y_cero <- max_no_cero + max(5, 0.05 * max_no_cero)
y_max_puntos <- if (any(vapply(datos, function(d) any(d$es_cero, na.rm = TRUE), logical(1)))) y_cero else max_no_cero
y_etiquetas <- y_max_puntos * 1.45
y_eje <- y_etiquetas * 1.10
cat("[A07c-auto] Mayor -log10(padj) num. positivo:", max_no_cero, "\n")
cat("[A07c-auto] Altura para p_adj=0 (censura):", y_cero, "\n")
cat("[A07c-auto] Altura de etiquetas / eje:", y_etiquetas, "/", y_eje, "\n")

# Marcas automaticas informadas en la escala ORIGINAL, no la transformada.
breaks_base <- c(0, 1.30103, 5, 10, 20, 50, 100, 150, 200, 250, 300, 400, 500, 700)
breaks_y <- breaks_base[breaks_base <= y_eje]
# Evitar demasiadas marcas juntas en el origen; el umbral horizontal se conserva.
breaks_y <- setdiff(breaks_y, 1.30103)
leyenda_ceros <- "Triangulos: p ajustado = 0 por precision numerica; altura indicativa, no exacta."
resumen <- vector("list", length(clusters))

for (i in seq_along(clusters)) {
  cl <- clusters[i]
  d <- datos[[i]]
  d$y[d$es_cero & d$valido] <- y_cero
  d <- d[d$valido & is.finite(d$y), , drop = FALSE]
  d <- d[order(as.character(d$tipo) == "No significativo", decreasing = TRUE), , drop = FALSE]

  # Elegir 3 candidatos por direccion; x de etiquetas separados en franja superior.
  candidatos <- d[as.character(d$tipo) != "No significativo" &
                    abs(d$log2FC) >= 0.5 & is.finite(d$delta_pct) &
                    abs(d$delta_pct) >= 0.10, , drop = FALSE]
  elegir <- function(lado) {
    z <- candidatos[as.character(candidatos$tipo) == lado, , drop = FALSE]
    if (!nrow(z)) return(z)
    z <- z[order(-abs(z$delta_pct), -abs(z$log2FC), z$padj, z$gene), , drop = FALSE]
    head(z, 3L)
  }
  etiquetas <- rbind(elegir("Disminuido"), elegir("Aumentado"))
  max_x <- max(10, ceiling(max(abs(d$log2FC), na.rm = TRUE)) + 0.5)
  if (nrow(etiquetas)) {
    etiquetas$x_etiqueta <- NA_real_
    for (lado in c("Disminuido", "Aumentado")) {
      indices <- which(as.character(etiquetas$tipo) == lado)
      if (!length(indices)) next
      if (lado == "Disminuido") {
        etiquetas$x_etiqueta[indices] <- seq(-max_x + 1.6, -2.1, length.out = length(indices))
      } else {
        etiquetas$x_etiqueta[indices] <- seq(2.1, max_x - 1.6, length.out = length(indices))
      }
    }
    etiquetas$y_etiqueta <- y_etiquetas
    etiquetas$y_fin_linea <- y_etiquetas / 1.08
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = log2FC, y = y, colour = tipo)) +
    ggplot2::geom_point(data = function(x) x[!x$es_cero, , drop = FALSE],
                        size = 0.7, alpha = 0.60) +
    ggplot2::geom_point(data = function(x) x[x$es_cero, , drop = FALSE],
                        shape = 17, size = 2.0, alpha = 0.90) +
    ggplot2::geom_hline(yintercept = -log10(p_lim), linetype = "dashed",
                        colour = "#555555", linewidth = 0.45) +
    ggplot2::geom_vline(xintercept = c(-fc_lim, fc_lim), linetype = "dashed",
                        colour = "#555555", linewidth = 0.45) +
    ggplot2::scale_colour_manual(values = colores, breaks = names(colores), drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(-max_x, max_x), breaks = scales::breaks_pretty(n = 7)) +
    ggplot2::scale_y_continuous(
      transform = scales::transform_pseudo_log(sigma = sigma_pseudolog),
      limits = c(0, y_eje), breaks = breaks_y,
      labels = function(x) format(round(x, 1), trim = TRUE, scientific = FALSE),
      expand = ggplot2::expansion(mult = c(0.01, 0.00))) +
    ggplot2::labs(
      title = paste0("GSE176078 | Volcano Plot | Clúster ", as.integer(cl), " vs resto"),
      subtitle = "FindMarkers (Wilcoxon) | reexportacion sin techo artificial Y | datos A/07c",
      x = "Cambio de expresion promedio (avg_log2FC)",
      y = "−log10(p ajustado, Bonferroni) · eje pseudolog",
      colour = "Resultado",
      caption = paste0("Umbrales: p_adj < 0,05 y |log2FC| >= 0,25. Escala Y pseudolog: comprime valores altos sin recortarlos. ",
                       leyenda_ceros, " No ajustado por donante.")) +
    ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 20),
      plot.subtitle = ggplot2::element_text(size = 12),
      plot.caption = ggplot2::element_text(size = 10.5, hjust = 0),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(face = "bold", size = 13),
      legend.text = ggplot2::element_text(size = 12),
      axis.title = ggplot2::element_text(size = 14),
      axis.text = ggplot2::element_text(size = 12),
      plot.margin = ggplot2::margin(12, 24, 12, 24))
  if (nrow(etiquetas)) {
    p <- p +
      ggplot2::geom_segment(data = etiquetas, inherit.aes = FALSE,
        ggplot2::aes(x = log2FC, y = y, xend = x_etiqueta, yend = y_fin_linea),
        colour = "#888888", alpha = 0.6, linewidth = 0.45) +
      ggplot2::geom_text(data = etiquetas, inherit.aes = FALSE,
        ggplot2::aes(x = x_etiqueta, y = y_etiqueta, label = gene, colour = tipo),
        size = 4, fontface = "bold", show.legend = FALSE)
  }
  ggplot2::ggsave(salidas[i], plot = p, width = 14.8, height = 10.1,
                  units = "in", dpi = 200, bg = "white", limitsize = FALSE)
  resumen[[i]] <- data.frame(
    cluster = as.integer(cl), genes_graficados = nrow(d),
    aumentado = sum(d$tipo == "Aumentado"),
    disminuido = sum(d$tipo == "Disminuido"),
    no_significativo = sum(d$tipo == "No significativo"),
    p_adj_cero = sum(d$es_cero),
    mayor_y_real_no_cero = max(d$y[!d$es_cero], na.rm = TRUE),
    y_censura_ceros = y_cero,
    y_limite_automatico = y_eje,
    escala_eje = "pseudo_log(sigma=6)",
    archivo = salidas[i]
  )
  cat("[A07c-auto] Clúster ", as.integer(cl), ": ", nrow(d),
      " genes | p_adj=0: ", sum(d$es_cero), " | PNG: ", salidas[i], "\n", sep = "")
}
utils::write.csv(do.call(rbind, resumen), file.path(dir_docs, "01_resumen_volcanes_auto.csv"), row.names = FALSE)
utils::write.csv(data.frame(
  eje_y_max_dato_valido = max_no_cero,
  y_censura_p_0 = y_cero,
  y_max_eje_auto = y_eje,
  transformacion_visual = "scales::transform_pseudo_log(sigma=6)",
  origen = "CSV originales A07c; no se ejecuta FindMarkers",
  clasificacion_inalterada = TRUE,
  ajuste_por_donante = FALSE),
  file.path(dir_docs, "02_parametros_volcanes_auto.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(dir_docs, "03_sessionInfo.txt"))
writeLines(c(
  "# A/07c03: volcano plots con eje Y automatico (sin recorte de 50/80)", "",
  "- Entrada: cinco CSV originales de FindMarkers A/07c (clusteres 9, 11, 19, 23 y 26).",
  "- No se ejecuta FindMarkers, no se abre ni modifica Seurat; los CSV originales no se modifican.",
  "- La altura de cada punto con p_adj>0 es -log10(p_adj), SIN topes o truncamientos.",
  "- Los valores p_adj=0 son underflow de representacion: se muestran con triangulos a altura indicativa por encima del maximo finito.",
  "- El eje Y se ajusta AUTOMATICAMENTE al rango de los cinco CSV (misma escala para comparacion).",
  "- Solo se aplica una transformacion VISUAL pseudo-log (sigma=6), etiquetando las marcas con valores reales de -log10(p_adj).",
  "- Nunca interpretar distancias verticales de ese eje como lineales.",
  "- Umbrales de color conservados: p_adj<0.05 y |avg_log2FC|>=0.25.",
  "- Resultados exploratorios: Wilcoxon por celula, maximo 1500 por identidad, no ajustado por donante."
), file.path(dir_docs, "04_metodologia_volcanes_auto.md"))
cat("[A07c-auto] COMPLETADO. Cinco PNG nuevos, mismos CSV, ningun DE recalculado.\n")
