# Adaptacion Windows del script historico HPC.
# Se conservan los calculos y parametros originales.
# Documentacion y figuras en subcarpetas windows.

# Bioinformatica II / E12 - Auditoria de flags por preservacion
# Cohorte completa TCGA-BRCA (1093 pacientes), a partir de E/10 y E/11.
# Solo usa CSV existentes: no relee TSV ni matrices grandes.
# No filtra muestras; no realiza deconvolucion ni inferencia causal.
options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")

if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")

ruta_e11 <- "data/processed/TCGA_BRCA/11_auditoria_atipicos/01_metricas_y_flags_por_muestra.csv"
ruta_tipos <- "data/processed/TCGA_BRCA/11_auditoria_atipicos/02_gene_type_muestras_extremas.csv"
ruta_cohorte <- "docs/E_Analisis_Bulk/06_cohorte_completa/cohorte_1093_seleccionada.csv"
salida_docs <- "docs/E_Analisis_Bulk/12_auditoria_preservacion/windows"
salida_fig <- "figures/E_Analisis_Bulk/12_auditoria_preservacion/windows"
salida_local <- "data/processed/TCGA_BRCA/12_auditoria_preservacion"

for (p in c(ruta_e11, ruta_tipos, ruta_cohorte)) {
  if (!file.exists(p)) stop("Falta archivo requerido: ", p)
}

metricas <- utils::read.csv(ruta_e11, check.names = FALSE)
cohorte <- utils::read.csv(ruta_cohorte, check.names = FALSE, fileEncoding = "UTF-8-BOM")
tipos <- utils::read.csv(ruta_tipos, check.names = FALSE)

nombres_flags <- c(
  "flag_total_conteos_genicos",
  "flag_genes_con_conteos_positivos",
  "flag_genes_con_10_o_mas_conteos",
  "flag_porcentaje_conteos_protein_coding"
)
requeridas_metricas <- c(
  "file_id", "atipica_exploratoria", "n_indicadores_atipicos",
  "total_conteos_genicos", "genes_con_conteos_positivos",
  "genes_con_10_o_mas_conteos", "porcentaje_conteos_protein_coding",
  nombres_flags
)
requeridas_cohorte <- c("File ID", "Case ID", "Preservation Method")
if (!all(requeridas_metricas %in% names(metricas))) {
  stop("Faltan columnas E/11: ", paste(setdiff(requeridas_metricas, names(metricas)), collapse = ", "))
}
if (!all(requeridas_cohorte %in% names(cohorte))) {
  stop("Faltan columnas de cohorte: ", paste(setdiff(requeridas_cohorte, names(cohorte)), collapse = ", "))
}
stopifnot(nrow(metricas) == 1093L, nrow(cohorte) == 1093L,
          !anyNA(metricas$file_id), !anyDuplicated(metricas$file_id),
          !anyNA(cohorte[["File ID"]]), !anyDuplicated(cohorte[["File ID"]]),
          !anyDuplicated(cohorte[["Case ID"]]),
          setequal(metricas$file_id, cohorte[["File ID"]]))

idx <- match(metricas$file_id, cohorte[["File ID"]])
metadatos <- data.frame(
  file_id = metricas$file_id,
  case_id = cohorte[["Case ID"]][idx],
  preservacion = cohorte[["Preservation Method"]][idx]
)
if (!setequal(unique(metadatos$preservacion), c("OCT", "Unknown")) ||
    sum(metadatos$preservacion == "OCT") != 679L ||
    sum(metadatos$preservacion == "Unknown") != 414L) {
  stop("La distribucion OCT/Unknown no corresponde a la cohorte E/06.")
}

flags <- metricas[, nombres_flags, drop = FALSE]
for (campo in nombres_flags) {
  flags[[campo]] <- as.logical(flags[[campo]])
  if (anyNA(flags[[campo]])) stop("Flag no interpretable: ", campo)
}
flag_global <- as.logical(metricas$atipica_exploratoria)
if (anyNA(flag_global) ||
    !all(flag_global == unname(rowSums(flags) > 0L)) ||
    !all(as.integer(metricas$n_indicadores_atipicos) == rowSums(flags))) {
  stop("Las marcas globales no concuerdan con los flags individuales E/11.")
}
if (sum(flag_global) != 55L ||
    !identical(as.integer(colSums(flags)), c(0L, 7L, 5L, 53L))) {
  stop("Los totales E/11 no coinciden con los resultados documentados.")
}
if (any(!is.finite(metricas$porcentaje_conteos_protein_coding)) ||
    any(metricas$porcentaje_conteos_protein_coding < 0 | metricas$porcentaje_conteos_protein_coding > 100)) {
  stop("Porcentajes protein_coding invalidos.")
}

for (d in c(salida_docs, salida_fig, salida_local)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Tabla por grupo y por indicador: estadistica descriptiva, sin excluir muestras.
nombres_categorias <- c("al_menos_un_flag", nombres_flags)
por_preservacion <- do.call(rbind, lapply(c("OCT", "Unknown"), function(grupo) {
  sel <- metadatos$preservacion == grupo
  do.call(rbind, lapply(nombres_categorias, function(categoria) {
    vector_flag <- if (categoria == "al_menos_un_flag") flag_global else flags[[categoria]]
    n <- sum(vector_flag[sel])
    data.frame(preservacion = grupo, indicador = categoria,
               n_muestras = sum(sel), n_con_flag = n,
               porcentaje_con_flag = 100 * n / sum(sel))
  }))
}))
rownames(por_preservacion) <- NULL
utils::write.csv(por_preservacion,
                 file.path(salida_docs, "01_flags_por_preservacion.csv"), row.names = FALSE)

# Resumen de distribuciones para detectar posibles diferencias tecnicas.
variables <- c("porcentaje_conteos_protein_coding",
               "genes_con_conteos_positivos", "total_conteos_genicos")
resumen <- do.call(rbind, lapply(c("OCT", "Unknown"), function(grupo) {
  sel <- metadatos$preservacion == grupo
  do.call(rbind, lapply(variables, function(v) {
    x <- metricas[[v]][sel]
    data.frame(preservacion = grupo, metrica = v, n = length(x),
               minimo = min(x), p25 = unname(quantile(x, 0.25)),
               mediana = median(x), p75 = unname(quantile(x, 0.75)),
               maximo = max(x))
  }))
}))
rownames(resumen) <- NULL
utils::write.csv(resumen,
                 file.path(salida_docs, "02_estadisticos_por_preservacion.csv"), row.names = FALSE)

# Distribucion de combinaciones de alertas; mascara 0000 indica cero flags.
patron <- apply(as.matrix(flags), 1L, function(x) paste(ifelse(x, "1", "0"), collapse = ""))
conteos_patrones <- sort(table(patron), decreasing = TRUE)
intersecciones <- data.frame(patron_4_flags = names(conteos_patrones),
                            n_muestras = as.integer(conteos_patrones))
utils::write.csv(intersecciones,
                 file.path(salida_docs, "03_intersecciones_flags.csv"), row.names = FALSE)

# Caso con menor porcentaje protein_coding: distribucion de gene_type.
# Publicar solo composicion agregada, sin File ID ni Case ID.
stopifnot(all(c("file_id", "gene_type", "conteos", "porcentaje") %in% names(tipos)))
idx_min <- which.min(metricas$porcentaje_conteos_protein_coding)
file_min <- metricas$file_id[idx_min]
composicion <- tipos[tipos$file_id == file_min,
                     c("gene_type", "conteos", "porcentaje"), drop = FALSE]
if (!nrow(composicion) ||
    !isTRUE(all.equal(sum(composicion$porcentaje), 100, tolerance = 1e-5))) {
  stop("No se encontro composicion gene_type valida para la muestra con menor protein_coding.")
}
composicion <- composicion[order(-composicion$porcentaje), , drop = FALSE]
rownames(composicion) <- NULL
utils::write.csv(composicion,
                 file.path(salida_docs, "04_composicion_gene_type_extremo.csv"), row.names = FALSE)

# Identificadores por muestra: solo datos locales, fuera de Git.
detalle <- cbind(metadatos,
                 metricas[, setdiff(names(metricas), "file_id"), drop = FALSE])
utils::write.csv(detalle,
                 file.path(salida_local, "01_flags_preservacion_por_muestra.csv"), row.names = FALSE)

# Graficos sin identificadores de personas o archivos.
png(file.path(salida_fig, "01_protein_coding_por_preservacion.png"),
    width = 1350, height = 850, res = 150, type = "cairo")
boxplot(metricas$porcentaje_conteos_protein_coding ~ metadatos$preservacion,
        xlab = "Preservacion documentada", ylab = "Conteos protein_coding (%)",
        main = "TCGA-BRCA: porcentaje protein_coding por preservacion (n=1093)",
        col = c("#95B5C9", "#D6C6A7"), outline = TRUE)
abline(h = 92.64280281237, col = "#B24B4B", lty = 2)
legend("bottomleft", legend = "Limite exploratorio E/11 (3*IQR)",
       col = "#B24B4B", lty = 2, bty = "n")
dev.off()

sel_any <- por_preservacion[por_preservacion$indicador == "al_menos_un_flag", ]
png(file.path(salida_fig, "02_porcentaje_flags_por_preservacion.png"),
    width = 1200, height = 800, res = 150, type = "cairo")
bp <- barplot(sel_any$porcentaje_con_flag, names.arg = sel_any$preservacion,
              ylim = c(0, max(5, sel_any$porcentaje_con_flag) * 1.25),
              col = c("#95B5C9", "#D6C6A7"),
              main = "TCGA-BRCA: alertas exploratorias por preservacion",
              ylab = "Muestras con al menos un flag (%)")
text(bp, sel_any$porcentaje_con_flag,
     labels = sprintf("%d/%d (%.1f%%)", sel_any$n_con_flag,
                      sel_any$n_muestras, sel_any$porcentaje_con_flag),
     pos = 3, cex = 0.9)
dev.off()

writeLines(c(
  "# E/12 - Auditoria descriptiva de alertas y preservacion", "",
  "- Entradas: CSV locales E/11 y cohorte E/06 versionada.",
  "- Analisis de 1093 muestras; 679 OCT y 414 Unknown, una por paciente.",
  "- Regla de alertas heredada de E/11: 3*IQR (exploratoria, no exclusion).",
  "- Se informa superposicion de flags y composicion gene_type del minimo protein_coding.",
  "- Los identificadores individuales quedan exclusivamente en data/processed/.",
  "- Unknown significa preservacion no especificada, no prueba de mala calidad.",
  "- No se realiza inferencia causal ni se elimina ninguna muestra.",
  "- No se recalculan los 1093 TSV ni se ejecuta deconvolucion."
), file.path(salida_docs, "05_metodologia_E12.md"))
writeLines(capture.output(sessionInfo()),
           file.path(salida_docs, "06_sessionInfo.txt"))

cat("\n=== E/12 AUDITORIA POR PRESERVACION ===\n")
print(por_preservacion, row.names = FALSE)
cat("\nPatrones de superposicion (orden: conteos, genes>0, genes>=10, protein_coding):\n")
print(intersecciones, row.names = FALSE)
cat("\nPrincipales gene_type de la muestra con menor protein_coding (%):\n")
print(head(composicion[, c("gene_type", "porcentaje")], 8), row.names = FALSE)
cat("\nE/12 COMPLETADO: 1093/1093, SIN EXCLUSIONES.\n")
