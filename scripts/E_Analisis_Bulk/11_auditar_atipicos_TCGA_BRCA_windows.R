# Adaptacion Windows del script historico HPC.
# Se conservan los calculos y parametros originales.
# Documentacion y figuras en subcarpetas windows.

# Bioinformatica II | E/11 | Auditoria exploratoria de valores atipicos
# Cohorte completa TCGA-BRCA (1093 muestras) - solo analisis descriptivo.
# Entradas LOCALES HPC: resultados E/10. No relee los 1093 TSV originales.
# No elimina muestras, no normaliza, no ejecuta deconvolucion.
options(stringsAsFactors = FALSE, scipen = 999, bitmapType = "cairo")

if (!file.exists("README.md")) stop("Ejecutar desde la raiz del repositorio.")
base <- "data/processed/TCGA_BRCA/10_qc_completo"
salida_docs <- "docs/E_Analisis_Bulk/11_auditoria_atipicos/windows"
salida_fig <- "figures/E_Analisis_Bulk/11_auditoria_atipicos/windows"
salida_local <- "data/processed/TCGA_BRCA/11_auditoria_atipicos"

rutas <- file.path(base, c("metricas_por_muestra.csv", "anotacion_genes_GDC.csv",
                            "matriz_unstranded_1093.rds"))
if (!all(file.exists(rutas))) {
  stop("Faltan salidas de E/10: ", paste(basename(rutas)[!file.exists(rutas)], collapse = ", "))
}
met <- read.csv(rutas[1], check.names = FALSE)
anot <- read.csv(rutas[2], check.names = FALSE)
stopifnot(nrow(met) == 1093L, !anyDuplicated(met$file_id),
          nrow(anot) == 60660L, !anyDuplicated(anot$gene_id),
          all(c("file_id", "total_conteos_genicos", "genes_con_conteos_positivos",
                "genes_con_10_o_mas_conteos", "porcentaje_conteos_protein_coding") %in% names(met)),
          all(c("gene_id", "gene_type") %in% names(anot)),
          !anyNA(anot$gene_type))

cat("[E/11] Abriendo matriz E/10, sin leer nuevamente los 1093 TSV...\n")
mat <- readRDS(rutas[3])
stopifnot(is.matrix(mat), is.numeric(mat),
          identical(dim(mat), c(60660L, 1093L)),
          identical(colnames(mat), as.character(met$file_id)),
          identical(rownames(mat), as.character(anot$gene_id)))

nombres <- c("total_conteos_genicos", "genes_con_conteos_positivos",
             "genes_con_10_o_mas_conteos", "porcentaje_conteos_protein_coding")
if (any(!is.finite(as.matrix(met[, nombres, drop = FALSE]))) ||
    any(met$total_conteos_genicos <= 0) ||
    any(met$genes_con_conteos_positivos <= 0)) {
  stop("Metricas no finitas o sin conteos: revisar E/10.")
}

# Regla puramente EXPLORATORIA: valores fuera de Q1-3*IQR / Q3+3*IQR.
# En conteos totales, aplicar la regla en log10(x+1) para reducir asimetria.
# No equivale a un filtro automatico de calidad ni a una exclusión biologica.
marcas <- matrix(FALSE, nrow = nrow(met), ncol = length(nombres),
                 dimnames = list(NULL, nombres))
limites <- vector("list", length(nombres))
for (k in seq_along(nombres)) {
  campo <- nombres[k]
  x <- met[[campo]]
  escala <- if (campo == "total_conteos_genicos") "log10(x+1)" else "original"
  y <- if (escala == "original") x else log10(x + 1)
  q <- unname(quantile(y, c(0.25, 0.5, 0.75)))
  rango <- q[3] - q[1]
  inferior <- q[1] - 3 * rango
  superior <- q[3] + 3 * rango
  marcas[, k] <- y < inferior | y > superior
  limites[[k]] <- data.frame(
    metrica = campo, escala = escala, q1 = q[1], mediana = q[2], q3 = q[3],
    limite_inferior_exploratorio = inferior,
    limite_superior_exploratorio = superior,
    n_bajo = sum(y < inferior), n_alto = sum(y > superior),
    n_total_atipicos = sum(marcas[, k]),
    stringsAsFactors = FALSE)
}
umbrales <- do.call(rbind, limites)

# Resultados con File ID: locales y excluidos de Git.
detalle <- cbind(met, as.data.frame(marcas))
names(detalle)[(ncol(met) + 1):ncol(detalle)] <- paste0("flag_", nombres)
detalle$n_indicadores_atipicos <- rowSums(marcas)
detalle$atipica_exploratoria <- detalle$n_indicadores_atipicos > 0

# Casos extremos para auditar composición, sin considerarlos muestras malas.
indices <- unique(c(which.min(met$porcentaje_conteos_protein_coding),
                    which.max(met$genes_con_conteos_positivos),
                    which.min(met$genes_con_conteos_positivos),
                    which.max(met$total_conteos_genicos),
                    which.min(met$total_conteos_genicos)))
por_tipo <- lapply(indices, function(j) {
  v <- mat[, j]
  suma <- tapply(v, anot$gene_type, sum)
  data.frame(file_id = met$file_id[j], gene_type = names(suma),
             conteos = unname(as.numeric(suma)),
             porcentaje = 100 * unname(as.numeric(suma)) / sum(v),
             stringsAsFactors = FALSE)
})
por_tipo <- do.call(rbind, por_tipo)

for (d in c(salida_docs, salida_fig, salida_local))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
write.csv(detalle, file.path(salida_local, "01_metricas_y_flags_por_muestra.csv"), row.names = FALSE)
write.csv(por_tipo, file.path(salida_local, "02_gene_type_muestras_extremas.csv"), row.names = FALSE)
write.csv(umbrales, file.path(salida_docs, "01_umbrales_exploratorios.csv"), row.names = FALSE)

resumen <- data.frame(indicador = c("muestras_analizadas", "muestras_con_al_menos_un_flag",
                                    "muestras_sin_flags", "min_protein_coding_pct",
                                    "mediana_protein_coding_pct", "max_genes_detectados"),
                      valor = c(nrow(met), sum(detalle$atipica_exploratoria),
                                sum(!detalle$atipica_exploratoria),
                                min(met$porcentaje_conteos_protein_coding),
                                median(met$porcentaje_conteos_protein_coding),
                                max(met$genes_con_conteos_positivos)))
write.csv(resumen, file.path(salida_docs, "02_resumen_auditoria.csv"), row.names = FALSE)

# Figura de relacion multivariable, sin identificadores individuales.
png(file.path(salida_fig, "01_genes_vs_protein_coding.png"),
    width = 1400, height = 900, res = 150)
plot(met$genes_con_conteos_positivos, met$porcentaje_conteos_protein_coding,
     pch = 16, cex = 0.65,
     col = ifelse(detalle$atipica_exploratoria, "#C45D4A", "#426A8A"),
     main = "TCGA-BRCA: genes detectados y fraccion protein_coding (n=1093)",
     xlab = "Genes con conteos positivos", ylab = "Porcentaje protein_coding")
legend("bottomleft", legend = c("Sin flag", "Flag exploratorio (3*IQR)"),
       col = c("#426A8A", "#C45D4A"), pch = 16, bty = "n")
dev.off()

png(file.path(salida_fig, "02_conteos_vs_protein_coding.png"),
    width = 1400, height = 900, res = 150)
plot(log10(met$total_conteos_genicos + 1), met$porcentaje_conteos_protein_coding,
     pch = 16, cex = 0.65,
     col = ifelse(detalle$atipica_exploratoria, "#C45D4A", "#426A8A"),
     main = "TCGA-BRCA: cantidad de RNA y fraccion protein_coding (n=1093)",
     xlab = "log10(conteos genicos + 1)", ylab = "Porcentaje protein_coding")
dev.off()

writeLines(capture.output(sessionInfo()),
           file.path(salida_docs, "03_session_info.txt"))
writeLines(c("# E/11 - Auditoria exploratoria de valores atipicos", "",
             "- Cohorte: 1093 muestras TCGA-BRCA completas, con E/09 y E/10 exitosos.",
             "- Fuente: matriz cruda y metricas locales del E/10.",
             "- Regla descriptiva: Q1 - 3*IQR y Q3 + 3*IQR.",
             "- Conteos totales evaluados en escala log10(x+1); otras metricas en escala original.",
             "- Las alertas NO constituyen umbrales predefinidos de exclusión.",
             "- No se eliminan muestras, no se normaliza y no se realiza deconvolucion.",
             "- Los detalles con File ID permanecen en data/processed/, fuera de Git.",
             "- Se estudia la composicion gene_type de las muestras mas extremas.",
             "- Despues se revisara si el patron se relaciona con OCT/Unknown, estadio o lote.",
             "- La atribucion de causas tecnicas/biologicas requiere evidencia adicional."),
           file.path(salida_docs, "04_metodologia_E11.md"))

cat("\n=== E/11 AUDITORIA DE ATIPICOS ===\n")
print(resumen, row.names = FALSE)
print(umbrales[, c("metrica", "escala", "n_bajo", "n_alto", "n_total_atipicos")], row.names = FALSE)
cat("Muestras extremas inspeccionadas por tipo de gen: ", length(indices), "\n", sep = "")
cat("Resultados agregados: ", salida_docs, "\n", sep = "")
cat("Resultados por muestra LOCALES: ", salida_local, "\n", sep = "")
cat("E/11 COMPLETADO: 1093/1093 analizadas, SIN EXCLUSIONES.\n")
