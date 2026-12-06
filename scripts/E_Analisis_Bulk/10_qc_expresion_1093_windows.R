# Adaptacion Windows del script historico HPC.
# Se conservan los calculos y parametros originales.
# Documentacion y figuras en subcarpetas windows.

# ============================================================================
# Bioinformatica II | E/10 | QC de expresion TCGA-BRCA: 1093 archivos (HPC)
# Entradas: manifiesto E/06, informe MD5 E/09, STAR Counts en data/raw/
# Salidas: CSV y figuras agregadas versionables, datos por muestra SOLO locales.
# No descarga, no filtra y no realiza deconvolucion. Solo R base.
# Ejecutar desde la raiz mediante Rscript en Windows.
# ============================================================================
options(stringsAsFactors = FALSE, scipen = 999)
options(bitmapType = 'cairo')

if (!file.exists('README.md') || !dir.exists('scripts/E_Analisis_Bulk')) {
  stop('Ejecutar desde la raiz del repositorio.')
}

archivo_m <- 'docs/E_Analisis_Bulk/06_cohorte_completa/manifest_1093_TCGA_BRCA.txt'
archivo_i <- 'docs/E_Analisis_Bulk/09_integridad_hpc/integridad_1093_HPC.csv'
base <- 'data/raw/TCGA_BRCA/expresion_completa'
salida_docs <- 'docs/E_Analisis_Bulk/10_qc_completo/windows'
salida_fig <- 'figures/E_Analisis_Bulk/10_qc_completo/windows'
salida_local <- 'data/processed/TCGA_BRCA/10_qc_completo'

if (!file.exists(archivo_m) || !file.exists(archivo_i) || !dir.exists(base)) {
  stop('Faltan manifiesto, validacion E/09 o carpeta de expresion completa.')
}

m <- read.delim(archivo_m, sep = '\t', quote = '', check.names = FALSE)
i <- read.csv(archivo_i, check.names = FALSE)
cols_m <- c('id', 'filename', 'md5', 'size')
cols_i <- c('id', 'filename', 'size_real', 'md5_esperado', 'md5_real', 'estado')
if (!all(cols_m %in% names(m)) || !all(cols_i %in% names(i))) {
  stop('Formato inesperado en el manifiesto o en la validacion E/09.')
}
if (nrow(m) != 1093L || nrow(i) != 1093L ||
    anyDuplicated(m$id) || anyDuplicated(m$filename) || anyDuplicated(i$id) ||
    anyNA(m$id) || anyNA(m$filename) || anyNA(m$md5) ||
    any(grepl('[/\\\\]', m$id)) || any(grepl('[/\\\\]', m$filename))) {
  stop('El manifiesto o el informe E/09 contienen identificadores invalidos.')
}
pos <- match(m$id, i$id)
if (anyNA(pos)) stop('E/09 no contiene todos los archivos del manifiesto.')
i <- i[pos, , drop = FALSE]
if (!identical(as.character(m$filename), as.character(i$filename)) ||
    !all(as.character(i$estado) == 'MD5_OK') ||
    !all(as.numeric(i$size_real) == as.numeric(m$size)) ||
    !all(tolower(as.character(i$md5_real)) == tolower(as.character(m$md5))) ||
    !all(tolower(as.character(i$md5_esperado)) == tolower(as.character(m$md5)))) {
  stop('E/09 no acredita integridad completa para este manifiesto.')
}
rutas <- file.path(base, m$id, m$filename)
if (!all(file.exists(rutas)) ||
    !all(as.numeric(file.info(rutas)$size) == as.numeric(m$size))) {
  stop('Faltan archivos o sus tamanos cambiaron desde E/09.')
}

cabecera <- c('gene_id', 'gene_name', 'gene_type', 'unstranded',
              'stranded_first', 'stranded_second', 'tpm_unstranded',
              'fpkm_unstranded', 'fpkm_uq_unstranded')

leer_star <- function(ruta) {
  primeras <- readLines(ruta, n = 8L, warn = FALSE)
  no_comentarios <- primeras[!startsWith(primeras, '#') & nzchar(primeras)]
  if (!length(no_comentarios)) stop('Falta la cabecera: ', ruta)
  campos <- strsplit(no_comentarios[[1L]], '\t', fixed = TRUE)[[1L]]
  if (!identical(campos, cabecera)) stop('Cabecera inesperada: ', ruta)
  linea_modelo <- primeras[startsWith(primeras, '# gene-model:')]
  modelo <- if (length(linea_modelo)) linea_modelo[[1L]] else NA_character_
  d <- read.delim(ruta, header = TRUE, sep = '\t', comment.char = '#',
                  quote = '', check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c('character', 'character', 'character', 'numeric',
                                 rep('NULL', 5L)))
  if (!identical(names(d), cabecera[1:4]) ||
      anyNA(d$gene_id) || anyDuplicated(d$gene_id) ||
      anyNA(d$gene_name) || anyNA(d$gene_type) ||
      anyNA(d$unstranded) || any(!is.finite(d$unstranded)) ||
      any(d$unstranded < 0) || any(d$unstranded != floor(d$unstranded))) {
    stop('Identificadores, anotaciones o conteos invalidos: ', ruta)
  }
  list(datos = d, modelo = modelo)
}

cat('[E/10] Iniciando QC de 1093 matrices verificadas en E/09.\n')
primero <- leer_star(rutas[[1L]])
patron <- primero$datos
ids <- patron$gene_id
anotacion_total <- patron[, c('gene_id', 'gene_name', 'gene_type')]
modelo <- primero$modelo
tecnicos <- c('N_unmapped', 'N_multimapping', 'N_noFeature', 'N_ambiguous')
if (!all(tecnicos %in% ids)) stop('Faltan filas tecnicas STAR.')
es_gen <- !(ids %in% tecnicos)
if (any(startsWith(ids[es_gen], 'N_'))) stop('Otras filas tecnicas no identificadas.')
anotacion <- anotacion_total[es_gen, , drop = FALSE]
if (nrow(anotacion) != 60660L) stop('Numero de genes distinto del piloto E/05.')
n <- nrow(m)
ng <- nrow(anotacion)
matriz <- matrix(NA_real_, nrow = ng, ncol = n,
                 dimnames = list(anotacion$gene_id, m$id))
metricas_lista <- vector('list', n)
detecciones <- integer(ng)
protein <- anotacion$gene_type == 'protein_coding'

for (j in seq_len(n)) {
  z <- if (j == 1L) primero else leer_star(rutas[[j]])
  d <- z$datos
  if (!identical(d$gene_id, ids) ||
      !identical(d$gene_name, anotacion_total$gene_name) ||
      !identical(d$gene_type, anotacion_total$gene_type) ||
      !identical(z$modelo, modelo)) {
    stop('Gene IDs, orden, anotaciones o modelo diferentes en archivo ', j,
         ' (', m$id[[j]], '). No mezclar matrices.')
  }
  cuenta <- d$unstranded[es_gen]
  matriz[, j] <- cuenta
  detecciones <- detecciones + as.integer(cuenta > 0)
  total <- sum(cuenta)
  tec <- d$unstranded[match(tecnicos, d$gene_id)]
  metricas_lista[[j]] <- data.frame(
    file_id = m$id[[j]],
    total_conteos_genicos = total,
    genes_con_conteos_positivos = sum(cuenta > 0),
    genes_con_10_o_mas_conteos = sum(cuenta >= 10),
    porcentaje_conteos_protein_coding = if (total > 0)
      100 * sum(cuenta[protein]) / total else NA_real_,
    N_unmapped = tec[[1L]],
    N_multimapping = tec[[2L]],
    N_noFeature = tec[[3L]],
    N_ambiguous = tec[[4L]]
  )
  if (j == 1L || j %% 50L == 0L || j == n) {
    cat(sprintf('[E/10] %d/%d matrices leidas y validadas.\n', j, n))
  }
}
stopifnot(!anyNA(matriz), ncol(matriz) == 1093L,
          identical(colnames(matriz), m$id))
metricas <- do.call(rbind, metricas_lista)

# Guardar solo resultados locales por muestra y matriz completa.
# La matriz preserva conteos crudos y los IDs Ensembl con version.
for (d in c(salida_docs, salida_fig, salida_local)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
saveRDS(matriz, file.path(salida_local, 'matriz_unstranded_1093.rds'),
        compress = 'gzip')
write.csv(anotacion, file.path(salida_local, 'anotacion_genes_GDC.csv'),
          row.names = FALSE)
write.csv(metricas, file.path(salida_local, 'metricas_por_muestra.csv'),
          row.names = FALSE)
write.csv(data.frame(gene_id = anotacion$gene_id,
                     muestras_con_conteo_positivo = detecciones),
          file.path(salida_local, 'deteccion_por_gen.csv'), row.names = FALSE)

nombres <- c('total_conteos_genicos', 'genes_con_conteos_positivos',
             'genes_con_10_o_mas_conteos', 'porcentaje_conteos_protein_coding')
resumir <- function(nm) {
  x <- metricas[[nm]]
  x <- x[is.finite(x)]
  if (!length(x)) stop('Todos los valores son NA para ', nm)
  data.frame(metrica = nm, muestras_validas = length(x),
             minimo = min(x), p25 = unname(quantile(x, 0.25)),
             mediana = median(x), media = mean(x),
             p75 = unname(quantile(x, 0.75)), maximo = max(x))
}
estadisticos <- do.call(rbind, lapply(nombres, resumir))
write.csv(estadisticos, file.path(salida_docs, '02_estadisticos_QC_1093.csv'),
          row.names = FALSE)
resumen <- data.frame(
  indicador = c('Archivos leidos', 'Genes cuantificados por muestra',
                'Genes con conteos positivos en alguna muestra',
                'Genes con conteos positivos en todas las muestras',
                'Muestras sin conteos genicos', 'Anotaciones gene-model distintas',
                'Muestras con porcentajes protein_coding calculables'),
  valor = c(n, ng, sum(detecciones > 0), sum(detecciones == n),
            sum(metricas$total_conteos_genicos == 0), 1,
            sum(is.finite(metricas$porcentaje_conteos_protein_coding)))
)
write.csv(resumen, file.path(salida_docs, '01_resumen_QC_1093.csv'),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(salida_docs, '03_sessionInfo.txt'))

metodo <- c(
  '# E/10 - QC completo de expresion TCGA-BRCA (1093 archivos)', '',
  '- Fuente: manifiesto E/06 (una muestra tumoral primaria por paciente).',
  '- Integridad: los 1093 archivos deben haber superado E/09 (MD5_OK).',
  '- Datos: STAR Counts, columna unstranded (conteos crudos).',
  '- Se excluyen solo las cuatro filas tecnicas N_ de la matriz genica.',
  '- Los genes, su orden, sus anotaciones y el modelo deben ser identicos entre muestras.',
  '- No se usa TPM/FPKM, no se normaliza, no se filtran muestras ni genes.',
  '- No se estiman proporciones celulares ni asociaciones clinicas.',
  '- Conteos genicos totales no equivalen a lecturas FASTQ secuenciadas.',
  '- Las categorias STAR se conservan sin convertirlas a una tasa de mapeo.',
  '- Metricas por muestra y matriz completa: data/processed/ (fuera de Git).',
  '- Resumen y estadisticos agregados: docs/E_Analisis_Bulk/10_qc_completo/windows/.',
  '- Figuras descriptivas: figures/E_Analisis_Bulk/10_qc_completo/windows/.',
  '- La armonizacion con GSE176078 y los filtros para modelado quedan pendientes.',
  '- Reproducibilidad: scripts/E_Analisis_Bulk/10_qc_expresion_1093_windows.R.'
)
writeLines(metodo, file.path(salida_docs, '04_metodologia_E10.md'))

png(file.path(salida_fig, '01_conteos_hist_1093.png'),
    width = 1400, height = 850, res = 150)
hist(log10(metricas$total_conteos_genicos + 1), breaks = 'FD',
     col = 'gray80', border = 'gray40',
     main = 'TCGA-BRCA: conteos genicos por muestra (n=1093)',
     xlab = 'log10(conteos genicos unstranded + 1)',
     ylab = 'Numero de muestras')
dev.off()

png(file.path(salida_fig, '02_genes_detectados_hist_1093.png'),
    width = 1400, height = 850, res = 150)
hist(metricas$genes_con_conteos_positivos, breaks = 'FD',
     col = 'gray80', border = 'gray40',
     main = 'TCGA-BRCA: genes detectados por muestra (n=1093)',
     xlab = 'Genes con conteo > 0', ylab = 'Numero de muestras')
dev.off()

png(file.path(salida_fig, '03_protein_coding_hist_1093.png'),
    width = 1400, height = 850, res = 150)
hist(metricas$porcentaje_conteos_protein_coding[
       is.finite(metricas$porcentaje_conteos_protein_coding)],
     breaks = 'FD', col = 'gray80', border = 'gray40',
     main = 'TCGA-BRCA: fraccion de conteos protein_coding',
     xlab = 'Porcentaje del total de conteos genicos',
     ylab = 'Numero de muestras')
dev.off()

png(file.path(salida_fig, '04_genes_vs_conteos_1093.png'),
    width = 1400, height = 850, res = 150)
plot(log10(metricas$total_conteos_genicos + 1),
     metricas$genes_con_conteos_positivos,
     pch = 16, cex = 0.65, col = '#365F80',
     main = 'TCGA-BRCA: genes detectados vs conteos genicos',
     xlab = 'log10(conteos genicos unstranded + 1)',
     ylab = 'Genes con conteo > 0')
dev.off()

cat('\n== E/10 QC COMPLETO TCGA-BRCA ==\n')
print(resumen, row.names = FALSE)
print(estadisticos, row.names = FALSE)
cat('Archivos locales:', salida_local, '\n')
cat('Tablas agregadas:', salida_docs, '\n')
cat('Figuras:', salida_fig, '\n')
cat('E/10 COMPLETADO: 1093/1093 matrices leidas. SIN FILTROS.\n')
