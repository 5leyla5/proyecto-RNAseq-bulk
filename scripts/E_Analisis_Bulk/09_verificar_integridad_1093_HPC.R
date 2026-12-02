# Bioinformatica II - E/09
# Verificacion de 1093 archivos TCGA-BRCA en Kutral
# No modifica archivos originales ni carga matrices de expresion.

manifest_path <- "docs/E_Analisis_Bulk/06_cohorte_completa/manifest_1093_TCGA_BRCA.txt"
base <- "data/raw/TCGA_BRCA/expresion_completa"
salida <- "docs/E_Analisis_Bulk/09_integridad_hpc"

if (!file.exists(manifest_path)) stop("Falta el manifiesto.")
if (!dir.exists(base)) stop("Falta la carpeta de expresion.")
dir.create(salida, recursive = TRUE, showWarnings = FALSE)

m <- read.delim(manifest_path, sep = "\t", quote = "",
                check.names = FALSE, stringsAsFactors = FALSE)

campos <- c("id", "filename", "md5", "size")
if (!all(campos %in% names(m))) stop("Columnas incorrectas.")

esperado <- as.numeric(m$size)

stopifnot(
  nrow(m) == 1093L,
  !anyDuplicated(m$id),
  !anyDuplicated(m$filename),
  all(!is.na(esperado) & esperado > 0),
  all(!is.na(m$id) & nzchar(m$id)),
  all(!is.na(m$filename) & nzchar(m$filename)),
  all(!is.na(m$md5) & grepl("^[0-9a-fA-F]{32}$", m$md5)),
  !any(grepl("[/\\\\]", m$id)),
  !any(grepl("[/\\\\]", m$filename)),
  sum(esperado) == 4637682942
)

rutas <- file.path(base, m$id, m$filename)
presente <- file.exists(rutas)

real <- rep(NA_real_, nrow(m))
real[presente] <- file.info(rutas[presente])$size

tam_ok <- presente & !is.na(real) & real == esperado
md5_real <- rep(NA_character_, nrow(m))

cat("Archivos esperados:", nrow(m), "\n")
cat("Archivos presentes:", sum(presente), "\n")
cat("Verificando MD5 por bloques...\n")

for (inicio in seq(1L, nrow(m), by = 50L)) {
  bloque <- inicio:min(inicio + 49L, nrow(m))
  indices <- bloque[tam_ok[bloque]]

  if (length(indices)) {
    md5_real[indices] <- unname(tools::md5sum(rutas[indices]))
  }

  cat("Procesados:", max(bloque), "/", nrow(m), "\n")
}

md5_ok <- tam_ok & !is.na(md5_real) &
  tolower(md5_real) == tolower(m$md5)

estado <- rep("FALTANTE", nrow(m))
estado[presente] <- "TAMANO_INCORRECTO"
estado[tam_ok] <- "MD5_INCORRECTO"
estado[md5_ok] <- "MD5_OK"

resultado <- data.frame(
  id = m$id,
  filename = m$filename,
  size_esperado = esperado,
  size_real = real,
  md5_esperado = m$md5,
  md5_real = md5_real,
  estado = estado
)

write.csv(resultado,
          file.path(salida, "integridad_1093_HPC.csv"),
          row.names = FALSE)

write.csv(
  data.frame(
    indicador = c("archivos", "presentes", "tamano_correcto",
                  "md5_correcto", "bytes_esperados"),
    valor = c(nrow(m), sum(presente), sum(tam_ok),
              sum(md5_ok), sum(esperado))
  ),
  file.path(salida, "resumen_integridad_HPC.csv"),
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()),
           file.path(salida, "session_info.txt"))

cat("\nRESULTADO FINAL:\n")
print(table(estado))

if (sum(md5_ok) != 1093L) {
  stop("INTEGRIDAD INCOMPLETA: revisar reporte CSV.")
}

cat("\nVALIDACION COMPLETA: 1093/1093 MD5_OK\n")
