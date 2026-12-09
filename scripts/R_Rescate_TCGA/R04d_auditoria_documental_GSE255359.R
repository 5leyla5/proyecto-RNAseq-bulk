# R04d: auditoria de metadata y correspondencia de muestras.
# No modifica datos originales ni referencias congeladas.
# No ejecuta deconvolucion ni aplica exclusiones.

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

raw <- "data/raw/GSE255359"

# 1. Verificar integridad de fuentes
fuentes <- read.csv(
  file.path(out, "01_fuentes.csv"),
  check.names = FALSE
)

stopifnot(all(file.exists(fuentes$path)))

actual <- unname(tools::md5sum(fuentes$path))

stopifnot(identical(actual, fuentes$md5))

cat("[R04d] Integridad MD5: OK\n")

# 2. Cargar metadata y encabezados originales

meta <- read.csv(
  file.path(out, "02_metadata_SOFT_literal.csv"),
  colClasses = "character",
  check.names = FALSE
)

cand <- read.csv(
  file.path(out, "10_metadata_candidata.csv"),
  colClasses = "character",
  check.names = FALSE
)

x <- read.csv(
  gzfile(file.path(
    raw,
    "GSE255359_RAW_RNAseq_counts.csv.gz"
  )),
  nrows = 0,
  check.names = FALSE
)

stopifnot(
  sum(names(x) == "geneID") == 1L,
  !anyDuplicated(names(x))
)

cols <- names(x)[names(x) != "geneID"]

tit <- meta[
  meta$key == "!Sample_title",
  c("GSM", "value")
]

names(tit)[2] <- "titulo"

stopifnot(
  length(cols) == 108L,
  nrow(tit) == 108L,
  !anyNA(tit$GSM),
  !anyNA(tit$titulo),
  all(nzchar(tit$GSM)),
  all(nzchar(tit$titulo)),
  !anyDuplicated(tit$GSM),
  !anyDuplicated(tit$titulo),
  setequal(cols, tit$titulo)
)

# 3. Correspondencia uno a uno

idx <- match(cols, tit$titulo)

stopifnot(!anyNA(idx))

cruce <- data.frame(
  columna_original = cols,
  GSM = tit$GSM[idx],
  titulo_GEO = tit$titulo[idx]
)

stopifnot(
  nrow(cand) == 108L,
  !anyDuplicated(cand$GSM),
  setequal(cruce$GSM, cand$GSM)
)

idx2 <- match(cruce$GSM, cand$GSM)

stopifnot(
  !anyNA(idx2),
  identical(cruce$titulo_GEO, cand$titulo[idx2]),
  all(cand$formato_valido == "TRUE")
)

cruce$paciente_candidato <-
  cand$paciente_candidato[idx2]

cruce$momento_candidato <-
  cand$momento_candidato[idx2]

cruce$tratamiento_GEO <-
  cand$tratamiento[idx2]

cruce$cohorte_propuesta <- ifelse(
  cruce$momento_candidato == "BASE",
  "BASE_exploratoria",
  "POST_reservada"
)

stopifnot(
  !anyDuplicated(cruce$GSM),
  !anyDuplicated(cruce$columna_original),
  sum(cruce$momento_candidato == "BASE") == 76L,
  sum(cruce$momento_candidato == "POST") == 32L,
  all(cruce$tratamiento_GEO[
    cruce$momento_candidato == "BASE"
  ] == "none"),
  all(cruce$tratamiento_GEO[
    cruce$momento_candidato == "POST"
  ] == "Bevacizumab")
)

write.csv(
  cruce,
  file.path(out, "15_cruce_muestras_validado.csv"),
  row.names = FALSE
)

# 4. Conservar protocolos originales

keys <- c(
  "!Sample_extract_protocol_ch1",
  "!Sample_data_processing",
  "!Sample_instrument_model",
  "!Sample_library_selection",
  "!Sample_library_source",
  "!Sample_library_strategy",
  "!Sample_molecule_ch1"
)

prot <- meta[
  meta$key %in% keys,
  c("GSM", "key", "value")
]

prot <- unique(prot)

prot_resumen <- aggregate(
  GSM ~ key + value,
  data = prot,
  FUN = function(v) length(unique(v))
)

names(prot_resumen)[3] <- "n_GSM"

write.csv(
  prot_resumen,
  file.path(out, "16_protocolos_literales.csv"),
  row.names = FALSE
)

# 5. Caracteristicas clinicas originales

clin <- meta[
  meta$key == "!Sample_characteristics_ch1",
  c("GSM", "value")
]

clin <- unique(clin)

clin_resumen <- aggregate(
  GSM ~ value,
  data = clin,
  FUN = function(v) length(unique(v))
)

names(clin_resumen)[2] <- "n_GSM"

write.csv(
  clin_resumen,
  file.path(out, "17_caracteristicas_clinicas.csv"),
  row.names = FALSE
)

# 6. Disponibilidad de variables

variables <- data.frame(
  variable = c(
    "GSM",
    "Titulo GEO",
    "Tejido",
    "Tratamiento",
    "Paciente candidato",
    "Momento candidato",
    "ER",
    "PR",
    "HER2",
    "Subtipo molecular",
    "Edad",
    "Estadio tumoral",
    "Respuesta al tratamiento",
    "Deduplicacion UMI"
  ),
  estado = c(
    rep("Disponible", 4),
    rep("Derivado del titulo", 2),
    rep("No informado en SOFT auditado", 7),
    "No documentada explicitamente"
  )
)

write.csv(
  variables,
  file.path(out, "18_disponibilidad_clinica.csv"),
  row.names = FALSE
)

# 7. Limitaciones y decision preliminar

writeLines(
  c(
    "# R04d: auditoria documental",
    "",
    "Correspondencia exacta y univoca de 108 muestras.",
    "La identidad biologica de los pares no esta confirmada.",
    "El protocolo individual describe tejido congelado.",
    "Biblioteca QuantSeq 3-prime con UMI de 6 nt.",
    "Deduplicacion UMI no documentada explicitamente.",
    "Conteos crudos por gen mediante featureCounts.",
    "El tratamiento literal GEO se conserva sin modificaciones.",
    "El momento BASE/POST deriva del titulo GEO.",
    "Las variables clinicas individuales son limitadas.",
    "La cobertura efectiva de MuSiC permanece pendiente.",
    "Cohorte propuesta: 76 BASE para analisis exploratorio.",
    "Las 32 POST se conservan sin exclusion definitiva.",
    "No se ejecutaron modelos ni se modificaron referencias.",
    "Elegibilidad definitiva: pendiente.",
    "",
    "Fuentes:",
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255359",
    "https://doi.org/10.1158/1078-0432.CCR-24-1518"
  ),
  file.path(out, "19_decision_documental.md")
)

# 8. Verificacion final de integridad

stopifnot(
  identical(
    actual,
    unname(tools::md5sum(fuentes$path))
  )
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(out, "20_sessionInfo.txt")
)

cat("\n=== CORRESPONDENCIA VALIDADA ===\n")
print(head(cruce, 10), row.names = FALSE)

cat("\n=== COHORTE PROPUESTA ===\n")
print(table(cruce$cohorte_propuesta))

cat("\n=== PROTOCOLOS ===\n")
print(prot_resumen[, c("key", "n_GSM")], row.names = FALSE)

cat("\n=== CARACTERISTICAS CLINICAS ===\n")
print(clin_resumen, row.names = FALSE)

cat("\n[R04d] COMPLETADO\n")