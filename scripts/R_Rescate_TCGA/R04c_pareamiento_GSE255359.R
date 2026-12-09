options(stringsAsFactors = FALSE)

base <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

m <- read.csv(
  file.path(base, "02_metadata_SOFT_literal.csv"),
  check.names = FALSE,
  fileEncoding = "UTF-8"
)

tit <- m[m$key == "!Sample_title", c("GSM", "value")]
names(tit)[2] <- "titulo"

trat <- m[
  m$key == "!Sample_characteristics_ch1" &
  grepl("^treatment:", m$value),
  c("GSM", "value")
]

names(trat)[2] <- "tratamiento"

stopifnot(
  nrow(tit) == 108,
  nrow(trat) == 108,
  !anyDuplicated(tit$GSM),
  !anyDuplicated(trat$GSM)
)

x <- merge(tit, trat, by = "GSM")

x$tratamiento <- trimws(
  sub("^treatment:", "", x$tratamiento)
)

x$paciente_candidato <- sub(
  "POST$", "",
  sub("^mjb-", "", x$titulo)
)

x$momento_candidato <- ifelse(
  grepl("POST$", x$titulo),
  "POST", "BASE"
)

x$formato_valido <- grepl(
  "^[0-9]+-[0-9]+$",
  x$paciente_candidato
)

tabla <- table(
  x$paciente_candidato,
  factor(
    x$momento_candidato,
    levels = c("BASE", "POST")
  )
)

pares <- data.frame(
  paciente_candidato = rownames(tabla),
  BASE = as.integer(tabla[, "BASE"]),
  POST = as.integer(tabla[, "POST"])
)

pares$grupo <- with(pares, ifelse(
  BASE > 1 | POST > 1, "Duplicado",
  ifelse(
    BASE == 1 & POST == 1, "Pareado",
    ifelse(BASE == 1, "Solo_BASE", "Solo_POST")
  )
))

cat("\n=== MOMENTO Y TRATAMIENTO ===\n")
print(table(x$momento_candidato, x$tratamiento))

cat("\n=== PACIENTES CANDIDATOS ===\n")
print(table(pares$grupo))

cat("\nTotal candidatos:", nrow(pares), "\n")

cat("\n=== FORMATOS NO VALIDOS ===\n")
print(x[!x$formato_valido, ])

cat("\n=== CASOS NO PAREADOS O DUPLICADOS ===\n")
print(pares[pares$grupo != "Pareado", ])

write.csv(
  x,
  file.path(base, "10_metadata_candidata.csv"),
  row.names = FALSE
)

write.csv(
  pares,
  file.path(base, "11_pacientes_candidatos.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(table(pares$grupo)),
  file.path(base, "12_resumen_pareamiento.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "Identificadores candidatos derivados de los titulos GEO.",
    "El pareamiento no constituye confirmacion clinica.",
    "No se aplicaron exclusiones ni deconvolucion.",
    "La deduplicacion UMI permanece sin confirmar."
  ),
  file.path(base, "13_decision_cohorte_preliminar.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(base, "14_sessionInfo.txt")
)

cat("\n[R04c] COMPLETADO\n")
