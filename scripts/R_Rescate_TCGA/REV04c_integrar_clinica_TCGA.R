# REV04c - Integracion clinica TCGA completa.
# No ejecuta deconvolucion.
# No modifica el piloto ni las referencias congeladas.

options(
  stringsAsFactors = FALSE,
  warn = 1,
  timeout = 180
)

suppressPackageStartupMessages({
  library(jsonlite)
  library(curl)
  library(readxl)
})

base <- "data/processed/TCGA_BRCA"

raw <- "data/raw/TCGA_BRCA/validacion_externa"

out <- "docs/Revision_Final/REV04c_cobertura_clinica"

local <- file.path(base, "REV04c_cobertura_clinica")

cache <- file.path(local, "gdc_cache")

for (d in c(out, local, cache)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

f <- c(
  metadata = file.path(
    base,
    "13_armonizacion_genica/02_metadata_bulk_armonizada.csv"
  ),
  counts = file.path(
    base,
    "13_armonizacion_genica/01_matriz_bulk_armonizada.rds"
  ),
  clinica = file.path(
    base,
    "clinica_por_paciente.csv"
  ),
  piloto = file.path(
    base,
    "15_piloto/01_entradas_piloto_50.rds"
  ),
  absolute = file.path(
    raw,
    "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
  ),
  til = file.path(
    raw,
    "41467_2023_41385_MOESM10_ESM.xlsx"
  ),
  pam50 = file.path(
    raw,
    "BRCA_clinicalMatrix"
  ),
  piloto_absolute = paste0(
    "docs/E_Analisis_Bulk/16a_ABSOLUTE/",
    "01_cruce_50_muestras.csv"
  ),
  piloto_til = paste0(
    "docs/E_Analisis_Bulk/16b_TILs/",
    "02_cruce_50_muestras.csv"
  ),
  piloto_pam50 = paste0(
    "docs/E_Analisis_Bulk/17_PAM50/",
    "01_cruce_50_muestras.csv"
  )
)

stopifnot(all(file.exists(f)))

md <- tools::md5sum(f)

leer <- function(nm) {
  read.csv(
    f[[nm]],
    check.names = FALSE,
    na.strings = c("", "NA")
  )
}

# 1. Cohorte original

m <- leer("metadata")
cl <- leer("clinica")

p <- readRDS(f[["piloto"]])
Y <- readRDS(f[["counts"]])

ids <- colnames(Y)

stopifnot(
  identical(dim(Y), c(20288L, 1093L)),
  nrow(m) == 1093L,
  !anyDuplicated(m$file_id),
  !anyDuplicated(m$case_id),
  setequal(ids, m$file_id),
  nrow(cl) == 1095L,
  !anyDuplicated(cl$paciente_tcga),
  nrow(p$metadata) == 50L
)

m <- m[match(ids, m$file_id), ]

stopifnot(
  identical(m$file_id, ids),
  all(p$metadata$file_id %in% ids)
)

piloto_ids <- p$metadata$file_id

piloto_cases <- toupper(
  trimws(as.character(p$metadata$case_id))
)

m$case_id <- toupper(
  trimws(as.character(m$case_id))
)

m$alerta_QC <- as.logical(
  m$atipica_exploratoria
)

stopifnot(!anyNA(m$alerta_QC))

rm(Y)
invisible(gc())

cat("[REV04c] Cohorte original: OK\n")

# 2. Metadatos GDC por bloques

campos <- paste(
  c(
    "file_id",
    "associated_entities.entity_submitter_id",
    "associated_entities.entity_type",
    "cases.case_id",
    "cases.submitter_id"
  ),
  collapse = ","
)

ids_ordenados <- sort(ids)

bloques <- split(
  ids_ordenados,
  ceiling(seq_along(ids_ordenados) / 100)
)

consultar_gdc <- function(v, i) {

  destino <- file.path(
    cache,
    sprintf("bloque_%03d.json", i)
  )

  obtener_hits <- function(z) {

    stopifnot(!is.null(z$data$hits))

    hits <- z$data$hits

    recuperados <- vapply(
      hits,
      function(h) h$file_id,
      character(1)
    )

    stopifnot(
      !anyDuplicated(recuperados),
      setequal(recuperados, v)
    )

    hits
  }

  if (file.exists(destino)) {

    hits <- obtener_hits(
      fromJSON(destino, simplifyVector = FALSE)
    )

    cat("Bloque", i, ": cache OK\n")

    return(hits)
  }

  body <- toJSON(
    list(
      filters = list(
        op = "in",
        content = list(
          field = "files.file_id",
          value = unname(v)
        )
      ),
      fields = campos,
      format = "JSON",
      size = length(v)
    ),
    auto_unbox = TRUE
  )

  h <- new_handle()

  handle_setopt(
    h,
    post = TRUE,
    postfields = body,
    timeout = 180
  )

  handle_setheaders(
    h,
    "Content-Type" = "application/json"
  )

  respuesta <- curl_fetch_memory(
    "https://api.gdc.cancer.gov/files",
    handle = h
  )

  stopifnot(respuesta$status_code == 200L)

  contenido <- rawToChar(respuesta$content)

  hits <- obtener_hits(
    fromJSON(contenido, simplifyVector = FALSE)
  )

  temporal <- tempfile(tmpdir = cache)

  writeBin(respuesta$content, temporal)

  stopifnot(file.rename(temporal, destino))

  cat(
    "Bloque", i, "/", length(bloques),
    ":", length(hits), "archivos OK\n"
  )

  hits
}

hits <- unlist(
  lapply(
    seq_along(bloques),
    function(i) consultar_gdc(bloques[[i]], i)
  ),
  recursive = FALSE
)

stopifnot(length(hits) == 1093L)

# 3. Identificar vial y paciente

extraer <- function(h) {

  bc <- unique(unlist(
    lapply(
      h$associated_entities,
      function(e) e$entity_submitter_id
    ),
    use.names = FALSE
  ))

  bc <- toupper(bc)

  bc <- bc[grepl(
    "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]($|-)",
    bc
  )]

  vial <- unique(substr(bc, 1, 16))

  ca <- unique(unlist(
    lapply(h$cases, function(e) e$submitter_id),
    use.names = FALSE
  ))

  cu <- unique(unlist(
    lapply(h$cases, function(e) e$case_id),
    use.names = FALSE
  ))

  ca <- toupper(ca)

  estado <- "ok"

  if (
    length(vial) != 1L ||
    length(ca) != 1L ||
    length(cu) != 1L
  ) {

    estado <- "GDC_ambiguo_o_sin_vial"

  } else if (substr(vial, 1, 12) != ca) {

    estado <- "GDC_case_inconsistente"
  }

  data.frame(
    file_id = h$file_id,
    case_barcode = if (length(ca) == 1L) {
      ca
    } else NA_character_,
    vial = if (length(vial) == 1L) {
      vial
    } else NA_character_,
    gdc_case_id = if (length(cu) == 1L) {
      cu
    } else NA_character_,
    rna_entities = paste(bc, collapse = ";"),
    mapping_status = estado
  )
}

g <- do.call(
  rbind,
  lapply(hits, extraer)
)

stopifnot(
  !anyDuplicated(g$file_id),
  setequal(g$file_id, ids)
)

g <- g[match(ids, g$file_id), ]

stopifnot(identical(g$file_id, m$file_id))

inconsistente <- (
  g$mapping_status == "ok" &
  g$case_barcode != m$case_id
)

g$mapping_status[inconsistente] <-
  "case_id_local_no_coincide"

repetido <- !is.na(g$case_barcode) & (
  duplicated(g$case_barcode) |
  duplicated(g$case_barcode, fromLast = TRUE)
)

g$mapping_status[repetido] <- "paciente_repetido"

z <- cbind(
  m,
  g[, setdiff(names(g), "file_id"), drop = FALSE]
)

z$piloto <- (
  z$file_id %in% piloto_ids |
  z$case_id %in% piloto_cases
)

z$mapeo_OK <- z$mapping_status == "ok"

stopifnot(sum(z$piloto) == 50L)

# 4. Pureza ABSOLUTE

a <- read.delim(
  f[["absolute"]],
  check.names = FALSE,
  quote = "",
  comment.char = "",
  na.strings = c("NA", "")
)

stopifnot(
  all(c(
    "array", "sample", "call status", "purity"
  ) %in% names(a))
)

a$purity <- suppressWarnings(
  as.numeric(a$purity)
)

a$sample <- toupper(trimws(a$sample))

a$vial <- substr(a$sample, 1, 16)

a$eligible <- (
  tolower(trimws(a[["call status"]])) == "called" &
  is.finite(a$purity) &
  a$purity >= 0 &
  a$purity <= 1 &
  grepl(
    "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$",
    a$vial
  )
)

z$purity <- NA_real_
z$absolute_sample <- NA_character_
z$ABSOLUTE_status <- "mapeo_GDC_no_valido"

for (i in which(z$mapeo_OK)) {

  ix <- which(
    !is.na(a$eligible) &
    a$eligible &
    a$vial == z$vial[i]
  )

  if (length(ix) == 1L) {

    z$purity[i] <- a$purity[ix]

    z$absolute_sample[i] <- a$sample[ix]

    z$ABSOLUTE_status[i] <- "matched_vial"

  } else {

    z$ABSOLUTE_status[i] <- if (length(ix) == 0L) {
      "sin_ABSOLUTE_called_mismo_vial"
    } else {
      "ABSOLUTE_ambiguo"
    }
  }
}

z$ABSOLUTE_OK <- z$ABSOLUTE_status == "matched_vial"

# 5. TILs: reproducir deduplicacion original

t <- as.data.frame(
  readxl::read_excel(
    f[["til"]],
    sheet = "Sheet1",
    skip = 3,
    col_types = c(
      "text", "text", "text", "numeric", "numeric"
    )
  )
)

stopifnot(
  nrow(t) == 8028L,
  identical(
    names(t),
    c(
      "sampleBarcode",
      "sampleID",
      "method",
      "predicted lymphocyte population",
      "Saltz et al-estimated TIL population"
    )
  )
)

t$sampleID <- toupper(trimws(t$sampleID))

t$sampleBarcode <- toupper(trimws(t$sampleBarcode))

t$til <- t[["Saltz et al-estimated TIL population"]]

stopifnot(
  all(grepl(
    "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]$",
    t$sampleID
  )),
  all(substr(t$sampleBarcode, 1, 16) == t$sampleID),
  !anyDuplicated(t[c("sampleID", "method")]),
  length(unique(t$sampleID)) == 892L,
  length(unique(t$method)) == 9L,
  all(table(t$sampleID) == 9L),
  all(is.finite(t$til)),
  all(t$til >= 0 & t$til <= 100)
)

u <- do.call(
  rbind,
  lapply(
    split(t, t$sampleID),
    function(d) {

      stopifnot(
        length(unique(d$til)) == 1L,
        length(unique(d$sampleBarcode)) == 1L
      )

      data.frame(
        vial = d$sampleID[1],
        source_RNA_barcode = d$sampleBarcode[1],
        TIL_reported = d$til[1]
      )
    }
  )
)

j <- match(z$vial, u$vial)

z$TIL_reported <- u$TIL_reported[j]

z$source_RNA_barcode <- u$source_RNA_barcode[j]

z$TIL_OK <- z$mapeo_OK & !is.na(j)

z$TIL_status <- ifelse(
  !z$mapeo_OK,
  "mapeo_GDC_no_valido",
  ifelse(z$TIL_OK, "matched_vial", "sin_TIL_mismo_vial")
)

z$TIL_RNA_exacto <- vapply(
  seq_len(nrow(z)),
  function(i) {

    if (!z$TIL_OK[i]) return(FALSE)

    z$source_RNA_barcode[i] %in%
      strsplit(
        z$rna_entities[i], ";", fixed = TRUE
      )[[1]]
  },
  logical(1)
)

# 6. PAM50: mismas reglas de E17

x <- read.delim(
  f[["pam50"]],
  check.names = FALSE,
  quote = "",
  comment.char = "",
  colClasses = "character",
  na.strings = c(
    "", "NA",
    "[Not Available]",
    "[Not Applicable]",
    "[Unknown]"
  ),
  fill = FALSE
)

stopifnot(
  nrow(x) == 1247L,
  !anyDuplicated(x$sampleID)
)

z$sampleID <- substr(z$vial, 1, 15)

j <- match(z$sampleID, x$sampleID)

z$PAM50 <- x$PAM50Call_RNAseq[j]

z$PAM50_source_vial <- x$bcr_sample_barcode[j]

z$PAM50_sample_type <- x$sample_type[j]

z$histologia <- x$histological_type[j]

conocido <- (
  !is.na(z$PAM50_source_vial) &
  nzchar(z$PAM50_source_vial)
)

z$PAM50_vial_exacto <- (
  conocido &
  !is.na(z$vial) &
  substr(z$PAM50_source_vial, 1, 16) == z$vial
)

lev <- c("LumA", "LumB", "Her2", "Basal", "Normal")

z$PAM50_status <- "matched_sample"

z$PAM50_status[is.na(j)] <- "sin_sampleID"

z$PAM50_status[
  !is.na(j) &
  (
    is.na(z$PAM50_sample_type) |
    z$PAM50_sample_type != "Primary Tumor"
  )
] <- "no_primario"

z$PAM50_status[
  z$PAM50_status == "matched_sample" &
  conocido &
  !z$PAM50_vial_exacto
] <- "vial_discordante"

z$PAM50_status[
  z$PAM50_status == "matched_sample" &
  is.na(z$PAM50)
] <- "sin_PAM50"

z$PAM50_status[
  z$PAM50_status == "matched_sample" &
  !z$PAM50 %in% lev
] <- "PAM50_no_reconocido"

z$PAM50_status[!z$mapeo_OK] <- "mapeo_GDC_no_valido"

z$PAM50_OK <- z$PAM50_status == "matched_sample"

# 7. Covariables clinicas

jc <- match(
  z$case_id,
  toupper(trimws(cl$paciente_tcga))
)

z$edad_anos <- cl$edad_anos[jc]

z$estadio_ajcc <- cl$estadio_ajcc[jc]

z$estadio_agrupado <- cl$estadio_agrupado[jc]

z$clinica_OK <- !is.na(jc)

# 8. Reproducir el piloto original

pa <- leer("piloto_absolute")
pt <- leer("piloto_til")
pp <- leer("piloto_pam50")

stopifnot(
  setequal(pa$file_id, piloto_ids),
  setequal(pt$file_id, piloto_ids),
  setequal(pp$file_id, piloto_ids)
)

zp <- z[match(piloto_ids, z$file_id), ]

pa <- pa[match(piloto_ids, pa$file_id), ]
pt <- pt[match(piloto_ids, pt$file_id), ]
pp <- pp[match(piloto_ids, pp$file_id), ]

stopifnot(
  identical(zp$vial, pa$vial),
  identical(zp$case_barcode, pa$case_barcode),
  identical(zp$ABSOLUTE_OK, pa$included),
  identical(zp$TIL_OK, pt$included),
  identical(zp$PAM50_OK, pp$included),
  isTRUE(all.equal(
    zp$purity[zp$ABSOLUTE_OK],
    pa$purity[pa$included]
  )),
  isTRUE(all.equal(
    zp$TIL_reported[zp$TIL_OK],
    pt$TIL_reported[pt$included]
  )),
  identical(
    zp$PAM50[zp$PAM50_OK],
    pp$PAM50[pp$included]
  ),
  sum(zp$ABSOLUTE_OK) == 48L,
  sum(zp$TIL_OK) == 42L,
  sum(zp$PAM50_OK) == 35L
)

cat("[REV04c] Correspondencias piloto reproducidas: OK\n")

# 9. Definicion de cohorte adicional
# No exige las tres variables simultaneamente.

z$n_variables_tumorales <- rowSums(
  z[, c("ABSOLUTE_OK", "TIL_OK", "PAM50_OK")]
)

z$elegible_adicional <- (
  !z$piloto &
  z$mapeo_OK &
  z$n_variables_tumorales >= 1L
)

stopifnot(
  !anyNA(z$elegible_adicional),
  !any(z$piloto & z$elegible_adicional)
)

# 10. Resumen de cobertura

resumir <- function(d, nombre) {

  data.frame(
    cohorte = nombre,
    n = nrow(d),
    mapeo_OK = sum(d$mapeo_OK),
    ABSOLUTE = sum(d$ABSOLUTE_OK),
    TILs = sum(d$TIL_OK),
    TIL_RNA_exacto = sum(
      d$TIL_OK & d$TIL_RNA_exacto
    ),
    PAM50 = sum(d$PAM50_OK),
    PAM50_vial_exacto = sum(
      d$PAM50_OK & d$PAM50_vial_exacto
    ),
    tres_variables = sum(
      d$n_variables_tumorales == 3L
    ),
    al_menos_una = sum(
      d$n_variables_tumorales >= 1L
    ),
    edad_disponible = sum(is.finite(d$edad_anos)),
    estadio_disponible = sum(!is.na(d$estadio_ajcc)),
    histologia_disponible = sum(!is.na(d$histologia)),
    alertas_QC = sum(d$alerta_QC)
  )
}

resumen <- rbind(
  resumir(z, "Total"),
  resumir(z[z$piloto, ], "Piloto"),
  resumir(z[!z$piloto, ], "No_piloto"),
  resumir(
    z[z$elegible_adicional, ],
    "Adicional_elegible"
  ),
  resumir(
    z[z$elegible_adicional & !z$alerta_QC, ],
    "Adicional_sin_alertas"
  )
)

subtipos <- do.call(
  rbind,
  lapply(
    c("Piloto", "No_piloto"),
    function(k) {

      d <- if (k == "Piloto") {
        z[z$piloto & z$PAM50_OK, ]
      } else {
        z[!z$piloto & z$PAM50_OK, ]
      }

      data.frame(
        cohorte = k,
        PAM50 = lev,
        n = as.integer(
          table(factor(d$PAM50, levels = lev))
        )
      )
    }
  )
)

flujo <- data.frame(
  etapa = c(
    "Cohorte_expresion",
    "Piloto_original",
    "No_piloto",
    "No_piloto_mapeo_valido",
    "No_piloto_sin_variables_tumorales",
    "Adicional_elegible"
  ),
  n = c(
    nrow(z),
    sum(z$piloto),
    sum(!z$piloto),
    sum(!z$piloto & z$mapeo_OK),
    sum(
      !z$piloto &
      z$mapeo_OK &
      z$n_variables_tumorales == 0L
    ),
    sum(z$elegible_adicional)
  )
)

# 11. Guardar datos individuales localmente
# No publicar automaticamente estos archivos.

write.csv(
  z,
  file.path(local, "01_metadata_integrada_1093.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  z[z$elegible_adicional, ],
  file.path(local, "02_cohorte_adicional.csv"),
  row.names = FALSE,
  na = ""
)

saveRDS(
  z,
  file.path(local, "03_metadata_integrada.rds")
)

# Resultados agregados para informe y repositorio.

wc <- function(x, nombre) {
  write.csv(
    x,
    file.path(out, nombre),
    row.names = FALSE
  )
}

wc(resumen, "01_cobertura_clinica.csv")
wc(subtipos, "02_distribucion_PAM50.csv")
wc(flujo, "03_flujo_cohorte.csv")

estados <- do.call(
  rbind,
  lapply(
    c(
      "mapping_status",
      "ABSOLUTE_status",
      "TIL_status",
      "PAM50_status"
    ),
    function(v) {

      tt <- table(
        z[[v]][!z$piloto],
        useNA = "ifany"
      )

      data.frame(
        variable = v,
        estado = names(tt),
        n = as.integer(tt)
      )
    }
  )
)

wc(estados, "04_estados_correspondencia.csv")

wc(
  as.data.frame(
    table(
      preservacion = z$preservacion[
        z$elegible_adicional
      ],
      alerta_QC = z$alerta_QC[
        z$elegible_adicional
      ]
    )
  ),
  "05_preservacion_QC.csv"
)

stopifnot(
  identical(md, tools::md5sum(f))
)

wc(
  data.frame(
    fuente = names(f),
    path = unname(f),
    md5 = unname(md)
  ),
  "06_integridad_fuentes.csv"
)

archivos_cache <- list.files(
  cache,
  pattern = "^bloque_.*\\.json$",
  full.names = TRUE
)

wc(
  data.frame(
    path = archivos_cache,
    md5 = unname(tools::md5sum(archivos_cache))
  ),
  "07_integridad_GDC.csv"
)

writeLines(
  c(
    "# REV04c - Integracion clinica TCGA",
    "",
    "Una observacion por paciente.",
    "Correspondencia GDC verificada por file_id y vial.",
    "Reglas ABSOLUTE, TILs y PAM50 de E16/E17.",
    "Se reproducen los cruces del piloto original.",
    "Se excluyen los 50 pacientes piloto de la ampliacion.",
    "Elegibilidad: mapeo valido y al menos una variable tumoral.",
    "No se exige disponibilidad simultanea de las tres.",
    "No se imputan variables faltantes.",
    "Alertas QC conservadas para sensibilidad.",
    "No se inspeccionan nuevas proporciones celulares.",
    "No se ejecuta deconvolucion en esta etapa.",
    "Datos individuales conservados localmente."
  ),
  file.path(out, "08_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "09_sessionInfo.txt")
)

# 12. Resultados en consola

cat("\n=== FLUJO COHORTE ===\n")
print(flujo, row.names = FALSE)

cat("\n=== COBERTURA CLINICA ===\n")
print(resumen, row.names = FALSE)

cat("\n=== SUBTIPOS PAM50 ===\n")
print(subtipos, row.names = FALSE)

cat("\n=== ESTADOS CORRESPONDENCIA ===\n")
print(estados, row.names = FALSE)

cat("\n=== PRESERVACION Y QC ===\n")

print(table(
  z$preservacion[z$elegible_adicional],
  z$alerta_QC[z$elegible_adicional]
))

cat("\n=== CANDIDATOS ADICIONALES ===\n")
print(sum(z$elegible_adicional))

cat("\nIntegridad MD5: OK\n")

writeLines(
  "OK",
  file.path(out, "REV04c_OK.txt")
)

cat("\n[REV04c] COMPLETADO\n")