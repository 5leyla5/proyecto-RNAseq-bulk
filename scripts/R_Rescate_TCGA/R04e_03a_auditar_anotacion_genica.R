# R04e_03a: auditoria de anotacion independiente.
# No modifica referencias congeladas.
# No incorpora alias automaticamente.
# No ejecuta deconvolucion.

options(stringsAsFactors = FALSE)
options(timeout = 600)

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

ann <- "data/raw/annotations/R04e_03"

dir.create(
  ann,
  recursive = TRUE,
  showWarnings = FALSE
)

# 1. Fuentes oficiales

urls <- c(
  HGNC = paste0(
    "https://storage.googleapis.com/",
    "public-download-files/hgnc/tsv/tsv/",
    "hgnc_complete_set.txt"
  ),
  GENCODE36 = paste0(
    "https://ftp.ebi.ac.uk/pub/databases/",
    "gencode/Gencode_human/release_36/",
    "gencode.v36.annotation.gtf.gz"
  )
)

destinos <- c(
  HGNC = file.path(
    ann,
    "hgnc_complete_set.txt"
  ),
  GENCODE36 = file.path(
    ann,
    "gencode.v36.annotation.gtf.gz"
  )
)

for (nm in names(urls)) {

  p <- destinos[[nm]]

  if (!file.exists(p)) {

    cat("\nDescargando:", nm, "\n")

    tmp <- paste0(p, ".download")

    status <- download.file(
      urls[[nm]],
      destfile = tmp,
      mode = "wb",
      method = "libcurl"
    )

    stopifnot(
      status == 0,
      file.exists(tmp),
      file.info(tmp)$size > 0
    )

    stopifnot(file.rename(tmp, p))

  } else {

    cat("\nArchivo existente:", p, "\n")
  }
}

stopifnot(
  all(file.exists(destinos)),
  all(file.info(destinos)$size > 0)
)

manifest_path <- file.path(
  out,
  "46_fuentes_anotacion.csv"
)

manifest <- data.frame(
  fuente = names(urls),
  URL = unname(urls),
  path = unname(destinos),
  bytes = file.info(destinos)$size,
  md5 = unname(tools::md5sum(destinos))
)

if (file.exists(manifest_path)) {

  anterior <- read.csv(
    manifest_path,
    colClasses = "character"
  )

  stopifnot(
    identical(anterior$fuente, manifest$fuente),
    identical(anterior$md5, manifest$md5)
  )

  manifest$fecha_registro_UTC <-
    anterior$fecha_registro_UTC

} else {

  manifest$fecha_registro_UTC <- format(
    Sys.time(),
    tz = "UTC",
    usetz = TRUE
  )
}

write.csv(
  manifest,
  manifest_path,
  row.names = FALSE
)

cat("\n=== FUENTES ANOTACION ===\n")
print(manifest, row.names = FALSE)

# 2. Cargar datos originales

counts_path <- paste0(
  "data/raw/GSE255359/",
  "GSE255359_RAW_RNAseq_counts.csv.gz"
)

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

aud_path <- file.path(
  out,
  "26_cobertura_NNLS450.csv"
)

sample_path <- file.path(
  out,
  "15_cruce_muestras_validado.csv"
)

inputs <- c(
  counts_path,
  ref_path,
  aud_path,
  sample_path,
  destinos
)

stopifnot(all(file.exists(inputs)))

md5_before <- tools::md5sum(inputs)

x <- read.csv(
  gzfile(counts_path),
  check.names = FALSE,
  colClasses = "character"
)

aud <- read.csv(
  aud_path,
  check.names = FALSE
)

samples <- read.csv(
  sample_path,
  colClasses = "character",
  check.names = FALSE
)

ref <- readRDS(ref_path)

stopifnot(
  "geneID" %in% names(x),
  !anyDuplicated(x$geneID),
  !anyDuplicated(aud$marcador),
  setequal(aud$marcador, ref$NNLS$genes),
  setequal(
    names(x)[names(x) != "geneID"],
    samples$columna_original
  )
)

strip_version <- function(v) {
  sub("\\.[0-9]+$", "", v)
}

valid_ens <- grepl(
  "^ENSG[0-9]+(\\.[0-9]+)?$",
  x$geneID
)

bulk_ids <- rep(
  NA_character_,
  nrow(x)
)

bulk_ids[valid_ens] <- strip_version(
  x$geneID[valid_ens]
)

stopifnot(
  !anyDuplicated(bulk_ids[valid_ens])
)

base_cols <- samples$columna_original[
  samples$momento_candidato == "BASE"
]

post_cols <- samples$columna_original[
  samples$momento_candidato == "POST"
]

stopifnot(
  length(base_cols) == 76L,
  length(post_cols) == 32L,
  length(intersect(base_cols, post_cols)) == 0L
)

genes_faltantes <- aud$marcador[
  !aud$mapeado
]

genes_cero <- aud$marcador[
  aud$mapeado &
  !aud$detectado_alguna_BASE
]

stopifnot(
  length(genes_faltantes) == 25L,
  length(genes_cero) == 12L
)

# 3. Anotacion HGNC

hgnc <- read.delim(
  destinos[["HGNC"]],
  sep = "\t",
  quote = "",
  comment.char = "",
  colClasses = "character",
  check.names = FALSE
)

required <- c(
  "hgnc_id",
  "symbol",
  "status",
  "prev_symbol",
  "alias_symbol",
  "ensembl_gene_id"
)

stopifnot(
  all(required %in% names(hgnc))
)

hgnc <- hgnc[
  !is.na(hgnc$status) &
  hgnc$status == "Approved",
]

split_field <- function(v) {

  if (
    length(v) != 1L ||
    is.na(v) ||
    !nzchar(v)
  ) {
    return(character(0))
  }

  trimws(
    strsplit(
      v,
      "|",
      fixed = TRUE
    )[[1]]
  )
}

prev <- lapply(
  hgnc$prev_symbol,
  split_field
)

aliases <- lapply(
  hgnc$alias_symbol,
  split_field
)

hgnc_candidates <- lapply(
  genes_faltantes,
  function(g) {

    exact <- which(hgnc$symbol == g)

    previous <- which(
      vapply(
        prev,
        function(v) g %in% v,
        logical(1)
      )
    )

    alias <- which(
      vapply(
        aliases,
        function(v) g %in% v,
        logical(1)
      )
    )

    construir <- function(idx, tipo) {

      if (!length(idx)) return(NULL)

      data.frame(
        marcador_original = g,
        fuente = "HGNC",
        tipo_coincidencia = tipo,
        simbolo_candidato = hgnc$symbol[idx],
        ensembl_candidato =
          hgnc$ensembl_gene_id[idx],
        hgnc_id = hgnc$hgnc_id[idx]
      )
    }

    rbind(
      construir(exact, "simbolo_oficial"),
      construir(previous, "simbolo_historico"),
      construir(alias, "alias")
    )
  }
)

cand_hgnc <- do.call(
  rbind,
  hgnc_candidates
)

# 4. GENCODE v36
# Lectura por bloques: conservar solo filas gene.

read_gene_gtf <- function(path) {

  con <- gzfile(path, "rt")
  on.exit(close(con))

  partes <- list()
  i <- 0L

  repeat {

    z <- readLines(
      con,
      n = 100000,
      warn = FALSE
    )

    if (!length(z)) break

    z <- z[
      grepl(
        "^[^#]*\t[^\t]*\tgene\t",
        z
      )
    ]

    if (length(z)) {

      i <- i + 1L
      partes[[i]] <- z
    }
  }

  unlist(
    partes,
    use.names = FALSE
  )
}

gtf <- read_gene_gtf(
  destinos[["GENCODE36"]]
)

stopifnot(length(gtf) > 0L)

extract_attr <- function(v, key) {

  pattern <- paste0(
    '.*\\b',
    key,
    ' "([^"]+)".*'
  )

  ok <- grepl(pattern, v)

  ans <- rep(
    NA_character_,
    length(v)
  )

  ans[ok] <- sub(
    pattern,
    "\\1",
    v[ok]
  )

  ans
}

gencode <- data.frame(
  gene_id = extract_attr(
    gtf, "gene_id"
  ),
  gene_name = extract_attr(
    gtf, "gene_name"
  ),
  gene_type = extract_attr(
    gtf, "gene_type"
  )
)

gencode <- unique(gencode)

stopifnot(
  !anyNA(gencode$gene_id),
  !anyNA(gencode$gene_name)
)

gencode$ensembl <- strip_version(
  gencode$gene_id
)

write.csv(
  gencode,
  file.path(
    out,
    "47_anotacion_genes_GENCODE36.csv"
  ),
  row.names = FALSE
)

# 5. Candidatos directos GENCODE

idx_g <- gencode$gene_name %in%
  genes_faltantes

cand_gencode <- data.frame(
  marcador_original =
    gencode$gene_name[idx_g],
  fuente = "GENCODE36",
  tipo_coincidencia = "simbolo_exacto",
  simbolo_candidato =
    gencode$gene_name[idx_g],
  ensembl_candidato =
    gencode$ensembl[idx_g],
  hgnc_id =
    rep(NA_character_, sum(idx_g))
)

cand <- unique(
  rbind(
    cand_hgnc,
    cand_gencode
  )
)

stopifnot(nrow(cand) > 0L)

cand$ensembl_candidato <- strip_version(
  cand$ensembl_candidato
)

valid_cand <- !is.na(
  cand$ensembl_candidato
) & grepl(
  "^ENSG[0-9]+$",
  cand$ensembl_candidato
)

idx_bulk <- rep(
  NA_integer_,
  nrow(cand)
)

idx_bulk[valid_cand] <- match(
  cand$ensembl_candidato[valid_cand],
  bulk_ids
)

cand$presente_bulk <- !is.na(idx_bulk)

cand$geneID_bulk <- x$geneID[
  idx_bulk
]

detectar <- function(i, cols) {

  if (is.na(i)) {
    return(NA_integer_)
  }

  v <- as.numeric(
    unlist(
      x[i, cols, drop = FALSE],
      use.names = FALSE
    )
  )

  stopifnot(
    all(is.finite(v)),
    all(v >= 0)
  )

  sum(v > 0)
}

cand$BASE_n_detectado <- vapply(
  idx_bulk,
  detectar,
  integer(1),
  cols = base_cols
)

cand$POST_n_detectado <- vapply(
  idx_bulk,
  detectar,
  integer(1),
  cols = post_cols
)

# Comprobar conflictos con marcadores
# congelados que ya tienen correspondencia.

prev_ids <- strip_version(
  aud$geneID_original[aud$mapeado]
)

cand$conflicto_marcador_existente <-
  valid_cand &
  cand$ensembl_candidato %in%
  prev_ids

cand <- cand[
  order(
    cand$marcador_original,
    cand$fuente,
    cand$tipo_coincidencia
  ),
]

write.csv(
  cand,
  file.path(
    out,
    "48_candidatos_marcadores_faltantes.csv"
  ),
  row.names = FALSE
)

# 6. Resumen conservador
# Un candidato unico no significa
# correspondencia aprobada.

resumen <- do.call(
  rbind,
  lapply(genes_faltantes, function(g) {

    d <- cand[
      cand$marcador_original == g,
    ]

    ens <- unique(
      d$ensembl_candidato[
        !is.na(d$ensembl_candidato) &
        grepl(
          "^ENSG[0-9]+$",
          d$ensembl_candidato
        )
      ]
    )

    presentes <- unique(
      d$ensembl_candidato[
        d$presente_bulk
      ]
    )

    data.frame(
      marcador = g,
      n_evidencias = nrow(d),
      n_ensembl_candidatos = length(ens),
      n_candidatos_presentes =
        length(presentes),
      estado = if (
        !length(ens)
      ) {
        "sin_candidato"
      } else if (
        length(ens) > 1L
      ) {
        "ambiguo_revisar"
      } else if (
        !length(presentes)
      ) {
        "candidato_no_presente"
      } else if (
        any(
          d$conflicto_marcador_existente
        )
      ) {
        "conflicto_revisar"
      } else {
        "candidato_unico_revisar"
      }
    )
  })
)

write.csv(
  resumen,
  file.path(
    out,
    "49_resumen_marcadores_faltantes.csv"
  ),
  row.names = FALSE
)

# 7. Marcadores mapeados sin deteccion BASE

ceros <- aud[
  aud$marcador %in% genes_cero,
]

idx_zero <- match(
  ceros$geneID_original,
  x$geneID
)

stopifnot(!anyNA(idx_zero))

ceros$n_BASE_positivo <- vapply(
  idx_zero,
  detectar,
  integer(1),
  cols = base_cols
)

ceros$n_POST_positivo <- vapply(
  idx_zero,
  detectar,
  integer(1),
  cols = post_cols
)

stopifnot(
  all(ceros$n_BASE_positivo == 0L)
)

ceros$n_total_positivo <-
  ceros$n_BASE_positivo +
  ceros$n_POST_positivo

ceros$estado_108 <- ifelse(
  ceros$n_total_positivo == 0L,
  "cero_en_108",
  "detectado_en_POST"
)

write.csv(
  ceros,
  file.path(
    out,
    "50_marcadores_cero_BASE_POST.csv"
  ),
  row.names = FALSE
)

# 8. Cobertura directa de anotacion
# Diagnostico, sin modificar el mapa previo.

gencode_valid <- grepl(
  "^ENSG[0-9]+$",
  gencode$ensembl
)

gencode_match <- gencode_valid &
  gencode$ensembl %in%
  bulk_ids[valid_ens]

cat("\n=== COBERTURA GENCODE ===\n")

cat(
  "Genes anotados:",
  nrow(gencode),
  "\n"
)

cat(
  "Filas anotacion presentes en bulk:",
  sum(gencode_match),
  "\n"
)

# 9. Integridad

stopifnot(
  identical(
    md5_before,
    tools::md5sum(inputs)
  )
)

writeLines(
  c(
    "# R04e_03a: auditoria de anotacion",
    "",
    "HGNC: copia local registrada mediante MD5.",
    "GENCODE v36: version fija GRCh38.",
    "La version de anotacion original GSE no esta confirmada.",
    "Los alias son candidatos, no equivalencias aprobadas.",
    "No se resuelven ambiguedades automaticamente.",
    "No se eliminan sufijos PAR_Y.",
    "No se modifican las referencias.",
    "No se ajustan modelos."
  ),
  file.path(
    out,
    "51_metodologia_R04e_03a.md"
  )
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(
    out,
    "52_sessionInfo.txt"
  )
)

cat("\n=== RESUMEN MARCADORES FALTANTES ===\n")
print(resumen, row.names = FALSE)

cat("\n=== ESTADOS CANDIDATOS ===\n")
print(table(resumen$estado))

cat("\n=== CANDIDATOS PRESENTES EN BULK ===\n")

print(
  cand[cand$presente_bulk, ],
  row.names = FALSE
)

cat("\n=== MARCADORES CERO BASE Y POST ===\n")

print(
  ceros[, c(
    "marcador",
    "geneID_original",
    "n_BASE_positivo",
    "n_POST_positivo",
    "estado_108"
  )],
  row.names = FALSE
)

cat("\nIntegridad MD5 final: OK\n")

cat("\n[R04e_03a] COMPLETADO\n")