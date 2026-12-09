# R04e_00: inspeccion de referencias congeladas.
# No modifica referencias, no armoniza ni ajusta modelos.

options(stringsAsFactors = FALSE)

stopifnot(file.exists("README.md"))

out <- "docs/R_Rescate_TCGA/04_datasets_alternativos/GSE255359"

ref_path <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

map_path <- paste0(
  "docs/E_Analisis_Bulk/",
  "13_armonizacion_genica/",
  "01_mapeo_genes_compartidos.csv"
)

counts_path <- paste0(
  "data/raw/GSE255359/",
  "GSE255359_RAW_RNAseq_counts.csv.gz"
)

stopifnot(
  file.exists(ref_path),
  file.exists(map_path),
  file.exists(counts_path)
)

paths <- c(ref_path, map_path, counts_path)
md5_before <- tools::md5sum(paths)

ref <- readRDS(ref_path)

inspeccionar <- function(x, nombre) {

  cat("\n---", nombre, "---\n")

  cat("Clase:\n")
  print(class(x))

  cat("Dimensiones:\n")
  print(dim(x))

  cat("Longitud:", length(x), "\n")

  if (!is.null(names(x))) {
    cat("Primeros nombres:\n")
    print(head(names(x), 20))
  }

  if (!is.null(dim(x))) {

    cat("Primeros nombres de filas:\n")
    print(head(rownames(x), 10))

    cat("Primeros nombres de columnas:\n")
    print(head(colnames(x), 10))
  }

  if (is.atomic(x) && is.null(dim(x))) {
    cat("Primeros valores:\n")
    print(head(x, 12))
  }
}

reporte <- capture.output({

  cat("=== 1. REFERENCIAS CONGELADAS ===\n")

  cat("Archivo:", ref_path, "\n")
  cat("MD5:", unname(md5_before[1]), "\n")

  print(names(ref))

  cat("\n=== 2. ESTRUCTURA GENERAL ===\n")

  str(
    ref,
    max.level = 2,
    list.len = 40,
    vec.len = 5
  )

  cat("\n=== 3. REFERENCIA NNLS ===\n")

  if (!is.null(ref$NNLS)) {

    for (nm in names(ref$NNLS)) {
      inspeccionar(
        ref$NNLS[[nm]],
        paste0("NNLS$", nm)
      )
    }

  } else {
    cat("NNLS no encontrado.\n")
  }

  cat("\n=== 4. REFERENCIA MUSIC ===\n")

  if (!is.null(ref$MuSiC)) {

    for (nm in names(ref$MuSiC)) {
      inspeccionar(
        ref$MuSiC[[nm]],
        paste0("MuSiC$", nm)
      )
    }

  } else {
    cat("MuSiC no encontrado.\n")
  }

  cat("\n=== 5. RUTA SCE DECLARADA ===\n")

  sce_path <- ref$MuSiC$sce_path

  print(sce_path)

  if (is.character(sce_path)) {
    print(
      data.frame(
        path = sce_path,
        exists = file.exists(sce_path)
      )
    )
  }

  cat("\n=== 6. ARCHIVOS RDS DISPONIBLES ===\n")

  archivos <- list.files(
    "data/processed/GSE176078",
    pattern = "\\.rds$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  print(
    data.frame(
      archivo = archivos,
      MB = round(
        file.info(archivos)$size / 1024^2,
        2
      )
    ),
    row.names = FALSE
  )

  cat("\n=== 7. MAPEO GENICO EXISTENTE ===\n")

  mp <- read.csv(
    map_path,
    check.names = FALSE,
    colClasses = "character"
  )

  print(dim(mp))
  print(names(mp))
  print(head(mp, 10))

  cat("\n=== 8. IDENTIFICADORES GSE255359 ===\n")

  x <- read.csv(
    gzfile(counts_path),
    check.names = FALSE,
    colClasses = "character"
  )

  stopifnot("geneID" %in% names(x))

  ids <- x$geneID

  strip_version <- function(v) {
    sub("\\.[0-9]+$", "", v)
  }

  ids_clean <- strip_version(ids)

  valid_ens <- grepl(
    "^ENSG[0-9]+(\\.[0-9]+)?$",
    ids
  )

  cat("Filas:", length(ids), "\n")

  cat(
    "Duplicados originales:",
    sum(duplicated(ids)),
    "\n"
  )

  cat(
    "Duplicados tras retirar version:",
    sum(duplicated(ids_clean)),
    "\n"
  )

  cat(
    "Identificadores Ensembl validos:",
    sum(valid_ens),
    "\n"
  )

  cat("\nIdentificadores no Ensembl:\n")

  print(ids[!valid_ens])

  cat("\nEjemplos de identificadores:\n")

  print(head(ids, 20))

  cat("\n=== 9. PAQUETES DISPONIBLES ===\n")

  paquetes <- c(
    "Matrix",
    "SingleCellExperiment",
    "SummarizedExperiment",
    "MuSiC",
    "Biobase",
    "nnls",
    "AnnotationDbi",
    "org.Hs.eg.db",
    "BPCells"
  )

  versiones <- vapply(
    paquetes,
    function(p) {
      if (requireNamespace(p, quietly = TRUE)) {
        as.character(packageVersion(p))
      } else {
        "NO INSTALADO"
      }
    },
    character(1)
  )

  print(versiones)

  cat("\n=== 10. INTEGRIDAD FINAL ===\n")

  stopifnot(
    identical(
      md5_before,
      tools::md5sum(paths)
    )
  )

  cat("Integridad MD5: OK\n")

})

writeLines(
  reporte,
  file.path(out, "21_inspeccion_referencias.txt")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(out, "22_sessionInfo.txt")
)

cat(paste(reporte, collapse = "\n"))

cat("\n\n[R04e_00] COMPLETADO\n")