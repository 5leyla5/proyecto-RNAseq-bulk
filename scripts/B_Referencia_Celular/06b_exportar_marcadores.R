# B06b - Reparar exportacion de marcadores NNLS
# No modifica las referencias congeladas.

d <- "docs/B_Referencia_Celular"

out <- file.path(d, "06_referencias_definitivas")

ref <- readRDS(
  "data/processed/GSE176078/B/06_referencias_definitivas/01_referencias_congeladas.rds"
)

extraer_marcadores <- function(d, genes, tipos) {

  candidatos <- read.csv(
    file.path(
      d,
      "05b_firmas_candidatas/03_marcadores_candidatos.csv"
    ),
    stringsAsFactors = FALSE
  )

  stopifnot(
    all(c("config_id", "gene") %in% names(candidatos))
  )

  m <- candidatos[
    candidatos$config_id == "U50_S4_N50",
    ,
    drop = FALSE
  ]

  stopifnot(
    nrow(m) == 450L,
    length(unique(m$gene)) == 450L,
    setequal(m$gene, genes)
  )

  columnas_tipo <- names(m)[vapply(
    m,
    function(x) {
      setequal(as.character(x), tipos)
    },
    logical(1)
  )]

  stopifnot(length(columnas_tipo) == 1L)

  cobertura <- table(m[[columnas_tipo]])

  stopifnot(
    length(cobertura) == 9L,
    all(cobertura == 50L)
  )

  print(cobertura)

  m
}

archivo_ref <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

hash_antes <- tools::md5sum(archivo_ref)

marcadores <- extraer_marcadores(
  d,
  ref$NNLS$genes,
  ref$types
)

matriz <- read.csv(
  file.path(out, "02_matriz_NNLS.csv"),
  check.names = FALSE
)

stopifnot(
  nrow(matriz) == 450L,
  setequal(matriz$gene, marcadores$gene),
  identical(
    rownames(ref$NNLS$A),
    as.character(matriz$gene)
  )
)

write.csv(
  marcadores,
  file.path(out, "03_marcadores_NNLS.csv"),
  row.names = FALSE
)

stopifnot(
  nrow(read.csv(
    file.path(out, "03_marcadores_NNLS.csv")
  )) == 450L,
  identical(
    hash_antes,
    tools::md5sum(archivo_ref)
  )
)

cat("Marcadores exportados:", nrow(marcadores), "\n")
cat("Referencia congelada sin modificaciones\n")

writeLines(
  "OK",
  file.path(out, "B06b_OK.txt")
)

cat("[B06b] COMPLETADO\n")
