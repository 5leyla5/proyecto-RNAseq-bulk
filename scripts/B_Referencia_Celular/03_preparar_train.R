# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/03 - Preparacion exclusiva de entrenamiento
# GSE176078
# ============================================================

inicio <- Sys.time()

cat("\n[B03] Iniciando preparacion de entrenamiento\n")

options(stringsAsFactors = FALSE)

# 1. Dependencias -------------------------------------------

paquetes <- c(
  "Seurat",
  "SeuratObject",
  "BPCells",
  "Matrix"
)

for (p in paquetes) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Paquete no disponible: ", p)
  }
}

library(Seurat)
library(BPCells)

# 2. Rutas --------------------------------------------------

run_a <- "windows_20261204_112143_2880"

entrada <- file.path(
  "data/processed/GSE176078/A08",
  run_a,
  "seurat_a08_final_r02.rds"
)

particion <- "docs/B_Referencia_Celular/02_particion"

docs <- "docs/B_Referencia_Celular/03_preparacion_train"

procesados <- "data/processed/GSE176078/B/03_train"

matriz_dir <- file.path(
  procesados,
  "bpcells_counts_train"
)

archivo_meta <- file.path(
  procesados,
  "metadata_train.rds"
)

stopifnot(
  file.exists(entrada),
  file.exists(
    file.path(particion, "B02_OK.txt")
  ),
  file.exists(
    file.path(
      particion,
      "01_asignacion_26_donantes.csv"
    )
  )
)

if (dir.exists(docs) || dir.exists(procesados)) {
  stop("Ya existe una salida B03. Revisar antes de repetir.")
}

# 3. Recuperar particion congelada --------------------------

asignacion <- read.csv(
  file.path(
    particion,
    "01_asignacion_26_donantes.csv"
  )
)

train <- readLines(
  file.path(
    particion,
    "07_donantes_train.txt"
  )
)

test <- readLines(
  file.path(
    particion,
    "08_donantes_test.txt"
  )
)

stopifnot(
  nrow(asignacion) == 26L,
  anyDuplicated(asignacion$Patient) == 0L,
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L,
  setequal(
    train,
    asignacion$Patient[
      asignacion$conjunto == "train"
    ]
  ),
  setequal(
    test,
    asignacion$Patient[
      asignacion$conjunto == "test"
    ]
  ),
  setequal(
    c(train, test),
    asignacion$Patient
  )
)

cat("\nParticion B02 validada\n")

# 4. Recuperar objeto original ------------------------------

cat("\n[B03] Leyendo objeto A08\n")

obj <- readRDS(entrada)

stopifnot(
  identical(
    as.integer(dim(obj)),
    c(29733L, 100064L)
  ),
  "counts" %in% Layers(obj[["RNA"]])
)

meta <- obj[[]]

variables <- c(
  "Patient",
  "celltype_major",
  "subtype",
  "nCount_RNA",
  "nFeature_RNA"
)

stopifnot(
  all(variables %in% names(meta)),
  anyDuplicated(rownames(meta)) == 0L
)

# 5. Identificar exclusivamente celulas TRAIN ---------------

seleccion <- meta$Patient %in% train

meta_train <- meta[
  seleccion,
  variables,
  drop = FALSE
]

for (v in c(
  "Patient",
  "celltype_major",
  "subtype"
)) {
  meta_train[[v]] <- as.character(
    meta_train[[v]]
  )
}

stopifnot(
  nrow(meta_train) == 56093L,
  !anyNA(meta_train),
  length(unique(meta_train$Patient)) == 18L,
  length(unique(meta_train$celltype_major)) == 9L,
  setequal(unique(meta_train$Patient), train),
  !any(meta_train$Patient %in% test)
)

cat(
  "\nCelulas TRAIN:",
  nrow(meta_train),
  "\n"
)

# 6. Extraer capa de conteos crudos -------------------------

cat("\n[B03] Extrayendo conteos UMI TRAIN\n")

counts <- LayerData(
  obj,
  assay = "RNA",
  layer = "counts"
)

stopifnot(
  identical(
    as.integer(dim(counts)),
    c(29733L, 100064L)
  ),
  !is.null(rownames(counts)),
  !is.null(colnames(counts)),
  anyDuplicated(rownames(counts)) == 0L,
  anyDuplicated(colnames(counts)) == 0L,
  all(rownames(meta_train) %in% colnames(counts))
)

indices <- match(
  rownames(meta_train),
  colnames(counts)
)

stopifnot(!anyNA(indices))

counts_train <- counts[
  ,
  indices,
  drop = FALSE
]

stopifnot(
  identical(
    as.integer(dim(counts_train)),
    c(29733L, 56093L)
  ),
  identical(
    colnames(counts_train),
    rownames(meta_train)
  )
)

rm(obj, counts, meta)
gc()

# 7. Guardar matriz BPCells independiente -------------------

cat("\n[B03] Escribiendo matriz BPCells TRAIN\n")

dir.create(
  procesados,
  recursive = TRUE
)

BPCells::write_matrix_dir(
  mat = counts_train,
  dir = matriz_dir,
  overwrite = FALSE
)

# 8. Reabrir matriz guardada --------------------------------

cat("\n[B03] Validando matriz guardada\n")

mat_train <- BPCells::open_matrix_dir(
  matriz_dir
)

stopifnot(
  identical(
    as.integer(dim(mat_train)),
    c(29733L, 56093L)
  ),
  identical(
    rownames(mat_train),
    rownames(counts_train)
  ),
  identical(
    colnames(mat_train),
    rownames(meta_train)
  )
)

# 9. Validar conteos y tamanos de biblioteca ----------------

cat("\n[B03] Calculando tamanos de biblioteca\n")

bibliotecas <- as.numeric(
  colSums(mat_train)
)

bibliotecas_origen <- as.numeric(
  colSums(counts_train)
)

stopifnot(
  length(bibliotecas) == 56093L,
  all(is.finite(bibliotecas)),
  all(bibliotecas > 0),
  all(bibliotecas == floor(bibliotecas)),
  identical(
    bibliotecas,
    bibliotecas_origen
  ),
  all(
    bibliotecas ==
      meta_train$nCount_RNA
  )
)

meta_train$library_size_UMI <- bibliotecas

# 10. Validar contenido exacto por bloques ------------------

cat("\n[B03] Comparando matrices por bloques\n")

tam_bloque <- 250L

inicios <- seq.int(
  1L,
  ncol(mat_train),
  by = tam_bloque
)

for (i in seq_along(inicios)) {

  columnas <- seq.int(
    inicios[i],
    min(
      inicios[i] + tam_bloque - 1L,
      ncol(mat_train)
    )
  )

  original <- as(
    counts_train[, columnas, drop = FALSE],
    "dgCMatrix"
  )

  guardado <- as(
    mat_train[, columnas, drop = FALSE],
    "dgCMatrix"
  )

  stopifnot(
    identical(original@p, guardado@p),
    identical(original@i, guardado@i),
    identical(original@x, guardado@x),
    all(is.finite(guardado@x)),
    all(guardado@x >= 0),
    all(guardado@x == floor(guardado@x))
  )

  rm(original, guardado)

  if (i %% 25L == 0L ||
      i == length(inicios)) {

    cat(
      "Bloques validados:",
      i,
      "/",
      length(inicios),
      "\n"
    )

    gc()
  }
}

cat("\nConteos originales conservados: SI\n")

# 11. Guardar metadatos TRAIN -------------------------------

saveRDS(
  meta_train,
  archivo_meta
)

write.csv(
  data.frame(
    cell_id = rownames(meta_train),
    meta_train,
    check.names = FALSE
  ),
  file.path(
    procesados,
    "metadata_train.csv"
  ),
  row.names = FALSE
)

# 12. Resumen de cobertura ----------------------------------

tipos <- sort(
  unique(meta_train$celltype_major)
)

cobertura <- table(
  Patient = factor(
    meta_train$Patient,
    levels = sort(train)
  ),
  celltype_major = factor(
    meta_train$celltype_major,
    levels = tipos
  )
)

stopifnot(
  sum(cobertura) == 56093L
)

resumen_tipos <- data.frame(
  celltype_major = tipos,
  n_cells = as.integer(
    colSums(cobertura)
  ),
  donantes_ge1 = as.integer(
    colSums(cobertura >= 1)
  ),
  donantes_ge25 = as.integer(
    colSums(cobertura >= 25)
  ),
  donantes_ge50 = as.integer(
    colSums(cobertura >= 50)
  ),
  donantes_ge100 = as.integer(
    colSums(cobertura >= 100)
  )
)

# Contrastar con B02

esperado <- read.csv(
  file.path(
    particion,
    "04_cobertura_por_tipo_y_conjunto.csv"
  )
)

comparacion <- merge(
  resumen_tipos,
  esperado,
  by = "celltype_major",
  all = TRUE
)

stopifnot(
  nrow(comparacion) == 9L,
  !anyNA(comparacion),
  all(
    comparacion$n_cells ==
      comparacion$cells_train
  ),
  all(
    comparacion$donantes_ge50 ==
      comparacion$train_ge50
  )
)

# 13. Resumen de bibliotecas --------------------------------

resumir <- function(x) {

  data.frame(
    n_cells = length(x),
    total_UMI = sum(x),
    media_UMI = mean(x),
    mediana_UMI = median(x),
    q25_UMI = unname(
      quantile(x, 0.25)
    ),
    q75_UMI = unname(
      quantile(x, 0.75)
    ),
    minimo_UMI = min(x),
    maximo_UMI = max(x)
  )
}

bibliotecas_tipo <- do.call(
  rbind,
  lapply(
    tipos,
    function(tipo) {

      x <- meta_train$library_size_UMI[
        meta_train$celltype_major == tipo
      ]

      data.frame(
        celltype_major = tipo,
        resumir(x)
      )
    }
  )
)

# 14. Resumen general ---------------------------------------

resumen <- data.frame(
  dataset = "GSE176078",
  conjunto = "train",
  n_genes = nrow(mat_train),
  n_cells = ncol(mat_train),
  n_donantes = length(train),
  n_tipos = length(tipos),
  donantes_test_incluidos = 0L,
  total_UMI = sum(bibliotecas),
  mediana_UMI = median(bibliotecas),
  conteos_crudos = TRUE,
  conteos_identicos_origen = TRUE,
  normalizacion_aplicada = FALSE,
  seleccion_genes = FALSE,
  filtrado_adicional = FALSE,
  matriz = matriz_dir,
  metadatos = archivo_meta
)

# 15. Guardar documentacion ---------------------------------

dir.create(
  docs,
  recursive = TRUE
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  resumen,
  "01_resumen_train.csv"
)

guardar(
  resumen_tipos,
  "02_cobertura_train.csv"
)

guardar(
  as.data.frame(cobertura),
  "03_cobertura_donante_tipo.csv"
)

guardar(
  bibliotecas_tipo,
  "04_bibliotecas_por_tipo.csv"
)

guardar(
  comparacion,
  "05_validacion_cobertura_B02.csv"
)

guardar(
  data.frame(
    archivo = c(
      entrada,
      file.path(
        particion,
        "01_asignacion_26_donantes.csv"
      ),
      file.path(
        particion,
        "07_donantes_train.txt"
      ),
      file.path(
        particion,
        "08_donantes_test.txt"
      )
    ),
    md5 = unname(
      tools::md5sum(
        c(
          entrada,
          file.path(
            particion,
            "01_asignacion_26_donantes.csv"
          ),
          file.path(
            particion,
            "07_donantes_train.txt"
          ),
          file.path(
            particion,
            "08_donantes_test.txt"
          )
        )
      )
    )
  ),
  "06_trazabilidad_entradas.csv"
)

# 16. Metodologia y referencias -----------------------------

metodologia <- c(
  "# B/03 - Preparacion exclusiva de entrenamiento",
  "",
  "Se utiliza la particion congelada B02.",
  "18 donantes y 56.093 celulas TRAIN.",
  "Los ocho donantes TEST no contribuyen",
  "a la matriz de entrenamiento.",
  "",
  "Se extrae exclusivamente la capa RNA counts.",
  "Se conservan los 29.733 genes originales.",
  "Se mantienen las nueve anotaciones celulares.",
  "",
  "No se realiza normalizacion, seleccion de genes,",
  "clustering ni filtrado celular adicional.",
  "",
  "La matriz se materializa mediante BPCells.",
  "Se comprueban dimensiones, nombres, conteos",
  "y tamanos de biblioteca.",
  "",
  "Se verifica igualdad exacta por bloques",
  "entre conteos originales y guardados.",
  "",
  "El tamano de biblioteca corresponde",
  "a la suma de UMI observadas por celula.",
  "No es una medicion directa del contenido",
  "absoluto de ARN celular.",
  "",
  "Las matrices y metadatos celula-nivel",
  "se conservan fuera de Git.",
  "",
  "## Fundamento bibliografico",
  "",
  "Tran et al. (2023).",
  "Nature Communications 14:5758.",
  "https://doi.org/10.1038/s41467-023-41385-5",
  "",
  "Respalda la independencia de donantes",
  "entre entrenamiento y evaluacion.",
  "",
  "Wang et al. (2019).",
  "Nature Communications 10:380.",
  "https://doi.org/10.1038/s41467-018-08023-x",
  "",
  "Respalda referencias multicelulares",
  "que conservan informacion por donante,",
  "tipo celular y tamano de biblioteca.",
  "",
  "Documentacion oficial MuSiC:",
  "https://xuranw.github.io/MuSiC/articles/MuSiC.html",
  "",
  "Especifica conteos crudos como entrada.",
  "",
  "Documentacion oficial BPCells:",
  "https://bnprks.github.io/BPCells/reference/matrix_io.html",
  "",
  "Respalda el almacenamiento disperso en disco.",
  "",
  "## Limitaciones",
  "",
  "No se ha demostrado todavia que los",
  "perfiles celulares sean discriminativos.",
  "La seleccion de genes y la normalizacion",
  "especifica se resolveran posteriormente",
  "solo con donantes TRAIN.",
  "",
  "El umbral de 50 celulas es descriptivo;",
  "no se utiliza como exclusion en B03."
)

writeLines(
  metodologia,
  file.path(docs, "07_metodologia_B03.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "08_sessionInfo.txt")
)

# 17. Validacion final --------------------------------------

meta_reabierto <- readRDS(
  archivo_meta
)

stopifnot(
  identical(meta_reabierto, meta_train),
  identical(
    colnames(mat_train),
    rownames(meta_reabierto)
  ),
  !any(
    meta_reabierto$Patient %in% test
  )
)

cat("\n=== RESUMEN TRAIN ===\n")

print(resumen, row.names = FALSE)

cat("\n=== COBERTURA TRAIN ===\n")

print(resumen_tipos, row.names = FALSE)

cat("\n=== BIBLIOTECAS POR TIPO CELULAR ===\n")

print(
  bibliotecas_tipo,
  row.names = FALSE
)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(
      Sys.time(),
      inicio,
      units = "mins"
    )
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "B03_OK.txt")
)

cat("\n[B03] COMPLETADO\n")
cat("Matriz:", matriz_dir, "\n")
cat("Metadatos:", archivo_meta, "\n")
cat("Documentacion:", docs, "\n")
