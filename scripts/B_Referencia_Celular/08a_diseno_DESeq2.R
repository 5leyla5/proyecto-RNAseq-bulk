# ============================================================
# BIOINFORMATICA II
# B08a - Diseno estadistico pseudobulk pareado
# ============================================================

options(stringsAsFactors = FALSE)

library(DESeq2)
library(ggplot2)

base <- "data/processed/GSE176078/B"

entrada <- file.path(
  base, "04_perfiles"
)

docs <- "docs/B_Referencia_Celular/08_DESeq2/01_diseno"

figs <- "figures/B_Referencia_Celular/08_DESeq2/01_diseno"

fuentes <- c(
  conteos = file.path(
    entrada,
    "01_conteos_agregados.rds"
  ),
  metadata = file.path(
    entrada,
    "04_metadata_perfiles.rds"
  ),
  referencia = file.path(
    base,
    "06_referencias_definitivas",
    "01_referencias_congeladas.rds"
  )
)

stopifnot(all(file.exists(fuentes)))

hash_antes <- unname(
  tools::md5sum(fuentes)
)

for (p in c(docs, figs)) {
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

marca <- file.path(docs, "B08a_OK.txt")

if (file.exists(marca)) {
  stop("B08a ya completado.")
}

# 1. Recuperar matriz pseudobulk -----------------------------

counts <- readRDS(fuentes["conteos"])

meta <- readRDS(fuentes["metadata"])

ref <- readRDS(fuentes["referencia"])

stopifnot(
  identical(
    as.integer(dim(counts)),
    c(29733L, 133L)
  ),
  nrow(meta) == 133L,
  !anyDuplicated(rownames(counts)),
  !anyDuplicated(colnames(counts)),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts)),
  sum(counts) == 412051903,
  all(
    c(
      "Patient",
      "celltype_major",
      "subtype",
      "profile_id",
      "n_cells",
      "ge50"
    ) %in% names(meta)
  )
)

stopifnot(
  setequal(
    colnames(counts),
    meta$profile_id
  )
)

meta <- meta[
  match(colnames(counts), meta$profile_id),
  ,
  drop = FALSE
]

rownames(meta) <- meta$profile_id

stopifnot(
  identical(
    colnames(counts),
    rownames(meta)
  )
)

# 2. Proteger independencia TRAIN / TEST --------------------

stopifnot(
  length(ref$train) == 18L,
  length(ref$test_reserved) == 8L,
  all(meta$Patient %in% ref$train),
  !any(meta$Patient %in% ref$test_reserved),
  length(
    intersect(ref$train, ref$test_reserved)
  ) == 0L
)

# 3. Seleccionar perfiles elegibles --------------------------

min_celulas <- 50L

min_pares <- 4L

elegible <- meta$n_cells >= min_celulas

stopifnot(
  identical(
    as.logical(meta$ge50),
    elegible
  ),
  sum(elegible) == 103L
)

meta_elegible <- meta[
  elegible,
  ,
  drop = FALSE
]

tipos <- sort(
  unique(as.character(meta$celltype_major))
)

stopifnot(length(tipos) == 9L)

# 4. Cobertura por donante y tipo ----------------------------

cobertura <- table(

  factor(
    meta_elegible$Patient,
    levels = sort(ref$train)
  ),

  factor(
    meta_elegible$celltype_major,
    levels = tipos
  )
)

stopifnot(all(cobertura <= 1))

pares_disponibles <- crossprod(
  cobertura > 0
)

# 5. Evaluar las 36 comparaciones ----------------------------

combinaciones <- combn(tipos, 2)

comparaciones <- vector(
  "list",
  ncol(combinaciones)
)

muestras <- list()

for (i in seq_len(ncol(combinaciones))) {

  tipo_A <- combinaciones[1, i]

  tipo_B <- combinaciones[2, i]

  donantes_A <- meta_elegible$Patient[
    meta_elegible$celltype_major == tipo_A
  ]

  donantes_B <- meta_elegible$Patient[
    meta_elegible$celltype_major == tipo_B
  ]

  comunes <- sort(
    intersect(donantes_A, donantes_B)
  )

  id <- sprintf("P%02d", i)

  n <- length(comunes)

  rango <- NA_integer_

  n_coeficientes <- NA_integer_

  grados_libertad <- NA_integer_

  estimable <- FALSE

  if (n >= 2L) {

    md <- meta_elegible[
      meta_elegible$Patient %in% comunes &
      meta_elegible$celltype_major %in%
        c(tipo_A, tipo_B),
      ,
      drop = FALSE
    ]

    md$Patient <- factor(md$Patient)

    md$celltype_major <- factor(
      md$celltype_major,
      levels = c(tipo_B, tipo_A)
    )

    stopifnot(
      nrow(md) == 2L * n,
      all(table(md$Patient) == 2L),
      all(
        table(
          md$Patient,
          md$celltype_major
        ) == 1L
      )
    )

    design <- model.matrix(
      ~ Patient + celltype_major,
      data = md
    )

    rango <- qr(design)$rank

    n_coeficientes <- ncol(design)

    grados_libertad <- nrow(design) -
      rango

    estimable <- (
      rango == n_coeficientes &&
      grados_libertad > 0L
    )

    if (n >= min_pares && estimable) {

      muestras[[id]] <- data.frame(
        comparison_id = id,
        profile_id = md$profile_id,
        Patient = as.character(md$Patient),
        celltype_major =
          as.character(md$celltype_major),
        subtype = md$subtype,
        n_cells = md$n_cells
      )
    }
  }

  comparaciones[[i]] <- data.frame(
    comparison_id = id,
    tipo_A = tipo_A,
    tipo_B = tipo_B,
    n_donantes_pareados = n,
    n_perfiles = 2L * n,
    rango_diseno = rango,
    n_coeficientes = n_coeficientes,
    grados_libertad = grados_libertad,
    estimable = estimable,
    elegible = n >= min_pares &&
      estimable,
    donantes = paste(
      comunes,
      collapse = ";"
    )
  )
}

comparaciones <- do.call(
  rbind,
  comparaciones
)

stopifnot(
  nrow(comparaciones) == 36L,
  any(comparaciones$elegible)
)

muestras <- do.call(
  rbind,
  muestras
)

rownames(muestras) <- NULL

stopifnot(
  all(muestras$Patient %in% ref$train),
  !any(
    muestras$Patient %in% ref$test_reserved
  ),
  all(muestras$n_cells >= 50L)
)

# 6. Guardar diseno estadistico -------------------------------

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  comparaciones,
  "01_comparaciones_posibles.csv"
)

guardar(
  comparaciones[comparaciones$elegible, ],
  "02_comparaciones_elegibles.csv"
)

guardar(
  comparaciones[!comparaciones$elegible, ],
  "03_comparaciones_no_elegibles.csv"
)

guardar(
  muestras,
  "04_perfiles_por_comparacion.csv"
)

guardar(
  data.frame(
    celltype_major = tipos,
    n_donantes = colSums(cobertura)
  ),
  "05_cobertura_por_tipo.csv"
)

# 7. Heatmap de donantes compartidos -------------------------

visual <- as.data.frame(
  as.table(pares_disponibles)
)

names(visual) <- c(
  "tipo_A",
  "tipo_B",
  "n_donantes"
)

visual$estado <- ifelse(
  as.character(visual$tipo_A) ==
    as.character(visual$tipo_B),
  "Diagonal",
  ifelse(
    visual$n_donantes >= min_pares,
    "Elegible",
    "Insuficiente"
  )
)

p <- ggplot(
  visual,
  aes(tipo_A, tipo_B, fill = n_donantes)
) +

  geom_tile(
    color = "white",
    linewidth = 0.5
  ) +

  geom_text(
    aes(label = n_donantes),
    size = 4
  ) +

  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#347B91",
    limits = c(0, 18)
  ) +

  coord_equal() +

  labs(
    title = "Donantes compartidos entre tipos celulares",
    subtitle = paste(
      "TRAIN | Perfiles con al menos",
      min_celulas,
      "celulas"
    ),
    x = NULL,
    y = NULL,
    fill = "Donantes",
    caption = paste(
      "Minimo operativo:",
      min_pares,
      "donantes pareados.",
      "Diagonal: cobertura individual."
    )
  ) +

  theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      figs,
      paste0(
        "01_donantes_pareados.",
        ext
      )
    ),
    p,
    width = 12,
    height = 10,
    dpi = 300,
    bg = "white"
  )
}

# 8. Congelar protocolo complementario ----------------------

protocolo <- list(
  finalidad =
    "Caracterizacion estadistica complementaria",
  metodo = "DESeq2",
  datos = "Conteos pseudobulk TRAIN",
  formula = "~ Patient + celltype_major",
  min_celulas = min_celulas,
  min_donantes_pareados = min_pares,
  min_conteos = 10L,
  min_perfiles_expresion = 3L,
  ajuste = "BH",
  FDR = 0.05,
  log2FC_minimo = 1,
  size_factor_type = "poscounts",
  comparaciones = comparaciones,
  muestras = muestras,
  modificar_firma_NNLS = FALSE,
  modificar_MuSiC = FALSE,
  utilizar_TEST = FALSE
)

saveRDS(
  protocolo,
  file.path(
    docs,
    "06_protocolo_B08.rds"
  )
)

# 9. Documentar metodologia ---------------------------------

writeLines(
  c(
    "# B08a - Diseno estadistico pseudobulk",
    "",
    "Se reutilizan los conteos crudos agregados en B04.",
    "Solo se consideran los 18 donantes TRAIN.",
    "Se incluyen perfiles con al menos 50 celulas.",
    "Se evaluan 36 pares de tipos celulares.",
    "",
    "Cada comparacion incluye un perfil de cada",
    "tipo celular por donante compartido.",
    "El diseno controla diferencias entre donantes:",
    "~ Patient + celltype_major.",
    "",
    "Se exigen cuatro donantes pareados como minimo",
    "y un diseno de rango completo.",
    "Este umbral es operativo y exploratorio.",
    "No garantiza potencia estadistica suficiente.",
    "",
    "El analisis posterior utiliza conteos crudos,",
    "filtrado de baja expresion y DESeq2.",
    "Los umbrales no se optimizan utilizando TEST.",
    "",
    "La firma de 450 genes permanece congelada.",
    "MuSiC y las predicciones TEST permanecen intactos.",
    "El analisis es complementario y post-hoc."
  ),
  file.path(
    docs,
    "07_metodologia.md"
  )
)

# 10. Verificar integridad -----------------------------------

hash_despues <- unname(
  tools::md5sum(fuentes)
)

stopifnot(
  identical(hash_antes, hash_despues)
)

guardar(
  data.frame(
    archivo = unname(fuentes),
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "08_integridad_fuentes.csv"
)

controles <- data.frame(
  indicador = c(
    "Genes",
    "Perfiles_totales",
    "Perfiles_elegibles",
    "Donantes_TRAIN",
    "Donantes_TEST_utilizados",
    "Comparaciones_posibles",
    "Comparaciones_elegibles",
    "Comparaciones_no_elegibles",
    "Fuentes_modificadas"
  ),
  valor = c(
    nrow(counts),
    nrow(meta),
    nrow(meta_elegible),
    length(unique(meta$Patient)),
    sum(meta$Patient %in% ref$test_reserved),
    nrow(comparaciones),
    sum(comparaciones$elegible),
    sum(!comparaciones$elegible),
    sum(hash_antes != hash_despues)
  )
)

guardar(
  controles,
  "09_controles_B08a.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(
    docs,
    "10_sessionInfo.txt"
  )
)

cat("\n=== B08a - DISENO ESTADISTICO ===\n\n")

print(controles, row.names = FALSE)

cat("\n--- DONANTES COMPARTIDOS ---\n")

print(pares_disponibles)

cat("\n--- COMPARACIONES ---\n")

print(
  comparaciones[
    ,
    c(
      "comparison_id",
      "tipo_A",
      "tipo_B",
      "n_donantes_pareados",
      "grados_libertad",
      "elegible"
    )
  ],
  row.names = FALSE
)

writeLines("OK", marca)

cat("\n[B08a] COMPLETADO\n")
