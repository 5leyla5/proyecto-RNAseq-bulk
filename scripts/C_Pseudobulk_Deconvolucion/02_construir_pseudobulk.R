# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# C02 - Construccion de mezclas pseudobulk TEST
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

suppressPackageStartupMessages({
  library(BPCells)
  library(Matrix)
})

cat("\n[C02] Construyendo mezclas pseudobulk TEST\n")

# 1. Rutas --------------------------------------------------

part <- "docs/B_Referencia_Celular/02_particion"

b06 <- "docs/B_Referencia_Celular/06_referencias_definitivas"

c01 <- "data/processed/GSE176078/C/01_test"

docs_c01 <- "docs/C_Pseudobulk_Deconvolucion/01_preparacion_test"

docs <- "docs/C_Pseudobulk_Deconvolucion/02_mezclas_pseudobulk"

proc <- "data/processed/GSE176078/C/02_mezclas"

stopifnot(
  identical(
    trimws(readLines(file.path(docs_c01, "C01_OK.txt"))),
    "OK"
  )
)

if (any(dir.exists(c(docs, proc)))) {
  stop("Existe una salida C02. Revisar antes de repetir.")
}

# 2. Verificar integridad de referencias --------------------

manifiesto <- read.csv(
  file.path(b06, "05_manifiesto_integridad.csv")
)

verificar_referencias <- function() {

  stopifnot(
    all(file.exists(manifiesto$path)),
    identical(
      unname(tools::md5sum(manifiesto$path)),
      as.character(manifiesto$md5)
    )
  )
}

verificar_referencias()

ref <- readRDS(
  paste0(
    "data/processed/GSE176078/B/",
    "06_referencias_definitivas/",
    "01_referencias_congeladas.rds"
  )
)

# 3. Recuperar datos TEST -----------------------------------

test <- sort(readLines(
  file.path(part, "08_donantes_test.txt")
))

train <- sort(readLines(
  file.path(part, "07_donantes_train.txt")
))

meta <- readRDS(
  file.path(c01, "metadata_test.rds")
)

mat <- BPCells::open_matrix_dir(
  file.path(c01, "bpcells_counts_test")
)

types <- ref$types

stopifnot(
  length(test) == 8L,
  length(train) == 18L,
  length(intersect(train, test)) == 0L,
  setequal(test, ref$test_reserved),
  setequal(train, ref$train),
  setequal(meta$Patient, test),
  !any(meta$Patient %in% train),
  identical(
    as.integer(dim(mat)),
    c(29733L, 43971L)
  ),
  identical(colnames(mat), rownames(meta)),
  length(types) == 9L,
  setequal(unique(meta$celltype_major), types),
  all(table(meta$Patient) >= 500L),
  all(ref$NNLS$genes %in% rownames(mat)),
  sum(meta$library_size_UMI) == 302336350
)

# 4. Configuracion experimental ----------------------------

seed <- 20261205L

n_mix <- 500L

reps <- 10L

RNGkind(
  "Mersenne-Twister",
  "Inversion",
  "Rejection"
)

set.seed(seed)

mixtures <- list()
membership <- list()
truth <- list()
cell_counts <- list()
mixinfo <- list()

# 5. Construccion de mezclas -------------------------------

for (d in test) {

  pool <- which(meta$Patient == d)

  labels <- meta$celltype_major[pool]

  freq <- table(labels)

  indices <- list(natural = pool)

  scenarios <- "natural"

  stopifnot(
    length(unique(meta$subtype[pool])) == 1L
  )

  for (scenario in c(
    "uniform",
    "balanced",
    "variable"
  )) {

    for (r in seq_len(reps)) {

      w <- switch(
        scenario,

        uniform = rep(
          1,
          length(pool)
        ),

        balanced = 1 / as.numeric(
          freq[labels]
        ),

        variable = {

          v <- setNames(
            rexp(length(freq)),
            names(freq)
          )

          as.numeric(v[labels]) /
            as.numeric(freq[labels])
        }
      )

      idx <- pool[
        sample.int(
          length(pool),
          n_mix,
          replace = FALSE,
          prob = w
        )
      ]

      indices[[paste0(
        scenario, "_", r
      )]] <- idx

      scenarios <- c(
        scenarios,
        scenario
      )
    }
  }

  # Sumar cuentas crudas de cada mezcla

  for (i in seq_along(indices)) {

    idx <- indices[[i]]

    id <- paste(
      d,
      names(indices)[i],
      sep = "__"
    )

    y <- as.numeric(
      rowSums(
        mat[, idx, drop = FALSE]
      )
    )

    n <- as.integer(
      table(
        factor(
          meta$celltype_major[idx],
          levels = types
        )
      )
    )

    stopifnot(
      all(meta$Patient[idx] == d),
      !any(meta$Patient[idx] %in% train),
      !anyDuplicated(idx),
      sum(n) == length(idx),
      sum(y) == sum(meta$library_size_UMI[idx]),
      sum(y) > 0,
      all(is.finite(y)),
      all(y >= 0),
      all(y == floor(y))
    )

    mixtures[[id]] <- y

    membership[[id]] <- rownames(meta)[idx]

    truth[[id]] <- n / length(idx)

    cell_counts[[id]] <- n

    mixinfo[[id]] <- data.frame(
      mix_id = id,
      Patient = d,
      subtype = unique(meta$subtype[pool]),
      scenario = scenarios[i],
      n_cells = length(idx),
      total_UMI = sum(y)
    )
  }

  cat(
    "Donante completado:",
    d,
    "| 31 mezclas\n"
  )
}

# 6. Consolidar matrices -----------------------------------

Y <- do.call(cbind, mixtures)

rownames(Y) <- rownames(mat)

P <- do.call(cbind, truth)

rownames(P) <- types

N <- do.call(cbind, cell_counts)

rownames(N) <- types

info <- do.call(rbind, mixinfo)

rownames(info) <- NULL

rm(mixtures, truth, cell_counts)
gc()

# 7. Validacion estructural --------------------------------

stopifnot(
  identical(dim(Y), c(29733L, 248L)),
  identical(dim(P), c(9L, 248L)),
  identical(dim(N), c(9L, 248L)),
  nrow(info) == 248L,
  !anyDuplicated(info$mix_id),
  identical(colnames(Y), info$mix_id),
  identical(colnames(P), info$mix_id),
  identical(colnames(N), info$mix_id),
  identical(names(membership), info$mix_id),
  all(table(info$Patient) == 31L),
  all(abs(colSums(P) - 1) < 1e-12),
  all(colSums(N) == info$n_cells),
  all(colSums(Y) == info$total_UMI),
  all(P >= 0),
  all(P <= 1),
  !any(info$Patient %in% train)
)

natural <- info$scenario == "natural"

simulated <- !natural

stopifnot(
  sum(natural) == 8L,
  sum(simulated) == 240L,
  all(info$n_cells[simulated] == 500L),
  sum(info$n_cells[natural]) == 43971L,
  sum(info$total_UMI[natural]) == 302336350,
  all(
    table(info$Patient, info$scenario)[
      , c("uniform", "balanced", "variable")
    ] == 10L
  )
)

# 8. Auditar composiciones y membresia ---------------------

for (j in seq_len(nrow(info))) {

  id <- info$mix_id[j]

  idx <- match(
    membership[[id]],
    rownames(meta)
  )

  stopifnot(
    !anyNA(idx),
    !anyDuplicated(idx),
    length(idx) == info$n_cells[j],
    all(meta$Patient[idx] == info$Patient[j])
  )

  esperado <- as.integer(
    table(
      factor(
        meta$celltype_major[idx],
        levels = types
      )
    )
  )

  stopifnot(
    all(N[, j] == esperado),
    all(abs(
      P[, j] - esperado / length(idx)
    ) < 1e-12)
  )

  if (natural[j]) {

    stopifnot(
      setequal(
        idx,
        which(meta$Patient == info$Patient[j])
      )
    )
  }
}

# 9. Crear tablas de resultados ----------------------------

proporciones <- data.frame(
  mix_id = rep(info$mix_id, each = 9),
  Patient = rep(info$Patient, each = 9),
  scenario = rep(info$scenario, each = 9),
  celltype_major = rep(types, nrow(info)),
  n_cells_type = as.vector(N),
  n_cells_total = rep(info$n_cells, each = 9),
  truth = as.vector(P)
)

stopifnot(
  nrow(proporciones) == 2232L,
  !anyDuplicated(
    proporciones[, c("mix_id", "celltype_major")]
  )
)

resumen <- do.call(
  rbind,
  lapply(
    c("natural", "uniform", "balanced", "variable"),
    function(s) {

      z <- info[info$scenario == s, ]

      data.frame(
        scenario = s,
        n_mezclas = nrow(z),
        n_donantes = length(unique(z$Patient)),
        total_celulas_sumadas = sum(z$n_cells),
        mediana_celulas = median(z$n_cells),
        mediana_UMI = median(z$total_UMI),
        minimo_UMI = min(z$total_UMI),
        maximo_UMI = max(z$total_UMI)
      )
    }
  )
)

ausencias <- aggregate(
  I(truth == 0) ~ celltype_major + scenario,
  data = proporciones,
  FUN = sum
)

names(ausencias)[3] <- "n_mezclas_tipo_ausente"

# 10. Guardar resultados -----------------------------------

dir.create(docs, recursive = TRUE)
dir.create(proc, recursive = TRUE)

archivo_mezclas <- file.path(
  proc,
  "01_mezclas_TEST.rds"
)

saveRDS(
  list(
    counts = Y,
    truth = P,
    cell_counts = N,
    info = info,
    membership = membership,
    seed = seed
  ),
  archivo_mezclas
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  info,
  "01_inventario_mezclas.csv"
)

guardar(
  proporciones,
  "02_proporciones_reales.csv"
)

guardar(
  resumen,
  "03_resumen_escenarios.csv"
)

guardar(
  ausencias,
  "04_tipos_ausentes.csv"
)

guardar(
  data.frame(
    seed = seed,
    n_cells_simulated = n_mix,
    reps_per_scenario = reps,
    n_donors = length(test),
    n_mixes = nrow(info),
    n_natural = sum(natural),
    n_simulated = sum(simulated),
    replacement_within_mixture = FALSE,
    raw_counts = TRUE
  ),
  "05_configuracion.csv"
)

guardar(
  data.frame(
    path = archivo_mezclas,
    md5 = unname(
      tools::md5sum(archivo_mezclas)
    ),
    bytes = file.info(archivo_mezclas)$size
  ),
  "06_integridad_mezclas.csv"
)

# 11. Metodologia ------------------------------------------

writeLines(
  c(
    "# C02 - Mezclas pseudobulk TEST",
    "",
    "Ocho donantes independientes reservados en B02.",
    "Referencias B06 congeladas y verificadas.",
    "",
    "Se replica el diseno experimental de B05c.",
    "Semilla TEST independiente: 20261205.",
    "",
    "Una mezcla natural por donante.",
    "Diez mezclas uniformes de 500 celulas.",
    "Diez mezclas equilibradas de 500 celulas.",
    "Diez mezclas variables de 500 celulas.",
    "",
    "Uniforme: pesos iguales por celula.",
    "Equilibrada: pesos inversos a frecuencia del tipo.",
    "Variable: pesos exponenciales por tipo divididos",
    "por la frecuencia celular del tipo.",
    "",
    "Se muestrea sin reemplazo dentro de cada mezcla.",
    "Puede existir solapamiento entre mezclas.",
    "Las mezclas del mismo donante no constituyen",
    "replicas biologicas independientes.",
    "",
    "Se suman conteos UMI crudos de los 29733 genes.",
    "No se crean celulas sinteticas.",
    "No se fuerza la presencia de poblaciones ausentes.",
    "No se normaliza ni se seleccionan genes en C02.",
    "",
    "Verdad conocida: numero de celulas de cada tipo",
    "dividido por el numero total de celulas.",
    "No corresponde a la fraccion de UMI por tipo.",
    "",
    "Los conteos y membresia celula-nivel se guardan",
    "localmente bajo data/processed/.",
    "",
    "Las 248 mezclas quedan congeladas antes",
    "de aplicar los metodos de deconvolucion.",
    "",
    "Los parametros de los metodos no se ajustan",
    "utilizando los resultados TEST.",
    "",
    "Fundamento metodologico:",
    "Tran et al. (2023).",
    "https://doi.org/10.1038/s41467-023-41385-5",
    "",
    "500 celulas y diez replicas por escenario",
    "son decisiones experimentales del proyecto,",
    "no valores optimos establecidos por el paper."
  ),
  file.path(docs, "07_metodologia.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "08_sessionInfo.txt")
)

# 12. Validacion final -------------------------------------

reabierto <- readRDS(archivo_mezclas)

stopifnot(
  identical(reabierto$counts, Y),
  identical(reabierto$truth, P),
  identical(reabierto$cell_counts, N),
  identical(reabierto$info, info),
  identical(reabierto$membership, membership)
)

rm(reabierto)

verificar_referencias()

cat("\n=== RESUMEN C02 ===\n")

cat("Donantes:", length(test), "\n")
cat("Genes:", nrow(Y), "\n")
cat("Mezclas:", ncol(Y), "\n")
cat("Naturales:", sum(natural), "\n")
cat("Simuladas:", sum(simulated), "\n")
cat("Registros de proporciones:", nrow(proporciones), "\n")

cat("\n=== ESCENARIOS ===\n")

print(resumen, row.names = FALSE)

cat("\n=== TIPOS AUSENTES ===\n")

print(ausencias, row.names = FALSE)

cat("\n=== MEZCLAS POR DONANTE ===\n")

print(table(info$Patient, info$scenario))

cat("\nReferencias B06 intactas: SI\n")

cat(
  "Minutos:",
  as.numeric(difftime(
    Sys.time(),
    inicio,
    units = "mins"
  )),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "C02_OK.txt")
)

cat("\n[C02] COMPLETADO\n")
