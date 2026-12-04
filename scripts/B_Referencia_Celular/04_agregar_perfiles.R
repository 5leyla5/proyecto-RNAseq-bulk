# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/04 - Agregacion por donante y tipo celular
# GSE176078 - Exclusivamente TRAIN
# ============================================================

inicio <- Sys.time()

options(stringsAsFactors = FALSE)

cat("\n[B04] Iniciando agregacion donante-tipo\n")

# 1. Dependencias -------------------------------------------

library(BPCells)
library(Matrix)

# 2. Rutas --------------------------------------------------

entrada <- "data/processed/GSE176078/B/03_train"

docs_b03 <- "docs/B_Referencia_Celular/03_preparacion_train"

particion <- "docs/B_Referencia_Celular/02_particion"

docs <- "docs/B_Referencia_Celular/04_perfiles_donante_tipo"

procesados <- "data/processed/GSE176078/B/04_perfiles"

figuras <- "figures/B_Referencia_Celular/04_perfiles_donante_tipo"

stopifnot(
  file.exists(file.path(docs_b03, "B03_OK.txt")),
  file.exists(file.path(particion, "B02_OK.txt")),
  dir.exists(file.path(entrada, "bpcells_counts_train")),
  file.exists(file.path(entrada, "metadata_train.rds"))
)

if (any(dir.exists(c(docs, procesados, figuras)))) {
  stop("Ya existe una salida B04. Revisar antes de repetir.")
}

# 3. Cargar exclusivamente TRAIN -----------------------------

mat <- BPCells::open_matrix_dir(
  file.path(entrada, "bpcells_counts_train")
)

meta <- readRDS(
  file.path(entrada, "metadata_train.rds")
)

train <- readLines(
  file.path(particion, "07_donantes_train.txt")
)

test <- readLines(
  file.path(particion, "08_donantes_test.txt")
)

stopifnot(
  identical(
    as.integer(dim(mat)),
    c(29733L, 56093L)
  ),
  nrow(meta) == 56093L,
  identical(colnames(mat), rownames(meta)),
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L,
  setequal(unique(meta$Patient), train),
  !any(meta$Patient %in% test),
  !anyNA(meta)
)

cat("\nEntrada TRAIN validada\n")

# 4. Definir perfiles disponibles ----------------------------

grupos <- unique(
  meta[, c("Patient", "celltype_major", "subtype")]
)

grupos <- grupos[
  order(grupos$celltype_major, grupos$Patient),
  ,
  drop = FALSE
]

rownames(grupos) <- NULL

grupos$profile_id <- paste(
  grupos$Patient,
  grupos$celltype_major,
  sep = "__"
)

clave <- paste(
  meta$Patient,
  meta$celltype_major,
  sep = "__"
)

stopifnot(
  nrow(grupos) == 133L,
  anyDuplicated(grupos$profile_id) == 0L,
  all(clave %in% grupos$profile_id)
)

indices <- split(
  seq_len(nrow(meta)),
  factor(
    clave,
    levels = grupos$profile_id
  )
)

grupos$n_cells <- lengths(indices)

stopifnot(
  all(grupos$n_cells > 0),
  sum(grupos$n_cells) == 56093L
)

cat("\nPerfiles disponibles:", nrow(grupos), "\n")

# 5. Agregar conteos crudos ----------------------------------

conteos <- matrix(
  0,
  nrow = nrow(mat),
  ncol = nrow(grupos),
  dimnames = list(
    rownames(mat),
    grupos$profile_id
  )
)

cat("\n[B04] Agregando conteos por perfil\n")

for (i in seq_len(nrow(grupos))) {

  idx <- indices[[i]]

  conteos[, i] <- as.numeric(
    rowSums(
      mat[, idx, drop = FALSE]
    )
  )

  if (i %% 10L == 0L || i == nrow(grupos)) {
    cat(
      "Perfiles agregados:",
      i, "/", nrow(grupos), "\n"
    )
  }
}

# 6. Validacion exhaustiva -----------------------------------

stopifnot(
  all(is.finite(conteos)),
  all(conteos >= 0),
  all(conteos == floor(conteos)),
  sum(conteos) == 412051903
)

# Comprobar conservacion por gen

stopifnot(
  identical(
    as.numeric(rowSums(conteos)),
    as.numeric(rowSums(mat))
  )
)

# Comprobar conservacion por perfil

umi_esperado <- vapply(
  indices,
  function(idx) {
    sum(meta$library_size_UMI[idx])
  },
  numeric(1)
)

stopifnot(
  identical(
    as.numeric(colSums(conteos)),
    as.numeric(umi_esperado)
  )
)

cat("\nConservacion de conteos: SI\n")

# 7. Caracterizar perfiles -----------------------------------

grupos$total_UMI <- as.numeric(
  colSums(conteos)
)

grupos$mean_UMI_per_cell <-
  grupos$total_UMI / grupos$n_cells

grupos$median_UMI_per_cell <- vapply(
  indices,
  function(idx) {
    median(meta$library_size_UMI[idx])
  },
  numeric(1)
)

grupos$n_genes_detected <- as.integer(
  colSums(conteos > 0)
)

grupos$ge25 <- grupos$n_cells >= 25

grupos$ge50 <- grupos$n_cells >= 50

grupos$ge100 <- grupos$n_cells >= 100

stopifnot(
  all(grupos$total_UMI > 0),
  sum(grupos$ge50) == 103L
)

# 8. Expresion relativa y media por celula -------------------

theta <- sweep(
  conteos,
  2,
  grupos$total_UMI,
  FUN = "/"
)

media_celula <- sweep(
  conteos,
  2,
  grupos$n_cells,
  FUN = "/"
)

stopifnot(
  all(is.finite(theta)),
  all(is.finite(media_celula)),
  max(abs(colSums(theta) - 1)) < 1e-10,
  isTRUE(
    all.equal(
      as.numeric(colSums(media_celula)),
      grupos$mean_UMI_per_cell
    )
  )
)

# 9. Validar cobertura con B03 ------------------------------

tipos <- sort(
  unique(grupos$celltype_major)
)

resumen_tipos <- do.call(
  rbind,
  lapply(
    tipos,
    function(k) {

      g <- grupos[
        grupos$celltype_major == k,
        ,
        drop = FALSE
      ]

      data.frame(
        celltype_major = k,
        n_profiles = nrow(g),
        profiles_ge25 = sum(g$ge25),
        profiles_ge50 = sum(g$ge50),
        profiles_ge100 = sum(g$ge100),
        n_cells = sum(g$n_cells),
        total_UMI = sum(g$total_UMI),

        mean_UMI_cell_weighted =
          sum(g$total_UMI) / sum(g$n_cells),

        mean_UMI_donor_weighted =
          mean(g$mean_UMI_per_cell),

        median_donor_mean_UMI =
          median(g$mean_UMI_per_cell),

        sd_donor_mean_UMI =
          sd(g$mean_UMI_per_cell),

        min_donor_mean_UMI =
          min(g$mean_UMI_per_cell),

        max_donor_mean_UMI =
          max(g$mean_UMI_per_cell)
      )
    }
  )
)

esperado <- read.csv(
  file.path(docs_b03, "02_cobertura_train.csv")
)

check <- merge(
  resumen_tipos,
  esperado,
  by = "celltype_major",
  all = TRUE,
  suffixes = c("_B04", "_B03")
)

stopifnot(
  nrow(check) == 9L,
  !anyNA(check),
  all(check$n_cells_B04 == check$n_cells_B03),
  all(check$n_profiles == check$donantes_ge1),
  all(check$profiles_ge25 == check$donantes_ge25),
  all(check$profiles_ge50 == check$donantes_ge50),
  all(check$profiles_ge100 == check$donantes_ge100)
)

# 10. Sensibilidad descriptiva a cobertura -------------------

sensibilidad <- do.call(
  rbind,
  lapply(
    tipos,
    function(k) {

      g <- grupos[
        grupos$celltype_major == k,
        ,
        drop = FALSE
      ]

      do.call(
        rbind,
        lapply(
          c(1L, 25L, 50L, 100L),
          function(u) {

            h <- g[g$n_cells >= u, , drop = FALSE]

            data.frame(
              celltype_major = k,
              umbral = u,
              n_donantes = nrow(h),
              n_cells = sum(h$n_cells),
              total_UMI = sum(h$total_UMI),

              mean_UMI_donor_weighted =
                if (nrow(h) > 0) {
                  mean(h$mean_UMI_per_cell)
                } else {
                  NA_real_
                },

              sd_UMI_donor =
                if (nrow(h) > 1) {
                  sd(h$mean_UMI_per_cell)
                } else {
                  NA_real_
                }
            )
          }
        )
      )
    }
  )
)

# 11. Crear directorios --------------------------------------

dir.create(docs, recursive = TRUE)
dir.create(procesados, recursive = TRUE)
dir.create(figuras, recursive = TRUE)

# 12. Guardar perfiles completos ----------------------------

saveRDS(
  conteos,
  file.path(procesados, "01_conteos_agregados.rds")
)

saveRDS(
  theta,
  file.path(procesados, "02_expresion_relativa.rds")
)

saveRDS(
  media_celula,
  file.path(procesados, "03_expresion_media_celula.rds")
)

saveRDS(
  grupos,
  file.path(procesados, "04_metadata_perfiles.rds")
)

# 13. Figuras descriptivas -----------------------------------

cat("\n[B04] Generando figuras\n")

png(
  file.path(figuras, "01_umi_por_donante_tipo.png"),
  width = 1800,
  height = 1200,
  res = 160
)

par(mar = c(10, 5, 4, 2))

boxplot(
  mean_UMI_per_cell ~ celltype_major,
  data = grupos,
  las = 2,
  log = "y",
  col = "lightsteelblue",
  outline = FALSE,
  ylab = "UMI promedio por celula (escala log)",
  main = "Variabilidad entre donantes TRAIN"
)

stripchart(
  mean_UMI_per_cell ~ celltype_major,
  data = grupos,
  vertical = TRUE,
  method = "jitter",
  add = TRUE,
  pch = 19,
  cex = 0.7,
  col = "gray30"
)

dev.off()

png(
  file.path(figuras, "02_cobertura_por_umbral.png"),
  width = 1800,
  height = 1200,
  res = 160
)

par(mar = c(10, 5, 4, 2))

m <- xtabs(
  n_donantes ~ umbral + celltype_major,
  data = sensibilidad
)

barplot(
  m,
  beside = TRUE,
  las = 2,
  col = c("#BDD7E7", "#6BAED6", "#3182BD", "#08519C"),
  ylim = c(0, 22),
  ylab = "Numero de donantes",
  main = "Cobertura de perfiles TRAIN",
  legend.text = rownames(m),
  args.legend = list(
    x = "topright",
    title = "Minimo de celulas",
    bty = "n"
  )
)

dev.off()

png(
  file.path(figuras, "03_ponderacion_donante_vs_celula.png"),
  width = 1800,
  height = 1200,
  res = 160
)

par(mar = c(10, 5, 4, 2))

m <- rbind(
  resumen_tipos$mean_UMI_cell_weighted,
  resumen_tipos$mean_UMI_donor_weighted
)

colnames(m) <- resumen_tipos$celltype_major

rownames(m) <- c(
  "Ponderado por celulas",
  "Igual peso por donante"
)

barplot(
  m,
  beside = TRUE,
  las = 2,
  col = c("#3182BD", "#E6AB02"),
  ylim = c(0, max(m) * 1.35),
  ylab = "UMI promedio por celula",
  main = "Efecto de la ponderacion entre donantes",
  legend.text = rownames(m),
  args.legend = list(
    x = "topright",
    bty = "n"
  )
)

dev.off()

# 14. Documentacion -----------------------------------------

resumen <- data.frame(
  dataset = "GSE176078",
  conjunto = "train",
  n_genes = nrow(conteos),
  n_profiles = ncol(conteos),
  n_donantes = length(unique(grupos$Patient)),
  n_tipos = length(tipos),
  n_cells = sum(grupos$n_cells),
  total_UMI = sum(conteos),
  perfiles_ge50 = sum(grupos$ge50),
  perfiles_lt50 = sum(!grupos$ge50),
  donantes_test_incluidos = 0L,
  conservacion_conteos = TRUE,
  filtrado_perfiles = FALSE,
  seleccion_genes = FALSE
)

guardar <- function(x, nombre) {
  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(resumen, "01_resumen_B04.csv")

guardar(grupos, "02_inventario_perfiles.csv")

guardar(resumen_tipos, "03_resumen_por_tipo.csv")

guardar(sensibilidad, "04_sensibilidad_cobertura.csv")

guardar(check, "05_validacion_B03.csv")

metodologia <- c(
  "# B/04 - Agregacion donante-tipo celular",
  "",
  "Se utilizan exclusivamente los datos TRAIN de B03.",
  "Los conteos UMI se suman por gen, donante y tipo.",
  "La unidad biologica independiente es el donante.",
  "",
  "Se conservan todos los perfiles observados.",
  "Las combinaciones ausentes no se representan",
  "como perfiles de expresion iguales a cero.",
  "",
  "Se comprueba la conservacion exacta de conteos",
  "globales, por gen y por perfil.",
  "",
  "Se calculan expresion relativa y media por celula.",
  "Se comparan ponderaciones por celula y donante.",
  "Ninguna ponderacion se declara definitiva.",
  "",
  "Se exploran umbrales 1, 25, 50 y 100 celulas.",
  "No se eliminan perfiles ni se seleccionan genes.",
  "",
  "## Fundamento bibliografico",
  "",
  "Wang et al. (2019). Nature Communications 10:380.",
  "https://doi.org/10.1038/s41467-018-08023-x",
  "",
  "Documentacion oficial music_basis:",
  "https://xuranw.github.io/MuSiC/reference/music_basis.html",
  "",
  "Tran et al. (2023). Nature Communications 14:5758.",
  "https://doi.org/10.1038/s41467-023-41385-5",
  "",
  "Los perfiles preservan informacion por donante",
  "para estudiar heterogeneidad y tamano de biblioteca.",
  "",
  "## Limitaciones",
  "",
  "El tamano de biblioteca UMI no mide directamente",
  "el contenido absoluto de ARN de una celula.",
  "Los umbrales de cobertura son exploratorios.",
  "No se ha ejecutado NNLS ni MuSiC.",
  "No se ha construido la firma definitiva."
)

writeLines(
  metodologia,
  file.path(docs, "06_metodologia_B04.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "07_sessionInfo.txt")
)

# 15. Validar archivos guardados -----------------------------

stopifnot(
  identical(
    readRDS(
      file.path(procesados, "01_conteos_agregados.rds")
    ),
    conteos
  ),
  identical(
    readRDS(
      file.path(procesados, "02_expresion_relativa.rds")
    ),
    theta
  ),
  identical(
    readRDS(
      file.path(procesados, "03_expresion_media_celula.rds")
    ),
    media_celula
  ),
  identical(
    readRDS(
      file.path(procesados, "04_metadata_perfiles.rds")
    ),
    grupos
  ),
  !any(grupos$Patient %in% test)
)

# 16. Resultados --------------------------------------------

cat("\n=== RESUMEN B04 ===\n")

print(resumen, row.names = FALSE)

cat("\n=== PERFILES POR TIPO CELULAR ===\n")

print(resumen_tipos, row.names = FALSE)

cat("\n=== SENSIBILIDAD A COBERTURA ===\n")

print(sensibilidad, row.names = FALSE)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "B04_OK.txt")
)

cat("\n[B04] COMPLETADO\n")
cat("Documentacion:", docs, "\n")
cat("Perfiles:", procesados, "\n")
cat("Figuras:", figuras, "\n")
