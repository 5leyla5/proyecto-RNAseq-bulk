# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/01 - Auditoria de cobertura celular por donante
# GSE176078
# ============================================================

inicio <- Sys.time()

cat("\n[B01] Iniciando auditoria de cobertura\n")

options(stringsAsFactors = FALSE)

# 1. Dependencias y rutas ------------------------------------

paquetes <- c("Seurat", "SeuratObject", "BPCells")

for (p in paquetes) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Paquete no disponible: ", p)
  }
}

run_a <- "windows_20261204_112143_2880"

entrada <- file.path(
  "data/processed/GSE176078/A08",
  run_a,
  "seurat_a08_final_r02.rds"
)

cobertura_a <- file.path(
  "docs/A_Analisis_SingleCell/04_filtrado_qc",
  "celulas_por_donante_y_tipo.csv"
)

salida <- "docs/B_Referencia_Celular/01_cobertura"

stopifnot(
  file.exists(entrada),
  file.exists(cobertura_a)
)

if (dir.exists(salida)) {
  stop("Ya existe la salida B01. Revisar antes de repetir.")
}

# 2. Recuperar metadatos ------------------------------------

obj <- readRDS(entrada)

stopifnot(
  identical(
    as.integer(dim(obj)),
    c(29733L, 100064L)
  )
)

meta <- obj[[]]

variables <- c(
  "Patient",
  "celltype_major",
  "subtype"
)

stopifnot(
  all(variables %in% colnames(meta))
)

meta <- meta[, variables, drop = FALSE]

rm(obj)
gc()

stopifnot(
  nrow(meta) == 100064L,
  !anyNA(meta),
  anyDuplicated(rownames(meta)) == 0L,
  length(unique(meta$Patient)) == 26L,
  length(unique(meta$celltype_major)) == 9L
)

for (v in variables) {
  meta[[v]] <- as.character(meta[[v]])
  stopifnot(all(nzchar(meta[[v]])))
}

# 3. Verificar subtipo unico por donante ---------------------

donantes <- unique(
  meta[, c("Patient", "subtype")]
)

donantes <- donantes[
  order(donantes$Patient),
]

stopifnot(
  nrow(donantes) == 26L,
  anyDuplicated(donantes$Patient) == 0L,
  setequal(
    donantes$subtype,
    c("ER+", "HER2+", "TNBC")
  )
)

distribucion <- table(
  factor(
    donantes$subtype,
    levels = c("ER+", "HER2+", "TNBC")
  )
)

stopifnot(
  identical(
    as.integer(distribucion),
    c(11L, 5L, 10L)
  )
)

# 4. Matriz donante x tipo celular ---------------------------

tipos <- sort(unique(meta$celltype_major))

mat <- table(
  Patient = factor(
    meta$Patient,
    levels = donantes$Patient
  ),
  celltype_major = factor(
    meta$celltype_major,
    levels = tipos
  )
)

stopifnot(
  identical(dim(mat), c(26L, 9L)),
  sum(mat) == 100064L
)

# 5. Contrastar con el inventario A04 ------------------------

anterior <- read.csv(cobertura_a)

stopifnot(
  nrow(anterior) == 234L,
  !anyNA(anterior),
  anyDuplicated(
    anterior[, c("Patient", "celltype_major")]
  ) == 0L
)

actual <- as.data.frame(mat)

names(actual)[3] <- "n_actual"

check <- merge(
  actual,
  anterior,
  by = c("Patient", "celltype_major"),
  all = TRUE
)

stopifnot(
  nrow(check) == 234L,
  !anyNA(check),
  all(
    check$n_actual ==
      check$n_celulas_conservadas
  )
)

cat("\nCobertura identica a A04: SI\n")

# 6. Inventario de donantes ---------------------------------

inventario <- data.frame(
  Patient = rownames(mat),
  subtype = donantes$subtype[
    match(rownames(mat), donantes$Patient)
  ],
  n_cells = as.integer(rowSums(mat)),
  as.matrix(unclass(mat)),
  check.names = FALSE
)

# 7. Evaluacion de umbrales ---------------------------------

umbrales <- c(1L, 25L, 50L, 100L)

cobertura <- data.frame(
  celltype_major = tipos,
  n_cells = as.integer(colSums(mat))
)

for (u in umbrales) {
  cobertura[[paste0("donantes_ge", u)]] <-
    as.integer(colSums(mat >= u))
}

# 8. Cobertura por subtipo ----------------------------------

por_subtipo <- do.call(
  rbind,
  lapply(
    c("ER+", "HER2+", "TNBC"),
    function(s) {

      ids <- donantes$Patient[
        donantes$subtype == s
      ]

      m <- mat[ids, , drop = FALSE]

      resultado <- data.frame(
        subtype = s,
        celltype_major = colnames(m),
        n_donantes = nrow(m),
        n_cells = as.integer(colSums(m))
      )

      for (u in umbrales) {
        resultado[[paste0("donantes_ge", u)]] <-
          as.integer(colSums(m >= u))
      }

      resultado
    }
  )
)

# 9. Evaluar las cuatro poblaciones prioritarias ------------

prioritarios <- c(
  "T-cells",
  "Myeloid",
  "CAFs",
  "Cancer Epithelial"
)

stopifnot(
  all(prioritarios %in% colnames(mat))
)

mat_prioritaria <- mat[
  , prioritarios, drop = FALSE
]

elegibilidad <- data.frame(
  Patient = inventario$Patient,
  subtype = inventario$subtype,
  as.matrix(unclass(mat_prioritaria)),
  minimo_celulas_prioritarias = apply(
    mat_prioritaria,
    1,
    min
  ),
  check.names = FALSE
)

for (u in umbrales) {

  elegibilidad[[paste0("cuatro_tipos_ge", u)]] <-
    rowSums(mat_prioritaria >= u) == 4L

  elegibilidad[[paste0("nueve_tipos_ge", u)]] <-
    rowSums(mat >= u) == 9L
}

# 10. Resumen de elegibilidad -------------------------------

resumen <- do.call(
  rbind,
  lapply(
    c("Todos", "ER+", "HER2+", "TNBC"),
    function(s) {

      e <- elegibilidad

      if (s != "Todos") {
        e <- e[e$subtype == s, , drop = FALSE]
      }

      do.call(
        rbind,
        lapply(
          umbrales,
          function(u) {

            data.frame(
              subtype = s,
              umbral = u,
              n_donantes = nrow(e),
              elegibles_4_tipos = sum(
                e[[paste0("cuatro_tipos_ge", u)]]
              ),
              elegibles_9_tipos = sum(
                e[[paste0("nueve_tipos_ge", u)]]
              )
            )
          }
        )
      )
    }
  )
)

# 11. Guardar resultados ------------------------------------

dir.create(salida, recursive = TRUE)

guardar <- function(x, nombre) {
  write.csv(
    x,
    file.path(salida, nombre),
    row.names = FALSE
  )
}

guardar(
  inventario,
  "01_inventario_26_donantes.csv"
)

guardar(
  cobertura,
  "02_cobertura_9_tipos.csv"
)

guardar(
  por_subtipo,
  "03_cobertura_por_subtipo.csv"
)

guardar(
  elegibilidad,
  "04_elegibilidad_por_donante.csv"
)

guardar(
  resumen,
  "05_resumen_elegibilidad.csv"
)

guardar(
  check,
  "06_validacion_inventario_A04.csv"
)

# 12. Documentar metodologia --------------------------------

metodologia <- c(
  "# B/01 - Auditoria de cobertura celular",
  "",
  paste("Entrada:", entrada),
  paste("RUN_ID A:", run_a),
  "",
  "Unidad independiente: donante.",
  "Anotacion biologica: celltype_major.",
  "Se utilizan exclusivamente metadatos.",
  "No se analiza expresion genica.",
  "",
  "Se verifica coincidencia exacta con A04.",
  "",
  "Umbrales descriptivos: 1, 25, 50 y 100.",
  "No constituyen criterios finales de exclusion.",
  "",
  "Se evalua cobertura de los nueve tipos",
  "y de las cuatro poblaciones prioritarias.",
  "",
  "No se eliminan celulas ni donantes.",
  "No se modifican anotaciones originales.",
  "No se realiza particion train/test.",
  "No se seleccionan genes ni marcadores.",
  "",
  "La particion se definira antes de ajustar",
  "la referencia y evaluar su desempeno.",
  "",
  "Los ceros indican ausencia de celulas",
  "capturadas y anotadas, no ausencia",
  "biologica demostrada."
)

writeLines(
  metodologia,
  file.path(salida, "07_metodologia_B01.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "08_sessionInfo.txt")
)

# 13. Resultados en consola ---------------------------------

cat("\n=== DONANTES POR SUBTIPO ===\n")

print(distribucion)

cat("\n=== COBERTURA POR TIPO CELULAR ===\n")

print(cobertura, row.names = FALSE)

cat("\n=== ELEGIBILIDAD POR UMBRAL ===\n")

print(resumen, row.names = FALSE)

cat("\n=== DONANTES CON 50 CELULAS EN LOS 4 TIPOS ===\n")

print(
  elegibilidad[
    elegibilidad$cuatro_tipos_ge50,
    c(
      "Patient",
      "subtype",
      prioritarios,
      "minimo_celulas_prioritarias"
    )
  ],
  row.names = FALSE
)

cat(
  "\nMinutos:",
  as.numeric(
    difftime(Sys.time(), inicio, units = "mins")
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(salida, "B01_OK.txt")
)

cat("\n[B01] COMPLETADO\n")
cat("Resultados:", salida, "\n")
