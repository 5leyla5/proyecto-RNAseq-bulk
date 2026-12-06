# ============================================================
# B09 - Similitud transcriptomica entre poblaciones celulares
# Windows | TRAIN | Diagnostico complementario
# ============================================================

options(stringsAsFactors = FALSE, warn = 1)

inicio <- Sys.time()

cat("[B09] Iniciando script\n")
flush.console()

library(ggplot2)

set.seed(42)

# 1. Rutas ---------------------------------------------------

base <- "data/processed/GSE176078/B"
documentos <- "docs/B_Referencia_Celular"

docs <- file.path(documentos, "09_similitud_celular")

figs <- "figures/B_Referencia_Celular/09_similitud_celular"

fuentes <- c(
  conteos = file.path(
    base, "04_perfiles/01_conteos_agregados.rds"
  ),
  metadata = file.path(
    base, "04_perfiles/04_metadata_perfiles.rds"
  ),
  referencia = file.path(
    base,
    "06_referencias_definitivas/01_referencias_congeladas.rds"
  ),
  protocolo = file.path(
    documentos,
    "08_DESeq2/01_diseno/06_protocolo_B08.rds"
  ),
  respaldo = file.path(
    documentos,
    "08_DESeq2/03_respaldo_marcadores",
    "01_detalle_marcador_comparador.csv"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  file.exists(file.path(
    documentos,
    "08_DESeq2/03_respaldo_marcadores/B08c_OK.txt"
  ))
)

hash_antes <- unname(tools::md5sum(fuentes))

dir.create(docs, recursive = TRUE, showWarnings = FALSE)
dir.create(figs, recursive = TRUE, showWarnings = FALSE)

marca <- file.path(docs, "B09_OK.txt")

if (file.exists(marca)) {
  stop("B09 ya completado.")
}

# 2. Cargar fuentes -----------------------------------------

cat("[B09] Cargando conteos\n")

counts <- readRDS(fuentes["conteos"])

cat("[B09] Cargando metadata y protocolo\n")

meta <- readRDS(fuentes["metadata"])
ref <- readRDS(fuentes["referencia"])
protocolo <- readRDS(fuentes["protocolo"])
respaldo <- read.csv(fuentes["respaldo"])

stopifnot(
  identical(as.integer(dim(counts)), c(29733L, 133L)),
  nrow(meta) == 133L,
  nrow(respaldo) == 3600L,
  !anyDuplicated(meta$profile_id),
  !anyDuplicated(colnames(counts)),
  !anyDuplicated(rownames(counts)),
  setequal(colnames(counts), meta$profile_id),
  all(meta$Patient %in% ref$train),
  !any(meta$Patient %in% ref$test_reserved),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts))
)

meta <- meta[
  match(colnames(counts), meta$profile_id),
  ,
  drop = FALSE
]

stopifnot(
  identical(colnames(counts), meta$profile_id)
)

# 3. Perfiles elegibles -------------------------------------

cat("[B09] Seleccionando perfiles elegibles\n")

idx <- meta$n_cells >= protocolo$min_celulas

md <- meta[idx, , drop = FALSE]
x <- counts[, idx, drop = FALSE]

bibliotecas <- colSums(x)

genes_NNLS <- ref$NNLS$genes

stopifnot(
  ncol(x) == 103L,
  length(genes_NNLS) == 450L,
  !anyDuplicated(genes_NNLS),
  all(genes_NNLS %in% rownames(x)),
  all(bibliotecas > 0)
)

rm(counts)
gc()

genes_activos <- which(rowSums(x) > 0)

genes_firma <- match(genes_NNLS, rownames(x))

stopifnot(!anyNA(genes_firma))

conjuntos <- c(
  "Todos_CPM",
  "NNLS450_CPM",
  "Todos_logCPM",
  "NNLS450_logCPM"
)

cat("Perfiles elegibles:", ncol(x), "\n")
cat("Genes activos:", length(genes_activos), "\n")
cat("Genes NNLS:", length(genes_firma), "\n")

# 4. Funciones numericas ------------------------------------

obtener_perfil <- function(id, conjunto) {

  columna <- match(id, colnames(x))

  stopifnot(!is.na(columna))

  genes <- if (grepl("^NNLS450", conjunto)) {
    genes_firma
  } else {
    genes_activos
  }

  valores <- as.numeric(x[genes, columna])

  valores <- valores / bibliotecas[columna] * 1e6

  if (grepl("logCPM$", conjunto)) {
    valores <- log1p(valores)
  }

  valores
}

coseno <- function(a, b) {

  stopifnot(length(a) == length(b))

  den <- sqrt(sum(a * a)) * sqrt(sum(b * b))

  if (!is.finite(den) || den == 0) {
    return(NA_real_)
  }

  valor <- sum(a * b) / den

  max(0, min(1, valor))
}

# 5. Comparaciones pareadas ---------------------------------

pares <- protocolo$comparaciones

stopifnot(
  nrow(pares) == 36L,
  sum(pares$elegible) == 28L
)

registros <- list()
k <- 0L

for (i in seq_len(nrow(pares))) {

  p <- pares[i, ]

  A <- p$tipo_A
  B <- p$tipo_B

  cat("[B09]", p$comparison_id, A, "vs", B, "\n")
  flush.console()

  a <- md[md$celltype_major == A, , drop = FALSE]
  b <- md[md$celltype_major == B, , drop = FALSE]

  comunes <- sort(intersect(a$Patient, b$Patient))

  stopifnot(
    length(comunes) == p$n_donantes_pareados
  )

  for (donante in comunes) {

    id_A <- a$profile_id[a$Patient == donante]
    id_B <- b$profile_id[b$Patient == donante]

    stopifnot(
      length(id_A) == 1L,
      length(id_B) == 1L
    )

    for (conjunto in conjuntos) {

      u <- obtener_perfil(id_A, conjunto)
      v <- obtener_perfil(id_B, conjunto)

      k <- k + 1L

      registros[[k]] <- data.frame(
        comparison_id = p$comparison_id,
        Patient = donante,
        tipo_A = A,
        tipo_B = B,
        conjunto = conjunto,
        n_genes = length(u),
        n_donantes_pareados = length(comunes),
        elegible = p$elegible,
        similitud = coseno(u, v)
      )
    }
  }
}

detalle <- do.call(rbind, registros)

stopifnot(
  all(is.finite(detalle$similitud)),
  all(detalle$similitud >= 0),
  all(detalle$similitud <= 1),
  all(detalle$Patient %in% ref$train),
  !any(detalle$Patient %in% ref$test_reserved),
  nrow(detalle) == 4L * sum(pares$n_donantes_pareados)
)

# 6. Resumen por par celular --------------------------------

cat("[B09] Resumiendo resultados\n")

grupos <- split(
  detalle,
  interaction(
    detalle$comparison_id,
    detalle$conjunto,
    drop = TRUE
  )
)

resumen <- do.call(rbind, lapply(grupos, function(z) {

  data.frame(
    comparison_id = z$comparison_id[1],
    tipo_A = z$tipo_A[1],
    tipo_B = z$tipo_B[1],
    conjunto = z$conjunto[1],
    n_donantes = nrow(z),
    elegible = z$elegible[1],
    similitud_media = mean(z$similitud),
    similitud_mediana = median(z$similitud),
    similitud_minima = min(z$similitud),
    similitud_maxima = max(z$similitud)
  )
}))

rownames(resumen) <- NULL

completo <- resumen[resumen$conjunto == "Todos_CPM", ]
firma <- resumen[resumen$conjunto == "NNLS450_CPM", ]

j <- match(completo$comparison_id, firma$comparison_id)

stopifnot(!anyNA(j))

comparacion <- data.frame(
  comparison_id = completo$comparison_id,
  tipo_A = completo$tipo_A,
  tipo_B = completo$tipo_B,
  n_donantes = completo$n_donantes,
  elegible = completo$elegible,
  similitud_todos = completo$similitud_media,
  similitud_NNLS450 = firma$similitud_media[j]
)

comparacion$delta_similitud <-
  comparacion$similitud_NNLS450 -
  comparacion$similitud_todos

# 7. Revisar marcadores concretos ----------------------------

cd79a <- respaldo[
  respaldo$gene == "CD79A" &
    respaldo$celltype_major == "B-cells",
  c(
    "gene", "tipo_comparador",
    "n_donantes_pareados",
    "log2FC_orientado", "padj",
    "estado_DESeq2"
  )
]

contrarios <- respaldo[
  respaldo$estado_DESeq2 == "Direccion contraria",
  c(
    "gene", "celltype_major",
    "tipo_comparador",
    "n_donantes_pareados",
    "log2FC_orientado", "padj",
    "estado_DESeq2"
  )
]

stopifnot(
  nrow(cd79a) == 8L,
  nrow(contrarios) == 2L
)

# 8. Guardar tablas antes de generar figuras -----------------

guardar <- function(z, nombre) {

  write.csv(
    z,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(detalle, "01_similitud_por_donante.csv")
guardar(resumen, "02_similitud_por_par.csv")
guardar(comparacion, "03_comparacion_todos_vs_NNLS450.csv")
guardar(cd79a, "04_revision_CD79A.csv")
guardar(contrarios, "05_resultados_contrarios_DESeq2.csv")

cat("[B09] Tablas guardadas\n")
flush.console()

# 9. Heatmaps ------------------------------------------------

tipos <- sort(unique(md$celltype_major))

visual <- resumen[
  resumen$conjunto %in% c("Todos_CPM", "NNLS450_CPM"),
]

inverso <- visual

inverso$tipo_A <- visual$tipo_B
inverso$tipo_B <- visual$tipo_A

visual <- rbind(visual, inverso)

visual$valor <- ifelse(
  visual$elegible,
  visual$similitud_media,
  NA_real_
)

visual$etiqueta <- ifelse(
  visual$elegible,
  sprintf("%.2f", visual$valor),
  "NE"
)

visual$tipo_A <- factor(visual$tipo_A, levels = tipos)
visual$tipo_B <- factor(visual$tipo_B, levels = tipos)

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p1 <- ggplot(
  visual,
  aes(tipo_A, tipo_B, fill = valor)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(
      label = etiqueta,
      color = !is.na(valor) & valor > 0.65
    ),
    size = 3
  ) +
  scale_color_manual(
    values = c("TRUE" = "white", "FALSE" = "black"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#21618C",
    limits = c(0, 1),
    na.value = "#D1D5DB"
  ) +
  facet_wrap(~conjunto, nrow = 1) +
  coord_equal() +
  labs(
    title = "Similitud transcriptomica entre tipos celulares",
    subtitle = "Coseno medio dentro de donantes TRAIN",
    x = NULL, y = NULL,
    fill = "Coseno",
    caption = "NE: menos de cuatro donantes. Diagonal omitida."
  ) +
  tema +
  theme(
    axis.text.x = element_text(angle = 55, hjust = 1),
    panel.grid = element_blank()
  )

# 10. Cambio de similitud -----------------------------------

grafico <- comparacion[comparacion$elegible, ]

grafico$par <- paste(
  grafico$tipo_A,
  "vs",
  grafico$tipo_B
)

p2 <- ggplot(
  grafico,
  aes(
    reorder(par, delta_similitud),
    delta_similitud,
    fill = delta_similitud < 0
  )
) +
  geom_col() +
  geom_hline(yintercept = 0) +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#347B91", "FALSE" = "#C98D47"),
    guide = "none"
  ) +
  labs(
    title = "Cambio de similitud con la firma NNLS",
    subtitle = "NNLS450 menos todos los genes | CPM",
    x = NULL,
    y = "Diferencia de similitud coseno",
    caption = "Negativo: menor similitud con la firma."
  ) +
  tema

# 11. Variabilidad por donante -------------------------------

inmunes <- detalle[
  detalle$comparison_id %in% c("P04", "P06", "P08"),
]

inmunes$par <- paste(
  inmunes$tipo_A,
  "vs",
  inmunes$tipo_B
)

inmunes$conjunto <- factor(
  inmunes$conjunto,
  levels = conjuntos
)

p3 <- ggplot(
  inmunes,
  aes(conjunto, similitud, group = Patient)
) +
  geom_line(alpha = 0.35, color = "#64748B") +
  geom_point(size = 2, color = "#347B91") +
  facet_wrap(~par) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Similitud inmunitaria por donante",
    subtitle = "Sensibilidad a los genes y escala de expresion",
    x = NULL,
    y = "Similitud coseno",
    caption = "Cada linea representa un donante pareado."
  ) +
  tema +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# 12. Exportar figuras ---------------------------------------

graficos <- list(
  "01_heatmaps_similitud" = p1,
  "02_cambio_similitud_firma" = p2,
  "03_similitud_inmunitaria_donantes" = p3
)

for (nombre in names(graficos)) {

  cat("[B09] Exportando", nombre, "\n")
  flush.console()

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nombre, ".", ext)),
      graficos[[nombre]],
      width = ifelse(nombre == names(graficos)[1], 17, 12),
      height = ifelse(nombre == names(graficos)[2], 11, 8),
      dpi = 300,
      bg = "white"
    )
  }
}

# 13. Auditoria ---------------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(identical(hash_antes, hash_despues))

guardar(
  data.frame(
    archivo = unname(fuentes),
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "06_integridad_fuentes.csv"
)

archivos <- list.files(
  figs,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

stopifnot(
  length(archivos) == 6L,
  all(file.info(archivos)$size > 0)
)

guardar(
  data.frame(
    archivo = archivos,
    bytes = file.info(archivos)$size,
    md5 = unname(tools::md5sum(archivos))
  ),
  "07_inventario_figuras.csv"
)

controles <- data.frame(
  indicador = c(
    "Perfiles_elegibles",
    "Genes_firma",
    "Comparaciones_posibles",
    "Comparaciones_elegibles",
    "Registros_similitud",
    "Donantes_TEST_utilizados",
    "Pares_similitud_menor_con_firma",
    "Resultados_DESeq2_contrarios",
    "Fuentes_modificadas",
    "Figuras"
  ),
  valor = c(
    ncol(x),
    length(genes_NNLS),
    nrow(pares),
    sum(pares$elegible),
    nrow(detalle),
    sum(detalle$Patient %in% ref$test_reserved),
    sum(
      comparacion$elegible &
      comparacion$delta_similitud < 0
    ),
    nrow(contrarios),
    sum(hash_antes != hash_despues),
    length(archivos)
  )
)

guardar(controles, "08_controles_B09.csv")

# 14. Documentacion -----------------------------------------

writeLines(
  c(
    "# B09 - Similitud transcriptomica",
    "",
    "Perfiles pseudobulk de donantes TRAIN.",
    "Comparaciones dentro del mismo donante.",
    "Minimo 50 celulas por perfil.",
    "Minimo operativo de cuatro donantes por par.",
    "",
    "Similitud coseno en cuatro conjuntos:",
    "- Todos los genes activos en CPM.",
    "- Firma NNLS450 en CPM.",
    "- Todos los genes activos en log1p(CPM).",
    "- Firma NNLS450 en log1p(CPM).",
    "",
    "La normalizacion usa la biblioteca completa.",
    "Cada donante tiene igual peso dentro de cada par.",
    "Los pares insuficientes se conservan en las tablas.",
    "",
    "Analisis descriptivo complementario post-hoc.",
    "La similitud depende de los genes y la escala.",
    "No demuestra causalidad de errores de MuSiC.",
    "No constituye validacion predictiva independiente.",
    "No se modifica la firma NNLS ni MuSiC.",
    "No se utiliza TEST."
  ),
  file.path(docs, "09_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "10_sessionInfo.txt")
)

# 15. Resultados finales ------------------------------------

cat("\n=== B09 - SIMILITUD CELULAR ===\n\n")

print(controles, row.names = FALSE)

cat("\n--- COMPARACIONES INMUNITARIAS ---\n")

print(
  resumen[
    resumen$comparison_id %in% c("P04", "P06", "P08"),
  ],
  row.names = FALSE
)

cat("\n--- TODOS LOS GENES VS FIRMA NNLS ---\n")

print(
  comparacion[order(comparacion$delta_similitud), ],
  row.names = FALSE
)

cat("\n--- REVISION CD79A ---\n")
print(cd79a, row.names = FALSE)

cat("\n--- RESULTADOS DESeq2 CONTRARIOS ---\n")
print(contrarios, row.names = FALSE)

cat(
  "\nTiempo en segundos:",
  round(as.numeric(
    difftime(Sys.time(), inicio, units = "secs")
  ), 2),
  "\n"
)

writeLines("OK", marca)

cat("\n[B09] COMPLETADO\n")
