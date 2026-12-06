# ============================================================
# B08b - Expresion diferencial pseudobulk pareada
# DESeq2 | TRAIN | Windows
# ============================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

set.seed(42)

inicio <- Sys.time()

base <- "data/processed/GSE176078/B"

previo <- "docs/B_Referencia_Celular/08_DESeq2/01_diseno"

docs <- "docs/B_Referencia_Celular/08_DESeq2/02_resultados"

figs <- "figures/B_Referencia_Celular/08_DESeq2/02_resultados"

procesados <- file.path(base, "08_DESeq2")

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
    previo, "06_protocolo_B08.rds"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  file.exists(file.path(previo, "B08a_OK.txt"))
)

hash_antes <- unname(tools::md5sum(fuentes))

for (p in c(docs, figs, procesados)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

marca <- file.path(docs, "B08b_OK.txt")

if (file.exists(marca)) stop("B08b ya completado.")

# 1. Cargar datos y protocolo --------------------------------

counts <- readRDS(fuentes["conteos"])

meta <- readRDS(fuentes["metadata"])

ref <- readRDS(fuentes["referencia"])

protocolo <- readRDS(fuentes["protocolo"])

comparaciones <- protocolo$comparaciones

comparaciones <- comparaciones[
  comparaciones$elegible,
  ,
  drop = FALSE
]

muestras <- protocolo$muestras

stopifnot(
  nrow(comparaciones) == 28L,
  identical(
    as.integer(dim(counts)),
    c(29733L, 133L)
  ),
  all(muestras$Patient %in% ref$train),
  !any(muestras$Patient %in% ref$test_reserved),
  all(muestras$n_cells >= protocolo$min_celulas),
  all(counts >= 0),
  all(counts == floor(counts))
)

# 2. Funciones auxiliares ------------------------------------

guardar <- function(x, archivo) {

  write.csv(
    x,
    archivo,
    row.names = FALSE,
    na = "NA"
  )
}

tema <- theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# 3. Ejecutar una comparacion --------------------------------

ejecutar_comparacion <- function(fila) {

  id <- fila$comparison_id

  A <- as.character(fila$tipo_A)

  B <- as.character(fila$tipo_B)

  cat("\n========================================\n")
  cat(id, ":", A, "vs", B, "\n")
  cat("Donantes:", fila$n_donantes_pareados, "\n")

  md <- muestras[
    muestras$comparison_id == id,
    ,
    drop = FALSE
  ]

  rownames(md) <- md$profile_id

  x <- counts[
    ,
    md$profile_id,
    drop = FALSE
  ]

  stopifnot(
    identical(colnames(x), rownames(md)),
    ncol(x) == 2L * fila$n_donantes_pareados,
    !any(md$Patient %in% ref$test_reserved)
  )

  # A y B son etiquetas tecnicas del contraste.
  # Log2FC positivo significa mayor expresion en A.

  md$Patient <- factor(md$Patient)

  md$tipo <- factor(
    ifelse(md$celltype_major == A, "A", "B"),
    levels = c("B", "A")
  )

  stopifnot(
    all(table(md$Patient, md$tipo) == 1L)
  )

  design <- model.matrix(
    ~ Patient + tipo,
    data = md
  )

  stopifnot(
    qr(design)$rank == ncol(design),
    nrow(design) > ncol(design)
  )

  # 4. Filtrado de genes -------------------------------------

  conservar <- rowSums(
    x >= protocolo$min_conteos
  ) >= protocolo$min_perfiles_expresion

  stopifnot(sum(conservar) > 0)

  xf <- x[conservar, , drop = FALSE]

  storage.mode(xf) <- "integer"

  cat("Genes originales:", nrow(x), "\n")
  cat("Genes tras filtrado:", nrow(xf), "\n")

  # 5. Modelo DESeq2 -----------------------------------------

  dds <- DESeqDataSetFromMatrix(
    countData = xf,
    colData = md,
    design = ~ Patient + tipo
  )

  dds <- DESeq(
    dds,
    test = "Wald",
    sfType = protocolo$size_factor_type,
    fitType = "parametric",
    minReplicatesForReplace = Inf,
    parallel = FALSE,
    quiet = TRUE
  )

  stopifnot(
    all(is.finite(sizeFactors(dds))),
    all(sizeFactors(dds) > 0)
  )

  res <- results(
    dds,
    contrast = c("tipo", "A", "B"),
    alpha = protocolo$FDR,
    pAdjustMethod = protocolo$ajuste,
    independentFiltering = TRUE
  )

  z <- as.data.frame(res)

  z$gene <- rownames(z)

  z$comparison_id <- id

  z$tipo_A <- A

  z$tipo_B <- B

  z$n_donantes <- fila$n_donantes_pareados

  z$convergencia <- mcols(dds)$betaConv

  # 6. Clasificacion de resultados ---------------------------

  z$estado <- "No significativo"

  z$estado[
    is.na(z$padj)
  ] <- "Sin p ajustado"

  evaluable <- (
    !is.na(z$padj) &
    is.finite(z$log2FoldChange) &
    z$convergencia %in% TRUE
  )

  mayor_A <- (
    evaluable &
    z$padj < protocolo$FDR &
    z$log2FoldChange >= protocolo$log2FC_minimo
  )

  mayor_B <- (
    evaluable &
    z$padj < protocolo$FDR &
    z$log2FoldChange <= -protocolo$log2FC_minimo
  )

  z$estado[mayor_A] <- "Mayor en A"

  z$estado[mayor_B] <- "Mayor en B"

  z$estado[
    !z$convergencia %in% TRUE
  ] <- "No convergente"

  z <- z[
    order(z$padj, na.last = TRUE),
    ,
    drop = FALSE
  ]

  # 7. Guardar resultados de todos los genes ------------------

  subdir <- file.path(docs, id)

  dir.create(
    subdir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  guardar(
    z,
    file.path(subdir, "01_resultados_DESeq2.csv")
  )

  guardar(
    z[z$estado %in% c("Mayor en A", "Mayor en B"), ],
    file.path(subdir, "02_genes_destacados.csv")
  )

  guardar(
    data.frame(
      gene = rownames(x),
      supera_prefiltro = conservar
    ),
    file.path(subdir, "03_genes_prefiltro.csv")
  )

  guardar(
    data.frame(
      profile_id = colnames(dds),
      Patient = as.character(md$Patient),
      celltype_major = md$celltype_major,
      n_cells = md$n_cells,
      total_UMI = colSums(x),
      size_factor = sizeFactors(dds)
    ),
    file.path(subdir, "04_normalizacion.csv")
  )

  saveRDS(
    dds,
    file.path(
      procesados,
      paste0(id, "_dds.rds")
    )
  )

  # 8. Volcano bilateral -------------------------------------

  visual <- z[
    is.finite(z$log2FoldChange) &
    !is.na(z$padj),
    ,
    drop = FALSE
  ]

  visual$neglog10 <- -log10(
    pmax(visual$padj, .Machine$double.xmin)
  )

  visual$neglog10_visual <- pmin(
    visual$neglog10,
    80
  )

  p <- ggplot(
    visual,
    aes(
      log2FoldChange,
      neglog10_visual,
      color = estado
    )
  ) +

    geom_point(size = 0.8, alpha = 0.55) +

    geom_hline(
      yintercept = -log10(protocolo$FDR),
      linetype = "dashed"
    ) +

    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed"
    ) +

    scale_color_manual(
      values = c(
        "Mayor en A" = "#B2182B",
        "Mayor en B" = "#2166AC",
        "No significativo" = "#B0B7BF",
        "No convergente" = "#555555",
        "Sin p ajustado" = "#D0D0D0"
      )
    ) +

    labs(
      title = paste(A, "vs", B),
      subtitle = paste(
        id,
        "| DESeq2 pareado |",
        fila$n_donantes_pareados,
        "donantes TRAIN"
      ),
      x = paste0(
        "Log2FC: ", A, " / ", B
      ),
      y = "-log10(p ajustado)",
      color = NULL,
      caption = paste(
        "FDR por contraste.",
        "Eje Y limitado visualmente a 80.",
        "Analisis complementario."
      )
    ) +

    tema

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(
        figs,
        paste0(id, "_volcano.", ext)
      ),
      plot = p,
      width = 9,
      height = 7,
      dpi = 300,
      bg = "white"
    )
  }

  # 9. Resumen de la comparacion -----------------------------

  resumen <- data.frame(
    comparison_id = id,
    tipo_A = A,
    tipo_B = B,
    n_donantes = fila$n_donantes_pareados,
    genes_originales = nrow(x),
    genes_prefiltrados = nrow(xf),
    genes_con_padj = sum(!is.na(z$padj)),
    genes_sin_padj = sum(is.na(z$padj)),
    genes_FDR_lt005 = sum(
      z$padj < protocolo$FDR,
      na.rm = TRUE
    ),
    genes_mayor_A = sum(mayor_A),
    genes_mayor_B = sum(mayor_B),
    genes_no_convergentes = sum(
      !z$convergencia %in% TRUE
    ),
    fit_type_real = attr(
      dispersionFunction(dds),
      "fitType"
    ),
    estado = "OK"
  )

  guardar(
    resumen,
    file.path(subdir, "05_resumen.csv")
  )

  print(resumen, row.names = FALSE)

  rm(dds, x, xf, z, visual)
  gc()

  resumen
}

# 10. Ejecutar los 28 contrastes -----------------------------

resultados <- list()

errores <- list()

for (i in seq_len(nrow(comparaciones))) {

  fila <- comparaciones[i, , drop = FALSE]

  id <- fila$comparison_id

  resultado <- tryCatch(

    ejecutar_comparacion(fila),

    error = function(e) {

      mensaje <- conditionMessage(e)

      cat("\nERROR EN", id, ":", mensaje, "\n")

      errores[[id]] <<- data.frame(
        comparison_id = id,
        mensaje = mensaje
      )

      NULL
    }
  )

  if (!is.null(resultado)) {
    resultados[[id]] <- resultado
  }

  if (length(resultados) > 0) {

    guardar(
      do.call(rbind, resultados),
      file.path(docs, "01_resumen_comparaciones.csv")
    )
  }

  if (length(errores) > 0) {

    guardar(
      do.call(rbind, errores),
      file.path(docs, "02_errores.csv")
    )
  }
}

stopifnot(length(resultados) > 0)

resumen <- do.call(rbind, resultados)

rownames(resumen) <- NULL

# 11. Figura global -----------------------------------------

resumen$comparacion <- paste(
  resumen$comparison_id,
  resumen$tipo_A,
  "vs",
  resumen$tipo_B
)

largo <- rbind(

  data.frame(
    comparacion = resumen$comparacion,
    direccion = "Mayor en A",
    genes = resumen$genes_mayor_A
  ),

  data.frame(
    comparacion = resumen$comparacion,
    direccion = "Mayor en B",
    genes = -resumen$genes_mayor_B
  )
)

largo$comparacion <- factor(
  largo$comparacion,
  levels = rev(resumen$comparacion)
)

p_global <- ggplot(
  largo,
  aes(comparacion, genes, fill = direccion)
) +

  geom_col() +

  coord_flip() +

  geom_hline(yintercept = 0) +

  scale_fill_manual(
    values = c(
      "Mayor en A" = "#B2182B",
      "Mayor en B" = "#2166AC"
    )
  ) +

  scale_y_continuous(
    labels = function(x) abs(x)
  ) +

  labs(
    title = "Expresion diferencial pseudobulk",
    subtitle = "DESeq2 pareado por donante TRAIN",
    x = NULL,
    y = "Genes destacados por direccion",
    fill = NULL,
    caption = "FDR <0.05 y |log2FC| >=1."
  ) +

  tema

for (ext in c("png", "pdf")) {

  ggsave(
    file.path(
      figs,
      paste0("00_resumen_DESeq2.", ext)
    ),
    p_global,
    width = 13,
    height = 12,
    dpi = 300,
    bg = "white"
  )
}

# 12. Integridad --------------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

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
  file.path(docs, "03_integridad_fuentes.csv")
)

archivos <- list.files(
  figs,
  pattern = "\\.(png|pdf)$",
  full.names = TRUE
)

guardar(
  data.frame(
    archivo = archivos,
    bytes = file.info(archivos)$size,
    md5 = unname(tools::md5sum(archivos))
  ),
  file.path(docs, "04_inventario_figuras.csv")
)

# 13. Metodologia -------------------------------------------

writeLines(
  c(
    "# B08b - Expresion diferencial pseudobulk",
    "",
    "Se utilizan exclusivamente donantes TRAIN.",
    "Se ejecutan los contrastes elegibles de B08a.",
    "Conteos UMI crudos agregados por donante y tipo.",
    "Minimo 50 celulas por perfil.",
    "Minimo cuatro donantes pareados.",
    "",
    "Prefiltro: >=10 conteos en >=3 perfiles.",
    "Normalizacion mediante poscounts.",
    "Modelo binomial negativo: ~ Patient + tipo.",
    "Prueba de Wald y ajuste BH por contraste.",
    "Filtrado independiente de DESeq2 habilitado.",
    "No se realiza reemplazo automatico de outliers.",
    "",
    "Genes destacados: FDR <0.05 y |log2FC| >=1.",
    "El umbral de FC se aplica despues del contraste.",
    "No es una prueba formal de efecto minimo.",
    "",
    "No existe ajuste global conjunto de los 28 contrastes.",
    "La normalizacion entre tipos celulares puede",
    "verse afectada por diferencias transcriptomicas amplias.",
    "No se estima abundancia absoluta de RNA.",
    "Los pares de donantes varian entre comparaciones.",
    "",
    "Analisis complementario post-hoc en TRAIN.",
    "No constituye validacion predictiva independiente.",
    "No se modifican las referencias congeladas.",
    "No se modifica ninguna prediccion TEST."
  ),
  file.path(docs, "05_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "06_sessionInfo.txt")
)

controles <- data.frame(
  indicador = c(
    "Comparaciones_planificadas",
    "Comparaciones_completadas",
    "Comparaciones_con_error",
    "Donantes_TEST_utilizados",
    "Genes_con_modelo_no_convergente",
    "Fuentes_modificadas",
    "Referencias_reajustadas",
    "Figuras_PNG",
    "Figuras_PDF"
  ),
  valor = c(
    nrow(comparaciones),
    nrow(resumen),
    length(errores),
    0L,
    sum(resumen$genes_no_convergentes),
    sum(hash_antes != hash_despues),
    0L,
    sum(tools::file_ext(archivos) == "png"),
    sum(tools::file_ext(archivos) == "pdf")
  )
)

guardar(
  controles,
  file.path(docs, "07_controles_B08b.csv")
)

cat("\n====================================\n")
cat("B08b - RESULTADOS FINALES\n")
cat("====================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESUMEN POR COMPARACION ---\n")

print(
  resumen[, c(
    "comparison_id",
    "tipo_A",
    "tipo_B",
    "n_donantes",
    "genes_mayor_A",
    "genes_mayor_B",
    "genes_no_convergentes"
  )],
  row.names = FALSE
)

cat(
  "\nTiempo en minutos:",
  round(
    as.numeric(
      difftime(Sys.time(), inicio, units = "mins")
    ),
    2
  ),
  "\n"
)

if (length(errores) > 0) {

  stop(
    "Existen comparaciones fallidas.",
    " Los resultados exitosos fueron conservados."
  )
}

stopifnot(nrow(resumen) == 28L)

writeLines("OK", marca)

cat("\n[B08b] COMPLETADO\n")
