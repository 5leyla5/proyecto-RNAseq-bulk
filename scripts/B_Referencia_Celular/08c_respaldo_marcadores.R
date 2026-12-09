# ============================================================
# B08c - Respaldo estadistico de marcadores NNLS
# DESeq2 pseudobulk | TRAIN | Windows
# ============================================================

options(stringsAsFactors = FALSE)

library(ggplot2)

inicio <- Sys.time()

base <- "docs/B_Referencia_Celular"

diseno <- file.path(base, "08_DESeq2/01_diseno")

resultados <- file.path(base, "08_DESeq2/02_resultados")

docs <- file.path(base, "08_DESeq2/03_respaldo_marcadores")

figs <- paste0(
  "figures/B_Referencia_Celular/",
  "08_DESeq2/03_respaldo_marcadores"
)

archivo_marcadores <- file.path(
  base,
  "07_auditoria_marcadores/01_auditoria_450_marcadores.csv"
)

archivo_ref <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

archivo_protocolo <- file.path(
  diseno, "06_protocolo_B08.rds"
)

stopifnot(
  file.exists(file.path(resultados, "B08b_OK.txt")),
  file.exists(archivo_marcadores),
  file.exists(archivo_ref),
  file.exists(archivo_protocolo)
)

for (p in c(docs, figs)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

marca <- file.path(docs, "B08c_OK.txt")

if (file.exists(marca)) stop("B08c ya completado.")

# 1. Cargar firma y protocolo -------------------------------

m <- read.csv(archivo_marcadores)

ref <- readRDS(archivo_ref)

protocolo <- readRDS(archivo_protocolo)

pares <- protocolo$comparaciones

tipos <- sort(unique(m$celltype_major))

stopifnot(
  nrow(m) == 450L,
  length(unique(m$gene)) == 450L,
  length(tipos) == 9L,
  all(table(m$celltype_major) == 50L),
  setequal(m$gene, ref$NNLS$genes),
  nrow(pares) == 36L,
  sum(pares$elegible) == 28L,
  !protocolo$utilizar_TEST
)

# 2. Inventario de fuentes ----------------------------------

archivos_DE <- file.path(
  resultados,
  pares$comparison_id[pares$elegible],
  "01_resultados_DESeq2.csv"
)

archivos_filtro <- file.path(
  resultados,
  pares$comparison_id[pares$elegible],
  "03_genes_prefiltro.csv"
)

fuentes <- c(
  archivo_marcadores,
  archivo_ref,
  archivo_protocolo,
  archivos_DE,
  archivos_filtro
)

stopifnot(all(file.exists(fuentes)))

hash_antes <- unname(tools::md5sum(fuentes))

# 3. Contrastar cada marcador con los otros tipos -----------

registros <- vector("list", nrow(pares))

for (i in seq_len(nrow(pares))) {

  p <- pares[i, ]

  A <- p$tipo_A

  B <- p$tipo_B

  id <- p$comparison_id

  x <- m[
    m$celltype_major %in% c(A, B),
    ,
    drop = FALSE
  ]

  stopifnot(nrow(x) == 100L)

  x$comparison_id <- id

  x$tipo_comparador <- ifelse(
    x$celltype_major == A,
    B, A
  )

  x$n_donantes_pareados <- p$n_donantes_pareados

  x$comparacion_elegible <- p$elegible

  x$log2FC_orientado <- NA_real_
  x$lfcSE <- NA_real_
  x$pvalue <- NA_real_
  x$padj <- NA_real_
  x$baseMean <- NA_real_
  x$supera_prefiltro <- NA
  x$convergencia <- NA

  x$estado_DESeq2 <- "No evaluable"

  if (p$elegible) {

    z <- read.csv(
      file.path(
        resultados, id,
        "01_resultados_DESeq2.csv"
      )
    )

    filtro <- read.csv(
      file.path(
        resultados, id,
        "03_genes_prefiltro.csv"
      )
    )

    stopifnot(
      !anyDuplicated(z$gene),
      !anyDuplicated(filtro$gene),
      all(z$tipo_A == A),
      all(z$tipo_B == B),
      all(z$n_donantes == p$n_donantes_pareados),
      all(x$gene %in% filtro$gene)
    )

    idx <- match(x$gene, z$gene)

    idx_filtro <- match(
      x$gene, filtro$gene
    )

    direccion <- ifelse(
      x$celltype_major == A,
      1, -1
    )

    x$log2FC_orientado <-
      z$log2FoldChange[idx] * direccion

    x$lfcSE <- z$lfcSE[idx]
    x$pvalue <- z$pvalue[idx]
    x$padj <- z$padj[idx]
    x$baseMean <- z$baseMean[idx]
    x$convergencia <- z$convergencia[idx]

    x$supera_prefiltro <-
      filtro$supera_prefiltro[idx_filtro]

    stopifnot(
      all(
        !is.na(idx) ==
          x$supera_prefiltro
      )
    )

    for (j in seq_len(nrow(x))) {

      lfc <- x$log2FC_orientado[j]
      q <- x$padj[j]

      x$estado_DESeq2[j] <- if (

        !isTRUE(x$supera_prefiltro[j])

      ) {

        "No supera prefiltro"

      } else if (

        !isTRUE(x$convergencia[j])

      ) {

        "No convergente"

      } else if (

        is.na(q) || !is.finite(lfc)

      ) {

        "Sin p ajustado"

      } else if (

        q >= protocolo$FDR

      ) {

        "No significativo"

      } else if (

        lfc >= protocolo$log2FC_minimo

      ) {

        "Respaldo"

      } else if (lfc > 0) {

        "Respaldo parcial"

      } else if (lfc < 0) {

        "Direccion contraria"

      } else {

        "No significativo"
      }
    }
  }

  registros[[i]] <- x
}

detalle <- do.call(rbind, registros)

rownames(detalle) <- NULL

stopifnot(
  nrow(detalle) == 3600L,
  !anyDuplicated(
    detalle[, c("gene", "tipo_comparador")]
  ),
  all(table(detalle$gene) == 8L),
  sum(detalle$comparacion_elegible) == 2800L,
  sum(!detalle$comparacion_elegible) == 800L
)

# 4. Resumen individual por marcador ------------------------

resumen <- do.call(
  rbind,
  lapply(split(detalle, detalle$gene), function(x) {

    estado <- x$estado_DESeq2

    n_eval <- sum(
      x$comparacion_elegible
    )

    n_respaldo <- sum(
      estado == "Respaldo"
    )

    data.frame(
      gene = x$gene[1],
      celltype_major = x$celltype_major[1],
      rank = x$rank[1],
      SecondFC = x$SecondFC[1],
      expresion_CPM = x$expresion_CPM[1],
      deteccion = x$deteccion[1],
      n_comparaciones = nrow(x),
      n_elegibles = n_eval,
      n_no_elegibles = sum(!x$comparacion_elegible),
      n_respaldo = n_respaldo,
      n_parcial = sum(estado == "Respaldo parcial"),
      n_contrarias = sum(estado == "Direccion contraria"),
      n_no_significativas = sum(estado == "No significativo"),
      n_sin_padj = sum(estado == "Sin p ajustado"),
      n_prefiltro = sum(estado == "No supera prefiltro"),
      n_no_convergentes = sum(estado == "No convergente"),
      porcentaje_respaldo = if (
        n_eval > 0
      ) 100 * n_respaldo / n_eval else NA_real_,
      respaldo_todas_elegibles = if (
        n_eval > 0
      ) n_respaldo == n_eval else NA,
      respaldo_al_menos_una = if (
        n_eval > 0
      ) n_respaldo > 0 else NA
    )
  })
)

rownames(resumen) <- NULL

resumen <- resumen[
  order(resumen$celltype_major, resumen$rank),
]

stopifnot(
  nrow(resumen) == 450L,
  all(
    with(resumen,
      n_respaldo + n_parcial +
      n_contrarias + n_no_significativas +
      n_sin_padj + n_prefiltro +
      n_no_convergentes == n_elegibles
    )
  )
)

# 5. Resumen por tipo celular -------------------------------

por_tipo <- do.call(
  rbind,
  lapply(
    split(resumen, resumen$celltype_major),
    function(x) {

      data.frame(
        celltype_major = x$celltype_major[1],
        marcadores = nrow(x),
        comparaciones_por_marcador =
          unique(x$n_elegibles),
        marcadores_evaluables = sum(x$n_elegibles > 0),
        marcadores_respaldo_alguno = sum(
          x$respaldo_al_menos_una, na.rm = TRUE
        ),
        marcadores_respaldo_todos = sum(
          x$respaldo_todas_elegibles, na.rm = TRUE
        ),
        marcadores_con_contradiccion = sum(
          x$n_contrarias > 0
        ),
        contrastes_respaldo = sum(x$n_respaldo),
        contrastes_elegibles = sum(x$n_elegibles),
        porcentaje_respaldo = if (
          sum(x$n_elegibles) > 0
        ) 100 * sum(x$n_respaldo) /
          sum(x$n_elegibles) else NA_real_
      )
    }
  )
)

rownames(por_tipo) <- NULL

# 6. Respaldo por tipo y comparador -------------------------

por_par <- do.call(
  rbind,
  lapply(
    split(
      detalle,
      interaction(
        detalle$celltype_major,
        detalle$tipo_comparador,
        drop = TRUE
      )
    ),
    function(x) {

      data.frame(
        celltype_major = x$celltype_major[1],
        tipo_comparador = x$tipo_comparador[1],
        n_donantes = x$n_donantes_pareados[1],
        elegible = x$comparacion_elegible[1],
        marcadores = nrow(x),
        respaldo = sum(
          x$estado_DESeq2 == "Respaldo"
        ),
        porcentaje = if (
          x$comparacion_elegible[1]
        ) 100 * mean(
          x$estado_DESeq2 == "Respaldo"
        ) else NA_real_
      )
    }
  )
)

stopifnot(
  nrow(por_par) == 72L,
  all(por_par$marcadores == 50L)
)

# 7. Guardar tablas -----------------------------------------

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE,
    na = "NA"
  )
}

guardar(
  detalle,
  "01_detalle_marcador_comparador.csv"
)

guardar(
  resumen,
  "02_resumen_450_marcadores.csv"
)

guardar(
  por_tipo,
  "03_respaldo_por_tipo.csv"
)

guardar(
  por_par,
  "04_respaldo_tipo_comparador.csv"
)

guardar(
  detalle[
    detalle$celltype_major %in%
      c("B-cells", "Plasmablasts", "Myeloid") &
    detalle$tipo_comparador %in%
      c("B-cells", "Plasmablasts", "Myeloid"),
  ],
  "05_respaldo_poblaciones_inmunitarias.csv"
)

guardar(
  detalle[
    detalle$estado_DESeq2 == "Direccion contraria",
  ],
  "06_resultados_contrarios.csv"
)

# 8. Figuras ------------------------------------------------

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

p1 <- ggplot(
  por_par,
  aes(tipo_comparador, celltype_major, fill = porcentaje)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = ifelse(
      elegible,
      sprintf("%.0f%%", porcentaje),
      "NE"
    )),
    size = 3.6
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#347B91",
    limits = c(0, 100),
    na.value = "#D1D5DB"
  ) +
  labs(
    title = "Respaldo estadistico de marcadores NNLS",
    subtitle = "DESeq2 pareado por donante TRAIN",
    x = "Tipo comparador",
    y = "Tipo objetivo",
    fill = "% respaldo",
    caption = "NE: no evaluable por falta de donantes pareados."
  ) +
  tema +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p2 <- ggplot(
  resumen[resumen$n_elegibles > 0, ],
  aes(celltype_major, porcentaje_respaldo)
) +
  geom_boxplot(
    fill = "#BDD9E2",
    outlier.shape = NA,
    width = 0.55
  ) +
  geom_jitter(
    position = position_jitter(
      width = 0.12,
      height = 0,
      seed = 20261209
    ),
    alpha = 0.6,
    size = 1.6
  ) +
  scale_y_continuous(
    breaks = seq(0, 120, 20),
    expand = expansion(mult = 0)
  ) +
  coord_flip(ylim = c(0, 120)) +
  labs(
    title = "Respaldo de los marcadores individuales",
    subtitle = "Porcentaje de contrastes elegibles",
    x = NULL,
    y = "Respaldo (%)",
    caption = "Epiteliales normales: sin contrastes elegibles."
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    plot.subtitle = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.title = element_text(size = 13),
    plot.caption = element_text(size = 10),
    panel.grid.minor = element_blank(),
    plot.margin = margin(12, 20, 12, 12)
  )

inmunes <- detalle[
  detalle$celltype_major == "B-cells" &
    detalle$tipo_comparador %in%
      c("Plasmablasts", "Myeloid") &
    detalle$rank <= 20,
]

inmunes$gene <- factor(
  inmunes$gene,
  levels = rev(unique(
    inmunes$gene[order(inmunes$rank)]
  ))
)

p3 <- ggplot(
  inmunes,
  aes(tipo_comparador, gene, fill = estado_DESeq2)
) +
  geom_tile(color = "white") +
  scale_fill_manual(
    values = c(
      "Respaldo" = "#438C78",
      "Respaldo parcial" = "#A5CCB7",
      "Direccion contraria" = "#B2182B",
      "No significativo" = "#D1D5DB",
      "Sin p ajustado" = "#D69A32",
      "No supera prefiltro" = "#9CA3AF",
      "No convergente" = "#555555",
      "No evaluable" = "#E5E7EB"
    )
  ) +
  labs(
    title = "Top 20 marcadores de B-cells",
    subtitle = "Comparacion frente a Myeloid y Plasmablasts",
    x = NULL,
    y = "Marcador NNLS",
    fill = "Evidencia"
  ) +
  tema

graficos <- list(
  "01_heatmap_respaldo" = p1,
  "02_respaldo_por_marcador" = p2,
  "03_marcadores_Bcells" = p3
)

for (nombre in names(graficos)) {

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nombre, ".", ext)),
      graficos[[nombre]],
      width = 12,
      height = if (nombre == "02_respaldo_por_marcador") 7 else 9,
      dpi = 300,
      bg = "white"
    )
  }
}

# 9. Integridad ---------------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(identical(hash_antes, hash_despues))

guardar(
  data.frame(
    archivo = fuentes,
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "07_integridad_fuentes.csv"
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
  "08_inventario_figuras.csv"
)

# 10. Controles ---------------------------------------------

controles <- data.frame(
  indicador = c(
    "Marcadores_auditados",
    "Registros_marcador_comparador",
    "Registros_elegibles",
    "Registros_no_elegibles",
    "Marcadores_evaluables",
    "Marcadores_respaldo_alguno",
    "Marcadores_respaldo_todos_elegibles",
    "Marcadores_con_direccion_contraria",
    "Marcadores_sin_contrastes_elegibles",
    "Referencias_modificadas",
    "Figuras"
  ),
  valor = c(
    nrow(resumen),
    nrow(detalle),
    sum(detalle$comparacion_elegible),
    sum(!detalle$comparacion_elegible),
    sum(resumen$n_elegibles > 0),
    sum(resumen$respaldo_al_menos_una, na.rm = TRUE),
    sum(resumen$respaldo_todas_elegibles, na.rm = TRUE),
    sum(resumen$n_contrarias > 0),
    sum(resumen$n_elegibles == 0),
    sum(hash_antes != hash_despues),
    length(archivos)
  )
)

guardar(controles, "09_controles_B08c.csv")

# 11. Metodologia -------------------------------------------

writeLines(
  c(
    "# B08c - Respaldo estadistico de marcadores",
    "",
    "Se reutilizan los resultados DESeq2 de B08b.",
    "Se auditan los 450 marcadores NNLS congelados.",
    "El log2FC se orienta hacia el tipo objetivo.",
    "",
    "Respaldo: padj <0.05 y log2FC orientado >=1.",
    "Respaldo parcial: padj <0.05 y 0 < log2FC <1.",
    "Direccion contraria: padj <0.05 y log2FC negativo.",
    "",
    "Se distinguen resultados no significativos,",
    "genes filtrados y comparaciones no elegibles.",
    "Los porcentajes usan los contrastes elegibles.",
    "Las comparaciones sin donantes no se cuentan",
    "como ausencia de respaldo estadistico.",
    "",
    "No se aplica un FDR global entre contrastes.",
    "El analisis se realiza en los mismos datos TRAIN",
    "usados para seleccionar la firma.",
    "No constituye validacion estadistica independiente.",
    "No se demuestra especificidad universal.",
    "",
    "No se cambian los marcadores congelados.",
    "No se modifica NNLS, MuSiC ni TEST.",
    "El analisis es complementario y post-hoc."
  ),
  file.path(docs, "10_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(docs, "11_sessionInfo.txt")
)

# 12. Resultados en consola ---------------------------------

cat("\n=== B08c - RESPALDO ESTADISTICO ===\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESUMEN POR TIPO ---\n")

print(por_tipo, row.names = FALSE)

cat("\n--- ESTADOS DE TODOS LOS CONTRASTES ---\n")

print(table(detalle$estado_DESeq2))

cat("\n--- MARCADORES B-CELLS: TOP 10 ---\n")

print(
  head(
    resumen[
      resumen$celltype_major == "B-cells",
      c(
        "gene", "rank", "n_elegibles",
        "n_respaldo", "n_parcial",
        "n_contrarias", "porcentaje_respaldo"
      )
    ],
    10
  ),
  row.names = FALSE
)

cat("\n--- B-CELLS FRENTE A MYELOID Y PLASMABLASTS ---\n")

print(
  por_par[
    por_par$celltype_major == "B-cells" &
      por_par$tipo_comparador %in%
      c("Myeloid", "Plasmablasts"),
  ],
  row.names = FALSE
)

cat(
  "\nTiempo en segundos:",
  round(as.numeric(
    difftime(Sys.time(), inicio, units = "secs")
  ), 2),
  "\n"
)

writeLines("OK", marca)

cat("\n[B08c] COMPLETADO\n")
