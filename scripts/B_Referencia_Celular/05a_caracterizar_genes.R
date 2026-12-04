# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B/05a - Caracterizacion de genes informativos
# GSE176078 - Exclusivamente TRAIN
# ============================================================

inicio <- Sys.time()

options(stringsAsFactors = FALSE)

library(ggplot2)

cat("\n[B05a] Iniciando caracterizacion genica\n")

# 1. Rutas --------------------------------------------------

entrada <- "data/processed/GSE176078/B/04_perfiles"

docs_b04 <- paste0(
  "docs/B_Referencia_Celular/",
  "04_perfiles_donante_tipo"
)

particion <- "docs/B_Referencia_Celular/02_particion"

docs <- paste0(
  "docs/B_Referencia_Celular/",
  "05a_caracterizacion_genes"
)

procesados <- "data/processed/GSE176078/B/05a_genes"

figuras <- paste0(
  "figures/B_Referencia_Celular/",
  "05a_caracterizacion_genes"
)

stopifnot(
  file.exists(file.path(docs_b04, "B04_OK.txt")),
  file.exists(file.path(particion, "B02_OK.txt")),
  file.exists(
    file.path(entrada, "01_conteos_agregados.rds")
  ),
  file.exists(
    file.path(entrada, "02_expresion_relativa.rds")
  ),
  file.exists(
    file.path(entrada, "04_metadata_perfiles.rds")
  )
)

if (any(dir.exists(c(docs, procesados, figuras)))) {
  stop("Ya existe una salida B05a. Revisar antes de repetir.")
}

# 2. Recuperar perfiles TRAIN ------------------------------

conteos <- readRDS(
  file.path(entrada, "01_conteos_agregados.rds")
)

theta <- readRDS(
  file.path(entrada, "02_expresion_relativa.rds")
)

perfiles <- readRDS(
  file.path(entrada, "04_metadata_perfiles.rds")
)

train <- readLines(
  file.path(particion, "07_donantes_train.txt")
)

test <- readLines(
  file.path(particion, "08_donantes_test.txt")
)

stopifnot(
  identical(
    as.integer(dim(conteos)),
    c(29733L, 133L)
  ),
  identical(dimnames(conteos), dimnames(theta)),
  identical(colnames(theta), perfiles$profile_id),
  nrow(perfiles) == 133L,
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L,
  setequal(unique(perfiles$Patient), train),
  !any(perfiles$Patient %in% test),
  sum(perfiles$n_cells) == 56093L,
  sum(conteos) == 412051903,
  !anyDuplicated(rownames(theta)),
  all(is.finite(theta)),
  all(theta >= 0),
  max(abs(colSums(theta) - 1)) < 1e-10,
  all(colSums(conteos) == perfiles$total_UMI)
)

genes <- rownames(theta)

tipos <- sort(unique(perfiles$celltype_major))

stopifnot(length(tipos) == 9L)

cat("\nEntrada TRAIN validada\n")

# 3. Auditoria de perfiles extremos ------------------------

auditoria <- do.call(
  rbind,
  lapply(
    tipos,
    function(k) {

      g <- perfiles[
        perfiles$celltype_major == k,
        ,
        drop = FALSE
      ]

      valores <- log10(g$mean_UMI_per_cell)

      q <- quantile(
        valores,
        probs = c(0.25, 0.75),
        names = FALSE
      )

      rango <- q[2] - q[1]

      inferior <- q[1] - 1.5 * rango

      superior <- q[2] + 1.5 * rango

      g$alerta_IQR_log <- (
        valores < inferior |
        valores > superior
      )

      g$alerta_menos_50 <- g$n_cells < 50

      g$limite_inferior_UMI <- 10^inferior

      g$limite_superior_UMI <- 10^superior

      g
    }
  )
)

stopifnot(nrow(auditoria) == 133L)

# 4. Funcion de caracterizacion reutilizable ----------------
# Debe volver a ejecutarse dentro de cada fold LODO.
# No reutilizar estadisticas globales para ajustar un fold.

caracterizar <- function(
  theta,
  perfiles,
  umbral,
  tipos
) {

  stopifnot(
    identical(
      colnames(theta),
      perfiles$profile_id
    )
  )

  seleccion <- perfiles$n_cells >= umbral

  p <- perfiles[
    seleccion,
    ,
    drop = FALSE
  ]

  m <- theta[
    ,
    seleccion,
    drop = FALSE
  ]

  genes <- rownames(m)

  media <- mediana <- desv <- deteccion <- matrix(
    NA_real_,
    nrow = nrow(m),
    ncol = length(tipos),
    dimnames = list(genes, tipos)
  )

  n_donantes <- setNames(
    integer(length(tipos)),
    tipos
  )

  for (k in tipos) {

    idx <- which(p$celltype_major == k)

    n_donantes[k] <- length(idx)

    if (length(idx) < 2L) {
      stop("Cobertura insuficiente para: ", k)
    }

    x <- m[, idx, drop = FALSE]

    media[, k] <- rowMeans(x)

    mediana[, k] <- apply(x, 1, median)

    desv[, k] <- apply(x, 1, sd)

    deteccion[, k] <- rowMeans(x > 0)
  }

  tablas <- lapply(
    tipos,
    function(k) {

      otros <- media[
        ,
        setdiff(tipos, k),
        drop = FALSE
      ]

      segundo <- apply(
        otros,
        1,
        max
      )

      rival <- colnames(otros)[
        max.col(otros, ties.method = "first")
      ]

      especificidad <- rep(
        NA_real_,
        length(genes)
      )

      positivos <- segundo > 0

      especificidad[positivos] <-
        media[positivos, k] /
        segundo[positivos]

      exclusivos <- (
        media[, k] > 0 &
        segundo == 0
      )

      especificidad[exclusivos] <- Inf

      cv <- rep(NA_real_, length(genes))

      detectados <- media[, k] > 0

      cv[detectados] <-
        desv[detectados, k] /
        media[detectados, k]

      data.frame(
        gene = genes,
        celltype_major = k,
        umbral = umbral,

        n_donantes = unname(
          n_donantes[k]
        ),

        mean_relative = media[, k],
        median_relative = mediana[, k],

        mean_CPM = media[, k] * 1e6,

        sd_relative = desv[, k],

        CV = cv,

        donor_detection = deteccion[, k],

        strongest_other_type = rival,

        max_other_relative = segundo,

        difference_relative =
          media[, k] - segundo,

        difference_CPM =
          (media[, k] - segundo) * 1e6,

        SecondFC = especificidad,

        exclusive_observed = exclusivos,

        positive_specificity =
          media[, k] > segundo,

        stringsAsFactors = FALSE
      )
    }
  )

  tabla <- do.call(rbind, tablas)

  rownames(tabla) <- NULL

  list(
    tabla = tabla,
    media = media,
    mediana = mediana,
    sd = desv,
    deteccion = deteccion,
    n_donantes = n_donantes,
    perfiles = p
  )
}

# 5. Evaluar umbrales candidatos ----------------------------

umbrales <- c(1L, 25L, 50L)

resultados <- setNames(
  vector("list", length(umbrales)),
  as.character(umbrales)
)

for (u in umbrales) {

  cat(
    "\nCaracterizando genes | Umbral:",
    u,
    "\n"
  )

  resultados[[as.character(u)]] <- caracterizar(
    theta = theta,
    perfiles = perfiles,
    umbral = u,
    tipos = tipos
  )

  stopifnot(
    nrow(
      resultados[[as.character(u)]]$tabla
    ) == length(genes) * length(tipos)
  )
}

# 6. Genes detectados en TRAIN -----------------------------

deteccion_genes <- data.frame(
  gene = genes,

  total_UMI_train = rowSums(conteos),

  n_perfiles_detectado =
    rowSums(conteos > 0),

  detectado_train =
    rowSums(conteos) > 0
)

genes_detectados <- deteccion_genes$gene[
  deteccion_genes$detectado_train
]

stopifnot(length(genes_detectados) > 0)

# 7. Resumen de caracterizacion -----------------------------

resumen <- do.call(
  rbind,
  lapply(
    umbrales,
    function(u) {

      r <- resultados[[as.character(u)]]

      do.call(
        rbind,
        lapply(
          tipos,
          function(k) {

            x <- r$tabla[
              r$tabla$celltype_major == k,
              ,
              drop = FALSE
            ]

            data.frame(
              umbral = u,
              celltype_major = k,

              n_donantes =
                unname(r$n_donantes[k]),

              genes_detectados =
                sum(x$mean_relative > 0),

              genes_detectados_todos =
                sum(x$donor_detection == 1),

              genes_detectados_ge50pct =
                sum(x$donor_detection >= 0.5),

              genes_especificidad_positiva =
                sum(x$positive_specificity),

              genes_exclusivos_observados =
                sum(x$exclusive_observed),

              genes_especificos_ge50pct =
                sum(
                  x$positive_specificity &
                  x$donor_detection >= 0.5
                )
            )
          }
        )
      )
    }
  )
)

# 8. Ranking exploratorio ----------------------------------
# No constituye una firma definitiva.
# Prioriza diferencia absoluta en escala relativa.
# Consistencia y variabilidad se conservan como indicadores.

rankings <- do.call(
  rbind,
  lapply(
    umbrales,
    function(u) {

      r <- resultados[[as.character(u)]]

      do.call(
        rbind,
        lapply(
          tipos,
          function(k) {

            x <- r$tabla[
              r$tabla$celltype_major == k &
              r$tabla$positive_specificity,
              ,
              drop = FALSE
            ]

            x <- x[
              order(
                -x$difference_relative,
                -x$donor_detection,
                x$gene,
                method = "radix"
              ),
              ,
              drop = FALSE
            ]

            x$rank_exploratorio <- seq_len(nrow(x))

            head(x, 200L)
          }
        )
      )
    }
  )
)

# 9. Estabilidad de rankings entre umbrales -----------------

estabilidad <- do.call(
  rbind,
  lapply(
    tipos,
    function(k) {

      do.call(
        rbind,
        lapply(
          c(25L, 50L, 100L, 200L),
          function(n) {

            do.call(
              rbind,
              lapply(
                c(25L, 50L),
                function(u) {

                  a <- rankings$gene[
                    rankings$celltype_major == k &
                    rankings$umbral == 1 &
                    rankings$rank_exploratorio <= n
                  ]

                  b <- rankings$gene[
                    rankings$celltype_major == k &
                    rankings$umbral == u &
                    rankings$rank_exploratorio <= n
                  ]

                  inter <- length(intersect(a, b))

                  uni <- length(union(a, b))

                  data.frame(
                    celltype_major = k,
                    top_n = n,
                    umbral_1 = 1L,
                    umbral_2 = u,
                    n_genes_1 = length(a),
                    n_genes_2 = length(b),
                    genes_compartidos = inter,

                    jaccard = if (uni > 0) {
                      inter / uni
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
    }
  )
)

# 10. Similitud entre perfiles celulares ---------------------

similitudes <- do.call(
  rbind,
  lapply(
    umbrales,
    function(u) {

      media <- resultados[[as.character(u)]]$media

      normas <- sqrt(colSums(media^2))

      stopifnot(all(normas > 0))

      normalizada <- sweep(
        media,
        2,
        normas,
        "/"
      )

      coseno <- crossprod(normalizada)

      pearson <- cor(
        media,
        method = "pearson"
      )

      tab <- expand.grid(
        tipo_1 = colnames(media),
        tipo_2 = colnames(media),
        stringsAsFactors = FALSE
      )

      tab$umbral <- u

      tab$coseno <- as.vector(coseno)

      tab$pearson <- as.vector(pearson)

      tab
    }
  )
)

pares <- similitudes[
  similitudes$tipo_1 < similitudes$tipo_2,
  ,
  drop = FALSE
]

pares <- pares[
  order(pares$umbral, -pares$coseno),
  ,
  drop = FALSE
]

# 11. Crear directorios -------------------------------------

dir.create(docs, recursive = TRUE)

dir.create(procesados, recursive = TRUE)

dir.create(figuras, recursive = TRUE)

# 12. Guardar resultados completos --------------------------

saveRDS(
  resultados,
  file.path(
    procesados,
    "01_caracterizacion_completa.rds"
  )
)

saveRDS(
  caracterizar,
  file.path(
    procesados,
    "02_funcion_caracterizar.rds"
  )
)

saveRDS(
  genes_detectados,
  file.path(
    procesados,
    "03_genes_detectados_train.rds"
  )
)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  auditoria,
  "01_auditoria_perfiles.csv"
)

guardar(
  auditoria[auditoria$alerta_IQR_log, ],
  "02_perfiles_extremos.csv"
)

guardar(
  resumen,
  "03_resumen_genes_por_tipo.csv"
)

guardar(
  rankings,
  "04_ranking_exploratorio_top200.csv"
)

guardar(
  estabilidad,
  "05_estabilidad_genes_umbral.csv"
)

guardar(
  similitudes,
  "06_similitud_tipos_celulares.csv"
)

guardar(
  pares,
  "07_pares_tipos_celulares.csv"
)

# 13. Figura de perfiles extremos ---------------------------

auditoria$tipo <- factor(
  auditoria$celltype_major,
  levels = rev(tipos)
)

auditoria$alerta <- ifelse(
  auditoria$alerta_IQR_log,
  "Alerta IQR",
  "Sin alerta"
)

tema <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      colour = "#172B3A"
    ),
    plot.subtitle = element_text(
      colour = "#526575"
    ),
    plot.caption = element_text(
      hjust = 0,
      colour = "#526575"
    ),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    plot.margin = margin(20, 25, 20, 20)
  )

p1 <- ggplot(
  auditoria,
  aes(
    x = mean_UMI_per_cell,
    y = tipo
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.5,
    fill = "#DCE8F1"
  ) +
  geom_point(
    aes(
      size = n_cells,
      colour = alerta
    ),
    position = position_jitter(
      width = 0,
      height = 0.12,
      seed = 42
    ),
    alpha = 0.8
  ) +
  scale_x_log10(
    breaks = c(
      500, 1000, 2000, 5000,
      10000, 20000, 50000
    ),
    labels = function(x) {
      format(
        x,
        big.mark = ".",
        scientific = FALSE,
        trim = TRUE
      )
    }
  ) +
  scale_colour_manual(
    values = c(
      "Alerta IQR" = "#C44E52",
      "Sin alerta" = "#326B92"
    ),
    name = NULL
  ) +
  scale_size_continuous(
    range = c(1.5, 5),
    name = "Numero de celulas"
  ) +
  labs(
    title = "Auditoria del tamano de biblioteca",
    subtitle = "TRAIN | 133 perfiles de 18 donantes",
    x = "UMI promedio por celula (escala logaritmica)",
    y = NULL,
    caption = paste(
      "Alertas descriptivas mediante 1,5 IQR",
      "en log10(UMI).",
      "No se excluyeron perfiles."
    )
  ) +
  tema

# 14. Figura de similitud celular ---------------------------

s <- similitudes[
  similitudes$umbral == 1,
  ,
  drop = FALSE
]

s$tipo_1 <- factor(
  s$tipo_1,
  levels = tipos
)

s$tipo_2 <- factor(
  s$tipo_2,
  levels = rev(tipos)
)

p2 <- ggplot(
  s,
  aes(
    x = tipo_1,
    y = tipo_2,
    fill = coseno
  )
) +
  geom_tile(colour = "white") +
  geom_text(
    aes(
      label = sprintf("%.2f", coseno),
      colour = coseno > 0.65
    ),
    size = 3.5
  ) +
  scale_colour_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#124A76",
    limits = c(0, 1),
    name = "Similitud coseno"
  ) +
  coord_equal() +
  labs(
    title = "Similitud transcriptomica entre tipos celulares",
    subtitle = "TRAIN | Expresion relativa media por donante",
    x = NULL,
    y = NULL,
    caption = paste(
      "Todos los genes originales.",
      "Similitud descriptiva antes de seleccionar firmas."
    )
  ) +
  tema +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

# 15. Figura de estabilidad de genes ------------------------

estabilidad$comparacion <- paste0(
  "1 vs ",
  estabilidad$umbral_2
)

p3 <- ggplot(
  estabilidad,
  aes(
    x = factor(top_n),
    y = celltype_major,
    fill = jaccard
  )
) +
  geom_tile(colour = "white") +
  geom_text(
    aes(
      label = sprintf("%.2f", jaccard),
      colour = jaccard > 0.65
    ),
    size = 3.5
  ) +
  scale_colour_manual(
    values = c("FALSE" = "black", "TRUE" = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#124A76",
    limits = c(0, 1),
    name = "Jaccard"
  ) +
  facet_wrap(~ comparacion) +
  labs(
    title = "Estabilidad de genes frente a cobertura",
    subtitle = "Comparacion exploratoria de rankings TRAIN",
    x = "Numero de genes por tipo",
    y = NULL,
    caption = paste(
      "Jaccard = interseccion / union.",
      "No mide precision predictiva."
    )
  ) +
  tema +
  theme(panel.grid = element_blank())

# 16. Exportar figuras --------------------------------------

graficos <- list(
  "01_auditoria_perfiles" = p1,
  "02_similitud_celular" = p2,
  "03_estabilidad_genes" = p3
)

for (nombre in names(graficos)) {

  ggsave(
    file.path(figuras, paste0(nombre, ".png")),
    plot = graficos[[nombre]],
    width = 11,
    height = 8,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figuras, paste0(nombre, ".pdf")),
    plot = graficos[[nombre]],
    width = 11,
    height = 8,
    device = "pdf",
    bg = "white"
  )
}

# 17. Resumen general ---------------------------------------

general <- data.frame(
  dataset = "GSE176078",
  conjunto = "train",
  n_genes_originales = length(genes),
  n_genes_detectados = length(genes_detectados),
  n_genes_sin_deteccion =
    length(genes) - length(genes_detectados),
  n_donantes = length(train),
  n_perfiles = nrow(perfiles),
  n_perfiles_alerta_IQR =
    sum(auditoria$alerta_IQR_log),
  n_perfiles_eliminados = 0L,
  donantes_test_incluidos = 0L,
  firma_definitiva = FALSE,
  validacion_predictiva = FALSE
)

guardar(
  general,
  "08_resumen_B05a.csv"
)

# 18. Metodologia -------------------------------------------

writeLines(
  c(
    "# B/05a - Caracterizacion genica",
    "",
    "Analisis exclusivamente TRAIN.",
    "Se conservan los 133 perfiles originales.",
    "",
    "Se identifican alertas mediante 1,5 IQR",
    "en escala log10 del UMI promedio.",
    "No constituyen criterios de exclusion.",
    "",
    "Se comparan umbrales de 1, 25 y 50 celulas.",
    "El umbral 100 queda como sensibilidad futura.",
    "",
    "Cada perfil observado aporta igual peso",
    "dentro de su tipo celular.",
    "",
    "Se calcula media, mediana, desviacion,",
    "deteccion entre donantes y especificidad.",
    "",
    "SecondFC compara la media del tipo objetivo",
    "con la mayor media de los otros tipos.",
    "Si el denominador es cero y el numerador",
    "positivo, SecondFC es infinito.",
    "Si ambos son cero, queda como NA.",
    "",
    "La deteccion se mide por perfil agregado;",
    "no corresponde al porcentaje de celulas.",
    "",
    "El ranking exploratorio usa diferencia absoluta",
    "de expresion relativa frente al tipo alternativo",
    "con mayor expresion, y deteccion como desempate.",
    "",
    "No se selecciona una firma definitiva.",
    "No se realizan pruebas de expresion diferencial.",
    "No se calculan p-valores.",
    "",
    "La caracterizacion debera repetirse dentro",
    "de cada fold de validacion interna LODO.",
    "",
    "Las tablas globales TRAIN no se utilizaran",
    "para seleccionar genes dentro de los folds.",
    "",
    "## Referencias",
    "",
    "Avila Cobos et al. (2020).",
    "Nature Communications 11:5650.",
    "https://doi.org/10.1038/s41467-020-19015-1",
    "",
    "Wang et al. (2019).",
    "Nature Communications 10:380.",
    "https://doi.org/10.1038/s41467-018-08023-x",
    "",
    "La estrategia es una adaptacion exploratoria,",
    "no una reproduccion exacta de dichos metodos.",
    "",
    "Documentacion oficial MuSiC:",
    "https://xuranw.github.io/MuSiC/reference/music_basis.html",
    "",
    "## Limitaciones",
    "",
    "Los genes exclusivos observados no implican",
    "exclusividad biologica demostrada.",
    "La similitud celular no mide desempeno predictivo.",
    "No se ha realizado armonizacion con TCGA-BRCA.",
    "Los umbrales y rankings son candidatos."
  ),
  file.path(
    docs,
    "09_metodologia_B05a.md"
  )
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "10_sessionInfo.txt")
)

# 19. Validacion final --------------------------------------

stopifnot(
  identical(
    readRDS(
      file.path(
        procesados,
        "01_caracterizacion_completa.rds"
      )
    ),
    resultados
  ),
  nrow(resumen) == 27L,
  nrow(similitudes) == 243L,
  nrow(estabilidad) == 72L,
  sum(perfiles$n_cells) == 56093L,
  !any(perfiles$Patient %in% test)
)

cat("\n=== RESUMEN B05a ===\n")

print(general, row.names = FALSE)

cat("\n=== PERFILES EXTREMOS ===\n")

print(
  auditoria[
    auditoria$alerta_IQR_log,
    c(
      "Patient",
      "celltype_major",
      "subtype",
      "n_cells",
      "mean_UMI_per_cell"
    )
  ],
  row.names = FALSE
)

cat("\n=== CARACTERIZACION GENICA ===\n")

print(resumen, row.names = FALSE)

cat("\n=== PARES CELULARES MAS SIMILARES ===\n")

print(
  head(
    pares[pares$umbral == 1, ],
    10
  ),
  row.names = FALSE
)

cat("\n=== TOP 10 GENES POR TIPO ===\n")

print(
  rankings[
    rankings$umbral == 1 &
    rankings$rank_exploratorio <= 10,
    c(
      "gene",
      "celltype_major",
      "mean_CPM",
      "donor_detection",
      "strongest_other_type",
      "SecondFC",
      "rank_exploratorio"
    )
  ],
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
  file.path(docs, "B05a_OK.txt")
)

cat("\n[B05a] COMPLETADO\n")
cat("Documentacion:", docs, "\n")
cat("Resultados:", procesados, "\n")
cat("Figuras:", figuras, "\n")
