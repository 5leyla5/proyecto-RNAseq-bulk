# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# B05b - Construccion de firmas candidatas
# GSE176078 - Exclusivamente TRAIN
# ============================================================

inicio <- Sys.time()

library(ggplot2)

source(
  "scripts/B_Referencia_Celular/05_comun_firmas.R"
)

cat("\n[B05b] Iniciando firmas candidatas\n")

entrada <- "data/processed/GSE176078/B/04_perfiles"

particion <- "docs/B_Referencia_Celular/02_particion"

docs_a <- paste0(
  "docs/B_Referencia_Celular/",
  "05a_caracterizacion_genes"
)

docs <- paste0(
  "docs/B_Referencia_Celular/",
  "05b_firmas_candidatas"
)

procesados <- "data/processed/GSE176078/B/05b_firmas"

figuras <- paste0(
  "figures/B_Referencia_Celular/",
  "05b_firmas_candidatas"
)

stopifnot(
  file.exists(file.path(docs_a, "B05a_OK.txt")),
  file.exists(file.path(particion, "B02_OK.txt")),
  file.exists(file.path(entrada, "02_expresion_relativa.rds")),
  file.exists(file.path(entrada, "04_metadata_perfiles.rds"))
)

if (any(dir.exists(c(docs, procesados, figuras)))) {
  stop("Ya existe salida B05b. Revisar antes de repetir.")
}

# 1. Leer perfiles TRAIN ------------------------------------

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
  identical(as.integer(dim(theta)), c(29733L, 133L)),
  identical(colnames(theta), perfiles$profile_id),
  setequal(unique(perfiles$Patient), train),
  !any(perfiles$Patient %in% test),
  length(train) == 18L,
  length(test) == 8L,
  length(intersect(train, test)) == 0L,
  !anyDuplicated(rownames(theta)),
  sum(perfiles$n_cells) == 56093L,
  max(abs(colSums(theta) - 1)) < 1e-10
)

tipos <- sort(unique(perfiles$celltype_major))

stopifnot(length(tipos) == 9L)

# 2. Configuraciones candidatas -----------------------------

config <- expand.grid(
  umbral = c(1L, 25L, 50L),
  estrategia = c("S1", "S2", "S3", "S4"),
  top_n = c(25L, 50L, 100L, 200L),
  stringsAsFactors = FALSE
)

config <- rbind(
  config,
  data.frame(
    umbral = c(1L, 25L, 50L),
    estrategia = "S5",
    top_n = NA_integer_
  )
)

config$config_id <- paste0(
  "U", config$umbral,
  "_", config$estrategia,
  "_N", ifelse(
    is.na(config$top_n),
    "ALL",
    config$top_n
  )
)

stopifnot(
  nrow(config) == 51L,
  !anyDuplicated(config$config_id)
)

# 3. Estadisticas recalculadas ------------------------------

estadisticas <- list()

for (u in c(1L, 25L, 50L)) {

  cat("\nCalculando estadisticas | Umbral:", u, "\n")

  estadisticas[[as.character(u)]] <-
    calcular_estadisticas(
      theta,
      perfiles,
      u,
      tipos
    )
}

# 4. Construir firmas y evaluar matrices --------------------

firmas <- list()
resultados <- list()
marcadores <- list()
coberturas <- list()
similitudes <- list()

for (i in seq_len(nrow(config))) {

  cfg <- config[i, ]

  id <- cfg$config_id

  est <- estadisticas[[as.character(cfg$umbral)]]

  f <- seleccionar_firma(
    est,
    cfg$estrategia,
    cfg$top_n,
    tipos
  )

  A <- est$media[
    f$genes, , drop = FALSE
  ]

  # Base lineal escalada por UMI promedio de cada tipo.
  # No renormalizar columnas despues de seleccionar genes.

  A_cell <- sweep(
    A,
    2,
    est$library_size[colnames(A)],
    "*"
  )

  d <- diagnosticar_matriz(A)

  dc <- diagnosticar_matriz(A_cell)

  rango <- if (is.null(d)) {
    0L
  } else {
    d$rango
  }

  completo <- f$completo

  factible <- completo &&
    !is.null(d) &&
    !is.null(dc) &&
    rango == length(tipos) &&
    dc$rango == length(tipos)

  firmas[[id]] <- list(
    configuracion = cfg,
    genes = f$genes,
    referencia_relativa = A,
    referencia_escalada = A_cell,
    library_size = est$library_size,
    factible = factible
  )

  resultados[[id]] <- data.frame(
    cfg,

    n_genes = length(f$genes),

    firma_completa = completo,

    rango = rango,

    condicion_relativa =
      if (is.null(d)) NA_real_ else d$condicion,

    condicion_escalada =
      if (is.null(dc)) NA_real_ else dc$condicion,

    condicion_columnas_unitarias =
      if (is.null(d)) NA_real_ else
        d$condicion_columnas_unitarias,

    coseno_medio =
      if (is.null(d)) NA_real_ else d$coseno_medio,

    coseno_maximo =
      if (is.null(d)) NA_real_ else d$coseno_maximo,

    factible = factible
  )

  coberturas[[id]] <- data.frame(
    config_id = id,
    celltype_major = tipos,
    n_perfiles = unname(est$cobertura[tipos]),
    genes_solicitados = cfg$top_n,
    genes_seleccionados = unname(f$por_tipo[tipos])
  )

  if (!is.null(f$marcadores)) {

    z <- f$marcadores

    z$config_id <- rep(id, nrow(z))

    marcadores[[id]] <- z
  }

  if (!is.null(d)) {

    ctab <- expand.grid(
      tipo_1 = tipos,
      tipo_2 = tipos,
      stringsAsFactors = FALSE
    )

    ctab$coseno <- as.vector(d$coseno)

    ctab$config_id <- id

    similitudes[[id]] <- ctab
  }

  cat(
    "Firma", i, "/", nrow(config),
    "|", id,
    "| Genes:", length(f$genes),
    "| Factible:", factible,
    "\n"
  )
}

# 5. Consolidar resultados ----------------------------------

resumen <- do.call(rbind, resultados)
cobertura <- do.call(rbind, coberturas)
marcadores <- do.call(rbind, marcadores)
similitud <- do.call(rbind, similitudes)

rownames(resumen) <- NULL
rownames(cobertura) <- NULL
rownames(marcadores) <- NULL
rownames(similitud) <- NULL

stopifnot(
  nrow(resumen) == 51L,
  length(firmas) == 51L,
  nrow(cobertura) == 459L,
  all(resumen$n_genes <= 29733L)
)

# 6. Resumen por estrategia ---------------------------------

resumen_estrategia <- do.call(
  rbind,
  lapply(
    c("S1", "S2", "S3", "S4", "S5"),
    function(s) {

      x <- resumen[
        resumen$estrategia == s, ,
        drop = FALSE
      ]

      data.frame(
        estrategia = s,
        configuraciones = nrow(x),
        factibles = sum(x$factible),
        no_factibles = sum(!x$factible)
      )
    }
  )
)

# 7. Comparar genes abundantes ------------------------------

composicion <- do.call(
  rbind,
  lapply(
    names(firmas),
    function(id) {

      genes <- firmas[[id]]$genes

      data.frame(
        config_id = id,
        n_genes = length(genes),
        n_MT = sum(grepl("^MT-", genes)),
        n_RP = sum(grepl(
          "^RP[LS][0-9]|^RPLP[0-9]",
          genes
        ))
      )
    }
  )
)

# 8. Crear directorios --------------------------------------

dir.create(docs, recursive = TRUE)
dir.create(procesados, recursive = TRUE)
dir.create(figuras, recursive = TRUE)

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(resumen, "01_diagnostico_51_firmas.csv")
guardar(cobertura, "02_cobertura_marcadores.csv")
guardar(marcadores, "03_marcadores_candidatos.csv")
guardar(similitud, "04_similitud_por_firma.csv")
guardar(resumen_estrategia, "05_resumen_estrategias.csv")
guardar(composicion, "06_composicion_genes_MT_RP.csv")

saveRDS(
  firmas,
  file.path(procesados, "01_firmas_candidatas.rds")
)

guardar(
  config,
  "07_configuraciones_B05b.csv"
)

# 9. Figuras ------------------------------------------------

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

r <- resumen[
  resumen$estrategia != "S5", ,
  drop = FALSE
]

r$umbral <- factor(
  r$umbral,
  levels = c(1, 25, 50),
  labels = c(
    "Minimo 1 celula",
    "Minimo 25 celulas",
    "Minimo 50 celulas"
  )
)

r$factibilidad <- ifelse(
  r$factible,
  "Factible",
  "No factible"
)

p1 <- ggplot(
  r,
  aes(
    x = factor(top_n),
    y = estrategia,
    fill = factibilidad
  )
) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n_genes), size = 4) +
  facet_wrap(~ umbral) +
  scale_fill_manual(
    values = c(
      "Factible" = "#8FCBB7",
      "No factible" = "#E7AAAA"
    ),
    name = NULL
  ) +
  labs(
    title = "Factibilidad de firmas candidatas",
    subtitle = "TRAIN | 48 configuraciones con seleccion de genes",
    x = "Genes solicitados por tipo celular",
    y = NULL,
    caption = paste(
      "Cada celda indica el numero efectivo de genes.",
      "Factibilidad no equivale a precision predictiva."
    )
  ) +
  tema +
  theme(panel.grid = element_blank())

p2 <- ggplot(
  r,
  aes(
    x = factor(top_n),
    y = estrategia,
    fill = coseno_medio
  )
) +
  geom_tile(colour = "white") +
  geom_text(
    aes(label = sprintf("%.2f", coseno_medio)),
    size = 4
  ) +
  facet_wrap(~ umbral) +
  scale_fill_gradient(
    low = "#F1F5F9",
    high = "#5486AA",
    limits = c(0, 1),
    name = "Coseno medio"
  ) +
  labs(
    title = "Similitud celular segun firma candidata",
    subtitle = "TRAIN | Comparacion de estrategias",
    x = "Genes solicitados por tipo celular",
    y = NULL,
    caption = paste(
      "Media de similitudes fuera de la diagonal.",
      "Incluye firmas incompletas cuando son calculables."
    )
  ) +
  tema +
  theme(panel.grid = element_blank())

rcond <- r[
  is.finite(r$condicion_columnas_unitarias), ,
  drop = FALSE
]

p3 <- ggplot(
  rcond,
  aes(
    x = top_n,
    y = condicion_columnas_unitarias,
    colour = estrategia,
    group = estrategia,
    shape = factibilidad
  )
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.5) +
  facet_wrap(~ umbral) +
  scale_x_continuous(
    breaks = c(25, 50, 100, 200)
  ) +
  scale_y_log10() +
  labs(
    title = "Condicion matricial de las firmas",
    subtitle = "Diagnostico con columnas de norma unitaria",
    x = "Genes solicitados por tipo celular",
    y = "Numero de condicion (escala log)",
    colour = "Estrategia",
    shape = NULL,
    caption = paste(
      "Valores menores indican menor sensibilidad numerica.",
      "Matrices singulares no se representan."
    )
  ) +
  tema

graficos <- list(
  "01_factibilidad_firmas" = p1,
  "02_similitud_firmas" = p2,
  "03_condicion_matricial" = p3
)

for (nombre in names(graficos)) {

  ggsave(
    file.path(figuras, paste0(nombre, ".png")),
    plot = graficos[[nombre]],
    width = 12,
    height = 7,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figuras, paste0(nombre, ".pdf")),
    plot = graficos[[nombre]],
    width = 12,
    height = 7,
    device = "pdf",
    bg = "white"
  )
}

# 10. Metodologia -------------------------------------------

writeLines(
  c(
    "# B/05b - Firmas candidatas",
    "",
    "Se construyen 51 configuraciones exclusivamente TRAIN.",
    "Se comparan umbrales 1, 25 y 50 celulas.",
    "",
    "S1: diferencia absoluta positiva.",
    "S2: S1 con SecondFC >= 2.",
    "S3: S2 con deteccion >= 50% de perfiles.",
    "S4: S3 sin genes identificados por prefijos MT/RPL/RPS.",
    "S5: todos los genes detectados en perfiles elegibles.",
    "",
    "S1-S4: 25, 50, 100 y 200 genes por tipo.",
    "Se conserva la union de marcadores.",
    "No se completan artificialmente firmas incompletas.",
    "",
    "El filtro MT/RP usa prefijos operativos.",
    "No constituye anotacion funcional exhaustiva.",
    "",
    "Se estudian rango, similitud coseno y condicion.",
    "La condicion con norma unitaria diagnostica",
    "colinealidad sin diferencias de escala de columnas.",
    "",
    "Se conserva una base relativa y otra escalada",
    "por el promedio UMI por celula de cada tipo.",
    "El escalado aproxima diferencias de biblioteca.",
    "No mide contenido absoluto de ARN.",
    "",
    "No se renormalizan columnas tras seleccionar genes.",
    "",
    "Estas firmas globales son diagnosticas.",
    "No deben utilizarse directamente en folds LODO.",
    "Cada fold recalculara sus propios marcadores,",
    "perfiles elegibles y tamanos de biblioteca.",
    "",
    "No se ejecuta deconvolucion.",
    "No se utiliza ningun donante TEST.",
    "No se elige una configuracion ganadora.",
    "",
    "## Referencias",
    "",
    "Avila Cobos et al. (2020).",
    "https://doi.org/10.1038/s41467-020-19015-1",
    "",
    "Wang et al. (2019).",
    "https://doi.org/10.1038/s41467-018-08023-x",
    "",
    "SecondFC >= 2 adapta un criterio de Avila Cobos.",
    "No se reproducen sus pruebas estadisticas.",
    "",
    "La deteccion del 50%, los prefijos excluidos",
    "y los tamanos de firma son decisiones experimentales.",
    "",
    "## Limitaciones",
    "",
    "No se demuestra precision predictiva.",
    "No se ha realizado armonizacion final con TCGA.",
    "No se ha ejecutado MuSiC.",
    "La factibilidad debe volver a evaluarse en cada fold."
  ),
  file.path(docs, "08_metodologia_B05b.md")
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "09_sessionInfo.txt")
)

# 11. Validacion final --------------------------------------

stopifnot(
  length(firmas) == 51L,
  any(resumen$factible),
  !any(perfiles$Patient %in% test),
  identical(
    readRDS(
      file.path(procesados, "01_firmas_candidatas.rds")
    ),
    firmas
  )
)

cat("\n=== RESUMEN POR ESTRATEGIA ===\n")
print(resumen_estrategia, row.names = FALSE)

cat("\n=== CONFIGURACIONES NO FACTIBLES ===\n")

print(
  resumen[
    !resumen$factible,
    c("config_id", "n_genes", "firma_completa", "rango")
  ],
  row.names = FALSE
)

cat("\n=== COBERTURA INSUFICIENTE ===\n")

print(
  cobertura[
    !is.na(cobertura$genes_solicitados) &
    !is.na(cobertura$genes_seleccionados) &
    cobertura$genes_seleccionados <
      cobertura$genes_solicitados,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\n=== COMPARADORES S5 ===\n")

print(
  resumen[resumen$estrategia == "S5", ],
  row.names = FALSE
)

cat("\n=== DIAGNOSTICO DE FIRMAS FACTIBLES ===\n")

z <- resumen[resumen$factible, ]

z <- z[
  order(z$condicion_columnas_unitarias),
  ,
  drop = FALSE
]

print(
  z[, c(
    "config_id",
    "n_genes",
    "rango",
    "coseno_medio",
    "coseno_maximo",
    "condicion_columnas_unitarias"
  )],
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
  file.path(docs, "B05b_OK.txt")
)

cat("\n[B05b] COMPLETADO\n")
cat("Documentacion:", docs, "\n")
cat("Figuras:", figuras, "\n")
cat("Firmas:", procesados, "\n")
