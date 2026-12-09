# REV06cd - Ajuste exploratorio y compartimentos.
# Reutiliza exclusivamente predicciones REV05.
# No modifica referencias ni ajusta deconvolucion.

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages(library(ggplot2))

set.seed(20261209)

base <- "data/processed/TCGA_BRCA"

out <- "docs/Revision_Final/REV06cd_profundizacion"

fig <- file.path(out, "figuras")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)

f <- c(
  resultados = file.path(
    base,
    "REV05_TCGA_ampliado/03_resultados_consolidados.rds"
  ),
  integridad = paste0(
    "docs/Revision_Final/REV05_TCGA_ampliado/",
    "08_integridad_resultados.csv"
  ),
  pruebas = paste0(
    "docs/Revision_Final/REV06ab_asociaciones/",
    "04_pruebas_PAM50.csv"
  ),
  mapa = paste0(
    "scripts/R_Rescate_TCGA/",
    "R03a_diagnostico_compartimentos.R"
  )
)

stopifnot(all(file.exists(f)))

md <- tools::md5sum(f)

integ <- read.csv(
  f[["integridad"]],
  colClasses = "character"
)

stopifnot(
  all(file.exists(integ$path)),
  identical(
    unname(tools::md5sum(integ$path)),
    integ$md5
  )
)

r <- readRDS(f[["resultados"]])

z <- r$metadata

modelos <- c(
  "MuSiC_counts",
  "NNLS425_counts"
)

stopifnot(
  nrow(z) == 1037L,
  !any(z$piloto),
  !anyDuplicated(z$case_id),
  !anyDuplicated(z$file_id),
  setequal(names(r$P), modelos)
)

wc <- function(x, nombre) {

  write.csv(
    x,
    file.path(out, nombre),
    row.names = FALSE,
    na = ""
  )
}

cor_segura <- function(x, y) {

  if (
    length(x) < 4L ||
    length(unique(x)) < 2L ||
    length(unique(y)) < 2L
  ) return(NA_real_)

  cor(x, y, method = "spearman")
}

# 1. Recuperar agrupacion original R03a

linea <- grep(
  "^map\\s*<-",
  readLines(f[["mapa"]], warn = FALSE),
  value = TRUE
)

stopifnot(length(linea) == 1L)

entorno <- new.env()

eval(parse(text = linea), envir = entorno)

map <- entorno$map

compartimentos <- c(
  "Epithelial", "Stromal",
  "Lymphoid", "Myeloid"
)

stopifnot(
  length(map) == 9L,
  setequal(unname(map), compartimentos)
)

P <- lapply(modelos, function(k) {

  M <- r$P[[k]]

  stopifnot(
    identical(dim(M), c(9L, 1037L)),
    setequal(rownames(M), names(map)),
    setequal(colnames(M), z$file_id),
    all(is.finite(M)),
    all(M >= 0),
    all(abs(colSums(M) - 1) < 1e-6)
  )

  M[names(map), z$file_id, drop = FALSE]
})

names(P) <- modelos

Q <- lapply(P, function(M) {

  A <- do.call(
    rbind,
    lapply(compartimentos, function(k) {
      colSums(
        M[names(map)[map == k], , drop = FALSE]
      )
    })
  )

  rownames(A) <- compartimentos

  stopifnot(
    all(abs(colSums(A) - 1) < 1e-6)
  )

  A
})

# 2. Preparar covariables

lev <- c("LumA", "LumB", "Her2", "Basal", "Normal")

# No interpretar estadio desconocido como estadio valido.

stage_raw <- toupper(
  trimws(as.character(z$estadio_ajcc))
)

stage_raw <- sub(
  "^STAGE\\s*", "", stage_raw
)

stage_raw <- gsub(
  "[[:space:]]", "", stage_raw
)

stage <- rep(NA_character_, nrow(z))

for (k in c("IV", "III", "II", "I")) {

  ix <- which(
    grepl(
      paste0("^", k, "[ABC]?$"),
      stage_raw
    )
  )

  stage[ix] <- k
}

z$stage_model <- factor(
  stage,
  levels = c("I", "II", "III", "IV")
)

z$age_model <- suppressWarnings(
  as.numeric(z$edad_anos)
)

z$preservation_model <- factor(
  z$preservacion,
  levels = c("OCT", "Unknown")
)

# Unknown representa falta de informacion,
# no una tecnica de preservacion confirmada.

z$pam_model <- factor(
  ifelse(z$PAM50_OK, z$PAM50, NA),
  levels = lev
)

wc(
  as.data.frame(table(
    original = z$estadio_ajcc,
    agrupado = z$stage_model,
    useNA = "ifany"
  )),
  "01_auditoria_estadio.csv"
)

datos <- do.call(
  rbind,
  lapply(modelos, function(k) {

    M <- P[[k]]

    data.frame(
      z,
      model = k,
      Cancer_Epithelial =
        as.numeric(M["Cancer Epithelial", ]),
      B_plus_T =
        colSums(M[c("B-cells", "T-cells"), ,
                  drop = FALSE])
    )
  })
)

# 3. Correlacion parcial de rangos
# Residualizar rangos de ambas variables
# respecto de las mismas covariables.

partial_rank <- function(d, covars) {

  d$rx <- rank(d$x, ties.method = "average")

  d$ry <- rank(d$y, ties.method = "average")

  if ("age_model" %in% covars) {

    d$age_model <- rank(
      d$age_model,
      ties.method = "average"
    )
  }

  d <- droplevels(d)

  X <- model.matrix(
    reformulate(covars),
    data = d
  )

  if (
    qr(X)$rank < ncol(X) ||
    nrow(X) <= ncol(X) + 3L
  ) return(NA_real_)

  ex <- lm.fit(X, d$rx)$residuals

  ey <- lm.fit(X, d$ry)$residuals

  if (sd(ex) == 0 || sd(ey) == 0) {
    return(NA_real_)
  }

  cor(ex, ey)
}

ajustar <- function(d, covars, B = 2000L) {

  vars <- c("x", "y", covars)

  d <- d[
    complete.cases(d[, vars, drop = FALSE]),
    vars,
    drop = FALSE
  ]

  d <- d[
    is.finite(d$x) & is.finite(d$y),
    ,
    drop = FALSE
  ]

  n <- nrow(d)

  rho_raw <- cor_segura(d$x, d$y)

  safe <- function(a) {
    tryCatch(
      partial_rank(a, covars),
      error = function(e) NA_real_
    )
  }

  rho_adj <- if (n >= 20L) {
    safe(d)
  } else NA_real_

  lo <- hi <- NA_real_

  nb <- 0L

  if (is.finite(rho_adj)) {

    boot <- replicate(B, {

      j <- sample.int(n, n, replace = TRUE)

      safe(d[j, , drop = FALSE])
    })

    nb <- sum(is.finite(boot))

    if (nb >= 1000L) {

      q <- quantile(
        boot,
        c(.025, .975),
        na.rm = TRUE
      )

      lo <- unname(q[1])
      hi <- unname(q[2])
    }
  }

  data.frame(
    n = n,
    rho_no_ajustado_mismos_casos = rho_raw,
    rho_parcial = rho_adj,
    IC95_low = lo,
    IC95_high = hi,
    bootstrap_validos = nb,
    porcentaje_ceros = if (n) {
      100 * mean(d$x <= 1e-8)
    } else NA_real_
  )
}

# Dos especificaciones predefinidas.
# M1: edad, estadio y preservacion registrada.
# M2: agrega subtipo PAM50.

especificaciones <- list(
  M1 = c(
    "age_model",
    "stage_model",
    "preservation_model"
  ),
  M2 = c(
    "age_model",
    "stage_model",
    "preservation_model",
    "pam_model"
  )
)

ajustes <- list()

for (k in modelos) {

  d <- datos[datos$model == k, ]

  for (v in c("ABSOLUTE", "TILs")) {

    a <- if (v == "ABSOLUTE") {

      d[d$ABSOLUTE_OK, ]

    } else {

      d[d$TIL_OK, ]
    }

    a$x <- if (v == "ABSOLUTE") {
      a$Cancer_Epithelial
    } else {
      a$B_plus_T
    }

    a$y <- if (v == "ABSOLUTE") {
      a$purity
    } else {
      a$TIL_reported
    }

    for (s in names(especificaciones)) {

      ajustes[[length(ajustes) + 1L]] <-
        data.frame(
          model = k,
          variable = v,
          especificacion = s,
          n_original = nrow(a),
          ajustar(a, especificaciones[[s]])
        )
    }
  }
}

ajustes <- do.call(rbind, ajustes)

wc(
  ajustes,
  "02_correlaciones_ajustadas.csv"
)

# 4. Estimaciones linfocitarias positivas por PAM50

umbral <- 1e-8

positivos <- list()

pruebas <- list()

for (k in modelos) {

  d <- datos[
    datos$model == k & datos$PAM50_OK,
    ,
    drop = FALSE
  ]

  for (g in lev) {

    v <- d$B_plus_T[
      which(d$PAM50 == g)
    ]

    p <- v[v > umbral]

    ic <- if (length(v)) {

      binom.test(
        length(p),
        length(v)
      )$conf.int

    } else c(NA_real_, NA_real_)

    positivos[[length(positivos) + 1L]] <-
      data.frame(
        model = k,
        PAM50 = g,
        n = length(v),
        n_positivos = length(p),
        porcentaje_positivo =
          100 * length(p) / length(v),
        IC95_low_pct = 100 * ic[1],
        IC95_high_pct = 100 * ic[2],
        mediana_positivos_pct =
          if (length(p)) {
            100 * median(p)
          } else NA_real_
      )
  }

  a <- d[d$PAM50 %in% lev[1:4], ]

  tab <- table(
    factor(a$PAM50, levels = lev[1:4]),
    factor(a$B_plus_T > umbral,
           levels = c(FALSE, TRUE))
  )

  chi <- suppressWarnings(
    chisq.test(tab)
  )

  # Monte Carlo si frecuencias esperadas pequenas.

  if (any(chi$expected < 5)) {

    chi <- chisq.test(
      tab,
      simulate.p.value = TRUE,
      B = 10000L
    )
  }

  pruebas[[length(pruebas) + 1L]] <-
    data.frame(
      model = k,
      n = sum(tab),
      Chi2 = unname(chi$statistic),
      V_Cramer = sqrt(
        unname(chi$statistic) / sum(tab)
      ),
      p = chi$p.value
    )
}

positivos <- do.call(rbind, positivos)

pruebas <- do.call(rbind, pruebas)

pruebas$p_BH <- p.adjust(
  pruebas$p,
  method = "BH"
)

wc(
  positivos,
  "03_positivos_linfocitos_PAM50.csv"
)

wc(
  pruebas,
  "04_pruebas_positivos_PAM50.csv"
)

# 5. Descomponer contraste TILs
# Analisis descriptivo condicionado a estimaciones positivas.

til_pos <- do.call(
  rbind,
  lapply(modelos, function(k) {

    d <- datos[
      datos$model == k & datos$TIL_OK,
      ,
      drop = FALSE
    ]

    pos <- d$B_plus_T > umbral

    data.frame(
      model = k,
      n_total = nrow(d),
      n_positivos = sum(pos),
      n_ceros = sum(!pos),
      mediana_TIL_ceros =
        median(d$TIL_reported[!pos]),
      mediana_TIL_positivos =
        median(d$TIL_reported[pos]),
      rho_todos = cor_segura(
        d$B_plus_T, d$TIL_reported
      ),
      rho_solo_positivos = cor_segura(
        d$B_plus_T[pos],
        d$TIL_reported[pos]
      )
    )
  })
)

wc(
  til_pos,
  "05_TILs_estimaciones_positivas.csv"
)

# 6. Compartimentos: resumen y concordancia

resumen <- do.call(
  rbind,
  lapply(modelos, function(k) {

    M <- Q[[k]]

    data.frame(
      model = k,
      compartimento = rownames(M),
      n = ncol(M),
      media_pct = 100 * rowMeans(M),
      mediana_pct = 100 * apply(M, 1, median),
      Q1_pct = 100 * apply(
        M, 1, quantile, probs = .25
      ),
      Q3_pct = 100 * apply(
        M, 1, quantile, probs = .75
      )
    )
  })
)

M <- Q[["MuSiC_counts"]]

N <- Q[["NNLS425_counts"]]

concordancia <- do.call(
  rbind,
  lapply(compartimentos, function(k) {

    x <- M[k, ]
    y <- N[k, ]

    data.frame(
      compartimento = k,
      n = length(x),
      Spearman = cor_segura(x, y),
      diferencia_media_pp =
        100 * mean(x - y),
      diferencia_absoluta_media_pp =
        100 * mean(abs(x - y))
    )
  })
)

tv9 <- colSums(
  abs(P[[1]] - P[[2]])
) / 2

tv4 <- colSums(
  abs(Q[[1]] - Q[[2]])
) / 2

stopifnot(
  all(tv4 <= tv9 + 1e-10)
)

tv <- data.frame(
  agrupacion = c(
    "9 tipos", "4 compartimentos"
  ),
  n = length(tv9),
  mediana_TV = c(
    median(tv9), median(tv4)
  ),
  media_TV = c(
    mean(tv9), mean(tv4)
  )
)

wc(
  resumen,
  "06_resumen_compartimentos.csv"
)

wc(
  concordancia,
  "07_concordancia_compartimentos.csv"
)

wc(
  tv,
  "08_distancias_composicionales.csv"
)

# 7. Corregir denominacion del tamano del efecto.
# Conservar la tabla original como fuente inmutable.

kw <- read.csv(f[["pruebas"]])

stopifnot("epsilon2" %in% names(kw))

calculado <- pmax(
  0,
  (kw$H - 4 + 1) / (kw$n - 4)
)

stopifnot(
  isTRUE(all.equal(
    kw$epsilon2,
    calculado,
    tolerance = 1e-10
  ))
)

names(kw)[names(kw) == "epsilon2"] <-
  "eta2_H"

wc(
  kw,
  "09_PAM50_tamano_efecto_corregido.csv"
)

# 8. Figuras

tema <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

guardar <- function(p, nombre, ancho, alto) {

  ggsave(
    file.path(fig, paste0(nombre, ".png")),
    p,
    width = ancho,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(fig, paste0(nombre, ".pdf")),
    p,
    width = ancho,
    height = alto,
    device = grDevices::pdf
  )
}

p1 <- ggplot(
  ajustes,
  aes(
    especificacion,
    rho_parcial,
    colour = model
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_errorbar(
    aes(
      ymin = IC95_low,
      ymax = IC95_high
    ),
    position = position_dodge(width = .4),
    width = .15
  ) +
  geom_point(
    position = position_dodge(width = .4),
    size = 3
  ) +
  facet_wrap(~variable) +
  labs(
    title = "Asociaciones parciales de rangos",
    subtitle = "IC95% bootstrap por paciente",
    x = "Especificacion",
    y = "Correlacion parcial",
    colour = "Metodo"
  ) +
  tema

guardar(
  p1, "REV06cd_F01_ajustes", 10, 5
)

positivos$PAM50 <- factor(
  positivos$PAM50,
  levels = lev
)

p2 <- ggplot(
  positivos,
  aes(
    PAM50,
    porcentaje_positivo,
    fill = model
  )
) +
  geom_col(
    position = position_dodge(width = .8),
    width = .7
  ) +
  geom_errorbar(
    aes(
      ymin = IC95_low_pct,
      ymax = IC95_high_pct
    ),
    position = position_dodge(width = .8),
    width = .2
  ) +
  labs(
    title = "Estimaciones linfocitarias positivas",
    subtitle = "Normal-like: grupo descriptivo",
    x = "PAM50",
    y = "Pacientes con B+T > 1e-8 (%)",
    fill = "Metodo"
  ) +
  tema

guardar(
  p2, "REV06cd_F02_positivos", 10, 6
)

p3 <- ggplot(
  resumen,
  aes(
    model,
    media_pct,
    fill = compartimento
  )
) +
  geom_col(width = .65) +
  labs(
    title = "Composicion estimada TCGA ampliado",
    subtitle = "1037 pacientes adicionales",
    x = NULL,
    y = "Proporcion media estimada (%)",
    fill = "Compartimento"
  ) +
  tema

guardar(
  p3, "REV06cd_F03_compartimentos", 8, 6
)

# Composicion individual de nueve tipos.
# Mismo orden de pacientes en ambos metodos.
# Orden fijo por identificador, sin seleccion por resultado.

orden <- sort(z$file_id)

individual <- do.call(
  rbind,
  lapply(modelos, function(k) {

    A <- P[[k]][, orden, drop = FALSE]

    data.frame(
      model = k,
      muestra = rep(
        seq_along(orden),
        each = nrow(A)
      ),
      tipo = rep(
        rownames(A),
        length(orden)
      ),
      porcentaje = 100 * as.vector(A)
    )
  })
)

p4 <- ggplot(
  individual,
  aes(muestra, porcentaje, fill = tipo)
) +
  geom_col(width = 1) +
  facet_wrap(~model, ncol = 1) +
  labs(
    title = "Composicion estimada por paciente",
    subtitle = "Mismo orden en ambos metodos",
    x = "Pacientes adicionales",
    y = "Proporcion estimada (%)",
    fill = "Tipo celular"
  ) +
  tema +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

guardar(
  p4, "REV06cd_F04_composicion_individual", 14, 8
)

# 9. Trazabilidad

stopifnot(
  identical(md, tools::md5sum(f))
)

wc(
  data.frame(
    fuente = names(f),
    path = unname(f),
    md5 = unname(md)
  ),
  "10_integridad_fuentes.csv"
)

writeLines(
  c(
    "# REV06cd - Profundizacion exploratoria",
    "",
    "Pacientes adicionales REV05, sin piloto.",
    "M1: edad, estadio y preservacion registrada.",
    "M2: M1 mas PAM50.",
    "Correlacion parcial de rangos mediante residuos.",
    "Comparacion no ajustada sobre mismos casos.",
    "IC95% bootstrap por paciente, 2000 replicas.",
    "Semilla 20261209.",
    "Sin imputacion de covariables.",
    "Edad ajustada mediante rangos.",
    "Estadio I-IV, desconocidos excluidos.",
    "Unknown no identifica tecnica de preservacion.",
    "Ajustes exploratorios, no causales.",
    "Histologia no incluida en estos ajustes.",
    "Estimacion positiva: proporcion > 1e-8.",
    "IC binomiales exactos de positividad.",
    "BH sobre dos pruebas de positividad.",
    "Contraste TIL condicionado a positivos: descriptivo.",
    "Mismo mapa de cuatro compartimentos de R03a.",
    "Menor TV al agregar es esperable matematicamente.",
    "Se corrige nombre epsilon2 a eta2_H.",
    "Se conserva intacta la tabla REV06ab original.",
    "No se modifican modelos ni predicciones."
  ),
  file.path(out, "11_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "12_sessionInfo.txt")
)

cat("\n=== CORRELACIONES AJUSTADAS ===\n")
print(ajustes, row.names = FALSE)

cat("\n=== POSITIVIDAD LINFOCITARIA PAM50 ===\n")
print(positivos, row.names = FALSE)

cat("\n=== PRUEBAS POSITIVIDAD ===\n")
print(pruebas, row.names = FALSE)

cat("\n=== TILs Y ESTIMACIONES POSITIVAS ===\n")
print(til_pos, row.names = FALSE)

cat("\n=== COMPARTIMENTOS ===\n")
print(resumen, row.names = FALSE)

cat("\n=== CONCORDANCIA COMPARTIMENTOS ===\n")
print(concordancia, row.names = FALSE)

cat("\n=== DISTANCIA COMPOSICIONAL ===\n")
print(tv, row.names = FALSE)

cat("\n=== TAMANO EFECTO CORREGIDO ===\n")
print(
  kw[kw$subset == "all_matched", ],
  row.names = FALSE
)

cat("\n=== FIGURAS ===\n")
print(list.files(fig))

cat("\nIntegridad MD5: OK\n")

writeLines(
  "OK",
  file.path(out, "REV06cd_OK.txt")
)

cat("\n[REV06cd] COMPLETADO\n")