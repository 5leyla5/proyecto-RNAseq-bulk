# REV06a/b - Asociaciones tumorales TCGA ampliado.
# No ajusta modelos de deconvolucion.
# Pacientes adicionales independientes del piloto.

options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages(library(ggplot2))

set.seed(20261209)

base <- "data/processed/TCGA_BRCA"

out <- "docs/Revision_Final/REV06ab_asociaciones"

fig <- file.path(out, "figuras")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)

# 1. Fuentes

f <- c(
  resultados = file.path(
    base,
    "REV05_TCGA_ampliado/03_resultados_consolidados.rds"
  ),
  piloto_ABSOLUTE = paste0(
    "docs/E_Analisis_Bulk/16a_ABSOLUTE/",
    "03_correlaciones.csv"
  ),
  piloto_TIL = paste0(
    "docs/E_Analisis_Bulk/16b_TILs/",
    "04_correlaciones.csv"
  ),
  integridad_REV05 = paste0(
    "docs/Revision_Final/REV05_TCGA_ampliado/",
    "08_integridad_resultados.csv"
  )
)

stopifnot(
  all(file.exists(f)),
  file.exists(
    paste0(
      "docs/Revision_Final/REV05_TCGA_ampliado/",
      "REV05_OK.txt"
    )
  )
)

md <- tools::md5sum(f)

integridad <- read.csv(
  f[["integridad_REV05"]],
  colClasses = "character"
)

stopifnot(
  all(file.exists(integridad$path)),
  identical(
    unname(tools::md5sum(integridad$path)),
    integridad$md5
  )
)

cat("[REV06ab] Integridad REV05: OK\n")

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
  setequal(names(r$P), modelos),
  sum(z$ABSOLUTE_OK) == 970L,
  sum(z$TIL_OK) == 850L,
  sum(z$PAM50_OK) == 806L
)

lev <- c(
  "LumA", "LumB", "Her2",
  "Basal", "Normal"
)

# 2. Recuperar variables celulares

datos <- do.call(
  rbind,
  lapply(modelos, function(k) {

    P <- r$P[[k]]

    stopifnot(
      identical(dim(P), c(9L, 1037L)),
      setequal(colnames(P), z$file_id),
      all(is.finite(P)),
      all(P >= 0),
      all(abs(colSums(P) - 1) < 1e-6)
    )

    P <- P[, z$file_id, drop = FALSE]

    data.frame(
      z,
      model = k,

      Cancer_Epithelial = as.numeric(
        P["Cancer Epithelial", ]
      ),

      B_plus_T = colSums(
        P[c("B-cells", "T-cells"), , drop = FALSE]
      )
    )
  })
)

stopifnot(nrow(datos) == 2074L)

wc <- function(x, nombre) {

  write.csv(
    x,
    file.path(out, nombre),
    row.names = FALSE,
    na = ""
  )
}

# 3. Correlaciones bootstrap por paciente

cor_metric <- function(
    x, y, B = 2000L
) {

  ok <- is.finite(x) & is.finite(y)

  x <- x[ok]
  y <- y[ok]

  n <- length(x)

  res <- data.frame(
    n = n,
    rho = NA_real_,
    IC95_low = NA_real_,
    IC95_high = NA_real_,
    Pearson = NA_real_,
    p = NA_real_,
    bootstrap_validos = 0L,
    porcentaje_ceros = if (n > 0L) {
      100 * mean(x <= 1e-8)
    } else NA_real_,
    status = "no_evaluable"
  )

  if (
    n < 4L ||
    length(unique(x)) < 2L ||
    length(unique(y)) < 2L
  ) {
    return(res)
  }

  res$rho <- cor(x, y, method = "spearman")

  res$Pearson <- cor(x, y)

  res$p <- suppressWarnings(
    cor.test(
      x, y,
      method = "spearman",
      exact = FALSE
    )$p.value
  )

  boot <- replicate(B, {

    j <- sample.int(n, n, replace = TRUE)

    if (
      length(unique(x[j])) < 2L ||
      length(unique(y[j])) < 2L
    ) {

      NA_real_

    } else {

      cor(
        x[j], y[j],
        method = "spearman"
      )
    }
  })

  res$bootstrap_validos <- sum(is.finite(boot))

  if (res$bootstrap_validos >= 1000L) {

    q <- quantile(
      boot,
      c(0.025, 0.975),
      na.rm = TRUE
    )

    res$IC95_low <- unname(q[1])
    res$IC95_high <- unname(q[2])
  }

  res$status <- "evaluado"

  res
}

# 4. ABSOLUTE y TILs

resultados_cor <- list()

for (k in modelos) {

  d <- datos[datos$model == k, ]

  for (variable in c("ABSOLUTE", "TILs")) {

    if (variable == "ABSOLUTE") {

      x <- d$Cancer_Epithelial
      y <- d$purity

      subsets <- list(
        all_matched = d$ABSOLUTE_OK,
        sin_alertas_QC =
          d$ABSOLUTE_OK & !d$alerta_QC
      )

    } else {

      x <- d$B_plus_T
      y <- d$TIL_reported

      subsets <- list(
        all_matched = d$TIL_OK,
        sin_alertas_QC =
          d$TIL_OK & !d$alerta_QC,
        RNA_barcode_exacto =
          d$TIL_OK & d$TIL_RNA_exacto
      )
    }

    for (s in names(subsets)) {

      ix <- which(subsets[[s]])

      resultados_cor[[
        length(resultados_cor) + 1L
      ]] <- data.frame(
        model = k,
        variable = variable,
        subset = s,
        cor_metric(x[ix], y[ix])
      )
    }
  }
}

correlaciones <- do.call(
  rbind,
  resultados_cor
)

# Familia de cuatro contrastes principales.
# Sensibilidades descriptivas.

correlaciones$p_BH <- NA_real_

ix <- correlaciones$subset == "all_matched"

stopifnot(sum(ix) == 4L)

correlaciones$p_BH[ix] <- p.adjust(
  correlaciones$p[ix],
  method = "BH",
  n = 4L
)

wc(
  correlaciones,
  "01_correlaciones_ABSOLUTE_TILs.csv"
)

# 5. Comparacion descriptiva con piloto

pa <- read.csv(f[["piloto_ABSOLUTE"]])

pt <- read.csv(f[["piloto_TIL"]])

extraer_piloto <- function(d, variable) {

  d <- d[
    d$model %in% modelos &
    d$subset == "all_matched",
  ]

  data.frame(
    cohorte = "Piloto",
    model = d$model,
    variable = variable,
    n = d$n,
    rho = d$spearman,
    IC95_low = d$IC95_low,
    IC95_high = d$IC95_high
  )
}

comparacion <- rbind(
  extraer_piloto(pa, "ABSOLUTE"),
  extraer_piloto(pt, "TILs"),

  data.frame(
    cohorte = "Adicional",
    correlaciones[
      correlaciones$subset == "all_matched",
      c(
        "model", "variable", "n",
        "rho", "IC95_low", "IC95_high"
      )
    ]
  )
)

stopifnot(nrow(comparacion) == 8L)

wc(
  comparacion,
  "02_comparacion_correlaciones_piloto.csv"
)

# 6. PAM50: cinco grupos descriptivos,
# cuatro grupos para inferencia.

resumen_pam <- list()

pruebas_pam <- list()

posthoc <- list()

for (k in modelos) {

  d <- datos[datos$model == k, ]

  subsets <- list(
    all_matched = d$PAM50_OK,
    sin_alertas_QC =
      d$PAM50_OK & !d$alerta_QC,
    vial_exacto =
      d$PAM50_OK & d$PAM50_vial_exacto
  )

  for (s in names(subsets)) {

    dd <- d[subsets[[s]], , drop = FALSE]

    for (o in c("Cancer_Epithelial", "B_plus_T")) {

      # Resumen de cinco subtipos.

      for (g in lev) {

        v <- dd[[o]][
          which(dd$PAM50 == g)
        ]

        q <- if (length(v)) {

          quantile(
            v * 100,
            c(0.25, 0.50, 0.75),
            names = FALSE
          )

        } else rep(NA_real_, 3)

        resumen_pam[[
          length(resumen_pam) + 1L
        ]] <- data.frame(
          model = k,
          subset = s,
          outcome = o,
          PAM50 = g,
          n = length(v),
          Q1_pct = q[1],
          mediana_pct = q[2],
          Q3_pct = q[3],
          ceros = sum(v <= 1e-8)
        )
      }

      # Cuatro subtipos principales.

      v <- dd[
        dd$PAM50 %in% lev[1:4],
        ,
        drop = FALSE
      ]

      v$grupo <- factor(
        v$PAM50,
        levels = lev[1:4]
      )

      v$value <- v[[o]]

      tab <- table(v$grupo)

      evaluable <- (
        all(tab >= 5L) &&
        length(unique(v$value)) > 1L
      )

      H <- pval <- efecto <- NA_real_

      if (evaluable) {

        kw <- kruskal.test(
          value ~ grupo,
          data = v
        )

        H <- unname(kw$statistic)

        pval <- kw$p.value

        # Epsilon cuadrado basado en H.
        # Estimacion negativa truncada a cero.

        efecto <- max(
          0,
          (H - 4 + 1) / (nrow(v) - 4)
        )
      }

      pruebas_pam[[
        length(pruebas_pam) + 1L
      ]] <- data.frame(
        model = k,
        subset = s,
        outcome = o,
        n = nrow(v),
        min_group = min(tab),
        H = H,
        p = pval,
        epsilon2 = efecto,
        status = if (evaluable) {
          "evaluado"
        } else "no_evaluable"
      )

      # Post-hoc exploratorios, solo cohorte principal.

      if (s == "all_matched" && evaluable) {

        pares <- combn(
          lev[1:4],
          2,
          simplify = FALSE
        )

        for (par in pares) {

          x1 <- v$value[v$grupo == par[1]]

          x2 <- v$value[v$grupo == par[2]]

          wt <- if (
            length(unique(c(x1, x2))) > 1L
          ) {

            suppressWarnings(
              wilcox.test(
                x1, x2,
                exact = FALSE
              )
            )

          } else NULL

          # Correlacion biserial de rangos.
          # Positivo: primer grupo mayor.

          efecto_par <- if (!is.null(wt)) {

            2 * unname(wt$statistic) /
              (length(x1) * length(x2)) - 1

          } else 0

          posthoc[[
            length(posthoc) + 1L
          ]] <- data.frame(
            model = k,
            outcome = o,
            grupo1 = par[1],
            grupo2 = par[2],
            n1 = length(x1),
            n2 = length(x2),
            delta_mediana_pp =
              100 * (median(x1) - median(x2)),
            rango_biserial = efecto_par,
            p = if (!is.null(wt)) {
              wt$p.value
            } else 1
          )
        }
      }
    }
  }
}

resumen_pam <- do.call(rbind, resumen_pam)

pruebas_pam <- do.call(rbind, pruebas_pam)

pruebas_pam$p_BH <- NA_real_

ix <- pruebas_pam$subset == "all_matched"

stopifnot(sum(ix) == 4L)

pruebas_pam$p_BH[ix] <- p.adjust(
  pruebas_pam$p[ix],
  method = "BH",
  n = 4L
)

wc(
  resumen_pam,
  "03_resumen_PAM50.csv"
)

wc(
  pruebas_pam,
  "04_pruebas_PAM50.csv"
)

if (length(posthoc)) {

  posthoc <- do.call(rbind, posthoc)

  # Familia prevista: 2 metodos x 2 desenlaces
  # x 6 comparaciones = 24.

  posthoc$p_BH <- p.adjust(
    posthoc$p,
    method = "BH",
    n = 24L
  )

  wc(
    posthoc,
    "05_posthoc_PAM50.csv"
  )
}

# 7. Figuras

tema <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

colores <- c(
  MuSiC_counts = "#7864B3",
  NNLS425_counts = "#419B83"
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
    device = grDevices::pdf,
    bg = "white"
  )
}

# Figura 1: pureza ABSOLUTE.

d1 <- datos[datos$ABSOLUTE_OK, ]

p1 <- ggplot(
  d1,
  aes(
    purity * 100,
    Cancer_Epithelial * 100,
    colour = model
  )
) +
  geom_point(alpha = 0.35, size = 1.2) +
  facet_wrap(~model) +
  scale_colour_manual(values = colores) +
  labs(
    title = "Componente maligno y pureza tumoral",
    subtitle = "970 pacientes adicionales",
    x = "Pureza ABSOLUTE (%)",
    y = "Cancer Epithelial estimada (%)"
  ) +
  tema +
  theme(legend.position = "none")

guardar(p1, "REV06_F01_ABSOLUTE", 10, 5)

# Figura 2: TILs.

d2 <- datos[datos$TIL_OK, ]

p2 <- ggplot(
  d2,
  aes(
    TIL_reported,
    B_plus_T * 100,
    colour = model
  )
) +
  geom_point(alpha = 0.35, size = 1.2) +
  facet_wrap(~model) +
  scale_colour_manual(values = colores) +
  labs(
    title = "Componente linfocitario y TILs",
    subtitle = "850 pacientes adicionales",
    x = "Saltz TIL (escala original publicada)",
    y = "B-cells + T-cells estimadas (%)"
  ) +
  tema +
  theme(legend.position = "none")

guardar(p2, "REV06_F02_TILs", 10, 5)

# Figura 3: comparacion de correlaciones.

p3 <- ggplot(
  comparacion,
  aes(
    model,
    rho,
    colour = cohorte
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
    position = position_dodge(width = 0.5),
    width = 0.15
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 3
  ) +
  facet_wrap(~variable) +
  coord_flip() +
  scale_y_continuous(limits = c(-1, 1)) +
  labs(
    title = "Asociaciones tumorales: piloto y ampliacion",
    subtitle = "Spearman e IC95% bootstrap por paciente",
    x = NULL,
    y = "Rho de Spearman",
    colour = "Cohorte"
  ) +
  tema

guardar(p3, "REV06_F03_correlaciones", 10, 5)

# Figura 4: PAM50.

dp <- datos[datos$PAM50_OK, ]

lp <- rbind(
  data.frame(
    model = dp$model,
    PAM50 = dp$PAM50,
    outcome = "Cancer Epithelial",
    value = dp$Cancer_Epithelial
  ),
  data.frame(
    model = dp$model,
    PAM50 = dp$PAM50,
    outcome = "B-cells + T-cells",
    value = dp$B_plus_T
  )
)

lp$PAM50 <- factor(
  lp$PAM50,
  levels = lev
)

p4 <- ggplot(
  lp,
  aes(
    PAM50,
    value * 100,
    fill = model
  )
) +
  geom_boxplot(outlier.alpha = 0.25) +
  facet_grid(outcome ~ model) +
  scale_fill_manual(values = colores) +
  labs(
    title = "Composicion estimada segun PAM50",
    subtitle = paste(
      "806 pacientes.",
      "Normal-like: solo descriptivo."
    ),
    x = "Subtipo molecular",
    y = "Proporcion estimada (%)"
  ) +
  tema +
  theme(legend.position = "none")

guardar(p4, "REV06_F04_PAM50", 12, 8)

# 8. Cobertura de covariables para REV06c.

cobertura <- do.call(
  rbind,
  lapply(
    c("ABSOLUTE", "TILs", "PAM50"),
    function(v) {

      ix <- switch(
        v,
        ABSOLUTE = z$ABSOLUTE_OK,
        TILs = z$TIL_OK,
        PAM50 = z$PAM50_OK
      )

      d <- z[ix, ]

      data.frame(
        variable = v,
        n = nrow(d),
        edad = sum(is.finite(d$edad_anos)),
        estadio = sum(!is.na(d$estadio_ajcc)),
        histologia = sum(!is.na(d$histologia)),
        PAM50 = sum(d$PAM50_OK),
        alertas_QC = sum(d$alerta_QC)
      )
    }
  )
)

wc(
  cobertura,
  "06_cobertura_covariables.csv"
)

# 9. Reproducibilidad

stopifnot(
  identical(md, tools::md5sum(f))
)

wc(
  data.frame(
    fuente = names(f),
    path = unname(f),
    md5 = unname(md)
  ),
  "07_integridad_fuentes.csv"
)

writeLines(
  c(
    "# REV06ab - Asociaciones tumorales",
    "",
    "Cohorte adicional de 1037 pacientes.",
    "Exclusion del piloto original.",
    "MuSiC principal, NNLS425 secundario.",
    "Solo escenarios con conteos.",
    "ABSOLUTE: Cancer Epithelial.",
    "TILs: suma de B-cells y T-cells.",
    "Spearman, Pearson e IC95% bootstrap.",
    "2000 remuestreos por paciente.",
    "Semilla: 20261209.",
    "BH: cuatro correlaciones principales.",
    "Sensibilidades QC y barcode descriptivas.",
    "PAM50: cinco grupos descriptivos.",
    "Kruskal-Wallis: cuatro grupos principales.",
    "Minimo operativo de cinco casos por grupo.",
    "Epsilon2 = max(0,(H-k+1)/(n-k)).",
    "BH: cuatro contrastes globales PAM50.",
    "Posthoc Wilcoxon: 24 contrastes exploratorios.",
    "Tamano efecto posthoc: rango biserial.",
    "Sin imputacion de datos faltantes.",
    "Sin seleccion retrospectiva de modelos.",
    "PAM50 deriva de expresion genica.",
    "Correlacion no demuestra exactitud celular.",
    "Asociaciones no ajustadas en esta etapa.",
    "Comparacion piloto descriptiva, no prueba de equivalencia.",
    "No se modifican referencias ni predicciones."
  ),
  file.path(out, "08_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "09_sessionInfo.txt")
)

# 10. Salida

cat("\n=== CORRELACIONES PRINCIPALES ===\n")

print(
  correlaciones[
    correlaciones$subset == "all_matched",
  ],
  row.names = FALSE
)

cat("\n=== SENSIBILIDADES ===\n")

print(
  correlaciones[
    correlaciones$subset != "all_matched",
  ],
  row.names = FALSE
)

cat("\n=== PILOTO VS ADICIONAL ===\n")

print(comparacion, row.names = FALSE)

cat("\n=== PAM50 PRINCIPAL ===\n")

print(
  pruebas_pam[
    pruebas_pam$subset == "all_matched",
  ],
  row.names = FALSE
)

cat("\n=== RESUMEN PAM50 ===\n")

print(
  resumen_pam[
    resumen_pam$subset == "all_matched",
  ],
  row.names = FALSE
)

if (is.data.frame(posthoc)) {

  cat("\n=== POSTHOC PAM50 ===\n")

  print(
    posthoc[order(posthoc$p_BH), ],
    row.names = FALSE
  )
}

cat("\n=== COBERTURA COVARIABLES ===\n")

print(cobertura, row.names = FALSE)

cat("\n=== FIGURAS GENERADAS ===\n")

print(list.files(fig))

cat("\nIntegridad final MD5: OK\n")

writeLines(
  "OK",
  file.path(out, "REV06ab_OK.txt")
)

cat("\n[REV06ab] COMPLETADO\n")