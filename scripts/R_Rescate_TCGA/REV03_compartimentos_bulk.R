# REV03: compartimentos celulares en bulk real.
# Reutiliza predicciones existentes.
# No ajusta modelos ni modifica referencias.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(ggplot2))

out <- "docs/Revision_Final/REV03_compartimentos"

fig <- file.path(out, "figuras")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)

f <- c(
  TCGA = paste0(
    "data/processed/TCGA_BRCA/15_piloto/",
    "03_resultados_piloto.rds"
  ),
  GSE = paste0(
    "data/processed/GSE255359/R06_deconvolucion/",
    "03_resultados_consolidados.rds"
  ),
  TEST = paste0(
    "docs/R_Rescate_TCGA/03a_diagnostico_compartimentos/",
    "02_metricas_por_compartimento.csv"
  ),
  mapa_original = paste0(
    "scripts/R_Rescate_TCGA/",
    "R03a_diagnostico_compartimentos.R"
  )
)

stopifnot(all(file.exists(f)))

md5 <- tools::md5sum(f)

# 1. Mismo mapa de R03a

map <- c(
  "Cancer Epithelial" = "Epithelial",
  "Normal Epithelial" = "Epithelial",
  "CAFs" = "Stromal",
  "Endothelial" = "Stromal",
  "PVL" = "Stromal",
  "B-cells" = "Lymphoid",
  "T-cells" = "Lymphoid",
  "Plasmablasts" = "Lymphoid",
  "Myeloid" = "Myeloid"
)

# Comprobar el mapa contra la definicion original.

codigo <- readLines(
  f[["mapa_original"]],
  warn = FALSE
)

linea <- grep(
  "^map\\s*<-",
  codigo,
  value = TRUE
)

stopifnot(length(linea) == 1L)

entorno <- new.env()

eval(parse(text = linea), envir = entorno)

stopifnot(
  identical(map, entorno$map)
)

tipos <- names(map)

compartimentos <- c(
  "Epithelial",
  "Stromal",
  "Lymphoid",
  "Myeloid"
)

# 2. Recuperar predicciones

tcga <- readRDS(f[["TCGA"]])

geo <- readRDS(f[["GSE"]])

matrices <- list(
  TCGA_MuSiC = t(tcga$P$MuSiC_counts),
  TCGA_NNLS = t(tcga$P$NNLS425_counts),
  GSE_MuSiC = as.matrix(geo$MuSiC),
  GSE_NNLS = as.matrix(geo$NNLS)
)

validar <- function(P, n) {

  stopifnot(
    nrow(P) == n,
    ncol(P) == 9L,
    setequal(colnames(P), tipos),
    !is.null(rownames(P)),
    !anyDuplicated(rownames(P)),
    all(is.finite(P)),
    all(P >= 0),
    all(abs(rowSums(P) - 1) < 1e-6)
  )

  P[, tipos, drop = FALSE]
}

for (nm in names(matrices)) {

  n <- if (startsWith(nm, "TCGA")) 50L else 76L

  matrices[[nm]] <- validar(
    matrices[[nm]], n
  )
}

# Alinear muestras por identificador, no por posicion.

for (ds in c("TCGA", "GSE")) {

  m <- paste0(ds, "_MuSiC")

  n <- paste0(ds, "_NNLS")

  stopifnot(
    setequal(
      rownames(matrices[[m]]),
      rownames(matrices[[n]])
    )
  )

  matrices[[n]] <- matrices[[n]][
    rownames(matrices[[m]]),
    ,
    drop = FALSE
  ]
}

# 3. Agregar predicciones

agrupar <- function(P) {

  Q <- sapply(
    compartimentos,
    function(k) {

      rowSums(
        P[, names(map)[map == k], drop = FALSE]
      )
    }
  )

  rownames(Q) <- rownames(P)

  stopifnot(
    all(abs(rowSums(Q) - 1) < 1e-6)
  )

  Q
}

agregadas <- lapply(matrices, agrupar)

identificar <- function(nm) {

  c(
    dataset = if (startsWith(nm, "TCGA")) {
      "TCGA-BRCA"
    } else {
      "GSE255359"
    },

    metodo = if (endsWith(nm, "MuSiC")) {
      "MuSiC"
    } else {
      "NNLS"
    }
  )
}

largo <- do.call(
  rbind,
  lapply(names(agregadas), function(nm) {

    P <- agregadas[[nm]]

    id <- identificar(nm)

    data.frame(
      dataset = unname(id["dataset"]),
      metodo = unname(id["metodo"]),
      muestra = rep(rownames(P), times = 4),
      compartimento = rep(
        colnames(P), each = nrow(P)
      ),
      proporcion = as.vector(P)
    )
  })
)

write.csv(
  largo,
  file.path(out, "01_proporciones_compartimentos.csv"),
  row.names = FALSE
)

# 4. Resumen descriptivo

resumen <- do.call(
  rbind,
  lapply(names(agregadas), function(nm) {

    P <- agregadas[[nm]]

    id <- identificar(nm)

    data.frame(
      dataset = unname(id["dataset"]),
      metodo = unname(id["metodo"]),
      compartimento = colnames(P),
      n = nrow(P),
      media_pct = 100 * colMeans(P),
      mediana_pct = 100 * apply(P, 2, median),
      Q1_pct = 100 * apply(
        P, 2, quantile, probs = 0.25
      ),
      Q3_pct = 100 * apply(
        P, 2, quantile, probs = 0.75
      )
    )
  })
)

write.csv(
  resumen,
  file.path(out, "02_resumen_compartimentos.csv"),
  row.names = FALSE
)

# 5. Concordancia por compartimento

cor_segura <- function(x, y) {

  if (sd(x) == 0 || sd(y) == 0) {
    return(NA_real_)
  }

  cor(x, y, method = "spearman")
}

concordancia <- do.call(
  rbind,
  lapply(c("TCGA", "GSE"), function(ds) {

    M <- agregadas[[paste0(ds, "_MuSiC")]]

    N <- agregadas[[paste0(ds, "_NNLS")]]

    do.call(
      rbind,
      lapply(compartimentos, function(k) {

        data.frame(
          dataset = if (ds == "TCGA") {
            "TCGA-BRCA"
          } else {
            "GSE255359"
          },
          compartimento = k,
          n = nrow(M),
          Spearman = cor_segura(M[, k], N[, k]),
          diferencia_absoluta_media_pp =
            100 * mean(abs(M[, k] - N[, k])),
          diferencia_media_pp =
            100 * mean(M[, k] - N[, k])
        )
      })
    )
  })
)

write.csv(
  concordancia,
  file.path(out, "03_concordancia_compartimentos.csv"),
  row.names = FALSE
)

# 6. Distancia de variacion total
# Comparar los mismos metodos y unidades.

distancias <- do.call(
  rbind,
  lapply(c("TCGA", "GSE"), function(ds) {

    m <- paste0(ds, "_MuSiC")
    n <- paste0(ds, "_NNLS")

    tv9 <- rowSums(
      abs(matrices[[m]] - matrices[[n]])
    ) / 2

    tv4 <- rowSums(
      abs(agregadas[[m]] - agregadas[[n]])
    ) / 2

    # La agregacion no puede incrementar TV.

    stopifnot(all(tv4 <= tv9 + 1e-10))

    data.frame(
      dataset = if (ds == "TCGA") {
        "TCGA-BRCA"
      } else {
        "GSE255359"
      },
      muestra = rownames(matrices[[m]]),
      TV_9_tipos = tv9,
      TV_4_compartimentos = tv4,
      reduccion_TV = tv9 - tv4
    )
  })
)

write.csv(
  distancias,
  file.path(out, "04_distancias_composicionales.csv"),
  row.names = FALSE
)

dist_resumen <- do.call(
  rbind,
  lapply(
    split(distancias, distancias$dataset),
    function(x) {

      data.frame(
        dataset = x$dataset[1],
        n = nrow(x),
        mediana_TV9 = median(x$TV_9_tipos),
        mediana_TV4 =
          median(x$TV_4_compartimentos),
        mediana_reduccion =
          median(x$reduccion_TV)
      )
    }
  )
)

write.csv(
  dist_resumen,
  file.path(out, "05_resumen_distancias.csv"),
  row.names = FALSE
)

# 7. Correccion de estimaciones nulas
# Mismo umbral para ambos datasets.

umbral <- 1e-8

ceros <- do.call(
  rbind,
  lapply(names(matrices), function(nm) {

    P <- matrices[[nm]]

    id <- identificar(nm)

    data.frame(
      dataset = unname(id["dataset"]),
      metodo = unname(id["metodo"]),
      tipo_celular = colnames(P),
      n = nrow(P),
      cero_exacto = colSums(P == 0),
      cero_operativo = colSums(P <= umbral),
      porcentaje_cero_operativo =
        100 * colMeans(P <= umbral)
    )
  })
)

write.csv(
  ceros,
  file.path(out, "06_ceros_umbral_comun.csv"),
  row.names = FALSE
)

# 8. Figuras

tema <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

colores <- c(
  Epithelial = "#B7794D",
  Stromal = "#7864B3",
  Lymphoid = "#419B83",
  Myeloid = "#6487B5"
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
  resumen,
  aes(metodo, media_pct, fill = compartimento)
) +
  geom_col(width = 0.65) +
  facet_wrap(~dataset) +
  scale_fill_manual(values = colores) +
  labs(
    title = "Composicion celular por compartimentos",
    subtitle = "Predicciones existentes, sin reajuste",
    x = NULL,
    y = "Proporcion media estimada (%)",
    fill = "Compartimento"
  ) +
  tema

guardar(p1, "REV03_F01_composicion", 9, 6)

p2 <- ggplot(
  largo,
  aes(metodo, 100 * proporcion, fill = metodo)
) +
  geom_boxplot(outlier.alpha = 0.4) +
  facet_grid(dataset ~ compartimento) +
  labs(
    title = "Distribucion de compartimentos celulares",
    x = NULL,
    y = "Proporcion estimada (%)"
  ) +
  tema

guardar(p2, "REV03_F02_distribuciones", 12, 7)

tv_plot <- rbind(
  data.frame(
    dataset = distancias$dataset,
    agrupacion = "9 tipos",
    TV = distancias$TV_9_tipos
  ),
  data.frame(
    dataset = distancias$dataset,
    agrupacion = "4 compartimentos",
    TV = distancias$TV_4_compartimentos
  )
)

p3 <- ggplot(
  tv_plot,
  aes(agrupacion, TV, fill = agrupacion)
) +
  geom_boxplot() +
  facet_wrap(~dataset) +
  labs(
    title = "Distancia composicional entre metodos",
    subtitle = "La agregacion reduce o mantiene TV por definicion",
    x = NULL,
    y = "Distancia de variacion total"
  ) +
  tema

guardar(p3, "REV03_F03_distancias", 9, 6)

# 9. Composicion individual por muestra
# Orden fijo por identificador.

largo$muestra <- factor(
  largo$muestra,
  levels = sort(unique(largo$muestra))
)

p4 <- ggplot(
  largo,
  aes(muestra, proporcion * 100, fill = compartimento)
) +
  geom_col(width = 1) +
  facet_grid(
    dataset ~ metodo,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_manual(values = colores) +
  labs(
    title = "Composicion estimada por muestra",
    x = "Muestras",
    y = "Proporcion estimada (%)",
    fill = "Compartimento"
  ) +
  tema +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )

guardar(p4, "REV03_F04_composicion_individual", 13, 8)

# 10. Trazabilidad

stopifnot(
  identical(md5, tools::md5sum(f))
)

write.csv(
  data.frame(
    path = unname(f),
    md5 = unname(md5)
  ),
  file.path(out, "07_integridad.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "# REV03 - Compartimentos celulares",
    "",
    "Mismo mapa de cuatro compartimentos de R03a.",
    "Se reutilizan predicciones congeladas.",
    "TCGA: piloto de 50 muestras.",
    "GSE255359: 76 muestras BASE.",
    "Ambos datasets: escenarios con conteos.",
    "Umbral comun para ceros operativos: <= 1e-8.",
    "Agrupar reduce o mantiene TV matematicamente.",
    "Menor TV no demuestra mayor exactitud biologica.",
    "Analisis retrospectivo y exploratorio.",
    "No se cambian modelos ni firmas."
  ),
  file.path(out, "08_metodologia.md")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "09_sessionInfo.txt")
)

cat("\n=== COMPOSICION MEDIA POR COMPARTIMENTO ===\n")
print(resumen, row.names = FALSE)

cat("\n=== CONCORDANCIA ===\n")
print(concordancia, row.names = FALSE)

cat("\n=== DISTANCIAS 9 VS 4 ===\n")
print(dist_resumen, row.names = FALSE)

cat("\n=== CEROS CON UMBRAL COMUN ===\n")
print(
  aggregate(
    cbind(cero_exacto, cero_operativo) ~
      dataset + metodo,
    ceros,
    sum
  ),
  row.names = FALSE
)

cat("\nIntegridad MD5: OK\n")
cat("\n[REV03] COMPLETADO\n")