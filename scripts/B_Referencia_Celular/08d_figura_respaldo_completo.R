# Figura final de respaldo diferencial.
# Utiliza resultados existentes de B08c.
# No recalcula DESeq2.

library(ggplot2)

fuente <- paste0(
  "docs/B_Referencia_Celular/08_DESeq2/",
  "03_respaldo_marcadores/",
  "02_resumen_450_marcadores.csv"
)

figs <- paste0(
  "figures/B_Referencia_Celular/08_DESeq2/",
  "03_respaldo_marcadores"
)

stopifnot(
  file.exists(fuente),
  dir.exists(figs)
)

hash_antes <- tools::md5sum(fuente)

d <- read.csv(
  fuente,
  stringsAsFactors = FALSE
)

x <- d[d$n_elegibles > 0, ]

stopifnot(
  nrow(d) == 450,
  nrow(x) == 400,
  all(x$n_elegibles == 7),
  all(table(x$celltype_major) == 50),
  all(is.finite(x$porcentaje_respaldo)),
  all(x$porcentaje_respaldo >= 0),
  all(x$porcentaje_respaldo <= 100)
)

tipos <- c(
  "B-cells",
  "CAFs",
  "Cancer Epithelial",
  "Endothelial",
  "Myeloid",
  "Plasmablasts",
  "PVL",
  "T-cells"
)

# Resumir respaldo completo por poblacion.

res <- do.call(
  rbind,
  lapply(tipos, function(t) {

    z <- x[x$celltype_major == t, ]

    completos <- sum(
      abs(z$porcentaje_respaldo - 100) < 1e-8
    )

    data.frame(
      tipo = t,
      total = nrow(z),
      completo = completos,
      no_completo = nrow(z) - completos,
      porcentaje = 100 * completos / nrow(z)
    )
  })
)

stopifnot(
  sum(res$total) == 400,
  sum(res$completo) == 326
)

res$tipo <- factor(
  res$tipo,
  levels = tipos
)

# Construir segmentos de las barras.

barras <- rbind(
  data.frame(
    tipo = res$tipo,
    inicio = 0,
    fin = res$completo,
    cantidad = res$completo,
    estado = "Completo (7/7)"
  ),
  data.frame(
    tipo = res$tipo,
    inicio = res$completo,
    fin = res$total,
    cantidad = res$no_completo,
    estado = "No completo (0-6/7)"
  )
)

barras <- barras[barras$cantidad > 0, ]

barras$estado <- factor(
  barras$estado,
  levels = c(
    "Completo (7/7)",
    "No completo (0-6/7)"
  )
)

barras$posicion <- (
  barras$inicio + barras$fin
) / 2

# Figura definitiva.

p <- ggplot(
  barras,
  aes(y = tipo)
) +
  geom_tile(
    aes(
      x = posicion,
      width = cantidad,
      fill = estado
    ),
    height = 0.65,
    colour = "white",
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      x = posicion,
      label = cantidad,
      colour = estado
    ),
    size = 4.2,
    fontface = "bold",
    show.legend = FALSE
  ) +
  geom_text(
    data = res,
    aes(
      x = 53,
      y = tipo,
      label = paste0(porcentaje, "%")
    ),
    inherit.aes = FALSE,
    size = 4.3,
    fontface = "bold",
    colour = "#23434D"
  ) +
  scale_fill_manual(
    values = c(
      "Completo (7/7)" = "#347B91",
      "No completo (0-6/7)" = "#BDD9E2"
    )
  ) +
  scale_colour_manual(
    values = c(
      "Completo (7/7)" = "#FFFFFF",
      "No completo (0-6/7)" = "#23434D"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 50, 10),
    limits = c(0, 57),
    expand = expansion(mult = 0)
  ) +
  labs(
    title = "Respaldo diferencial de los marcadores NNLS",
    subtitle = paste0(
      "50 marcadores por poblacion; ",
      "siete contrastes elegibles"
    ),
    x = "Numero de marcadores",
    y = NULL,
    fill = NULL,
    caption = paste0(
      "326/400 marcadores con respaldo completo (81,5%).\n",
      "Normal Epithelial: no evaluable."
    )
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17
    ),
    plot.subtitle = element_text(size = 13),
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 13),
    legend.position = "top",
    legend.text = element_text(size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 10,
      hjust = 0
    ),
    plot.margin = margin(15, 20, 12, 12)
  )

# Guardar con nombre propio.
# No sobrescribir el boxplot anterior.

for (ext in c("png", "pdf")) {

  destino <- file.path(
    figs,
    paste0("04_respaldo_completo_marcadores.", ext)
  )

  ggsave(
    filename = destino,
    plot = p,
    width = 12,
    height = 7,
    dpi = 300,
    bg = "white"
  )

  cat("Figura guardada:", destino, "\n")
}

stopifnot(
  identical(
    hash_antes,
    tools::md5sum(fuente)
  )
)

print(res)

cat("\nIntegridad de datos: OK\n")
cat("[FIGURA_5_FINAL] COMPLETADA\n")