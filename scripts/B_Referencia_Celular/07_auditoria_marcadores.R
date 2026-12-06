# ============================================================
# B07 - Auditoria de Fold Change de la firma NNLS congelada
# ============================================================

options(stringsAsFactors = FALSE)

library(ggplot2)

base <- "docs/B_Referencia_Celular"

entrada <- file.path(
  base,
  "06_referencias_definitivas/03_marcadores_NNLS.csv"
)

referencia <- paste0(
  "data/processed/GSE176078/B/",
  "06_referencias_definitivas/",
  "01_referencias_congeladas.rds"
)

docs <- file.path(base, "07_auditoria_marcadores")

figs <- paste0(
  "figures/B_Referencia_Celular/",
  "07_auditoria_marcadores"
)

fuentes <- c(entrada, referencia)

stopifnot(all(file.exists(fuentes)))

hash_antes <- unname(tools::md5sum(fuentes))

for (p in c(docs, figs)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

marca <- file.path(docs, "B07_OK.txt")

if (file.exists(marca)) stop("B07 ya completado.")

# 1. Leer marcadores congelados -------------------------------

m <- read.csv(entrada)

ref <- readRDS(referencia)

stopifnot(
  nrow(m) == 450L,
  length(unique(m$gene)) == 450L,
  length(unique(m$celltype_major)) == 9L,
  all(table(m$celltype_major) == 50L),
  all(m$config_id == "U50_S4_N50"),
  setequal(m$gene, ref$NNLS$genes),
  all(m$SecondFC >= 2),
  all(m$deteccion >= 0.5),
  all(m$diferencia > 0),
  all(m$n_donantes >= 2),
  !any(m$mitocondrial),
  !any(m$ribosomal),
  all(is.finite(m$mean_relative)),
  all(is.finite(m$max_other)),
  all(m$mean_relative > 0),
  all(m$max_other >= 0)
)

# 2. Recalcular SecondFC -------------------------------------

fc <- ifelse(
  m$max_other == 0,
  Inf,
  m$mean_relative / m$max_other
)

stopifnot(
  isTRUE(all.equal(fc, m$SecondFC, tolerance = 1e-10))
)

# 3. Expresion en escala comparable --------------------------
# Expresion relativa multiplicada por un millon.

m$expresion_CPM <- m$mean_relative * 1e6

m$comparador_CPM <- m$max_other * 1e6

m$diferencia_CPM <- m$diferencia * 1e6

m$log2_SecondFC <- log2(m$SecondFC)

m$FC_infinito <- is.infinite(m$SecondFC)

m$FC_ge100 <- m$SecondFC >= 100

m$denominador_lt1_CPM <- m$comparador_CPM < 1

m$objetivo_lt10_CPM <- m$expresion_CPM < 10

m$deteccion_lt75 <- m$deteccion < 0.75

m$donantes_detectados <- round(
  m$deteccion * m$n_donantes
)

# Alerta exploratoria: FC extremo y expresion objetivo baja.
# No se usa como criterio de exclusion.

m$alerta_FC <- (
  m$FC_ge100 &
  m$objetivo_lt10_CPM
)

m$alerta <- (
  m$FC_infinito |
  m$alerta_FC |
  m$deteccion_lt75
)

# 4. Resumen por tipo celular --------------------------------

resumen <- do.call(
  rbind,
  lapply(
    split(m, m$celltype_major),
    function(x) {

      data.frame(
        celltype_major = x$celltype_major[1],
        n_marcadores = nrow(x),
        n_donantes = unique(x$n_donantes)[1],
        FC_mediano = median(x$SecondFC),
        FC_maximo = max(x$SecondFC),
        FC_infinitos = sum(x$FC_infinito),
        FC_ge100 = sum(x$FC_ge100),
        denominador_lt1_CPM =
          sum(x$denominador_lt1_CPM),
        objetivo_lt10_CPM =
          sum(x$objetivo_lt10_CPM),
        deteccion_lt75 = sum(x$deteccion_lt75),
        expresion_mediana_CPM =
          median(x$expresion_CPM),
        diferencia_mediana_CPM =
          median(x$diferencia_CPM),
        alertas_FC = sum(x$alerta_FC),
        marcadores_con_alertas = sum(x$alerta)
      )
    }
  )
)

rownames(resumen) <- NULL

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(m, "01_auditoria_450_marcadores.csv")

guardar(resumen, "02_resumen_por_tipo.csv")

guardar(
  m[m$alerta, ],
  "03_marcadores_con_alertas.csv"
)

guardar(
  m[m$celltype_major %in%
      c("B-cells", "Plasmablasts", "Myeloid"), ],
  "04_marcadores_inmunitarios.csv"
)

# 5. Comparacion de Fold Change y expresion ------------------

tema <- theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

# Limite exclusivamente visual para mostrar FC infinito.

m$FC_visual <- pmin(
  m$log2_SecondFC,
  20
)

p1 <- ggplot(
  m,
  aes(
    log10(expresion_CPM),
    FC_visual,
    color = alerta_FC,
    shape = FC_infinito
  )
) +

  geom_point(size = 2, alpha = 0.8) +

  geom_hline(
    yintercept = log2(100),
    linetype = "dashed"
  ) +

  geom_vline(
    xintercept = log10(10),
    linetype = "dashed"
  ) +

  facet_wrap(~celltype_major, ncol = 3) +

  scale_color_manual(
    values = c(
      "TRUE" = "#B2182B",
      "FALSE" = "#347B91"
    )
  ) +

  labs(
    title = "Fold Change frente a expresion del marcador",
    subtitle = "450 marcadores NNLS congelados",
    x = "log10 expresion media (CPM)",
    y = "log2 SecondFC (limite visual 20)",
    color = "FC extremo y baja expresion",
    shape = "FC infinito",
    caption = "Umbrales exploratorios; no se excluyen genes."
  ) +

  tema

# 6. Cobertura entre donantes --------------------------------

p2 <- ggplot(
  m,
  aes(celltype_major, 100 * deteccion)
) +

  geom_boxplot(
    fill = "#BDD9E2",
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.15,
    height = 0,
    size = 1.3,
    alpha = 0.5,
    color = "#347B91"
  ) +

  geom_hline(
    yintercept = 75,
    linetype = "dashed"
  ) +

  coord_flip() +

  labs(
    title = "Deteccion de marcadores entre donantes",
    subtitle = "Perfiles TRAIN con al menos 50 celulas",
    x = NULL,
    y = "Perfiles con expresion detectable (%)"
  ) +

  tema

# 7. Diferencia absoluta de expresion ------------------------

p3 <- ggplot(
  m,
  aes(celltype_major, diferencia_CPM)
) +

  geom_boxplot(
    fill = "#B9DCCF",
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.15,
    size = 1.2,
    alpha = 0.5,
    color = "#438C78"
  ) +

  scale_y_log10() +

  coord_flip() +

  labs(
    title = "Diferencia absoluta de expresion",
    subtitle = "Criterio principal del ranking NNLS",
    x = NULL,
    y = "Diferencia en CPM (escala log10)"
  ) +

  tema

# 8. Guardar figuras -----------------------------------------

graficos <- list(
  "01_FC_vs_expresion" = p1,
  "02_deteccion_por_donante" = p2,
  "03_diferencia_absoluta" = p3
)

for (nombre in names(graficos)) {

  for (ext in c("png", "pdf")) {

    ggsave(
      file.path(figs, paste0(nombre, ".", ext)),
      graficos[[nombre]],
      width = 12,
      height = ifelse(nombre == names(graficos)[1], 10, 7),
      dpi = 300,
      bg = "white"
    )
  }
}

# 9. Auditoria final -----------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(identical(hash_antes, hash_despues))

guardar(
  data.frame(
    archivo = fuentes,
    md5_antes = hash_antes,
    md5_despues = hash_despues,
    intacto = hash_antes == hash_despues
  ),
  "05_integridad_fuentes.csv"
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
  "06_inventario_figuras.csv"
)

controles <- data.frame(
  indicador = c(
    "Marcadores_auditados",
    "Tipos_celulares",
    "FC_infinitos",
    "FC_ge100",
    "Denominador_lt1_CPM",
    "Objetivo_lt10_CPM",
    "FC_extremo_expresion_baja",
    "Deteccion_lt75",
    "Marcadores_con_alertas",
    "Marcadores_eliminados",
    "Referencias_modificadas",
    "Figuras"
  ),
  valor = c(
    nrow(m),
    nrow(resumen),
    sum(m$FC_infinito),
    sum(m$FC_ge100),
    sum(m$denominador_lt1_CPM),
    sum(m$objetivo_lt10_CPM),
    sum(m$alerta_FC),
    sum(m$deteccion_lt75),
    sum(m$alerta),
    0L,
    0L,
    length(archivos)
  )
)

guardar(controles, "07_controles_B07.csv")

writeLines(
  c(
    "# B07 - Auditoria de marcadores NNLS",
    "",
    "Se utiliza exclusivamente la firma congelada TRAIN.",
    "Se recalcula SecondFC y se conserva el ranking.",
    "CPM corresponde a expresion relativa por un millon.",
    "No representa TPM ni abundancia absoluta de RNA.",
    "",
    "Umbrales exploratorios:",
    "- SecondFC >=100.",
    "- Denominador menor a 1 CPM.",
    "- Expresion objetivo menor a 10 CPM.",
    "- Deteccion menor al 75% de perfiles elegibles.",
    "",
    "Los umbrales son diagnosticos post-hoc.",
    "No constituyen pruebas de significancia.",
    "No se elimina ni sustituye ningun marcador.",
    "No se modifica NNLS ni MuSiC.",
    "No se reajusta utilizando TEST."
  ),
  file.path(docs, "08_metodologia.md")
)

writeLines(
  trimws(capture.output(sessionInfo()), which = "right"),
  file.path(docs, "09_sessionInfo.txt")
)

cat("\n=== B07 - AUDITORIA DE MARCADORES ===\n\n")

print(controles, row.names = FALSE)

cat("\n--- RESUMEN POR TIPO ---\n")

print(resumen, row.names = FALSE)

cat("\n--- MARCADORES B-CELLS: TOP 10 ---\n")

print(
  head(
    m[m$celltype_major == "B-cells",
      c("gene", "rank", "SecondFC",
        "expresion_CPM", "comparador_CPM",
        "deteccion", "alerta")],
    10
  ),
  row.names = FALSE
)

writeLines("OK", marca)

cat("\n[B07] COMPLETADO\n")
