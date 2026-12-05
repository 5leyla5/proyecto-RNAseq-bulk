# Entrega parcial 2 - Informe HTML reproducible.
# Ejecutar desde la raiz del repositorio.

options(stringsAsFactors = FALSE)

paquetes <- c(
  "rmarkdown",
  "knitr",
  "base64enc",
  "ggplot2"
)

faltantes <- paquetes[
  !vapply(
    paquetes,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(faltantes)) {
  stop(
    "Paquetes faltantes: ",
    paste(faltantes, collapse = ", ")
  )
}

stopifnot(file.exists("README.md"))

raiz <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

carpeta <- file.path(
  raiz,
  "docs/Entrega_2"
)

entrada <- file.path(
  carpeta,
  "Informe_Entrega_2.Rmd"
)

css <- file.path(
  carpeta,
  "estilo_informe.css"
)

salida <- file.path(
  carpeta,
  "Informe_Entrega_2.html"
)

assets <- file.path(carpeta, "assets")

dir.create(
  assets,
  showWarnings = FALSE
)

# 1. Figura de validacion interna LODO

cat("\n[1/4] Generando figura LODO\n")

library(ggplot2)

metricas <- read.csv(
  file.path(
    raiz,
    paste0(
      "docs/B_Referencia_Celular/",
      "06_referencias_definitivas/",
      "04_metricas_internas.csv"
    )
  )
)

z <- metricas[
  metricas$evaluation == "simulated",
  ,
  drop = FALSE
]

metodos <- c("BASE", "U50_S4_N50", "MuSiC")

z <- z[
  match(metodos, z$config_id),
  ,
  drop = FALSE
]

stopifnot(
  nrow(z) == 3L,
  !anyNA(z$MAE),
  !anyNA(z$RMSE)
)

graf <- rbind(
  data.frame(
    Metodo = c("Basal", "NNLS", "MuSiC"),
    Metrica = "MAE",
    Error = z$MAE * 100
  ),
  data.frame(
    Metodo = c("Basal", "NNLS", "MuSiC"),
    Metrica = "RMSE",
    Error = z$RMSE * 100
  )
)

graf$Metodo <- factor(
  graf$Metodo,
  levels = c("Basal", "NNLS", "MuSiC")
)

g <- ggplot(
  graf,
  aes(
    x = Metodo,
    y = Error,
    fill = Metrica
  )
) +
  geom_col(
    position = position_dodge(0.75),
    width = 0.65
  ) +
  geom_text(
    aes(label = sprintf("%.2f", Error)),
    position = position_dodge(0.75),
    vjust = -0.4,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(
      "MAE" = "#377EB8",
      "RMSE" = "#8799B2"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 17)
  ) +
  labs(
    title = "Validacion interna LODO",
    subtitle = "540 mezclas simuladas de donantes TRAIN",
    x = NULL,
    y = "Error (puntos porcentuales)",
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

lodo <- file.path(
  assets,
  "comparacion_LODO.png"
)

ggsave(
  lodo,
  g,
  width = 8,
  height = 4,
  dpi = 300,
  bg = "white"
)

# 2. Imagenes existentes

imagenes <- c(
  FIGURA_UMAP = file.path(
    raiz,
    paste0(
      "figures/A_Analisis_SingleCell/",
      "08_comparacion_resoluciones/",
      "windows_20261204_112143_2880/",
      "08a_umap_r0.2.png"
    )
  ),
  FIGURA_LODO = lodo,
  FIGURA_COMPOSICION = file.path(
    raiz,
    paste0(
      "figures/C_Pseudobulk_Deconvolucion/",
      "06b_figuras_conclusiones/",
      "01_composicion_natural.png"
    )
  ),
  FIGURA_QC_BULK = file.path(
    raiz,
    paste0(
      "figures/E_Analisis_Bulk/",
      "11_auditoria_atipicos/",
      "01_genes_vs_protein_coding.png"
    )
  )
)

stopifnot(
  all(file.exists(imagenes)),
  all(file.exists(c(entrada, css)))
)

# Deteccion de Pandoc

if (!rmarkdown::pandoc_available(version = "2.8")) {

  candidatos <- c(
    Sys.getenv("RSTUDIO_PANDOC"),
    file.path(
      Sys.getenv("ProgramFiles"),
      "Positron/resources/app/quarto/bin/tools"
    ),
    file.path(
      Sys.getenv("LOCALAPPDATA"),
      "Programs/Positron/resources/app/quarto/bin/tools"
    ),
    file.path(
      Sys.getenv("ProgramFiles"),
      "Quarto/bin/tools"
    )
  )

  candidatos <- unique(
    candidatos[nzchar(candidatos)]
  )

  for (p in candidatos) {

    ejecutable <- if (.Platform$OS.type == "windows") {
      "pandoc.exe"
    } else {
      "pandoc"
    }

    if (file.exists(file.path(p, ejecutable))) {

      Sys.setenv(RSTUDIO_PANDOC = p)

      rmarkdown::find_pandoc(cache = FALSE)

      if (rmarkdown::pandoc_available(version = "2.8")) {
        break
      }
    }
  }
}

if (!rmarkdown::pandoc_available(version = "2.8")) {
  stop("Se requiere Pandoc >= 2.8.")
}

cat(
  "Pandoc:",
  as.character(rmarkdown::pandoc_version()),
  "\n"
)

# 3. Renderizar fragmento

cat("\n[2/4] Renderizando R Markdown\n")

tmp <- tempfile("entrega2_")

dir.create(tmp)

fragmento <- rmarkdown::render(
  input = entrada,
  output_format = rmarkdown::html_fragment(),
  output_file = "fragmento.html",
  output_dir = tmp,
  knit_root_dir = raiz,
  envir = new.env(parent = globalenv()),
  quiet = FALSE
)

texto <- paste(
  readLines(
    fragmento,
    encoding = "UTF-8",
    warn = FALSE
  ),
  collapse = "\n"
)

# 4. Incrustar figuras despues de Pandoc

cat("\n[3/4] Incrustando imagenes PNG\n")

alturas <- c(
  FIGURA_UMAP = "8.2cm",
  FIGURA_LODO = "7.2cm",
  FIGURA_COMPOSICION = "5.7cm",
  FIGURA_QC_BULK = "6.2cm"
)

for (id in names(imagenes)) {

  marca <- paste0(
    "<!-- ",
    id,
    " -->"
  )

  if (!grepl(marca, texto, fixed = TRUE)) {
    stop("Marcador no encontrado: ", marca)
  }

  con <- file(
    imagenes[[id]],
    open = "rb"
  )

  firma <- readBin(
    con,
    what = "raw",
    n = 8L
  )

  close(con)

  stopifnot(
    identical(
      firma,
      as.raw(c(
        0x89, 0x50, 0x4E, 0x47,
        0x0D, 0x0A, 0x1A, 0x0A
      ))
    )
  )

  uri <- base64enc::dataURI(
    file = imagenes[[id]],
    mime = "image/png"
  )

  etiqueta <- paste0(
    '<img src="',
    uri,
    '" alt="',
    id,
    '" style="max-height:',
    alturas[[id]],
    ';max-width:100%;height:auto;" />'
  )

  texto <- sub(
    marca,
    etiqueta,
    texto,
    fixed = TRUE
  )
}

# 5. HTML autonomo

cat("\n[4/4] Guardando informe final\n")

estilos <- paste(
  readLines(
    css,
    encoding = "UTF-8",
    warn = FALSE
  ),
  collapse = "\n"
)

html <- paste0(
  '<!DOCTYPE html>\n',
  '<html lang="es">\n<head>\n',
  '<meta charset="UTF-8">\n',
  '<meta name="viewport" ',
  'content="width=device-width, initial-scale=1">\n',
  '<title>Bioinformatica II - Entrega parcial 2</title>\n',
  '<style>\n',
  estilos,
  '\n</style>\n</head>\n<body>\n',
  '<main class="main-container">\n',
  texto,
  '\n</main>\n</body>\n</html>'
)

writeLines(
  enc2utf8(html),
  salida,
  useBytes = TRUE
)

stopifnot(
  file.exists(salida),
  file.info(salida)$size > 10000,
  !grepl(
    "<!-- FIGURA_",
    html,
    fixed = TRUE
  )
)

n_img <- lengths(
  regmatches(
    html,
    gregexpr(
      "data:image/png;base64,",
      html,
      fixed = TRUE
    )
  )
)

stopifnot(n_img == 4L)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(
    carpeta,
    "sessionInfo.txt"
  )
)

cat("\n=== INFORME ENTREGA 2 ===\n")
cat("Archivo:", salida, "\n")
cat("Imagenes incrustadas:", n_img, "\n")
cat("Tamano:", file.info(salida)$size, "bytes\n")
cat("Revision de impresion A4: pendiente\n")
cat("[ENTREGA 2] HTML COMPLETADO\n")
