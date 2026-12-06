# ============================================================
# BIOINFORMATICA II - PROYECTO RNA-SEQ BULK
# D06 - Bootstrap pareado por donante
# ============================================================

options(stringsAsFactors = FALSE)

inicio <- Sys.time()

stopifnot(file.exists("README.md"))

raiz <- "docs/D_Evaluacion_Independiente"

docs <- file.path(
  raiz,
  "06_bootstrap_donantes"
)

figuras <- paste0(
  "figures/D_Evaluacion_Independiente/",
  "06_bootstrap_donantes"
)

# 1. Fuentes --------------------------------------------------

fuentes <- c(

  protocolo = file.path(
    raiz,
    "01_protocolo/02_protocolo_congelado.rds"
  ),

  metricas_donante = file.path(
    raiz,
    "03_metricas_globales/02_metricas_por_donante.csv"
  ),

  contraste_D03 = file.path(
    raiz,
    "03_metricas_globales/03_contraste_primario_descriptivo.csv"
  ),

  contraste_D04 = file.path(
    raiz,
    "04_evaluacion_desagregada/07_contraste_pareado_donante.csv"
  ),

  control_D05 = file.path(
    raiz,
    "05_correlaciones_ausencias/D05_OK.txt"
  )
)

stopifnot(
  all(file.exists(fuentes)),
  identical(
    trimws(readLines(fuentes["control_D05"])),
    "OK"
  )
)

hash_antes <- unname(tools::md5sum(fuentes))

protocolo <- readRDS(fuentes["protocolo"])

metricas <- read.csv(
  fuentes["metricas_donante"]
)

contraste_D03 <- read.csv(
  fuentes["contraste_D03"]
)

contraste_D04 <- read.csv(
  fuentes["contraste_D04"]
)

# 2. Verificar protocolo congelado ----------------------------

stopifnot(

  identical(
    protocolo$metodo_principal,
    "MuSiC"
  ),

  identical(
    protocolo$comparador,
    "BASE"
  ),

  identical(
    protocolo$metrica_primaria,
    "MAE"
  ),

  identical(
    protocolo$verdad_principal,
    "fraccion_celular"
  ),

  identical(
    protocolo$bootstrap_unidad,
    "donante_pareado"
  ),

  identical(
    protocolo$bootstrap_B,
    10000L
  ),

  identical(
    protocolo$bootstrap_seed,
    20261206L
  ),

  identical(
    protocolo$nivel_confianza,
    0.95
  ),

  identical(
    protocolo$ajuste_TEST_permitido,
    FALSE
  )
)

# 3. Seleccionar evaluacion primaria --------------------------

primario <- metricas[

  metricas$evaluacion == "simulated" &
    metricas$verdad == "fraccion_celular",

  ,
  drop = FALSE
]

stopifnot(
  nrow(primario) == 24L,
  setequal(
    primario$Patient,
    protocolo$donantes_test
  ),
  setequal(
    primario$config_id,
    protocolo$metodos
  ),
  !anyDuplicated(
    primario[c("Patient", "config_id")]
  ),
  all(table(primario$Patient) == 3L),
  all(is.finite(primario$MAE_pp))
)

# 4. Construir diferencias pareadas ---------------------------

extraer <- function(metodo, nombre) {

  tabla <- primario[

    primario$config_id == metodo,

    c("Patient", "MAE_pp"),

    drop = FALSE
  ]

  names(tabla)[2] <- nombre

  stopifnot(nrow(tabla) == 8L)

  tabla
}

basal <- extraer(
  "BASE",
  "MAE_basal_pp"
)

music <- extraer(
  "MuSiC",
  "MAE_MuSiC_pp"
)

nnls <- extraer(
  "U50_S4_N50",
  "MAE_NNLS_pp"
)

pareados <- Reduce(
  function(x, y) merge(x, y, by = "Patient"),
  list(basal, music, nnls)
)

pareados <- pareados[
  order(pareados$Patient),
  ,
  drop = FALSE
]

pareados$delta_MuSiC_pp <- (

  pareados$MAE_MuSiC_pp -
    pareados$MAE_basal_pp
)

pareados$delta_NNLS_pp <- (

  pareados$MAE_NNLS_pp -
    pareados$MAE_basal_pp
)

stopifnot(
  nrow(pareados) == 8L,
  !anyDuplicated(pareados$Patient),
  !anyNA(pareados)
)

delta_observado <- mean(
  pareados$delta_MuSiC_pp
)

delta_nnls <- mean(
  pareados$delta_NNLS_pp
)

# Reconciliar contraste con D03.

stopifnot(

  abs(
    delta_observado -
      contraste_D03$delta_MAE_pp[
        contraste_D03$metodo == "MuSiC"
      ]
  ) < 1e-8,

  abs(
    delta_nnls -
      contraste_D03$delta_MAE_pp[
        contraste_D03$metodo == "U50_S4_N50"
      ]
  ) < 1e-8
)

# Reconciliar diferencias individuales con D04.

d04_music <- contraste_D04[
  contraste_D04$config_id == "MuSiC",
  c("Patient", "delta_MAE_pp")
]

d04_music <- d04_music[
  match(pareados$Patient, d04_music$Patient),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    pareados$Patient,
    d04_music$Patient
  ),
  all(
    abs(
      pareados$delta_MuSiC_pp -
        d04_music$delta_MAE_pp
    ) < 1e-8
  )
)

# 5. Bootstrap pareado ---------------------------------------

B <- protocolo$bootstrap_B

n <- nrow(pareados)

RNGkind(
  "Mersenne-Twister",
  "Inversion",
  "Rejection"
)

set.seed(protocolo$bootstrap_seed)

indices <- replicate(

  B,

  sample.int(
    n,
    size = n,
    replace = TRUE
  )
)

stopifnot(
  identical(
    dim(indices),
    c(n, B)
  ),
  all(indices >= 1L),
  all(indices <= n)
)

# Los mismos donantes se remuestrean para ambos metodos.
# No se remuestrean mezclas individuales.

boot_music <- colMeans(

  matrix(
    pareados$delta_MuSiC_pp[indices],
    nrow = n,
    ncol = B
  )
)

boot_basal <- colMeans(

  matrix(
    pareados$MAE_basal_pp[indices],
    nrow = n,
    ncol = B
  )
)

boot_mae_music <- colMeans(

  matrix(
    pareados$MAE_MuSiC_pp[indices],
    nrow = n,
    ncol = B
  )
)

stopifnot(
  length(boot_music) == B,
  all(is.finite(boot_music)),
  all(
    abs(
      boot_music -
        (boot_mae_music - boot_basal)
    ) < 1e-10
  )
)

# 6. Intervalo percentil --------------------------------------

alpha <- 1 - protocolo$nivel_confianza

intervalo <- quantile(

  boot_music,

  probs = c(
    alpha / 2,
    1 - alpha / 2
  ),

  names = FALSE,

  type = 7
)

stopifnot(
  length(intervalo) == 2L,
  intervalo[1] <= intervalo[2]
)

interpretacion <- if (

  intervalo[2] < 0

) {

  "Evidencia adicional favorable a MuSiC"

} else if (

  intervalo[1] > 0

) {

  "Evidencia adicional favorable al basal"

} else {

  "Resultado inconcluso respecto de superioridad"

}

resumen <- data.frame(

  metodo_principal = "MuSiC",

  comparador = "BASE",

  evaluacion = "simulated",

  verdad = "fraccion_celular",

  n_donantes = n,

  n_bootstrap = B,

  semilla = protocolo$bootstrap_seed,

  MAE_MuSiC_pp = mean(
    pareados$MAE_MuSiC_pp
  ),

  MAE_basal_pp = mean(
    pareados$MAE_basal_pp
  ),

  delta_MAE_pp = delta_observado,

  IC95_inferior_pp = intervalo[1],

  IC95_superior_pp = intervalo[2],

  incluye_cero = (
    intervalo[1] <= 0 &
      intervalo[2] >= 0
  ),

  error_estandar_bootstrap_pp = sd(
    boot_music
  ),

  donantes_favorables_MuSiC = sum(
    pareados$delta_MuSiC_pp < 0
  ),

  donantes_favorables_basal = sum(
    pareados$delta_MuSiC_pp > 0
  ),

  donantes_empatados = sum(
    pareados$delta_MuSiC_pp == 0
  ),

  interpretacion = interpretacion
)

distribucion <- data.frame(

  repeticion = seq_len(B),

  MAE_MuSiC_pp = boot_mae_music,

  MAE_basal_pp = boot_basal,

  delta_MAE_pp = boot_music
)

# 7. Diagnostico de influencia -------------------------------

# Analisis descriptivo adicional:
# repetir el promedio dejando fuera un donante.
# No se reajusta ningun modelo.
# No modifica el contraste primario.

influencia <- data.frame(

  donante_omitido = pareados$Patient,

  delta_MAE_completo_pp = delta_observado,

  delta_MAE_sin_donante_pp = vapply(

    seq_len(n),

    function(i) {

      mean(pareados$delta_MuSiC_pp[-i])
    },

    numeric(1)
  )
)

influencia$cambio_pp <- (

  influencia$delta_MAE_sin_donante_pp -
    influencia$delta_MAE_completo_pp
)

stopifnot(nrow(influencia) == 8L)

# 8. Guardar resultados --------------------------------------

for (ruta in c(docs, figuras)) {

  dir.create(
    ruta,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

guardar <- function(x, nombre) {

  write.csv(
    x,
    file.path(docs, nombre),
    row.names = FALSE
  )
}

guardar(
  pareados,
  "01_diferencias_pareadas.csv"
)

guardar(
  distribucion,
  "02_distribucion_bootstrap.csv"
)

guardar(
  resumen,
  "03_resultado_contraste_primario.csv"
)

guardar(
  influencia,
  "04_influencia_donantes.csv"
)

# Registrar indices para reproducibilidad.

indices_tabla <- data.frame(

  repeticion = seq_len(B),

  t(indices)
)

names(indices_tabla)[-1] <- paste0(
  "posicion_",
  seq_len(n)
)

guardar(
  indices_tabla,
  "05_indices_bootstrap.csv"
)

# 9. Figuras --------------------------------------------------

stopifnot(
  requireNamespace("ggplot2", quietly = TRUE)
)

library(ggplot2)

tema <- theme_minimal(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Distribucion bootstrap.

g1 <- ggplot(
  distribucion,
  aes(x = delta_MAE_pp)
) +

  geom_histogram(
    bins = 40,
    fill = "#83A9C5",
    color = "white"
  ) +

  geom_vline(
    xintercept = 0,
    color = "gray25",
    linewidth = 0.8
  ) +

  geom_vline(
    xintercept = delta_observado,
    color = "#287A68",
    linewidth = 1.1
  ) +

  geom_vline(
    xintercept = intervalo,
    color = "#B46B47",
    linetype = "dashed",
    linewidth = 0.9
  ) +

  labs(

    title = "Bootstrap pareado por donante",

    subtitle = sprintf(
      "Delta MAE = %.2f pp; IC95%% [%.2f, %.2f]",
      delta_observado,
      intervalo[1],
      intervalo[2]
    ),

    x = "Delta MAE: MuSiC - basal (pp)",

    y = "Frecuencia",

    caption = paste(
      "10000 remuestreos de ocho donantes.",
      "Intervalo percentil exploratorio."
    )
  ) +

  tema

# Diferencias individuales por donante.

g2 <- ggplot(

  pareados,

  aes(
    x = reorder(Patient, delta_MuSiC_pp),
    y = delta_MuSiC_pp,
    fill = delta_MuSiC_pp < 0
  )

) +

  geom_col(width = 0.7) +

  geom_hline(
    yintercept = 0,
    color = "gray30"
  ) +

  geom_hline(
    yintercept = delta_observado,
    linetype = "dashed",
    color = "#28587B"
  ) +

  coord_flip() +

  scale_fill_manual(

    values = c(
      "TRUE" = "#438C78",
      "FALSE" = "#C06B51"
    ),

    guide = "none"
  ) +

  labs(

    title = "Diferencias pareadas por donante",

    subtitle = "Valores negativos favorecen a MuSiC",

    x = "Donante TEST",

    y = "Delta MAE (pp)",

    caption = "Linea discontinua: diferencia media global."
  ) +

  tema

# Resumen del efecto e intervalo.

g3 <- ggplot(

  resumen,

  aes(
    x = "MuSiC - basal",
    y = delta_MAE_pp
  )

) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray40"
  ) +

  geom_errorbar(

    aes(
      ymin = IC95_inferior_pp,
      ymax = IC95_superior_pp
    ),

    width = 0.12,

    linewidth = 1,

    color = "#497BB4"
  ) +

  geom_point(
    size = 4,
    color = "#28587B"
  ) +

  coord_flip() +

  labs(

    title = "Contraste primario en TEST",

    subtitle = "Diferencia media pareada e IC95% bootstrap",

    x = NULL,

    y = "Delta MAE (pp)",

    caption = "Ocho donantes biologicamente independientes."
  ) +

  tema

# Influencia descriptiva de cada donante.

g4 <- ggplot(

  influencia,

  aes(
    x = reorder(
      donante_omitido,
      delta_MAE_sin_donante_pp
    ),
    y = delta_MAE_sin_donante_pp
  )

) +

  geom_hline(
    yintercept = 0,
    color = "gray30"
  ) +

  geom_hline(
    yintercept = delta_observado,
    linetype = "dashed",
    color = "#28587B"
  ) +

  geom_point(
    size = 3,
    color = "#497BB4"
  ) +

  coord_flip() +

  labs(

    title = "Influencia descriptiva de los donantes",

    subtitle = "Promedio de diferencias al omitir un donante",

    x = "Donante omitido",

    y = "Delta MAE de siete donantes (pp)",

    caption = "No corresponde a reentrenamiento ni nueva validacion."
  ) +

  tema

graficos <- list(

  "01_distribucion_bootstrap" = g1,

  "02_diferencias_por_donante" = g2,

  "03_contraste_IC95" = g3,

  "04_influencia_donantes" = g4
)

for (nombre in names(graficos)) {

  alto <- if (
    nombre == "03_contraste_IC95"
  ) 3.6 else 5.5

  ggsave(
    file.path(figuras, paste0(nombre, ".png")),
    graficos[[nombre]],
    width = 9,
    height = alto,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(figuras, paste0(nombre, ".pdf")),
    graficos[[nombre]],
    width = 9,
    height = alto
  )
}

# 10. Metodologia y resultado automatico ----------------------

writeLines(

  c(

    "# D06 - Bootstrap pareado por donante",

    "",

    "## Contraste primario",

    "",

    "MuSiC menos basal, utilizando MAE en puntos porcentuales.",

    "240 mezclas simuladas de ocho donantes TEST.",

    "Verdad principal: fraccion por numero de celulas.",

    "",

    "## Remuestreo",

    "",

    paste(
      "Se remuestrean ocho donantes completos",
      "con reemplazo en cada repeticion."
    ),

    "Se conserva el emparejamiento entre metodos.",

    "No se remuestrean mezclas como observaciones independientes.",

    "10000 repeticiones. Semilla 20261206.",

    "Intervalo percentil del 95%, quantile type 7.",

    "",

    "## Resultado",

    "",

    sprintf(
      "- MAE MuSiC: %.4f pp.",
      resumen$MAE_MuSiC_pp
    ),

    sprintf(
      "- MAE basal: %.4f pp.",
      resumen$MAE_basal_pp
    ),

    sprintf(
      "- Diferencia pareada: %.4f pp.",
      delta_observado
    ),

    sprintf(
      "- IC95%%: [%.4f, %.4f] pp.",
      intervalo[1],
      intervalo[2]
    ),

    sprintf(
      "- Interpretacion: %s.",
      interpretacion
    ),

    "",

    "## Diagnostico adicional",

    "",

    paste(
      "Se informa la diferencia media al omitir",
      "individualmente cada donante."
    ),

    "Este diagnostico no modifica el contraste primario.",

    "",

    "## Limitaciones",

    "",

    "Solo existen ocho unidades biologicas independientes.",

    paste(
      "El intervalo percentil bootstrap es aproximado",
      "y su cobertura puede ser limitada con n = 8."
    ),

    paste(
      "Un intervalo que incluye cero no demuestra",
      "equivalencia ni ausencia de efecto."
    ),

    paste(
      "La inferencia se limita al diseno pseudobulk",
      "y a los donantes evaluados."
    ),

    "No se realizan pruebas sobre las mezclas como independientes.",

    "No se interpreta la frecuencia bootstrap como p-valor.",

    "No se modifican referencias, predicciones ni criterios."

  ),

  file.path(docs, "06_metodologia_y_resultado.md")
)

# 11. Verificar integridad ------------------------------------

hash_despues <- unname(tools::md5sum(fuentes))

stopifnot(
  identical(hash_antes, hash_despues)
)

integridad <- data.frame(

  fuente = names(fuentes),

  archivo = unname(fuentes),

  md5_antes = hash_antes,

  md5_despues = hash_despues,

  intacto = hash_antes == hash_despues
)

guardar(
  integridad,
  "07_integridad_fuentes.csv"
)

controles <- data.frame(

  indicador = c(
    "Donantes_independientes",
    "Remuestreos_bootstrap",
    "Donantes_por_remuestreo",
    "Contraste_primario",
    "Diagnosticos_influencia",
    "Figuras_PNG",
    "Figuras_PDF",
    "Fuentes_modificadas"
  ),

  valor = c(
    n,
    B,
    nrow(indices),
    nrow(resumen),
    nrow(influencia),
    length(graficos),
    length(graficos),
    sum(!integridad$intacto)
  )
)

guardar(
  controles,
  "08_controles_D06.csv"
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(docs, "09_sessionInfo.txt")
)

# 12. Resultados en consola ----------------------------------

mostrar <- function(x) {

  numericas <- vapply(
    x,
    is.numeric,
    logical(1)
  )

  x[numericas] <- lapply(
    x[numericas],
    round,
    digits = 4
  )

  print(x, row.names = FALSE)
}

cat("\n========================================\n")
cat("D06 - BOOTSTRAP PAREADO POR DONANTE\n")
cat("========================================\n\n")

print(controles, row.names = FALSE)

cat("\n--- DIFERENCIAS INDIVIDUALES ---\n")

mostrar(pareados)

cat("\n--- CONTRASTE PRIMARIO ---\n")

mostrar(resumen)

cat("\n--- INFLUENCIA DE DONANTES ---\n")

mostrar(influencia)

cat("\n--- INTERPRETACION ---\n")

cat(
  sprintf(
    "Delta MAE: %.4f pp\n",
    delta_observado
  )
)

cat(
  sprintf(
    "IC95%%: [%.4f, %.4f] pp\n",
    intervalo[1],
    intervalo[2]
  )
)

cat(
  "Incluye cero:",
  resumen$incluye_cero,
  "\n"
)

cat(
  "Resultado:",
  interpretacion,
  "\n"
)

cat("\nReferencias reajustadas: NO\n")
cat("Predicciones modificadas: NO\n")
cat("Remuestreo de mezclas individuales: NO\n")

cat(
  "\nTiempo de ejecucion (segundos):",
  round(
    as.numeric(
      difftime(
        Sys.time(),
        inicio,
        units = "secs"
      )
    ),
    2
  ),
  "\n"
)

writeLines(
  "OK",
  file.path(docs, "D06_OK.txt")
)

cat("\n[D06] COMPLETADO\n")
