# ============================================================
# R04 - Cierre metodologico de QC y exclusiones TCGA-BRCA
# No modifica matrices ni ejecuta deconvolucion.
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n[R04] Consolidando decisiones de QC\n")

# 1. Entradas versionadas ----------------------------------

base <- "docs/E_Analisis_Bulk"

rutas <- c(
  cohorte = file.path(
    base, "06_cohorte_completa",
    "cohorte_1093_seleccionada.csv"
  ),
  integridad = file.path(
    base, "06_cohorte_completa",
    "integridad_1093.csv"
  ),
  qc = file.path(
    base, "10_qc_completo",
    "01_resumen_QC_1093.csv"
  ),
  umbrales = file.path(
    base, "11_auditoria_atipicos",
    "01_umbrales_exploratorios.csv"
  ),
  alertas = file.path(
    base, "11_auditoria_atipicos",
    "02_resumen_auditoria.csv"
  ),
  preservacion = file.path(
    base, "12_auditoria_preservacion",
    "01_flags_por_preservacion.csv"
  ),
  intersecciones = file.path(
    base, "12_auditoria_preservacion",
    "03_intersecciones_flags.csv"
  )
)

stopifnot(all(file.exists(rutas)))

datos <- lapply(
  rutas,
  function(p) {
    read.csv(
      p,
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM"
    )
  }
)

# 2. Validar resultados anteriores -------------------------

cohorte <- datos$cohorte
integridad <- datos$integridad
qc <- datos$qc
alertas <- datos$alertas
pres <- datos$preservacion
umbrales <- datos$umbrales

obtener <- function(tabla, indicador) {

  ix <- which(tabla$indicador == indicador)

  stopifnot(length(ix) == 1L)

  as.numeric(tabla$valor[ix])
}

n <- nrow(cohorte)

n_alertas <- obtener(
  alertas,
  "muestras_con_al_menos_un_flag"
)

n_sin_alertas <- obtener(
  alertas,
  "muestras_sin_flags"
)

stopifnot(
  n == 1093L,
  !anyDuplicated(cohorte[["Case ID"]]),
  !anyDuplicated(cohorte[["File ID"]]),
  !any(cohorte[["Preservation Method"]] == "FFPE"),
  nrow(integridad) == n,
  all(integridad$estado == "MD5_OK"),
  obtener(qc, "Archivos leidos") == n,
  obtener(qc, "Genes cuantificados por muestra") == 60660,
  obtener(qc, "Muestras sin conteos genicos") == 0,
  obtener(qc, "Anotaciones gene-model distintas") == 1,
  obtener(alertas, "muestras_analizadas") == n,
  n_alertas == 55,
  n_sin_alertas == 1038,
  n_alertas + n_sin_alertas == n
)

# 3. Validar preservacion ----------------------------------

pres_total <- pres[
  pres$indicador == "al_menos_un_flag",
  ,
  drop = FALSE
]

stopifnot(
  setequal(
    pres_total$preservacion,
    c("OCT", "Unknown")
  ),
  sum(pres_total$n_muestras) == n,
  sum(pres_total$n_con_flag) == n_alertas
)

oct <- pres_total[
  pres_total$preservacion == "OCT",
  ,
  drop = FALSE
]

unknown <- pres_total[
  pres_total$preservacion == "Unknown",
  ,
  drop = FALSE
]

stopifnot(
  oct$n_muestras == 679,
  oct$n_con_flag == 29,
  unknown$n_muestras == 414,
  unknown$n_con_flag == 26,
  sum(cohorte[["Preservation Method"]] == "OCT") == 679,
  sum(cohorte[["Preservation Method"]] == "Unknown") == 414
)

# 4. Validar alertas y superposiciones ----------------------

inter <- datos$intersecciones

stopifnot(
  sum(inter$n_muestras) == n
)

protein <- umbrales[
  umbrales$metrica ==
    "porcentaje_conteos_protein_coding",
  ,
  drop = FALSE
]

stopifnot(
  nrow(protein) == 1L,
  protein$n_bajo == 53,
  protein$n_alto == 0
)

# 5. Consolidar criterios de QC ----------------------------

criterios <- data.frame(
  criterio = c(
    "Un archivo por paciente",
    "Preservacion FFPE",
    "Archivo ausente o corrupto",
    "MD5 incorrecto",
    "Anotacion genica incompatible",
    "Conteos invalidos o no finitos",
    "Biblioteca genica nula",
    "Preservacion Unknown",
    "Alerta exploratoria 3*IQR",
    "Estadio clinico faltante"
  ),
  decision = c(
    "Seleccion determinista",
    "Excluir de la cohorte seleccionada",
    "Reintentar descarga; excluir si no se resuelve",
    "No analizar hasta resolver integridad",
    "Investigar; excluir si no se resuelve",
    "Investigar; excluir si no se resuelve",
    "Excluir de deconvolucion",
    "Conservar y registrar",
    "Conservar en analisis principal",
    "Conservar para deconvolucion"
  ),
  fundamento = c(
    "Evitar duplicacion de pacientes",
    "Reducir heterogeneidad tecnica de preservacion",
    "Integridad del insumo",
    "Verificacion contra manifiesto GDC",
    "Comparabilidad de la expresion",
    "Validez de la matriz de entrada",
    "Ausencia de expresion utilizable",
    "Desconocido no equivale a mala calidad",
    "Atipicidad estadistica no confirma falla tecnica",
    "La falta de estadio no invalida la expresion"
  ),
  estado = c(
    "Aplicado E01-E06",
    "Aplicado E06",
    "Control previo E09-E10",
    "Control previo E09",
    "Control previo E10",
    "Control previo E10",
    "Control previo E10-E11",
    "Decision R04",
    "Decision R04",
    "Decision R04"
  )
)

# 6. Definir cohortes de analisis ---------------------------

plan <- data.frame(
  analisis = c(
    "Principal",
    "Sensibilidad sin alertas"
  ),
  n_muestras_previstas = c(
    n,
    n_sin_alertas
  ),
  muestras_con_alertas = c(
    n_alertas,
    0
  ),
  regla = c(
    "Conservar muestras elegibles con QC valido",
    "Restringir a muestras sin alertas exploratorias"
  ),
  estado = c(
    "Planificado; deconvolucion pendiente",
    "Planificado; deconvolucion pendiente"
  )
)

resumen <- data.frame(
  indicador = c(
    "Muestras_seleccionadas",
    "MD5_correcto",
    "Muestras_sin_conteos",
    "Alertas_exploratorias",
    "Sin_alertas",
    "Porcentaje_con_alertas",
    "Exclusiones_adicionales_QC",
    "Cohorte_principal_prevista",
    "Cohorte_sensibilidad_prevista"
  ),
  valor = c(
    n,
    nrow(integridad),
    0,
    n_alertas,
    n_sin_alertas,
    100 * n_alertas / n,
    0,
    n,
    n_sin_alertas
  )
)

# 7. Guardar tablas auditables -----------------------------

salida <- "docs/00_Reproducibilidad/04_decisiones_QC"

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  criterios,
  file.path(salida, "01_criterios_conservacion_exclusion.csv"),
  row.names = FALSE
)

write.csv(
  plan,
  file.path(salida, "02_plan_cohortes_analisis.csv"),
  row.names = FALSE
)

write.csv(
  resumen,
  file.path(salida, "03_resumen_QC.csv"),
  row.names = FALSE
)

write.csv(
  umbrales,
  file.path(salida, "04_umbrales_exploratorios.csv"),
  row.names = FALSE
)

write.csv(
  pres_total,
  file.path(salida, "05_alertas_preservacion.csv"),
  row.names = FALSE
)

# 8. Documento metodologico --------------------------------

md <- c(
  "# Decision metodologica de QC - TCGA-BRCA",
  "",
  "Fecha: 4 de diciembre de 2026.",
  "",
  "## 1. Alcance",
  "",
  "Consolidacion de E06 y E09-E12 antes de armonizar",
  "genes y ejecutar la deconvolucion bulk.",
  "",
  "No se recalculan matrices ni se modifican resultados",
  "previamente obtenidos.",
  "",
  "## 2. Resultados observados",
  "",
  sprintf("- Cohorte seleccionada: %d pacientes.", n),
  "- Una muestra tumoral primaria por paciente.",
  "- Dos pacientes excluidos previamente por seleccion FFPE.",
  "- Todos los archivos superaron la comprobacion MD5.",
  "- Una anotacion genica comun; 60660 genes por muestra.",
  "- Ninguna muestra con biblioteca genica nula.",
  sprintf("- %d muestras con alertas exploratorias.", n_alertas),
  sprintf("- %d muestras sin alertas.", n_sin_alertas),
  "- Cero exclusiones adicionales durante el QC.",
  "",
  "## 3. Interpretacion de las alertas",
  "",
  "Las alertas de E11 corresponden a valores fuera de",
  "Q1 - 3*IQR o Q3 + 3*IQR.",
  "",
  "Para los conteos totales se utilizo log10(x+1).",
  "Las restantes metricas se evaluaron en escala original.",
  "",
  "Se trata de una regla exploratoria, no de un umbral",
  "clinico ni de un criterio validado de exclusi?n.",
  "",
  sprintf(
    paste(
      "El principal motivo de alerta fue una fraccion",
      "protein_coding inferior a %.2f%%,",
      "observada en %d muestras."
    ),
    protein$limite_inferior_exploratorio,
    protein$n_bajo
  ),
  "",
  sprintf(
    "- OCT: %d/%d con alertas (%.2f%%).",
    oct$n_con_flag,
    oct$n_muestras,
    100 * oct$n_con_flag / oct$n_muestras
  ),
  sprintf(
    "- Unknown: %d/%d con alertas (%.2f%%).",
    unknown$n_con_flag,
    unknown$n_muestras,
    100 * unknown$n_con_flag / unknown$n_muestras
  ),
  "",
  "La categoria Unknown indica preservacion no informada.",
  "No permite inferir que una muestra sea OCT o FFPE.",
  "Las diferencias descriptivas entre grupos no demuestran",
  "un efecto causal de la preservacion.",
  "",
  "## 4. Decision de conservacion",
  "",
  "Se conservan las 1093 muestras elegibles para el",
  "analisis principal previsto.",
  "",
  "No se excluyen las 55 muestras unicamente por presentar",
  "alertas estadisticas, dado que no se ha establecido una",
  "falla tecnica que invalide su expresion.",
  "",
  "La conservacion es provisional hasta superar los",
  "controles de armonizacion y deconvolucion del objetivo E.",
  "",
  "Una falla posterior de integridad, compatibilidad",
  "genica o estimacion debera registrarse de manera",
  "explicita, sin excluir muestras por conveniencia.",
  "",
  "## 5. Analisis de sensibilidad previsto",
  "",
  "| Analisis | Muestras previstas | Regla |",
  "|---|---:|---|",
  "| Principal | 1093 | Todas las elegibles |",
  "| Sensibilidad | 1038 | Sin alertas exploratorias |",
  "",
  "Se compararan las distribuciones de proporciones",
  "estimadas y las asociaciones exploratorias entre",
  "ambas cohortes, considerando preservacion y faltantes.",
  "",
  "No se seleccionara una cohorte por producir resultados",
  "estadisticamente mas favorables.",
  "",
  "La sensibilidad evalua robustez, no exactitud real,",
  "porque TCGA-BRCA no dispone de proporciones celulares",
  "verdaderas directamente comparables.",
  "",
  "Este analisis aun no ha sido ejecutado.",
  "",
  "## 6. Datos clinicos faltantes",
  "",
  "La ausencia de estadio AJCC no es criterio de",
  "exclusion de la deconvolucion.",
  "",
  "Antes de las asociaciones clinicas se verificara",
  "la correspondencia de pacientes y la disponibilidad",
  "de variables en la cohorte final seleccionada.",
  "",
  "No se imputaran estadios arbitrariamente.",
  "",
  "## 7. Evidencias",
  "",
  "- [Criterios de conservacion y exclusion](01_criterios_conservacion_exclusion.csv)",
  "- [Plan de cohortes](02_plan_cohortes_analisis.csv)",
  "- [Resumen QC](03_resumen_QC.csv)",
  "- [Umbrales exploratorios](04_umbrales_exploratorios.csv)",
  "- [Alertas por preservacion](05_alertas_preservacion.csv)",
  "- [QC E10](../../E_Analisis_Bulk/10_qc_completo/)",
  "- [Auditoria E11](../../E_Analisis_Bulk/11_auditoria_atipicos/)",
  "- [Auditoria E12](../../E_Analisis_Bulk/12_auditoria_preservacion/)",
  "",
  "## 8. Limitaciones",
  "",
  "El presente documento consolida resultados agregados.",
  "No vuelve a inspeccionar los TSV de expresion originales.",
  "",
  "La asignacion individual a la cohorte de sensibilidad",
  "se generara desde las tablas locales E11 mediante File ID.",
  "",
  "Las reglas de sensibilidad son decisiones de diseno",
  "del proyecto y no se presentan como umbrales derivados",
  "literalmente de una referencia bibliografica."
)

writeLines(
  enc2utf8(md),
  file.path(salida, "DECISION_FINAL_QC_TCGA_BRCA.md"),
  useBytes = TRUE
)

# 9. Integridad y registro del entorno ----------------------

write.csv(
  data.frame(
    fuente = names(rutas),
    archivo = unname(rutas),
    md5 = unname(tools::md5sum(rutas))
  ),
  file.path(salida, "06_integridad_fuentes.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "07_sessionInfo.txt")
)

writeLines(
  "OK",
  file.path(salida, "R04_OK.txt")
)

cat("\n=== RESUMEN R04 ===\n")

print(resumen, row.names = FALSE)

cat("\n=== COHORTES PREVISTAS ===\n")

print(plan, row.names = FALSE)

cat("\n[R04] COMPLETADO\n")
