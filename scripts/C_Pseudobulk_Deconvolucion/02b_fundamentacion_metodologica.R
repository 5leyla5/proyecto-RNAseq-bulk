# C02b - Fundamentacion metodologica de C02
# No modifica mezclas ni referencias.

out <- "docs/C_Pseudobulk_Deconvolucion/02_mezclas_pseudobulk"

stopifnot(
  identical(
    trimws(readLines(file.path(out, "C02_OK.txt"))),
    "OK"
  )
)

manifiesto <- read.csv(
  file.path(out, "06_integridad_mezclas.csv")
)

stopifnot(
  identical(
    unname(tools::md5sum(manifiesto$path)),
    as.character(manifiesto$md5)
  )
)

texto <- c(
  "# Fundamentacion cientifica del diseno pseudobulk",
  "",
  "## 1. Requisito academico",
  "",
  "Construir mezclas de donantes reservados mediante",
  "la suma de conteos crudos de celulas observadas.",
  "Registrar numero de celulas y proporciones conocidas.",
  "",
  "## 2. Antecedentes bibliograficos",
  "",
  "### Wang et al. (2019)",
  "",
  "Bulk tissue cell type deconvolution with",
  "multi-subject single-cell expression reference.",
  "",
  "Nature Communications, 10, 380.",
  "https://doi.org/10.1038/s41467-018-08023-x",
  "",
  "Los autores generan bulk artificial mediante",
  "la suma de conteos de celulas del mismo individuo.",
  "Este procedimiento respalda el escenario natural.",
  "",
  "### Tran et al. (2023)",
  "",
  "Performance of tumour microenvironment deconvolution",
  "methods in breast cancer using single-cell",
  "simulated bulk mixtures.",
  "",
  "Nature Communications, 14, 5758.",
  "https://doi.org/10.1038/s41467-023-41385-5",
  "",
  "Utilizan el atlas de cancer de mama de Wu et al.",
  "Separan 18 pacientes TRAIN y 8 pacientes TEST.",
  "Construyen mezclas de 500 celulas.",
  "",
  "Diferencias respecto a nuestro proyecto:",
  "Tran et al. utilizan SMOTE y conteos normalizados.",
  "Nuestro proyecto utiliza celulas observadas,",
  "sin reemplazo dentro de cada mezcla y conteos crudos.",
  "",
  "Por tanto, no se replica exactamente su protocolo.",
  "",
  "### Vathrakokoili Pournara et al. (2024)",
  "",
  "CATD: a reproducible pipeline for selecting",
  "cell-type deconvolution methods across tissues.",
  "",
  "Bioinformatics Advances, 4(1), vbae048.",
  "https://doi.org/10.1093/bioadv/vbae048",
  "",
  "Evalua diferentes estrategias de simulacion",
  "pseudobulk, muestreo celular y composicion.",
  "Demuestra que el desempeno de deconvolucion",
  "depende de la estrategia de simulacion.",
  "",
  "Respalda evaluar escenarios diversos.",
  "No establece nuestros cuatro escenarios exactos.",
  "",
  "## 3. Adaptacion experimental del proyecto",
  "",
  "| Escenario | Procedimiento | Finalidad |",
  "|---|---|---|",
  "| Natural | Todas las celulas del donante | Recuperar composicion observada |",
  "| Uniforme | Igual probabilidad por celula | Evaluar submuestreo de composicion original |",
  "| Equilibrado | Pesos inversos a frecuencia | Favorecer tipos poco representados |",
  "| Variable | Pesos exponenciales por tipo | Evaluar composiciones heterogeneas |",
  "",
  "El escenario equilibrado no impone cuotas exactas.",
  "El escenario variable no garantiza composiciones",
  "representativas de tumores clinicos reales.",
  "",
  "Se registra la composicion efectivamente obtenida.",
  "",
  "## 4. Origen de las decisiones",
  "",
  "- Conteos crudos: requisito del profesor.",
  "- Donantes independientes: profesor y literatura.",
  "- Particion 18/8: antecedente de Tran et al.",
  "- Mezclas de 500 celulas: antecedente de Tran et al.",
  "- Agregacion natural: antecedente de Wang et al.",
  "- Escenarios diversos: antecedente general de CATD.",
  "- Cuatro escenarios especificos: adaptacion propia.",
  "- Pesos inversos y exponenciales: adaptacion propia.",
  "- Diez repeticiones por escenario: decision propia.",
  "- Semilla 20261205: decision de reproducibilidad.",
  "",
  "Las 500 celulas no se presentan como un tamano optimo.",
  "Las diez repeticiones no derivan de un calculo de potencia.",
  "",
  "## 5. Resultados de C02",
  "",
  "- 8 donantes TEST independientes.",
  "- 8 mezclas naturales.",
  "- 80 mezclas uniformes.",
  "- 80 mezclas equilibradas.",
  "- 80 mezclas variables.",
  "- 248 mezclas totales.",
  "- 2232 registros de proporciones conocidas.",
  "- 29733 genes originales.",
  "",
  "## 6. Limitaciones",
  "",
  "Las mezclas del mismo donante pueden reutilizar celulas.",
  "No constituyen replicas biologicas independientes.",
  "La unidad independiente de evaluacion es el donante.",
  "",
  "No se generan celulas sinteticas mediante SMOTE.",
  "No se pueden representar poblaciones ausentes",
  "del conjunto de celulas disponibles del donante.",
  "",
  "El diseno equilibrado favorece tipos minoritarios,",
  "pero su disponibilidad limita las proporciones.",
  "",
  "Las mezclas naturales y simuladas no tienen",
  "necesariamente la misma profundidad de secuenciacion.",
  "",
  "Los resultados pseudobulk no demuestran por si solos",
  "validez en muestras bulk de tejido real.",
  "",
  "## 7. Integridad metodologica",
  "",
  "Se conserva el diseno experimental utilizado en B05c.",
  "No se modifican referencias ni parametros a partir",
  "de los resultados TEST.",
  "",
  "Esta fundamentacion complementaria se documenta",
  "despues de construir C02 y antes de la deconvolucion.",
  "No se modifica ninguna mezcla ya generada.",
  "",
  "El protocolo es una adaptacion metodologica propia",
  "fundamentada en antecedentes publicados."
)

writeLines(
  texto,
  file.path(out, "09_fundamentacion_bibliografica.md")
)

stopifnot(
  identical(
    unname(tools::md5sum(manifiesto$path)),
    as.character(manifiesto$md5)
  )
)

writeLines(
  "OK",
  file.path(out, "C02b_OK.txt")
)

cat("[C02b] Fundamentacion bibliografica guardada\n")
cat("Mezclas originales intactas: SI\n")
cat("[C02b] COMPLETADO\n")
