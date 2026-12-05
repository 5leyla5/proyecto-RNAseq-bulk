# Proyecto RNA-seq bulk | Bioinformática II

**Deconvolución celular de RNA-seq bulk en cáncer de mama mediante una referencia scRNA-seq.**

**Responsable:** Leyla Victoria Saavedra Quinteros\
**Programa:** Magíster en Informática Médica, Universidad de Chile\
**Actualización:** 4 de diciembre de 2026

## 1. Documentos principales

| Documento | Acceso |
|---|---|
| Entrega Parcial 1 | [Documentación](docs/Entrega_1/) |
| Entrega Parcial 2 | [Informe PDF](docs/Entrega_2/Informe_Entrega_2.pdf) |
| Informe reproducible | [HTML](docs/Entrega_2/Informe_Entrega_2.html) |
| Fuente del informe | [R Markdown](docs/Entrega_2/Informe_Entrega_2.Rmd) |
| Diccionario de variables | [Markdown](docs/DICCIONARIO_VARIABLES.md) / [CSV](docs/DICCIONARIO_VARIABLES.csv) |
| Historial detallado | [Trazabilidad](docs/HISTORIAL_Y_TRAZABILIDAD.md) |
| Registro de dependencias | [renv.lock](renv.lock) |

## 2. Pregunta de investigación

¿Con qué precisión puede una referencia celular construida a partir de scRNA-seq estimar proporciones conocidas de tipos celulares en mezclas pseudobulk de donantes independientes, y es técnicamente factible aplicar ese procedimiento a tumores primarios de TCGA-BRCA?

### Hipótesis

Un método de deconvolución construido a partir de donantes de entrenamiento obtendrá menor error absoluto medio (MAE) en pseudobulk de donantes reservados que un comparador basal que prediga la composición promedio del entrenamiento.

La hipótesis permanece pendiente de contrastación en el conjunto TEST (objetivo D).

## 3. Fuentes de datos

| Característica | GSE176078 | TCGA-BRCA |
|---|---:|---:|
| Tecnología | scRNA-seq | RNA-seq bulk |
| Donantes/pacientes catalogados | 26 | 1.095 |
| Donantes/pacientes seleccionados | 26 | 1.093 |
| Células individuales | 100.064 | No observadas |
| Genes originales | 29.733 | 60.660 |
| Tipos celulares | 9 | Por estimar |
| Unidad independiente | Donante | Paciente |

- [GEO GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078).
- [Broad Single Cell Portal SCP1039](https://singlecell.broadinstitute.org/single_cell/study/SCP1039).
- [GDC TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA).
- [Registro de insumos originales y MD5](docs/01_registro_datos.csv).

## 4. Diseño metodológico y estado de avance

| Objetivo | Actividad | Estado |
|---|---|---|
| A | QC, normalización, PCA, UMAP y caracterización celular | Completado |
| B | Partición por donante, referencia y validación interna | Completado |
| C | Pseudobulk TEST y aplicación de métodos congelados | Completado |
| D | Evaluación cuantitativa independiente | Pendiente |
| E | Aplicación exploratoria a TCGA-BRCA | Preparación y QC completados |
| F | Discusión crítica y limitaciones | Pendiente |

### Independencia de entrenamiento y prueba

| Subtipo | Total | TRAIN | TEST |
|---|---:|---:|---:|
| ER+ | 11 | 8 | 3 |
| HER2+ | 5 | 3 | 2 |
| TNBC | 10 | 7 | 3 |
| Total | 26 | 18 | 8 |

La selección predictiva de marcadores y configuraciones se realiza exclusivamente con TRAIN.

El análisis descriptivo global del objetivo A no se utiliza para optimizar las firmas predictivas.

La unidad biológica independiente es el donante. Las mezclas repetidas de un mismo donante no constituyen observaciones independientes.

[Asignación de donantes](docs/B_Referencia_Celular/02_particion/01_asignacion_26_donantes.csv).

## 5. Resultados preliminares

### A. Análisis single-cell

- 100.064 células y 29.733 genes conservados.
- No se aplicaron exclusiones adicionales a los datos previamente procesados del atlas.
- 2.000 genes altamente variables.
- 30 componentes principales calculados y 20 utilizados.
- Resolución seleccionada: 0,2; 24 clústeres.
- Pureza ponderada descriptiva: 96,79%.
- ARI medio entre semillas: 0,9970.

La pureza y estabilidad de clustering no representan precisión predictiva de deconvolución.

La referencia utiliza las nueve anotaciones originales de celltype_major, no los 24 clústeres.

[Resultados del objetivo A](docs/A_Analisis_SingleCell/).

![UMAP exploratorio final](figures/A_Analisis_SingleCell/08_comparacion_resoluciones/windows_20261204_112143_2880/08a_umap_r0.2.png)

### B. Referencia celular y validación interna

- 18 donantes TRAIN y 56.093 células.
- 133 perfiles donante-tipo celular observados.
- 103 perfiles con al menos 50 células.
- 51 configuraciones NNLS candidatas.
- 558 mezclas de validación interna LODO: 540 simuladas y 18 naturales.
- Firma NNLS congelada: U50_S4_N50, con 450 marcadores.
- Método principal seleccionado: MuSiC.

Resultados LODO en mezclas simuladas TRAIN:

| Método | MAE (pp) | RMSE (pp) |
|---|---:|---:|
| Basal | 8,30 | 11,79 |
| NNLS | 8,44 | 14,38 |
| MuSiC | 6,40 | 10,13 |

Estos resultados corresponden exclusivamente a validación interna. No demuestran superioridad en TEST.

[Resultados del objetivo B](docs/B_Referencia_Celular/).

![Comparación interna LODO](docs/Entrega_2/assets/comparacion_LODO.png)

### C. Pseudobulk y deconvolución TEST

- 8 donantes reservados y 43.971 células.
- 248 mezclas pseudobulk con composición conocida.
- 8 mezclas naturales.
- 240 mezclas simuladas: 80 uniformes, 80 balanceadas y 80 variables.
- 3 métodos: basal, NNLS y MuSiC.
- 6.696 predicciones consolidadas de proporciones celulares.
- Sin ajuste de los métodos utilizando resultados TEST.

Las predicciones están disponibles; su evaluación cuantitativa independiente corresponde al objetivo D.

[Resultados del objetivo C](docs/C_Pseudobulk_Deconvolucion/).

[Predicciones consolidadas](docs/C_Pseudobulk_Deconvolucion/06_predicciones_consolidadas/01_predicciones_TEST_consolidadas.csv).

### E. Preparación y QC de TCGA-BRCA

- 1.111 archivos catalogados, correspondientes a 1.095 pacientes.
- Selección determinista de una muestra por paciente.
- Exclusión de 2 pacientes con muestra seleccionada FFPE.
- 1.093 muestras no FFPE seleccionadas.
- 1.093 archivos verificados por MD5 y procesados.
- 679 muestras OCT y 414 con preservación Unknown.
- 55 muestras con alertas exploratorias de QC.
- 0 exclusiones adicionales por QC.
- 20.288 símbolos génicos compartidos no ambiguos en comparación preliminar.

Las alertas exploratorias no equivalen automáticamente a fallas técnicas.

El QC de expresión de la cohorte completa se ejecutó en Kutral mediante Slurm.

La armonización génica, adaptación entre plataformas y deconvolución de TCGA-BRCA todavía están pendientes.

[Resultados del objetivo E](docs/E_Analisis_Bulk/).

[Figuras QC bulk](figures/E_Analisis_Bulk/10_qc_completo/).

[Auditoría de valores atípicos](docs/E_Analisis_Bulk/11_auditoria_atipicos/).

[Auditoría de preservación](docs/E_Analisis_Bulk/12_auditoria_preservacion/).

### Decision de conservacion y sensibilidad

- Analisis principal previsto: 1.093 pacientes elegibles.
- Analisis de sensibilidad previsto: 1.038 pacientes sin alertas.
- Las 55 muestras con alertas se conservan provisionalmente.
- No se excluyen muestras solo por atipicidad estadistica.

La comparacion de sensibilidad se realizara en el objetivo E.

[Decision metodologica de QC](docs/00_Reproducibilidad/04_decisiones_QC/DECISION_FINAL_QC_TCGA_BRCA.md).

## 6. Diccionario de variables

Se documentan las variables principales utilizadas en los objetivos A, B, C y E:

- 95 registros distribuidos en 12 grupos.
- 44 columnas verificadas automáticamente en cuatro tablas públicas.
- Definición, unidad de análisis, tipo, codificación, origen y tratamiento de faltantes.

Los campos futuros se distinguen de las variables efectivamente utilizadas.

[Diccionario de variables](docs/DICCIONARIO_VARIABLES.md).

[Auditoría del diccionario](docs/00_Reproducibilidad/01_diccionario/).

## 7. Reproducibilidad

[Documentación actualizada de reproducción](docs/REPRODUCCION_PIPELINE.md).

### Entornos utilizados

| Componente | Windows | Kutral |
|---|---|---|
| R | 4.5.3 | 4.5.1 |
| Seurat | 5.6.0 | 6.0.0 |
| Matrix | 1.7-4 | 1.7-3 |
| BPCells | 0.3.1 | 0.3.1 |

El archivo renv.lock actualizado registra el entorno Windows:

- 196 paquetes.
- Bioconductor 3.22.
- MuSiC 1.0.0.
- Commit MuSiC: f21fe67f5670d5e9fca0ad7550abaae3423eb59c.

Se incorporaron 40 dependencias sin modificar las versiones anteriores.

[Auditoría de dependencias](docs/00_Reproducibilidad/02_entorno/).

La restauración integral desde un clon limpio permanece pendiente de verificación.

### Organización del repositorio

- scripts/: código R, PowerShell y trabajos Slurm.
- docs/: metodología, resultados tabulares, auditorías e informes.
- figures/: visualizaciones científicas.
- data/raw/: insumos originales locales, excluidos de Git.
- data/processed/: matrices y objetos procesados locales, excluidos de Git.
- renv.lock: registro de dependencias del entorno Windows.

Las matrices de expresión y objetos BPCells requieren reconstrucción o acceso a sus archivos originales.

No se publican TSV clínicos originales ni tablas clínicas procesadas a nivel individual. Los identificadores públicos del GDC incluidos en manifiestos y catálogos se conservan para trazabilidad.

### Regenerar informe Entrega 2

Desde la raíz del repositorio, con R y Pandoc disponibles:

    Rscript --vanilla scripts/00_render_informe_entrega2.R

El informe se genera a partir de tablas y figuras versionadas, sin repetir la deconvolución.

[Instrucciones del informe](docs/Entrega_2/LEEME_informe.md).

### Reproduccion verificada del informe

R07 demostro la regeneracion exacta del HTML desde un clon independiente, sin matrices originales ni objetos Seurat procesados.

- Codigo de salida: 0.
- Cuatro figuras incrustadas.
- Identidad SHA256 confirmada.
- R 4.5.3 y Pandoc 3.6.3.

La prueba utiliza el entorno Windows previamente instalado. No equivale a restaurar todas las dependencias ni reconstruir el pipeline cientifico desde datos crudos.

[Evidencia de reproduccion R07](docs/00_Reproducibilidad/07_prueba_clon/).

## 8. Plan de análisis final

### D. Evaluación independiente

Calcular MAE, RMSE, sesgo y errores por método, tipo celular, escenario y donante. Evaluar tipos celulares ausentes y comparar contra el basal sin reajustar configuraciones utilizando TEST.

### E. Aplicación bulk real

Resolver identificadores génicos, auditar cobertura de la firma NNLS y definir transformaciones compatibles con cada método. Aplicar deconvolución exploratoria y estudiar asociaciones clínicas o moleculares, considerando faltantes y factores técnicos.

### F. Discusión crítica

Discutir generalización, variabilidad entre donantes, ausencia de poblaciones celulares, sesgos de captura, diferencias tecnológicas y reproducibilidad.

TCGA-BRCA no dispone de proporciones celulares verdaderas directamente comparables con las estimaciones obtenidas.

## 9. Referencias principales

- Wu et al. (2021). A single-cell and spatially resolved atlas of human breast cancers. Nature Genetics. https://doi.org/10.1038/s41588-021-00911-1
- Wang et al. (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. Nature Communications. https://doi.org/10.1038/s41467-018-08023-x
- Avila Cobos et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data. Nature Communications. https://doi.org/10.1038/s41467-020-19015-1

La metodología y las referencias específicas de cada etapa se encuentran en sus correspondientes carpetas de documentación.

## 10. Alcance de la entrega

El presente repositorio documenta el análisis preliminar de la Entrega Parcial 2.

Los resultados internos de selección de métodos no sustituyen la evaluación independiente TEST. La aplicación de los métodos a TCGA-BRCA y las asociaciones clínicas todavía no se han ejecutado.

El historial de decisiones, resultados anteriores y procedimientos detallados se conserva en [HISTORIAL_Y_TRAZABILIDAD.md](docs/HISTORIAL_Y_TRAZABILIDAD.md).
