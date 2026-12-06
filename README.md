# Proyecto RNA-seq bulk | Bioinformática II

**Deconvolución celular de RNA-seq bulk en cáncer de mama mediante una referencia scRNA-seq.**

**Responsable:** Leyla Victoria Saavedra Quinteros\
**Programa:** Magíster en Informática Médica, Universidad de Chile\
**Actualización:** 6 de diciembre de 2026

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

La hipótesis recibió apoyo descriptivo en TEST, aunque el contraste bootstrap por donante resultó inconcluso respecto de la superioridad de MuSiC.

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
| D | Evaluación cuantitativa independiente | Completado |
| E | Aplicación exploratoria a TCGA-BRCA | Completado: piloto de 50 muestras |
| F | Discusión crítica y limitaciones | Desarrollado |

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

## 5. Resultados finales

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

Las 6.696 predicciones fueron evaluadas en el objetivo D sin reajustar los métodos ni las referencias.

[Resultados del objetivo C](docs/C_Pseudobulk_Deconvolucion/).

[Predicciones consolidadas](docs/C_Pseudobulk_Deconvolucion/06_predicciones_consolidadas/01_predicciones_TEST_consolidadas.csv).

### D. Evaluación cuantitativa independiente

Se evaluaron 248 mezclas pseudobulk de ocho donantes TEST independientes: 240 simuladas y ocho naturales.

La referencia primaria corresponde a proporciones por número de células. La fracción UMI se evaluó de manera complementaria.

#### Resultados principales: mezclas simuladas

| Método | MAE (pp) | RMSE (pp) |
|---|---:|---:|
| Basal | 8,4487 | 11,9258 |
| NNLS | 9,8403 | 16,8169 |
| MuSiC | 7,8110 | 12,3355 |

#### Resultados secundarios: mezclas naturales

| Método | MAE (pp) | RMSE (pp) |
|---|---:|---:|
| Basal | 8,8282 | 13,6212 |
| NNLS | 9,2892 | 17,3736 |
| MuSiC | 6,6186 | 10,8523 |

#### Contraste de hipótesis

- Reducción relativa del MAE de MuSiC frente al basal: 7,55%.
- Diferencia media pareada: -0,6377 puntos porcentuales.
- IC95% bootstrap: [-1,9141; 0,9821] puntos porcentuales.
- 10.000 remuestreos pareados a nivel de donante.
- Seis de ocho donantes presentaron menor MAE con MuSiC.

La hipótesis recibe apoyo descriptivo, pero el resultado es inconcluso respecto de la superioridad de MuSiC. El intervalo incluye cero y no demuestra equivalencia entre métodos.

#### Hallazgos y limitaciones

- MuSiC obtiene menor MAE en tres de cuatro escenarios.
- MuSiC obtiene menor MAE en cinco de nueve tipos celulares.
- El basal presenta menor RMSE global en mezclas simuladas.
- B-cells presenta un sesgo de +21,46 pp con MuSiC.
- B-cells representa el 57,34% del error cuadrático de MuSiC.
- En 30 mezclas simuladas de un único donante sin B-cells observadas, MuSiC estima una proporción media de 34,41%.
- Se observaron diferencias relevantes entre fracción celular y fracción UMI.
- Las mezclas repetidas no se consideran réplicas biológicas independientes.
- No se modificaron referencias ni predicciones utilizando TEST.

[Protocolo metodológico](docs/D_Evaluacion_Independiente/01_protocolo/03_protocolo_metodologico.md).

[Resultados del objetivo D](docs/D_Evaluacion_Independiente/).

[Conclusiones científicas](docs/D_Evaluacion_Independiente/07_figuras_conclusiones/04_conclusiones_objetivo_D.md).

[Auditoría final D08](docs/D_Evaluacion_Independiente/08_auditoria_final/).

![Evaluación independiente](figures/D_Evaluacion_Independiente/07_figuras_conclusiones/01_metricas_globales.png)

![Contraste primario e intervalo bootstrap](figures/D_Evaluacion_Independiente/06_bootstrap_donantes/03_contraste_IC95.png)

![MAE por tipo celular](figures/D_Evaluacion_Independiente/07_figuras_conclusiones/02_heatmap_MAE_tipo.png)

### E. Aplicación exploratoria a TCGA-BRCA

Se verificaron 1.093 archivos de tumores primarios mediante MD5 (679 OCT, 414 Unknown; 55 alertas QC, sin exclusión automática). Se armonizaron 20.288 símbolos génicos unívocos y 425 de 450 marcadores NNLS. La deconvolución se limitó a un piloto de 50 muestras, no a la cohorte completa. Se conservaron las cuatro combinaciones MuSiC/NNLS425 y Counts/TPM.

| Configuración | Spearman ABSOLUTE (n=48) | Spearman TILs (n=42) |
|---|---:|---:|
| MuSiC Counts | 0,371 | 0,236 |
| MuSiC TPM | 0,471 | -0,004 |
| NNLS425 Counts | 0,396 | 0,195 |
| NNLS425 TPM | 0,257 | 0,405 |

MuSiC TPM mostró la mayor correlación tumoral observada (IC95% 0,163–0,718); NNLS425 TPM la mayor correlación B+T con TILs (IC95% 0,098–0,674). No se demuestra superioridad entre métodos ni exactitud de las nueve poblaciones. MuSiC TPM estimó B+T igual a cero en 40/42 muestras. La sensibilidad a unidades es una limitación central.

PAM50 estuvo disponible en 35/50 muestras (LumA 16, LumB 8, Basal 7, Her2 3, Normal 1). No se ejecutó Kruskal-Wallis por no cumplir el mínimo predefinido de cinco pacientes por cada subtipo principal. Asociaciones descriptivas, sin ajuste multivariable ni interpretación causal.

Las auditorías R02, R02b y R03a documentaron consistencia FPKM/TPM, efectos diferenciales por marcador y limitaciones de agregación de compartimentos. No se modificaron las referencias congeladas. La selección retrospectiva de configuraciones en E16 es exploratoria.

[Resultados integrados E18b](docs/E_Analisis_Bulk/18b_integracion/) · [Auditorías](docs/R_Rescate_TCGA/).

![Pureza tumoral](figures/E_Analisis_Bulk/16a_ABSOLUTE/01_pureza.png)

![Infiltración linfocitaria](figures/E_Analisis_Bulk/16b_TILs/01_TILs.png)

![PAM50 descriptivo](figures/E_Analisis_Bulk/17_PAM50/01_PAM50.png)

### F. Discusión y conclusiones

[Discusión crítica](docs/F_Discusion_Conclusiones/F_discusion_conclusiones.md). La evidencia apoya el uso exploratorio, no clínico, de la deconvolución. El rendimiento depende de población, método y unidad; el contraste bootstrap de TEST no demuestra superioridad de MuSiC frente al basal. No se combinan fracciones de métodos diferentes.
## 6. Diccionario de variables

Se documentan variables principales de A, B, C y E, incluida la extensión final E13–E18:

- 156 registros; extensión E13–E18 verificada por encabezados.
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

## 8. Alcance metodológico final

A–D completados; E exploratorio y F desarrollado. Los resultados no constituyen validación clínica. Las ejecuciones finales se realizaron en Windows tras problemas de infraestructura Kutral. No se ejecutó la deconvolución masiva de TCGA.

## 9. Referencias principales

- Wu et al. (2021). A single-cell and spatially resolved atlas of human breast cancers. Nature Genetics. https://doi.org/10.1038/s41588-021-00911-1
- Wang et al. (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. Nature Communications. https://doi.org/10.1038/s41467-018-08023-x
- Avila Cobos et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data. Nature Communications. https://doi.org/10.1038/s41467-020-19015-1

La metodología y las referencias específicas de cada etapa se encuentran en sus correspondientes carpetas de documentación.

- Tran et al. (2023). Performance of tumour microenvironment deconvolution methods in breast cancer using single-cell simulated bulk mixtures. https://doi.org/10.1038/s41467-023-41385-5
- Carter et al. (2012). Absolute quantification of somatic DNA alterations in human cancer. https://doi.org/10.1038/nbt.2203
- Saltz et al. (2018). Spatial Organization and Molecular Correlation of Tumor-Infiltrating Lymphocytes Using Deep Learning on Pathology Images. https://doi.org/10.1016/j.celrep.2018.03.086
- UCSC Xena: https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix

## 10. Alcance de la entrega

El repositorio conserva las entregas parciales y documenta los objetivos A–F. El piloto TCGA incluye 50 muestras; las asociaciones son descriptivas. No se distribuyen datos clínicos individuales. La publicación final y la restauración integral desde datos crudos requieren verificación.

[Historial y trazabilidad](docs/HISTORIAL_Y_TRAZABILIDAD.md).
