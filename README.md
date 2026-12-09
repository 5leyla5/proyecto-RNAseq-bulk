# Deconvolución celular de RNA-seq bulk en cáncer de mama

**Proyecto 2 | Bioinformática II**

Magíster en Informática Médica  
Universidad de Chile  
Autora: Leyla Victoria Saavedra Quinteros  
Diciembre de 2026

## Entrega final

- [Informe científico PDF](docs/Entrega_Final/Informe_Final.pdf)
- [Informe científico HTML](docs/Entrega_Final/Informe_Final.html)
- [Informe reproducible R Markdown](docs/Entrega_Final/Informe_Final.Rmd)
- [Resultados principales A–F](docs/Entrega_Final/INDICE_RESULTADOS.md)
- [Instrucciones para reproducir el informe](docs/Entrega_Final/LEEME_informe.md)

## Pregunta de investigación

¿Con qué precisión puede una referencia celular construida
a partir de scRNA-seq estimar proporciones conocidas de
tipos celulares en mezclas pseudobulk de donantes
independientes, y es técnicamente factible aplicar ese
procedimiento a tumores primarios de TCGA-BRCA?

## Hipótesis

Un método de deconvolución desarrollado con donantes TRAIN
obtendrá menor MAE en donantes TEST que un comparador basal
basado en la composición promedio de TRAIN.

## Datos utilizados

| Dataset | Descripción | Rol |
|---|---|---|
| GSE176078 | 100.064 células de 26 donantes | Referencia y evaluación |
| TCGA-BRCA | RNA-seq bulk de tumores primarios | Aplicación principal |
| GSE255359 | 76 muestras BASE | Transferibilidad complementaria |

Fuentes públicas:

- [GEO GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078)
- [GDC TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA)
- [GEO GSE255359](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255359)

## Metodología y objetivos

| Objetivo | Procedimiento |
|---|---|
| A | Caracterización single-cell, QC, PCA, UMAP y marcadores |
| B | Referencia celular construida con 18 donantes TRAIN |
| C | 248 mezclas pseudobulk de ocho donantes TEST |
| D | Evaluación independiente frente a proporciones conocidas |
| E | Aplicación a bulk real y características tumorales |
| F | Interpretación crítica, limitaciones y conclusiones |

Las referencias fueron congeladas antes de la evaluación
TEST. MuSiC fue seleccionado como método principal mediante
validación interna LODO. NNLS se utilizó como alternativa
y la composición promedio de TRAIN como comparador basal.

## Resultados principales

### Caracterización single-cell

100.064 células, 29.733 genes, 26 donantes y nueve
poblaciones celulares.

![UMAP](figures/A_Analisis_SingleCell/10_concordancia_final/02_UMAP_tipos_originales.png)

### Evaluación independiente

| Método | MAE simulado (pp) | RMSE simulado (pp) |
|---|---:|---:|
| Basal | 8,45 | 11,93 |
| MuSiC | 7,81 | 12,34 |
| NNLS450 | 9,84 | 16,82 |

Diferencia de MAE MuSiC menos basal: -0,64 pp.
IC95 % bootstrap por donante: [-1,91; 0,98] pp.

La hipótesis recibe apoyo descriptivo, pero no se
demostró superioridad estadística.

### Aplicación a TCGA-BRCA

Se analizaron 50 pacientes en el piloto y 1.037 pacientes
adicionales, sin superposición.

| Contraste en cohorte adicional | N | MuSiC | NNLS425 |
|---|---:|---:|---:|
| Cancer Epithelial vs. ABSOLUTE | 970 | 0,515 | 0,322 |
| B-cells + T-cells vs. TILs | 850 | 0,171 | 0,270 |

Valores expresados como correlaciones de Spearman.

Se evaluaron diferencias según PAM50 en 784 pacientes
de los cuatro subtipos moleculares principales.

La asociación MuSiC-ABSOLUTE se mantuvo positiva tras
el ajuste exploratorio por edad, estadio, preservación
registrada y PAM50.

### Conclusión

La deconvolución permitió recuperar información relevante
sobre composición celular y características tumorales,
con rendimiento dependiente de la población y el método.

No se demostró exactitud clínica de las proporciones
estimadas en bulk real.

## Reproducibilidad

- R 4.5.3.
- Seurat 5.6.0.
- BPCells 0.3.1.
- MuSiC 1.0.0.
- nnls 1.6.
- DESeq2 1.50.2.
- renv.lock: 213 paquetes registrados.

MuSiC conserva el commit:

`f21fe67f5670d5e9fca0ad7550abaae3423eb59c`

Consultar la documentación:

- [Guía técnica de ejecución](GUIA_TECNICA.md)
- [Diccionario de variables](docs/DICCIONARIO_VARIABLES.md)
- [Historial y trazabilidad](docs/HISTORIAL_Y_TRAZABILIDAD.md)
- [Dependencias](renv.lock)
- [Scripts](scripts/)

Para restaurar las dependencias:

    renv::restore()

Para regenerar el informe desde la raíz del repositorio:

    Rscript --vanilla scripts/00_render_informe_final.R

El informe utiliza resultados previamente calculados,
sin reajustar los modelos.

El desarrollo comenzó en Kutral y continuó en Windows
debido a incidencias del almacenamiento BeegFS.
La reconstrucción integral desde datos crudos en un
entorno limpio no ha sido verificada de principio a fin.

## Material complementario

La sensibilidad Counts/TPM, GSE255359, los compartimentos
celulares y otros análisis secundarios se encuentran
documentados en el índice de resultados.

Los datos originales, objetos procesados y nuevos
resultados individuales se conservan localmente.