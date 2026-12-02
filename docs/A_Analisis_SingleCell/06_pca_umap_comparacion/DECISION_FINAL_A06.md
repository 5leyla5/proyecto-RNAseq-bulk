# Objetivo A/06 — Cierre metodológico de PCA, clustering y UMAP

**Proyecto:** Bioinformática II — GSE176078 / TCGA-BRCA
**Fecha de decisión:** 2 de diciembre de 2026
**Estado:** decisión de análisis exploratorio (no validación predictiva)
**Datos:** GSE176078, 100.064 células, 29.733 genes, 26 donantes, 9 categorías celulares principales.

## 1. Decisión definitiva

Se adopta **2.000 genes altamente variables (HVG) y las primeras 20 componentes principales (PC 1–20)** como configuración principal para el análisis exploratorio del objetivo A. Se conservan como análisis comparativos **3.000 HVG + 20 PC** y **2.000 HVG + 12 PC**. No se borran los resultados previos.

La configuración de referencia corresponde a: normalización `LogNormalize` (factor 10.000), selección `FindVariableFeatures(..., selection.method = "vst")` con 2.000 HVG, `ScaleData()` sobre dichos HVG, `RunPCA(..., npcs = 30)`, `FindNeighbors(..., dims = 1:20)`, `FindClusters(..., resolution = 0.5, random.seed = 42)` y `RunUMAP(..., dims = 1:20, n.neighbors = 30, min.dist = 0.3, seed.use = 42)`. **Se calcularon 30 PC; se usaron 20 para vecinos, clústeres y UMAP.**

Los conteos UMI crudos se mantienen en la capa `counts` del objeto original respaldado por BPCells. No se utiliza la normalización para sumar conteos pseudobulk.

## 2. Pruebas efectuadas

| Configuración | Células | Clústeres | Concordancia con tipo dominante del clúster | Concordancia con donante dominante | Clústeres >=100 células y >=80 % de un donante |
|---|---:|---:|---:|---:|---:|
| 2.000 HVG + 20 PC | 100.064 | 32 | 96,779 % | 44,816 % | 12 |
| 3.000 HVG + 20 PC | 100.064 | 34 | 96,89 % | 44,44 % | 13 |
| 2.000 HVG + 12 PC | 100.064 | 28 | 93,786 % | 41,336 % | 9 |

La diferencia global al aumentar de 2.000 a 3.000 HVG fue pequeña (aprox. +0,11 puntos porcentuales). Los análisis de 2.000 HVG ya ofrecen una representación comparable con menos variables.

### Observación decisiva: células B

- Con **2.000 HVG + 20 PC**, 92,39 % de las 3.206 células B pertenecía a clústeres dominados por B-cells.
- Con **2.000 HVG + 12 PC**, **ningún clúster** tenía a B-cells como tipo dominante. **2.977 B-cells**, equivalentes a aproximadamente 92,9 % del total de B-cells, se concentraron en el clúster 1, que tenía 7.816 células y estaba dominado por **4.425 T-cells**.
- La reducción a 12 PC parece fusionar poblaciones inmunitarias que con 20 PC permanecían mejor separadas. Por esto se mantiene **PC 1–20** como elección exploratoria.

### Observación adicional: epitelio normal / tumoral

- Con 2.000 HVG + 20 PC, **1.227** células *Normal Epithelial* estaban en clústeres dominados por *Cancer Epithelial*.
- Con 2.000 HVG + 12 PC, fueron **1.240**. Con 3.000 HVG + 20 PC, fueron aproximadamente **1.227**.
- Este resultado justifica revisar marcadores y anotaciones en A/07. **No** demuestra identidad mal asignada, malignidad, contaminación ni origen clonal.

## 3. Interpretación y límites

La métrica denominada aquí «concordancia dominante» es la proporción de células cuya anotación coincide con la etiqueta celular más frecuente de su clúster, ponderada por tamaño de clúster. **No mide precisión predictiva ni desempeño de deconvolución**, y puede mejorar simplemente al producir más clústeres.

La concentración de ciertos clústeres en un donante no equivale por sí sola a un efecto de lote: puede reflejar variación biológica, diferencias de subtipo o características técnicas. No se aplicó una corrección de lote de manera automática. La elección de 20 PC es **provisional para el objetivo A**, respaldada por evidencia descriptiva de estructura celular; la referencia del objetivo B se construirá con donantes de entrenamiento separados antes de seleccionar sus marcadores, sin reutilizar automáticamente los HVG exploratorios.

## 4. Resultados y archivos reproducibles

**Scripts utilizados, ejecutados en nodos de Kutral mediante Slurm:**

- `scripts/A_Analisis_SingleCell/05_comparar_hvg_2000_3000.R` y `.sbatch`: normalización y HVG 2.000/3.000.
- `scripts/A_Analisis_SingleCell/06_pca_umap_hvg.R` y `.sbatch`: PCA, clustering, UMAP con 20 PC para ambas variantes HVG.
- `scripts/A_Analisis_SingleCell/06b_reexportar_figuras_legibles.R` y `.sbatch`: mejoras exploratorias de visualización.
- `scripts/A_Analisis_SingleCell/06c_figuras_finales_hvg2000.R` y `.sbatch`: **ocho figuras finales**, sin recalcular PCA o UMAP.
- `scripts/A_Analisis_SingleCell/06d_pc12_hvg2000.R` y `.sbatch`: comparación 12 PC contra 20 PC.
- `scripts/A_Analisis_SingleCell/06e_comparar_tipos_pc12_pc20.py`: tabla complementaria de concordancia por tipo, calculada sobre CSV.

**Evidencias tabuladas:**

- `docs/A_Analisis_SingleCell/05_comparacion_hvg/`: HVG, normalización y parámetros.
- `docs/A_Analisis_SingleCell/06_pca_umap_comparacion/hvg2000/` y `hvg3000/`: resúmenes de clústeres y parámetros.
- `docs/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/`: parámetros y tabla de tamaños de clúster.
- `docs/A_Analisis_SingleCell/06d_pc12_hvg2000/`: comparativa PC12/PC20, por tipo/donante, metodologías y `sessionInfo()`.

**Figuras principales (2.000 HVG + 20 PC):**

- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/01_pca_pc1_pc2_tipos.png` — PCA PC1/PC2 por tipo.
- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/02_elbow_pca.png` — Elbow Plot.
- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/03_clusters_umap_colores.png` y `04_clusters_umap_etiquetas.png` — clústeres sobre UMAP.
- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/05_tamano_clusters.png` — tamaño de clústeres.
- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/06_umap_tipos_celulares.png` — **UMAP anotado principal**.
- `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/07_umap_subtipo.png` y `08_umap_donante.png` — variación por subtipo y donante.

Los objetos Seurat/UMAP PCA se guardan localmente bajo `data/processed/GSE176078/` (ignorado por Git), incluidos `seurat_a06_hvg2000.rds`, `seurat_a06_hvg3000.rds` y `seurat_a06_hvg2000_pc12.rds`. Los archivos originales tampoco se publican.

**Ejecución confirmada:** A/06d con PC12, trabajo Slurm `1111494`, `COMPLETED`, `ExitCode 0:0`, 6 min 29 s. Las demás evidencias fueron generadas y revisadas en Kutral durante las pruebas A/05–A/06. Los logs Slurm permanecen localmente en `logs/`.

## 5. Próximos pasos

1. Revisar marcadores celulares y las anotaciones de B-cells, T-cells, Myeloid, CAFs y de las poblaciones epiteliales (A/07), siguiendo la secuencia de los prácticos de Noemí.
2. Completar el cierre del objetivo A documentando distribución de tipos celulares y límites de inferencia.
3. **Separar donantes antes** de construir la referencia y seleccionar marcadores del modelo (objetivo B); la evaluación pseudobulk se hará únicamente en donantes reservados.

**Conclusión:** se selecciona **2.000 HVG + 20 PC** como configuración exploratoria principal de A/06. Las alternativas probadas quedan registradas como análisis de sensibilidad, no como resultados descartados o borrados.
