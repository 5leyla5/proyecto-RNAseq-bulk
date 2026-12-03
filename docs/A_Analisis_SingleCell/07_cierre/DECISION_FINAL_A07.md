# Bioinformática II — Objetivo A/07: cierre exploratorio de marcadores

**Fecha:** 3 de diciembre de 2026
**Estudio:** GSE176078; 100.064 células, 29.733 genes, 26 donantes, 9 tipos celulares anotados.
**Base exploratoria:** 2.000 HVG, 20 PC para vecinos/UMAP, resolución 0,5, 32 clústeres.

## Resultados reproducibles

- **A/07a:** revisión de un panel de 27 marcadores conocidos por tipo celular y por clúster mediante DotPlot, FeaturePlot y violines. La señal de genes como CD3D/CD3E (T), MS4A1/CD79A (B), MZB1 (plasmablastos), LYZ/LST1 (mieloides), DCN/COL1A1 (CAFs) y PECAM1/VWF (endoteliales) es coherente con las anotaciones exploratorias.
- **A/07b01:** copia de la capa normalizada RNA/data desde almacenamiento BPCells `col` a `row`. Dimensiones conservadas: 29.733 × 100.064; comprobación puntual de identidad de una submatriz 5 × 5; 32 identidades de clúster conservadas. La comprobación 5 × 5 no equivale a validar todas las entradas. El original A/06 se conserva.
- **A/07b02:** `FindAllMarkers`, contraste un clúster contra el resto, Wilcoxon, `only.pos=TRUE`, `min.pct=0.10`, `logfc.threshold=0.25`, `densify=FALSE`, `max.cells.per.ident=1500`, semilla 42. Resultado: 92.972 asociaciones gen-clúster; 74.041 con p ajustado (Bonferroni) menor que 0,05. No son 74.041 genes únicos. Se conserva archivo completo y top 3 de cada clúster. El filtro `min.pct=0.10` es más permisivo que el ejemplo docente con 0,25; no afirmar equivalencia exacta.
- **A/07b03:** heatmap de 27 marcadores conocidos, y dos heatmaps de top 3 por clúster (96 asociaciones, 80 genes únicos en la figura resultante). Los gráficos utilizan una submuestra de hasta 50 células por clúster; los promedios visuales de z-score **no** son pseudobulk.
- **A/07c:** `FindMarkers` bilateral (`only.pos=FALSE`, `min.pct=0`, `logfc.threshold=0`) para clústeres 9, 11, 19, 23 y 26 versus resto; Wilcoxon, hasta 1.500 células por grupo. Las tablas CSV contienen 29.733 genes por contraste. Se conserva la salida original y se publican como finales los **cinco Volcano Plots con eje Y pseudologarítmico automático** (`figures/A_Analisis_SingleCell/07c_volcano_plots_auto/`). Valores p iguales a cero por precisión numérica se distinguen con triángulos; su altura representativa no es un valor exacto.

## Interpretación inicial y límites

1. El clúster **9** está enriquecido en señales B (MS4A1, CD79A); el **19** presenta señal proliferativa (MKI67, TYMS, PTTG1); el **23** presenta señal ERBB2/GRB7; el **26** expresa genes vasculares/perivasculares (RGS5, ADGRL4, CLEC14A).
2. El clúster **11** agrupa anotaciones Cancer Epithelial y Normal Epithelial; su perfil epitelial (AZGP1, KRT8, KRT18) no demuestra por sí solo malignidad ni resuelve la anotación normal/tumoral.
3. El clúster **31** contiene solo 22 células y requiere examinar donantes, QC y posible mezcla de señal antes de interpretarlo.
4. Los 32 clústeres siguen siendo **exploratorios**: el hecho de que genes seleccionados mediante contraste clúster-vs-resto formen bloques en heatmaps no valida de forma independiente el clustering.
5. La prueba Wilcoxon por célula **no modela la dependencia entre células del mismo paciente**; no interpretar sus p-valores como validación independiente a nivel de donante.
6. **No se ha realizado todavía** una selección de marcadores para la referencia del objetivo B, una separación definitiva de donantes train/test, agregación pseudobulk, NNLS/MuSiC ni validación. La selección de genes para la referencia deberá hacerse usando exclusivamente los donantes de entrenamiento para evitar fuga de información.

## Decisión y siguiente etapa

Conservar A/07 como **caracterización exploratoria completada**, sin afirmar identidad celular final de los 32 clústeres. En **A/08** comparar resoluciones 0,2 / 0,3 / 0,5 / 0,8, estabilidad de agrupamientos, composición por donante, tamaño de clúster y coherencia de marcadores. La referencia final de deconvolución puede construirse sobre los 9 tipos celulares principales si la calidad y cobertura por donante lo respaldan; **no** es obligatorio usar 32 componentes.

Los archivos RDS originales y derivados, BPCells y datos crudos se conservan en `data/` y permanecen fuera de GitHub mediante `.gitignore`.
