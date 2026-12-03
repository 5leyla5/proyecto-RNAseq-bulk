# Bioinformática II — Objetivo A/07a: interpretación de marcadores conocidos

**Fuente de los resultados:** `BioII_A07a_Resultados.zip`, trabajo Slurm 1116889 (COMPLETED, 3-12-2026).
**Datos:** GSE176078, 100.064 células, 26 donantes, 9 tipos celulares anotados, 32 clústeres; objeto A/06 de 2.000 HVG y 20 PC.
**Etapa:** descriptiva/exploratoria; no constituye una validación independiente de anotaciones ni un modelo de deconvolución.

## 1. Integridad y método

- Disponibilidad: 27/27 genes del panel presentes.
- `02_expresion_marcadores_por_tipo.csv`: 9 grupos × 27 genes = 243 combinaciones.
- `03_expresion_marcadores_por_cluster.csv`: 32 clústeres × 27 genes = 864 combinaciones.
- DotPlot y violin: todas las 100.064 células; capa `data` LogNormalize.
- FeaturePlot: submuestra fija de 30.000 células (semilla 42) **solo visual**, con IDs guardados.
- En DotPlot, `pct.exp` representa el porcentaje de células del grupo con expresión detectable, no sensibilidad ni especificidad. `avg.exp.scaled` es una escala relativa por gen; no equivale a conteos UMI.

## 2. Expresión descriptiva por tipo celular

| Población anotada | Genes y % células con detección |
|---|---|
| B-cells | MS4A1 **81,6 %**; CD79A **78,1 %**; CD79B 44,9 % |
| T-cells | CD3D **66,4 %**; CD3E **72,9 %**; TRAC 44,9 % |
| Plasmablasts | MZB1 **92,8 %**; JCHAIN **78,9 %**; CD79A 76,6 % |
| Myeloid | LYZ **85,7 %**; LST1 **75,6 %** |
| CAFs | COL1A1 **90,2 %**; DCN **95,4 %** |
| Endothelial | PECAM1 **84,9 %**; VWF **82,1 %** |
| PVL | RGS5 **67,9 %**; COL1A1 53,0 %; CSPG4 22,6 % |
| Cancer Epithelial | EPCAM **70,7 %**; KRT8 **88,4 %**; KRT18 **91,1 %**; KRT19 84,7 %; KRT17 10,1 %; MKI67 11,6 % |
| Normal Epithelial | EPCAM **63,2 %**; KRT8 **90,7 %**; KRT18 **80,8 %**; KRT19 65,1 %; KRT17 47,0 %; MKI67 0,3 % |

**Interpretación:** las anotaciones muestran patrones esperados para células B, T, plasmablastos, mieloides, CAFs, endoteliales y PVL. CD79A también aparece en plasmablastos, por lo que no debe interpretarse como un marcador exclusivo de células B convencionales. EPCAM/KRT8/KRT18/KRT19 identifican linaje epitelial, no malignidad. La diferencia global de MKI67 sugiere variación proliferativa, pero tampoco demuestra malignidad ni es específica del epitelio tumoral.

## 3. Clústeres que requieren seguimiento

| Clúster | Composición basada en A/06 | Evidencia A/07a y observación |
|---|---|---|
| **9** | B-cells 2.962/3.447 (**85,9 %**); Myeloid 368 (**10,7 %**) | MS4A1 detectable en 73,5 % del clúster; CD79A 71,7 %. Contiene **92,4 % de todas las B-cells** (2.962/3.206). Examinar la minoría mieloide sin asumir error o doblete. |
| **11** | Cancer Epithelial 1.331/2.521 (**52,8 %**); Normal Epithelial 1.172 (**46,5 %**) | EPCAM 70,7 %, KRT18 97,9 %, KRT8 93,7 %. **1.172/1.227 (~95,5 %) de las células normales en clústeres dominados por cáncer** corresponden a este clúster. Los genes epiteliales no resuelven el origen maligno. |
| **12, 22** | Plasmablasts 2.398/2.440 (98,3 %) y 992/1.038 (95,6 %) | MZB1 94,6 % y 88,9 %: buena coherencia descriptiva con su anotación. |
| **19** | T-cells 1.394/1.498 (93,1 %) | CD3D 70,4 %, CD3E 76,8 %, **MKI67 74,4 %**. Posible subgrupo T proliferativo; verificar ciclo celular y donante. |
| **20, 21** | 20: Cancer Epithelial 1.167/1.169 (99,8 %); 21: Normal Epithelial 1.096/1.105 (99,2 %) | **KRT17 94,5 % en clúster 20 y 91,4 % en 21**. KRT17 no separa normal de tumoral de manera general. |
| **26** | Endothelial 455/469 (97,0 %), PVL 13/469 (2,8 %) | PECAM1 96,6 %, VWF 93,0 %, **RGS5 97,0 %**, PDGFRB 82,9 %. Coexpresión de perfiles vasculares/perivasculares: revisar distribuciones por célula, QC y donantes; no concluir automáticamente doblete o transición. |
| **27** | Myeloid 364/375 (97,1 %) | LYZ 90,9 %, LST1 78,7 %, **MKI67 76,3 %**. Posible población mieloide proliferativa; validar con marcadores independientes. |
| **31** | Cancer Epithelial **22/22** (clúster muy pequeño) | EPCAM 95,5 %, KRT18 100 %, **RGS5 95,5 %**, PDGFRB 81,8 %, mientras PECAM1 y VWF solo 4,5 %. Perfil epitelial/perivascular llamativo; priorizar revisión técnica sin eliminar automáticamente. |

## 4. Límites metodológicos

1. Las anotaciones son metadatos de referencia del estudio, no verdad clínica validada por este análisis.
2. Clustering y expresión descriptiva no establecen clasificación predictiva, causalidad, malignidad, identidad clonal ni dobletes por sí solos.
3. La muestra de 30.000 células se utilizó exclusivamente para visualizar UMAP; las tablas no están limitadas a ella.
4. Todos los donantes participan en esta exploración. Los contrastes célula contra célula ignoran la correlación intradonante si se interpretan como inferencia a nivel de pacientes; para inferencia se necesita un diseño por donante/pseudobulk apropiado.
5. En el objetivo B, fijar primero la partición train/test de donantes, y seleccionar genes **solo con train**. No reutilizar como selección de características un análisis hecho con todos los donantes.

## 5. Próxima etapa

- **A/07b:** evaluar `FindAllMarkers()` como exploración de marcadores positivos por clúster, mantener resultados completos y top marcadores por clúster, documentar los criterios de filtrado y la posibilidad de sesgos por donante.
- **Antes de ejecutar un DE masivo**, verificar el orden de almacenamiento de `RNA/data` BPCells, porque `FindAllMarkers` puede transponer temporalmente una capa de acceso por columnas en cada comparación. Se incluye un script reproducible de preflight para verificarlo, sin modificar el objeto Seurat.
- Examinar primero los clústeres 9, 11, 19, 20, 21, 26, 27 y 31.

## 6. Proveniencia

- Resultado A/07a del trabajo Slurm `1116889`, con R 4.5.1, Seurat 6.0.0, BPCells 0.3.1, SeuratObject 5.4.0.
- Composición de clústeres: `docs/A_Analisis_SingleCell/06_pca_umap_comparacion/hvg2000/01_clusters_por_tipo.csv` del commit `53319f4`.
- Parámetros y limitaciones de `FindAllMarkers`: https://satijalab.org/seurat/reference/findallmarkers
- Precaución de almacenamiento BPCells: https://github.com/satijalab/seurat/issues/10334
