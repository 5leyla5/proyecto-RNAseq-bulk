# A09d - Marcadores de la resolucion definitiva

Resolucion 0.2: 24 clusters.
Se conserva el objeto original A08.
No se recalcula normalizacion ni clustering.
Se utiliza RNA/data con BPCells row-major.
FindAllMarkers: Wilcoxon, cluster contra resto.
min.pct=0.10 y logfc.threshold=0.25.
only.pos=TRUE y return.thresh=1.
max.cells.per.ident=1500, semilla 42.

El analisis es exploratorio a nivel celular.
No se modela la dependencia entre celulas
procedentes de un mismo donante.

El ajuste de Seurat es Bonferroni, no FDR.
Marcadores prioritarios: p ajustado <0.05,
log2FC >=0.5 y delta de deteccion >=0.10.

Se senalan clusters con menos de 50 celulas.
La pureza se calcula respecto de etiquetas originales.
No representa confianza de transferencia de etiquetas.

Se utilizan los 26 donantes exclusivamente
para caracterizacion descriptiva del atlas.
Estos marcadores NO modifican la firma NNLS
ni las referencias congeladas en B.
No se modifica ninguna prediccion TEST.

Se complementara con un analisis pseudobulk
considerando al donante y utilizando TRAIN.
