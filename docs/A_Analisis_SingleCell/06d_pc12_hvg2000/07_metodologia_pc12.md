# A/06d | PCA existente y clustering/UMAP con 12 PC

- Entrada: seurat_a06_hvg2000.rds (calculado con 2000 HVG y PCA de 30 componentes).
- No se repiten NormalizeData, FindVariableFeatures, ScaleData ni RunPCA.
- Se recalculan FindNeighbors, FindClusters (resolution=0.5) y RunUMAP con PC1-12.
- Se mantienen vecinos UMAP=30, min.dist=0.3 y semilla=42.
- Se preserva el objeto anterior de PC1-20; se genera un objeto separado de PC1-12.
- El PCA PC1/PC2 es identico al previo, pues cambiar PCs para UMAP no modifica PCA.
- Las figuras y tablas son exploratorias; alta pureza de clusters no equivale a exactitud de deconvolucion.
- Se comparan pureza descriptiva y concentracion por donante para PC12 y PC20.
- Se prefiere PC12 por criterio exploratorio del Elbow, sujeto a revisar las nuevas metricas.
- NO se seleccionan aqui marcadores para el objetivo B; B utilizara solo donantes de entrenamiento.
