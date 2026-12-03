# A/07a - Revision exploratoria de marcadores conocidos

- Entrada: seurat_a06_hvg2000.rds (2000 HVG, PC 1:20, res=0.5, 32 clusters).
- Se revisan genes marcadores predefinidos, por tipo anotado y por cluster.
- DotPlot y VlnPlot usan todas las 100064 celulas y la capa `data` LogNormalize.
- FeaturePlot usa una submuestra aleatoria de hasta 30000 celulas, semilla 42,
  exclusivamente para visualizacion; los identificadores quedan en CSV.
- EPCAM, KRT8 y KRT18 son marcadores epiteliales compartidos y no demuestran malignidad.
- Las anotaciones de referencia no equivalen a etiquetas confirmadas independientemente.
- NO se hace FindAllMarkers todavia; sera la etapa A/07b tras revisar expresion.
- Los HVG y marcadores del futuro modelo B deben seleccionarse SOLO en donantes train.
- No se alteran conteos UMI ni se sobrescriben objetos Seurat.
- Revisar los genes ausentes en 01_panel_marcadores_disponibilidad.csv.
