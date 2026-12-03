# A/07b03a - Heatmap de 27 marcadores conocidos (A07a)

- Entrada: objeto derivado row-major A07b01 (A06 inalterado).
- Genes: panel de 27 predefinidos en A07a (no seleccion de FindAllMarkers).
- Se muestran hasta 50 celulas por cluster; muestra con semilla 42 guardada en CSV.
- ScaleData solo sobre la submuestra y los 27 genes; se grafican z-scores (no UMI crudos).
- DoHeatmap agrupado por los 32 clusters; raster FALSE para evitar dependencias opcionales.
- Figura EXPLORATORIA, no inferencia y no validacion de anotaciones de tumor.
