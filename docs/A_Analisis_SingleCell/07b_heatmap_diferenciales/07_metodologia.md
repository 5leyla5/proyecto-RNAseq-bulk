# Objetivo A/07b03b - heatmap de marcadores diferenciales

- Fuente: 06_top3_por_cluster.csv (A07b02; FindAllMarkers exploratorio)
- El resultado diferencial usa only.pos=TRUE, min.pct=0.10, logfc.threshold=0.25,
  test.use=wilcox, max.cells.per.ident=1500, semilla 42, RNA/data BPCells row.
- Para el top3 se aplico Bonferroni p_val_adj<0.05, avg_log2FC>=0.5 y delta_pct>=0.10.
- Se esperan 3 filas por cluster (96 asociaciones); los genes repetidos se muestran una vez.
- Se eligen hasta 50 celulas por cluster con semilla 42, sin modificar datos originales.
- Solo la submuestra y los genes del heatmap se escalan (ScaleData).
- Grafico 01 = celulas individuales; grafico 02 = media de z-scores en muestra.
- Promedio de z-scores NO es pseudobulk ni estima la expresion media de todas las celulas.
- Exploratorio; no validacion por donante; no identifica malignidad por si solo.
- No utiliza donantes de prueba para seleccionar marcadores del futuro modelo B.
  La referencia B se desarrollara por separado SOLO con donantes train.
