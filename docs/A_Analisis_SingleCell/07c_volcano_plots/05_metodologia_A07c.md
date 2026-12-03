# Bioinformática II — Objetivo A/07c: Volcano Plots

- Contrastes: clústeres 9, 11, 19, 23 y 26, cada uno contra todos los demás.
- Entrada: objeto A/07b01, capa RNA/data almacenada en BPCells row-major.
- Función: Seurat::FindMarkers, test.use='wilcox', only.pos=FALSE,
  min.pct=0, logfc.threshold=0, max.cells.per.ident=1500, random.seed=42,
  densify=FALSE. Otros mínimos internos de Seurat pueden excluir genes.
- Estas comparaciones no son equivalentes al A/07b02, que evaluó solo genes positivos.
- Colores del volcano: p_val_adj (Bonferroni)<0.05 y |avg_log2FC|>=0.25.
- Para etiquetas: también |avg_log2FC|>=0.5 y |pct.1-pct.2|>=0.10.
- En el eje Y, los p=0 por underflow se representan usando piso 1e-300,
  y valores -log10(p)>50 se muestran a 50. Valores sin truncar en los CSV.
- El muestreo del test se limita a 1500 células por identidad (clúster y resto).
- Por lo tanto se trata de resultados exploratorios, sin independencia por donante.
- NO concluye malignidad, ni validación de 32 clústeres, ni DE paciente-nivel.
- La selección de genes del objetivo B requiere donantes TRAIN separados previamente.
- No se modifican los conteos UMI ni los objetos A/06 o A/07b01.
