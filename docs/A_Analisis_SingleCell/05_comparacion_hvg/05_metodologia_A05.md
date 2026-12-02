# A/05: comparacion de 2000 vs 3000 HVG

- Fuente: GSE176078, conteos UMI originales, objeto Seurat A/02.
- Se aplico LogNormalize(scale.factor=10000) una sola vez.
- Se genero un ranking de 3000 genes variables con vst.
- Alternativa 2000 = los primeros 2000 del mismo ranking.
- Alternativa 3000 = los 3000 del ranking.
- Solo la representacion exploratoria del objetivo A utiliza estas listas.
- No se borraron celulas, genes ni la capa counts.
- La comparacion de utilidad biologica se completara en A/06 con PCA/UMAP,
  anotaciones, relacion con donantes y coherencia de grupos.
- Los genes de la referencia B se seleccionaran de nuevo SOLO con train.
- Histogramas: muestra aleatoria de 200 celulas x 100 HVG, valores positivos;
  no representan necesariamente la distribucion de todo el dataset.
- El objeto normalizado grande queda en data/processed y no se sube a Git.
