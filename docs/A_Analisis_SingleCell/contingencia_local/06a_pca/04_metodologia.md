# A/06a - Reconstruccion local PCA

- Entrada: objeto normalizado A05 local.
- Se utilizan los 2000 HVG seleccionados en Kutral.
- ScaleData exclusivamente sobre estos HVG.
- RunPCA: 30 componentes, approx=TRUE, semilla 42.
- No se eliminan genes ni celulas del objeto.
- Se retira scale.data despues del PCA para ahorrar RAM.
- Los embeddings PCA permanecen disponibles.
- Los porcentajes de varianza son relativos a los 30 PC.
- No se ha ejecutado clustering ni UMAP.
- No se sobrescriben resultados de Kutral.
