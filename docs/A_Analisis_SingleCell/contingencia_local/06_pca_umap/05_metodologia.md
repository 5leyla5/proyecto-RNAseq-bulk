# A/06 PCA, clustering y UMAP: 2000 HVG

- Se parte del mismo objeto A/05 normalizado y de conteos crudos preservados.
- Diferencia frente a la otra ejecucion: 2000 HVG.
- ScaleData solo sobre HVG; RunPCA(30 PCs, aprox=TRUE).
- Vecinos y UMAP PCs 1:20, resolution 0.5, n.neighbors 30, min.dist 0.3.
- Se revisan el tipo celular original, clúster, donante y subtipo.
- El UMAP es descriptivo; no se elige el numero HVG solo por estetica.
- Las tablas en docs son agregadas; las coordenadas y objeto grande quedan locales.
