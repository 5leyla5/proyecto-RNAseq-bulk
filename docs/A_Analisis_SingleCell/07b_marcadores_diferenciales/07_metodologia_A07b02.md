# A/07b02 - DE exploratorio de marcadores por cluster

- Objeto derivado A07b01 con RNA/data BPCells row-major. A06 intacto.
- Seurat::FindAllMarkers, Wilcoxon, 32 clusters, comparacion uno contra resto.
- Se prueban genes disponibles en RNA (no restringido a 2000 HVG).
- min.pct=0.10, logfc.threshold=0.25, only.pos=TRUE, return.thresh=1.
- max.cells.per.ident=1500 y semilla 42: resultados EXPLORATORIOS SUBMUESTREADOS.
- p_val_adj de Seurat corresponde a ajuste Bonferroni; no llamarlo FDR.
- Los valores p a nivel celular no constituyen inferencia independiente por paciente.
- 06_top3_por_cluster filtra Bonferroni<0.05, avg_log2FC>=0.5 y delta pct>=0.10.
- La seleccion para firma predictiva en objetivo B se hara SOLO con donantes TRAIN.
- No se sustituye evidencia de malignidad ni se reclasifican automaticamente celulas.
