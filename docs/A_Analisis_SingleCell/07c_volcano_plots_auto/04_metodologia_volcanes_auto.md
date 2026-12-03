# A/07c03: volcano plots con eje Y automatico (sin recorte de 50/80)

- Entrada: cinco CSV originales de FindMarkers A/07c (clusteres 9, 11, 19, 23 y 26).
- No se ejecuta FindMarkers, no se abre ni modifica Seurat; los CSV originales no se modifican.
- La altura de cada punto con p_adj>0 es -log10(p_adj), SIN topes o truncamientos.
- Los valores p_adj=0 son underflow de representacion: se muestran con triangulos a altura indicativa por encima del maximo finito.
- El eje Y se ajusta AUTOMATICAMENTE al rango de los cinco CSV (misma escala para comparacion).
- Solo se aplica una transformacion VISUAL pseudo-log (sigma=6), etiquetando las marcas con valores reales de -log10(p_adj).
- Nunca interpretar distancias verticales de ese eje como lineales.
- Umbrales de color conservados: p_adj<0.05 y |avg_log2FC|>=0.25.
- Resultados exploratorios: Wilcoxon por celula, maximo 1500 por identidad, no ajustado por donante.
