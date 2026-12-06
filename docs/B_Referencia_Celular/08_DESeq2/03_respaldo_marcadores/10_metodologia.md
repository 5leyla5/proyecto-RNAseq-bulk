# B08c - Respaldo estadistico de marcadores

Se reutilizan los resultados DESeq2 de B08b.
Se auditan los 450 marcadores NNLS congelados.
El log2FC se orienta hacia el tipo objetivo.

Respaldo: padj <0.05 y log2FC orientado >=1.
Respaldo parcial: padj <0.05 y 0 < log2FC <1.
Direccion contraria: padj <0.05 y log2FC negativo.

Se distinguen resultados no significativos,
genes filtrados y comparaciones no elegibles.
Los porcentajes usan los contrastes elegibles.
Las comparaciones sin donantes no se cuentan
como ausencia de respaldo estadistico.

No se aplica un FDR global entre contrastes.
El analisis se realiza en los mismos datos TRAIN
usados para seleccionar la firma.
No constituye validacion estadistica independiente.
No se demuestra especificidad universal.

No se cambian los marcadores congelados.
No se modifica NNLS, MuSiC ni TEST.
El analisis es complementario y post-hoc.
