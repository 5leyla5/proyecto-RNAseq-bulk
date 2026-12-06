# B09 - Similitud transcriptomica

Perfiles pseudobulk de donantes TRAIN.
Comparaciones dentro del mismo donante.
Minimo 50 celulas por perfil.
Minimo operativo de cuatro donantes por par.

Similitud coseno en cuatro conjuntos:
- Todos los genes activos en CPM.
- Firma NNLS450 en CPM.
- Todos los genes activos en log1p(CPM).
- Firma NNLS450 en log1p(CPM).

La normalizacion usa la biblioteca completa.
Cada donante tiene igual peso dentro de cada par.
Los pares insuficientes se conservan en las tablas.

Analisis descriptivo complementario post-hoc.
La similitud depende de los genes y la escala.
No demuestra causalidad de errores de MuSiC.
No constituye validacion predictiva independiente.
No se modifica la firma NNLS ni MuSiC.
No se utiliza TEST.
