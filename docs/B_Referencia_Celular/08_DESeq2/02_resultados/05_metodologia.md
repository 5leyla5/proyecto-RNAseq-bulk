# B08b - Expresion diferencial pseudobulk

Se utilizan exclusivamente donantes TRAIN.
Se ejecutan los contrastes elegibles de B08a.
Conteos UMI crudos agregados por donante y tipo.
Minimo 50 celulas por perfil.
Minimo cuatro donantes pareados.

Prefiltro: >=10 conteos en >=3 perfiles.
Normalizacion mediante poscounts.
Modelo binomial negativo: ~ Patient + tipo.
Prueba de Wald y ajuste BH por contraste.
Filtrado independiente de DESeq2 habilitado.
No se realiza reemplazo automatico de outliers.

Genes destacados: FDR <0.05 y |log2FC| >=1.
El umbral de FC se aplica despues del contraste.
No es una prueba formal de efecto minimo.

No existe ajuste global conjunto de los 28 contrastes.
La normalizacion entre tipos celulares puede
verse afectada por diferencias transcriptomicas amplias.
No se estima abundancia absoluta de RNA.
Los pares de donantes varian entre comparaciones.

Analisis complementario post-hoc en TRAIN.
No constituye validacion predictiva independiente.
No se modifican las referencias congeladas.
No se modifica ninguna prediccion TEST.
