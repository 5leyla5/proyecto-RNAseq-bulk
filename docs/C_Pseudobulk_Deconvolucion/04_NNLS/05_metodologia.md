# C04 - Deconvolucion NNLS TEST

Se utiliza exclusivamente la referencia B06.
Configuracion U50_S4_N50, 450 genes y nueve tipos.

La referencia fue construida con 18 donantes TRAIN.
Se aplica a 248 mezclas de ocho donantes TEST.

Se reproduce la formulacion de B05c.
La mezcla se divide por su biblioteca UMI completa.
Despues se utilizan los 450 genes seleccionados.
No se renormaliza sobre la firma de marcadores.

La matriz de referencia escalada por UMI por tipo
se divide por la constante numerica 10000.

Se utiliza NNLS en escala lineal.
Se comprueba optimalidad mediante condiciones KKT.
Los coeficientes se normalizan a suma uno.

No se utiliza la verdad conocida para ajustar.
No se seleccionan marcadores en TEST.
No se modifica la referencia congelada.

El residuo L2 mide ajuste de expresion.
No equivale al error de proporciones celulares.

Las metricas MAE y RMSE se evaluaran en D.

Fundamento metodologico:
Avila Cobos et al. (2020).
https://doi.org/10.1038/s41467-020-19015-1

Paquete NNLS:
https://CRAN.R-project.org/package=nnls

La formulacion especifica de referencia escalada
es una adaptacion experimental definida en B.
