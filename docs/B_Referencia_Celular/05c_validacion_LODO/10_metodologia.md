# B/05c - Validacion interna LODO

18 donantes TRAIN; 17 ajuste y 1 validacion por fold. TEST original no utilizado.
Una mezcla natural y 30 simuladas de 500 celulas por donante; sin reemplazo dentro de mezcla, posible solapamiento entre mezclas.
Uniforme: pesos iguales por celula. Balanced: pesos inversos a frecuencia del tipo. Variable: pesos exponenciales por tipo divididos por frecuencia.
Balanced y variable son muestreos ponderados, no cuotas exactas. Verdad = composicion realizada. No se crean celulas sinteticas.
NNLS en escala lineal; referencia relativa media por donante escalada por UMI promedio por tipo. Coeficientes normalizados a suma uno.
Baseline: promedio de proporciones celulares por donante de ajuste, incluyendo todos los tipos y ceros de ausencia.
Criterio primario: MAE sobre simuladas con igual peso por donante y tipo; natural se analiza por separado.
RMSE: raiz del promedio de errores cuadrados. Sesgo global firmado es trivial por cierre composicional; interpretar sesgo por tipo.
Se requiere factibilidad en los 18 folds y TRAIN completo para ranking principal. No se selecciona ganador automaticamente.
La validacion interna estima desempeno para seleccionar parametros; no sustituye TEST. Mezclas correlacionadas dentro de donante.
Los umbrales, 500 celulas y 10 replicas por escenario son decisiones experimentales, no optimos publicados.
El escalado UMI aproxima contribucion celular, no contenido absoluto de ARN ni garantiza transporte a TCGA.
Tran et al. 2023: https://doi.org/10.1038/s41467-023-41385-5
Avila Cobos et al. 2020: https://doi.org/10.1038/s41467-020-19015-1
Wang et al. 2019: https://doi.org/10.1038/s41467-018-08023-x
NNLS: https://CRAN.R-project.org/package=nnls
