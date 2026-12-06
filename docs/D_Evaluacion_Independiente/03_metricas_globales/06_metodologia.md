# D03 - Evaluacion cuantitativa global TEST

## Evaluacion primaria

240 mezclas simuladas de ocho donantes TEST.
La verdad primaria es la fraccion celular.
Las mezclas naturales se analizan separadamente.
Cada donante aporta el mismo peso.

## Metricas

MAE: promedio del error absoluto en pp.
RMSE: raiz del promedio del error cuadratico en pp.
BIAS: promedio del error firmado en pp.

El RMSE global es la raiz del MSE promediado entre donantes.
Tambien se informa la media de los RMSE individuales por donante.

El sesgo global es aproximadamente cero por la naturaleza composicional de las proporciones.
El sesgo por tipo celular se evaluara en D04, donde resulta informativo.

## Contraste primario

Delta MAE = MAE MuSiC menos MAE BASE.
Un delta negativo favorece descriptivamente a MuSiC.
Un delta positivo favorece descriptivamente al basal.

Este paso no establece significacion estadistica. La incertidumbre se evaluara en D06.

## Analisis complementario

Se comparan los errores respecto de la fraccion UMI.
La fraccion UMI no sustituye la verdad celular ni modifica la hipotesis principal.

## Integridad

No se reajustan modelos ni se modifican predicciones.
No se eliminan mezclas segun el error observado.
No se modifica la seleccion del metodo principal.
