# D01 - Protocolo de evaluacion independiente

## Pregunta

Evaluar si la referencia construida exclusivamente con TRAIN permite estimar proporciones celulares en donantes TEST independientes.

## Hipotesis

El metodo principal MuSiC obtiene menor MAE que el comparador basal en las mezclas simuladas de los donantes TEST.

## Poblacion de evaluacion

- 8 donantes TEST independientes.
- 248 mezclas pseudobulk.
- 240 mezclas simuladas: analisis principal.
- 8 mezclas naturales: analisis secundario.
- 9 tipos celulares.
- 3 metodos congelados.
- 6696 predicciones.

## Verdad de referencia

La verdad principal es la fraccion por numero de celulas.
La fraccion de UMI por tipo celular se calculara como analisis complementario, sin sustituir la verdad principal.
Los UMI observados son una aproximacion al contenido de RNA capturado, no una medida absoluta del RNA celular.

## Metricas

- MAE: media de abs(prediccion - verdad).
- RMSE: raiz de la media del error cuadratico.
- BIAS: media de prediccion - verdad.
- Pearson: asociacion lineal.
- Spearman: asociacion monotona.

Los errores se expresaran en puntos porcentuales multiplicando por 100.
Las correlaciones se calcularan por tipo celular. Si alguna variable es constante, se informara NA.

## Evaluacion primaria

Calcular MAE por donante utilizando las 30 mezclas simuladas y nueve tipos celulares.
Cada donante aporta el mismo peso al promedio final. Las mezclas naturales se analizan separadamente.

## Contraste principal

Delta MAE = MAE MuSiC - MAE BASE.

- Delta negativo: menor error de MuSiC.
- Delta positivo: menor error del basal.
- Delta cero: igualdad observada en la metrica.

La igualdad observada no constituye una prueba estadistica de equivalencia.

## Incertidumbre

Bootstrap pareado de los ocho donantes, con reemplazo, 10000 repeticiones, semilla 20261206 e intervalo percentil de confianza del 95%.
Se remuestrea el donante completo, no las mezclas ni las predicciones individuales.
Con ocho donantes la incertidumbre es elevada. El intervalo bootstrap se interpreta como exploratorio.

## Criterio de interpretacion

Si Delta MAE es negativo, existe una ventaja descriptiva de MuSiC frente al basal.
Si el intervalo permanece bajo cero, existe evidencia adicional favorable a la hipotesis, condicionada al diseno y su limitada muestra.
Si el intervalo incluye cero, el resultado se considera inconcluso respecto de la superioridad.
Si Delta MAE es positivo, la hipotesis no recibe apoyo descriptivo en TEST.

## Analisis secundarios

- Comparacion por escenario.
- Comparacion por tipo celular.
- Comparacion por donante.
- Comparacion secundaria NNLS.
- Correlaciones observado versus estimado.
- Fraccion celular versus fraccion UMI.

## Poblaciones ausentes

Ausencia conocida: truth == 0, segun la membresia de la mezcla.
Se informara la proporcion estimada cuando el tipo esta ausente y la frecuencia de estimaciones superiores a 1e-8.
Como analisis exploratorio se informara la frecuencia de estimaciones superiores al 1%.
El 1% es un umbral operativo propio, no un limite biologico validado.

## Reglas de integridad

- No reajustar las referencias utilizando TEST.
- No eliminar mezclas debido a sus errores.
- No seleccionar metodos retrospectivamente.
- No considerar las 248 mezclas independientes.
- Informar resultados favorables y desfavorables.
- Mantener separadas seleccion interna y evaluacion TEST.

## Referencias

Wang et al. (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference.
https://doi.org/10.1038/s41467-018-08023-x

Avila Cobos et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data.
https://doi.org/10.1038/s41467-020-19015-1

Las decisiones concretas de agregacion, bootstrap y contraste son propias del presente estudio.
