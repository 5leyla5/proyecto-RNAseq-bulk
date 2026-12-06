# D02 - Fraccion celular versus fraccion UMI

## Metodologia

Se utiliza la membresia original de las 248 mezclas C02.
No se reconstruyen ni se remuestrean las mezclas.
Los UMI celulares se recuperan de metadata_test.rds.
Se valida la composicion celular original en cada mezcla.

Fraccion celular: numero de celulas del tipo / total.
Fraccion UMI: suma UMI del tipo / suma UMI de la mezcla.
Delta: fraccion UMI menos fraccion celular, en pp.

La distancia de variacion total corresponde a la mitad de la suma de diferencias absolutas entre ambas composiciones.

## Agregacion

Se resumen las mezclas dentro de cada donante y escenario.
Cada donante contribuye con igual peso.
Las mezclas naturales se analizan separadamente.

## Interpretacion

Un delta positivo indica mayor contribucion relativa de UMI que abundancia celular.
Un delta negativo indica menor contribucion relativa de UMI que abundancia celular.
Estas diferencias no demuestran por si solas errores de deconvolucion.

## Limitaciones

Los UMI representan RNA capturado y dependen del contenido celular y de factores tecnicos.
No constituyen una medida absoluta del RNA biologico.
La verdad primaria sigue siendo la fraccion celular.
La fraccion UMI es un analisis complementario.
No se ajustan referencias ni predicciones.
No se calculan metricas predictivas en D02.
