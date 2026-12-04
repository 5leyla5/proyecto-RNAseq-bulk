# B/05b - Firmas candidatas

Se construyen 51 configuraciones exclusivamente TRAIN.
Se comparan umbrales 1, 25 y 50 celulas.

S1: diferencia absoluta positiva.
S2: S1 con SecondFC >= 2.
S3: S2 con deteccion >= 50% de perfiles.
S4: S3 sin genes identificados por prefijos MT/RPL/RPS.
S5: todos los genes detectados en perfiles elegibles.

S1-S4: 25, 50, 100 y 200 genes por tipo.
Se conserva la union de marcadores.
No se completan artificialmente firmas incompletas.

El filtro MT/RP usa prefijos operativos.
No constituye anotacion funcional exhaustiva.

Se estudian rango, similitud coseno y condicion.
La condicion con norma unitaria diagnostica
colinealidad sin diferencias de escala de columnas.

Se conserva una base relativa y otra escalada
por el promedio UMI por celula de cada tipo.
El escalado aproxima diferencias de biblioteca.
No mide contenido absoluto de ARN.

No se renormalizan columnas tras seleccionar genes.

Estas firmas globales son diagnosticas.
No deben utilizarse directamente en folds LODO.
Cada fold recalculara sus propios marcadores,
perfiles elegibles y tamanos de biblioteca.

No se ejecuta deconvolucion.
No se utiliza ningun donante TEST.
No se elige una configuracion ganadora.

## Referencias

Avila Cobos et al. (2020).
https://doi.org/10.1038/s41467-020-19015-1

Wang et al. (2019).
https://doi.org/10.1038/s41467-018-08023-x

SecondFC >= 2 adapta un criterio de Avila Cobos.
No se reproducen sus pruebas estadisticas.

La deteccion del 50%, los prefijos excluidos
y los tamanos de firma son decisiones experimentales.

## Limitaciones

No se demuestra precision predictiva.
No se ha realizado armonizacion final con TCGA.
No se ha ejecutado MuSiC.
La factibilidad debe volver a evaluarse en cada fold.
