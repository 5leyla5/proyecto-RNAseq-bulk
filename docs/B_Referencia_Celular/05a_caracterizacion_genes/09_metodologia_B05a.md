# B/05a - Caracterizacion genica

Analisis exclusivamente TRAIN.
Se conservan los 133 perfiles originales.

Se identifican alertas mediante 1,5 IQR
en escala log10 del UMI promedio.
No constituyen criterios de exclusion.

Se comparan umbrales de 1, 25 y 50 celulas.
El umbral 100 queda como sensibilidad futura.

Cada perfil observado aporta igual peso
dentro de su tipo celular.

Se calcula media, mediana, desviacion,
deteccion entre donantes y especificidad.

SecondFC compara la media del tipo objetivo
con la mayor media de los otros tipos.
Si el denominador es cero y el numerador
positivo, SecondFC es infinito.
Si ambos son cero, queda como NA.

La deteccion se mide por perfil agregado;
no corresponde al porcentaje de celulas.

El ranking exploratorio usa diferencia absoluta
de expresion relativa frente al tipo alternativo
con mayor expresion, y deteccion como desempate.

No se selecciona una firma definitiva.
No se realizan pruebas de expresion diferencial.
No se calculan p-valores.

La caracterizacion debera repetirse dentro
de cada fold de validacion interna LODO.

Las tablas globales TRAIN no se utilizaran
para seleccionar genes dentro de los folds.

## Referencias

Avila Cobos et al. (2020).
Nature Communications 11:5650.
https://doi.org/10.1038/s41467-020-19015-1

Wang et al. (2019).
Nature Communications 10:380.
https://doi.org/10.1038/s41467-018-08023-x

La estrategia es una adaptacion exploratoria,
no una reproduccion exacta de dichos metodos.

Documentacion oficial MuSiC:
https://xuranw.github.io/MuSiC/reference/music_basis.html

## Limitaciones

Los genes exclusivos observados no implican
exclusividad biologica demostrada.
La similitud celular no mide desempeno predictivo.
No se ha realizado armonizacion con TCGA-BRCA.
Los umbrales y rankings son candidatos.
