# C05 - Deconvolucion MuSiC TEST

Se utiliza la referencia completa TRAIN congelada
en B06: 18 donantes y 56093 celulas.

Se utiliza MuSiC 1.0.0, con el commit registrado
durante la instalacion y validacion interna.

Todos los parametros se recuperan de B06.
No se ajustan parametros utilizando TEST.

Se utilizan conteos crudos como entrada.
No se aplica logaritmo, CPM ni TPM previamente.

Los 29733 genes son compartidos de entrada.
MuSiC realiza internamente sus filtros y seleccion
de genes elegibles durante la estimacion.

Se procesan 31 mezclas por donante TEST.
Cada grupo utiliza la misma referencia TRAIN.
Este agrupamiento conserva el esquema de B05f4.

Se extrae Est.prop.weighted del resultado.
No se renormalizan ni corrigen las predicciones
despues de su estimacion.

Se guardan 2232 proporciones estimadas.
No se utiliza la verdad conocida para ajustar.

La evaluacion MAE, RMSE y sesgo se realiza en D.

Referencia bibliografica:
Wang et al. (2019). Nature Communications 10:380.
https://doi.org/10.1038/s41467-018-08023-x

Documentacion oficial:
https://xuranw.github.io/MuSiC/articles/MuSiC.html
https://xuranw.github.io/MuSiC/reference/music_prop.html
