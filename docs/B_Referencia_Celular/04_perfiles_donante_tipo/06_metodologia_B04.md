# B/04 - Agregacion donante-tipo celular

Se utilizan exclusivamente los datos TRAIN de B03.
Los conteos UMI se suman por gen, donante y tipo.
La unidad biologica independiente es el donante.

Se conservan todos los perfiles observados.
Las combinaciones ausentes no se representan
como perfiles de expresion iguales a cero.

Se comprueba la conservacion exacta de conteos
globales, por gen y por perfil.

Se calculan expresion relativa y media por celula.
Se comparan ponderaciones por celula y donante.
Ninguna ponderacion se declara definitiva.

Se exploran umbrales 1, 25, 50 y 100 celulas.
No se eliminan perfiles ni se seleccionan genes.

## Fundamento bibliografico

Wang et al. (2019). Nature Communications 10:380.
https://doi.org/10.1038/s41467-018-08023-x

Documentacion oficial music_basis:
https://xuranw.github.io/MuSiC/reference/music_basis.html

Tran et al. (2023). Nature Communications 14:5758.
https://doi.org/10.1038/s41467-023-41385-5

Los perfiles preservan informacion por donante
para estudiar heterogeneidad y tamano de biblioteca.

## Limitaciones

El tamano de biblioteca UMI no mide directamente
el contenido absoluto de ARN de una celula.
Los umbrales de cobertura son exploratorios.
No se ha ejecutado NNLS ni MuSiC.
No se ha construido la firma definitiva.
