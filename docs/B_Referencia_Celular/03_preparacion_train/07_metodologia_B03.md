# B/03 - Preparacion exclusiva de entrenamiento

Se utiliza la particion congelada B02.
18 donantes y 56.093 celulas TRAIN.
Los ocho donantes TEST no contribuyen
a la matriz de entrenamiento.

Se extrae exclusivamente la capa RNA counts.
Se conservan los 29.733 genes originales.
Se mantienen las nueve anotaciones celulares.

No se realiza normalizacion, seleccion de genes,
clustering ni filtrado celular adicional.

La matriz se materializa mediante BPCells.
Se comprueban dimensiones, nombres, conteos
y tamanos de biblioteca.

Se verifica igualdad exacta por bloques
entre conteos originales y guardados.

El tamano de biblioteca corresponde
a la suma de UMI observadas por celula.
No es una medicion directa del contenido
absoluto de ARN celular.

Las matrices y metadatos celula-nivel
se conservan fuera de Git.

## Fundamento bibliografico

Tran et al. (2023).
Nature Communications 14:5758.
https://doi.org/10.1038/s41467-023-41385-5

Respalda la independencia de donantes
entre entrenamiento y evaluacion.

Wang et al. (2019).
Nature Communications 10:380.
https://doi.org/10.1038/s41467-018-08023-x

Respalda referencias multicelulares
que conservan informacion por donante,
tipo celular y tamano de biblioteca.

Documentacion oficial MuSiC:
https://xuranw.github.io/MuSiC/articles/MuSiC.html

Especifica conteos crudos como entrada.

Documentacion oficial BPCells:
https://bnprks.github.io/BPCells/reference/matrix_io.html

Respalda el almacenamiento disperso en disco.

## Limitaciones

No se ha demostrado todavia que los
perfiles celulares sean discriminativos.
La seleccion de genes y la normalizacion
especifica se resolveran posteriormente
solo con donantes TRAIN.

El umbral de 50 celulas es descriptivo;
no se utiliza como exclusion en B03.
