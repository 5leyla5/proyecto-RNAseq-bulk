# B/05f.2 - Referencia SingleCellExperiment

Se reutilizan exclusivamente los datos TRAIN de B03.
Se conservan 29.733 genes y 56.093 celulas.
18 donantes y nueve tipos celulares.

La matriz BPCells se convierte a dgCMatrix.
No se construye una matriz densa.

Se verifican dimensiones, nombres, conteos enteros,
sumas por gen, bibliotecas celulares y cobertura.

Se mantienen las anotaciones celltype_major originales.
No se utilizan clusters, HVG, PCA ni UMAP de A.

No se seleccionan genes ni se normaliza la expresion.
No se realiza filtrado adicional.

La referencia completa TRAIN es un objeto de entrada.
No debe utilizarse directamente para evaluar LODO.
Cada fold excluira al donante de validacion antes
de construir la referencia utilizada por MuSiC.

Los ocho donantes TEST permanecen reservados.

## Referencias

Wang et al. (2019). Nature Communications 10:380.
https://doi.org/10.1038/s41467-018-08023-x

Documentacion oficial MuSiC 1.0.0:
https://xuranw.github.io/MuSiC/articles/MuSiC.html

https://xuranw.github.io/MuSiC/reference/music_prop.html

## Limitaciones

Todavia no se ha ejecutado la deconvolucion.
La compatibilidad operativa y el consumo de memoria
de music_prop se comprobaran mediante un piloto.
La referencia contiene todos los perfiles observados.
