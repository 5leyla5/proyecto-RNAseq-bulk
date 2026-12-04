# C02 - Mezclas pseudobulk TEST

Ocho donantes independientes reservados en B02.
Referencias B06 congeladas y verificadas.

Se replica el diseno experimental de B05c.
Semilla TEST independiente: 20261205.

Una mezcla natural por donante.
Diez mezclas uniformes de 500 celulas.
Diez mezclas equilibradas de 500 celulas.
Diez mezclas variables de 500 celulas.

Uniforme: pesos iguales por celula.
Equilibrada: pesos inversos a frecuencia del tipo.
Variable: pesos exponenciales por tipo divididos
por la frecuencia celular del tipo.

Se muestrea sin reemplazo dentro de cada mezcla.
Puede existir solapamiento entre mezclas.
Las mezclas del mismo donante no constituyen
replicas biologicas independientes.

Se suman conteos UMI crudos de los 29733 genes.
No se crean celulas sinteticas.
No se fuerza la presencia de poblaciones ausentes.
No se normaliza ni se seleccionan genes en C02.

Verdad conocida: numero de celulas de cada tipo
dividido por el numero total de celulas.
No corresponde a la fraccion de UMI por tipo.

Los conteos y membresia celula-nivel se guardan
localmente bajo data/processed/.

Las 248 mezclas quedan congeladas antes
de aplicar los metodos de deconvolucion.

Los parametros de los metodos no se ajustan
utilizando los resultados TEST.

Fundamento metodologico:
Tran et al. (2023).
https://doi.org/10.1038/s41467-023-41385-5

500 celulas y diez replicas por escenario
son decisiones experimentales del proyecto,
no valores optimos establecidos por el paper.
