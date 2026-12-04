# B05f.4 - MuSiC LODO
18 donantes TRAIN, 31 mezclas por donante. Se excluye el donante de validacion antes de ajustar.
Se reutiliza el piloto CID3838 y las mezclas B05c. No se accede a expresion TEST.
MuSiC 1.0.0, commit f21fe67f5670d5e9fca0ad7550abaae3423eb59c; markers=NULL, cell_size=NULL, ct.cov=FALSE, iter.max=1000, nu=1e-4, eps=0.01, centered=FALSE, normalize=FALSE.
Criterio primario: MAE de las 540 mezclas simuladas, 30 por donante y nueve tipos. Naturales por separado.
RMSE calculado sobre todos los errores cuadrados del grupo. Sesgo global cercano a cero por composicionalidad; interpretar sesgo por tipo.
Resultados de validacion interna, no evaluacion final independiente.
Wang et al. 2019 https://doi.org/10.1038/s41467-018-08023-x
