# B07 - Auditoria de marcadores NNLS

Se utiliza exclusivamente la firma congelada TRAIN.
Se recalcula SecondFC y se conserva el ranking.
CPM corresponde a expresion relativa por un millon.
No representa TPM ni abundancia absoluta de RNA.

Umbrales exploratorios:
- SecondFC >=100.
- Denominador menor a 1 CPM.
- Expresion objetivo menor a 10 CPM.
- Deteccion menor al 75% de perfiles elegibles.

Los umbrales son diagnosticos post-hoc.
No constituyen pruebas de significancia.
No se elimina ni sustituye ningun marcador.
No se modifica NNLS ni MuSiC.
No se reajusta utilizando TEST.
