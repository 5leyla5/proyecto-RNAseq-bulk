# B/02 - Particion de donantes

Particion aproximada 70/30 por donante.
18 donantes train y 8 donantes test.

Estratificacion:
- ER+: 8 train / 3 test.
- HER2+: 3 train / 2 test.
- TNBC: 7 train / 3 test.

Semilla: 20261204
Intento seleccionado: 1

Restricciones de cobertura:
- Train: >=3 donantes con >=50 celulas
  por cada uno de los nueve tipos.
- Test: >=1 donante con >=50 celulas
  por cada uno de los nueve tipos.
- Al menos un donante elegible para
  mezclas de cuatro tipos por subtipo
  y por conjunto.

Se conserva la primera particion admisible.
Los umbrales son decisiones de diseno.
No constituyen filtros de exclusion de celulas.

La particion utiliza exclusivamente metadatos
y disponibilidad de tipos celulares.
No utiliza expresion genica, clusters,
HVG, marcadores ni desempeno predictivo.

No se eliminan donantes ni celulas.
No se exige que cada donante tenga nueve tipos.

La evaluacion queda condicionada por las
restricciones de cobertura predefinidas.

La asignacion queda congelada antes
de construir la referencia.
Los donantes test no se utilizaran para
seleccionar genes ni ajustar el modelo.

La seleccion de parametros posteriores
debera realizarse exclusivamente en train.
