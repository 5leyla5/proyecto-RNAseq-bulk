# D06 - Bootstrap pareado por donante

## Contraste primario

MuSiC menos basal, utilizando MAE en puntos porcentuales.
240 mezclas simuladas de ocho donantes TEST.
Verdad principal: fraccion por numero de celulas.

## Remuestreo

Se remuestrean ocho donantes completos con reemplazo en cada repeticion.
Se conserva el emparejamiento entre metodos.
No se remuestrean mezclas como observaciones independientes.
10000 repeticiones. Semilla 20261206.
Intervalo percentil del 95%, quantile type 7.

## Resultado

- MAE MuSiC: 7.8110 pp.
- MAE basal: 8.4487 pp.
- Diferencia pareada: -0.6377 pp.
- IC95%: [-1.9141, 0.9821] pp.
- Interpretacion: Resultado inconcluso respecto de superioridad.

## Diagnostico adicional

Se informa la diferencia media al omitir individualmente cada donante.
Este diagnostico no modifica el contraste primario.

## Limitaciones

Solo existen ocho unidades biologicas independientes.
El intervalo percentil bootstrap es aproximado y su cobertura puede ser limitada con n = 8.
Un intervalo que incluye cero no demuestra equivalencia ni ausencia de efecto.
La inferencia se limita al diseno pseudobulk y a los donantes evaluados.
No se realizan pruebas sobre las mezclas como independientes.
No se interpreta la frecuencia bootstrap como p-valor.
No se modifican referencias, predicciones ni criterios.
