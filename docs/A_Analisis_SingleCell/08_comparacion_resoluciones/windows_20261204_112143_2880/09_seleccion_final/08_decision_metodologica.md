# Cierre del objetivo A - GSE176078

## Decision metodologica

Se selecciona la resolucion 0.2 para la
caracterizacion exploratoria final del atlas.

- RUN_ID: windows_20261204_112143_2880
- Celulas: 100064
- Genes: 29733
- Donantes: 26
- HVG: 2000
- PC utilizadas: 20
- Clusters: 24
- Pureza ponderada (%): 96.7891
- ARI medio: 0.997046
- ARI minimo: 0.99646

## Fundamento

- Mayor estabilidad algoritmica observada.
- Menor complejidad del agrupamiento.
- Conservacion de los principales linajes.
- Ausencia de mejora relevante de pureza
  al incrementar la resolucion.
- Coherencia con el objetivo de deconvolucion
  de tipos celulares principales.

## Resoluciones alternativas

- 0.3: alternativa de sensibilidad.
- 0.5: configuracion historica A06 y A07.
- 0.8: exploracion de mayor granularidad.

## Limitaciones

- Solo tres semillas sobre un grafo fijo.
- Pureza relativa a anotaciones originales.
- Especificidad de clusters por donante.
- DotPlots descriptivos, no pruebas DE.
- Diferencias de software entre plataformas.
- No se demuestra superioridad predictiva
  de la resolucion seleccionada.

## Implicaciones para el objetivo B

- Conservar celltype_major como etiqueta original.
- No utilizar los 24 clusters como clases
  automaticas de deconvolucion.
- Seleccionar firmas solo con donantes train.
- No utilizar resultados globales de A
  para seleccionar marcadores predictivos.
- Validar mediante pseudobulk independiente.
- Las banderas de revision no implican
  eliminacion o reclasificacion de celulas.

## Referencias

- Wu et al. (2021). Nature Genetics.
  https://doi.org/10.1038/s41588-021-00911-1
- Wang et al. (2019). Nature Communications.
  https://doi.org/10.1038/s41467-018-08023-x
- Luecken y Theis (2019).
  https://doi.org/10.15252/msb.20188746
