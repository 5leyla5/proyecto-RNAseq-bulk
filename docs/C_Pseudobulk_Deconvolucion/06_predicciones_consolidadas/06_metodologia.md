# C06 - Consolidacion de predicciones TEST

Se consolidan tres conjuntos de predicciones:
BASE, NNLS U50_S4_N50 y MuSiC.

Cada metodo aporta 2232 predicciones.
248 mezclas por nueve tipos celulares.
6696 registros totales.

Se utilizan las proporciones reales de C02.
La union se realiza mediante mix_id y celltype_major.
Se verifica coincidencia de donante y escenario.

Se registran los numeros de celulas reales,
proporciones conocidas y proporciones estimadas.

No se modifican las predicciones originales.
No se ajustan referencias ni parametros.
No se realiza ninguna correccion posterior.

La verdad conocida se incorpora exclusivamente
para preparar la evaluacion independiente D.

No se calculan MAE, RMSE ni sesgo en C06.

La unidad biologica independiente es el donante.
Las mezclas del mismo donante no son replicas
biologicas independientes.

Las mezclas naturales se mantienen separadas
de las simuladas para la evaluacion.
