# D04 - Evaluacion desagregada

Se utilizan las predicciones congeladas evaluadas en D03.

## Agregacion

Primero se resumen las mezclas dentro de cada donante.
Los ocho donantes reciben igual peso en el resumen global.
Las mezclas naturales y simuladas se mantienen separadas.
Se evalua cada escenario y cada tipo celular.

## Metricas

MAE: promedio del error absoluto, en pp.
RMSE: raiz del MSE promedio entre donantes, en pp.
BIAS: promedio del error firmado, en pp.

El sesgo positivo indica sobreestimacion.
El sesgo negativo indica subestimacion.

## Errores extremos

Se documentan las 20 predicciones con mayor error absoluto de cada metodo en simuladas.
No se eliminan observaciones extremas.
La contribucion al MSE permite identificar los tipos asociados a mayor error cuadratico.

## Interpretacion

Los resultados son descriptivos.
No se realizan contrastes inferenciales en D04.
No se reajustan modelos ni predicciones.
No se presupone una causa biologica del error.
La evaluacion primaria conserva todos los tipos, incluidos aquellos ausentes en una mezcla.
La evaluacion especifica de ausencias se realiza en D05.
