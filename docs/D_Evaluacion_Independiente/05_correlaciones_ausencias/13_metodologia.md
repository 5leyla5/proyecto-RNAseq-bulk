# D05 - Correlaciones y poblaciones ausentes

## Correlaciones

Se calculan Pearson y Spearman por tipo celular.

Las correlaciones agrupadas por mezcla son descriptivas y no consideran independencia biologica.
Se calculan tambien correlaciones dentro de donante utilizando las 30 mezclas simuladas.
Se informan medias descriptivas de correlaciones calculables y el numero de donantes que contribuyen.
No se interpretan estas medias como estimadores inferenciales de una correlacion poblacional.
Se calculan correlaciones entre ocho perfiles medios de donante, por tipo celular.
Las correlaciones con variables constantes se informan como NA, no como cero.
No se calculan p-valores de correlacion.

## Ausencias

Ausencia verdadera: ninguna celula del tipo en la mezcla.
Se conserva la definicion principal por numero de celulas.
Tolerancia numerica: prediccion superior a 1e-8.
Umbral exploratorio: prediccion superior a 0.01.

El 1% es una decision operativa del estudio, no un limite biologico validado.

Los resumenes agrupados por ausencia son descriptivos y pueden ponderar mas a ciertos donantes.
Se incluyen resumenes con igual peso por donante entre aquellos que aportan al menos una ausencia.

## Omisiones

Se evalua si un tipo presente recibe una prediccion inferior o igual a la tolerancia numerica.
Para el umbral de 1%, el denominador contiene solo tipos con proporcion verdadera superior al 1%.

## Integridad

No se modifican referencias ni predicciones.
No se eliminan mezclas ni tipos celulares.
No se reajustan los umbrales con los resultados.
Los resultados son descriptivos y complementarios.
