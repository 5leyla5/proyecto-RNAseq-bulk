# D08 - Auditoria final del objetivo D

Se verificaron los resultados de D01-D07.
Se valido la sintaxis de los siete scripts previos.
Se recalcularon hashes MD5 de las fuentes registradas.
Se conservaron las 6696 predicciones originales de C.
Se reconciliaron las metricas globales y el contraste.
Se recupero el intervalo desde las 10000 replicas bootstrap.
Se verificaron 13 figuras en PNG y sus 13 versiones PDF.

## Conclusion cientifica

Delta MAE: -0.6377 pp; IC95% [-1.9141, 0.9821].

Resultado inconcluso respecto de superioridad

## Reproduccion

Ejecutar desde la raiz del repositorio:

```
Rscript --vanilla scripts/D_Evaluacion_Independiente/01_protocolo_evaluacion.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/02_fraccion_UMI.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/03_metricas_globales.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/04_evaluacion_desagregada.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/05_correlaciones_ausencias.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/06_bootstrap_donantes.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/07_figuras_conclusiones.R
Rscript --vanilla scripts/D_Evaluacion_Independiente/08_auditoria_final.R
```

D02 requiere los objetos locales generados en C01 y C02.
No se incluyen matrices originales ni procesadas en Git.

## Limites de esta auditoria

Se verifica integridad de los resultados locales existentes.
No equivale a una reconstruccion completa desde datos crudos.
No se prueba la restauracion integral de renv.
No se certifica la ejecucion completa en Kutral.
La integridad de las figuras no sustituye la revision visual.
