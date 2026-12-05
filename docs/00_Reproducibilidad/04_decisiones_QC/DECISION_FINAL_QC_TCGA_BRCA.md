# Decision metodologica de QC - TCGA-BRCA

Fecha: 4 de diciembre de 2026.

## 1. Alcance

Consolidacion de E06 y E09-E12 antes de armonizar
genes y ejecutar la deconvolucion bulk.

No se recalculan matrices ni se modifican resultados
previamente obtenidos.

## 2. Resultados observados

- Cohorte seleccionada: 1093 pacientes.
- Una muestra tumoral primaria por paciente.
- Dos pacientes excluidos previamente por seleccion FFPE.
- Todos los archivos superaron la comprobacion MD5.
- Una anotacion genica comun; 60660 genes por muestra.
- Ninguna muestra con biblioteca genica nula.
- 55 muestras con alertas exploratorias.
- 1038 muestras sin alertas.
- Cero exclusiones adicionales durante el QC.

## 3. Interpretacion de las alertas

Las alertas de E11 corresponden a valores fuera de
Q1 - 3*IQR o Q3 + 3*IQR.

Para los conteos totales se utilizo log10(x+1).
Las restantes metricas se evaluaron en escala original.

Se trata de una regla exploratoria, no de un umbral
clinico ni de un criterio validado de exclusi?n.

El principal motivo de alerta fue una fraccion protein_coding inferior a 92.64%, observada en 53 muestras.

- OCT: 29/679 con alertas (4.27%).
- Unknown: 26/414 con alertas (6.28%).

La categoria Unknown indica preservacion no informada.
No permite inferir que una muestra sea OCT o FFPE.
Las diferencias descriptivas entre grupos no demuestran
un efecto causal de la preservacion.

## 4. Decision de conservacion

Se conservan las 1093 muestras elegibles para el
analisis principal previsto.

No se excluyen las 55 muestras unicamente por presentar
alertas estadisticas, dado que no se ha establecido una
falla tecnica que invalide su expresion.

La conservacion es provisional hasta superar los
controles de armonizacion y deconvolucion del objetivo E.

Una falla posterior de integridad, compatibilidad
genica o estimacion debera registrarse de manera
explicita, sin excluir muestras por conveniencia.

## 5. Analisis de sensibilidad previsto

| Analisis | Muestras previstas | Regla |
|---|---:|---|
| Principal | 1093 | Todas las elegibles |
| Sensibilidad | 1038 | Sin alertas exploratorias |

Se compararan las distribuciones de proporciones
estimadas y las asociaciones exploratorias entre
ambas cohortes, considerando preservacion y faltantes.

No se seleccionara una cohorte por producir resultados
estadisticamente mas favorables.

La sensibilidad evalua robustez, no exactitud real,
porque TCGA-BRCA no dispone de proporciones celulares
verdaderas directamente comparables.

Este analisis aun no ha sido ejecutado.

## 6. Datos clinicos faltantes

La ausencia de estadio AJCC no es criterio de
exclusion de la deconvolucion.

Antes de las asociaciones clinicas se verificara
la correspondencia de pacientes y la disponibilidad
de variables en la cohorte final seleccionada.

No se imputaran estadios arbitrariamente.

## 7. Evidencias

- [Criterios de conservacion y exclusion](01_criterios_conservacion_exclusion.csv)
- [Plan de cohortes](02_plan_cohortes_analisis.csv)
- [Resumen QC](03_resumen_QC.csv)
- [Umbrales exploratorios](04_umbrales_exploratorios.csv)
- [Alertas por preservacion](05_alertas_preservacion.csv)
- [QC E10](../../E_Analisis_Bulk/10_qc_completo/)
- [Auditoria E11](../../E_Analisis_Bulk/11_auditoria_atipicos/)
- [Auditoria E12](../../E_Analisis_Bulk/12_auditoria_preservacion/)

## 8. Limitaciones

El presente documento consolida resultados agregados.
No vuelve a inspeccionar los TSV de expresion originales.

La asignacion individual a la cohorte de sensibilidad
se generara desde las tablas locales E11 mediante File ID.

Las reglas de sensibilidad son decisiones de diseno
del proyecto y no se presentan como umbrales derivados
literalmente de una referencia bibliografica.
