# Entrega Parcial 2 - Analisis preliminar

Fecha: 4 de diciembre de 2026.

## Archivos

- Informe_Entrega_2.Rmd: fuente del informe.
- Informe_Entrega_2.html: informe autonomo.
- estilo_informe.css: estilos de presentacion.
- assets/: figura comparativa LODO.
- sessionInfo.txt: versiones del entorno.

## Reproduccion

Ejecutar desde la raiz del repositorio.

Requisitos:

- R 4.5.3 (entorno utilizado).
- rmarkdown.
- knitr.
- base64enc.
- ggplot2.
- Pandoc 2.8 o superior.

En PowerShell, configurar Pandoc si se utiliza Positron:

$env:RSTUDIO_PANDOC = "C:\Program Files\Positron\resources\app\quarto\bin\tools"

La ruta debe adaptarse a cada instalacion.

Ejecutar:

Rscript --vanilla scripts/00_render_informe_entrega2.R

Si Rscript no esta en PATH, utilizar su ruta completa.

## Origen de los resultados

El informe utiliza tablas y figuras versionadas
de los objetivos A, B, C y E.

No requiere volver a descargar datos originales,
reconstruir matrices ni ejecutar deconvolucion.

Las metricas LODO corresponden exclusivamente
a validacion interna TRAIN.

La evaluacion cuantitativa independiente TEST
corresponde al objetivo D y sigue pendiente.

## Limitaciones de reproducibilidad

La regeneracion del informe no equivale a
reconstruir todos los analisis desde datos crudos.

La restauracion integral mediante renv y la
reconstruccion desde un clon limpio siguen
pendientes de verificacion.

## Impresion

Abrir el HTML en un navegador.
Seleccionar A4 vertical.
Activar graficos de fondo.
Desactivar encabezados y pies del navegador.
Comprobar la paginacion antes de exportar a PDF.
