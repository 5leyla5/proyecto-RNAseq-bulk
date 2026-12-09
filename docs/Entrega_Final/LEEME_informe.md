# Informe final Bioinformática II

Fuente: resultados del commit 6ff7e6e16dc44b89ea3434484f4a7deb1f8e7b57.
Desde la raíz del repositorio ejecutar `Rscript --vanilla scripts/00_render_informe_final.R` con R, rmarkdown, knitr, base64enc y Pandoc disponibles. El HTML autónomo incorpora 12 PNG originales y tablas leídas de CSV publicados; no utiliza datos crudos ni ajusta modelos. Algunas cifras descriptivas se transcriben de la documentación publicada. Las referencias numeradas se mantienen en el Rmd para controlar la extensión.

Abrir Informe_Final.html en Edge o Chrome, imprimir en A4 vertical, escala 100%, márgenes predeterminados del CSS, sin encabezado/pie del navegador, gráficos de fondo activados. Revisar que el PDF tenga 8 páginas sin desbordamientos y guardar como Informe_Final.pdf. Si no coincide, ajustar CSS después de inspeccionar la vista previa; no reducir texto indiscriminadamente. No se ha probado la ejecución en el entorno Windows desde este paquete.

## Version 2
La figura 8 se genera exclusivamente desde las 6696 predicciones TEST publicadas (tres tipos ilustrativos, 248 mezclas por panel). No se recalculan modelos. El resto de figuras conserva las fuentes originales. Imprimir A4, escala 100%, sin encabezados ni pies de navegador; verificar ocho paginas y guardar Informe_Final.pdf.
