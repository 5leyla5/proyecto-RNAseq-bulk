# R07 - Prueba de reproduccion del informe

Fecha de ejecucion: 4 de diciembre de 2026.

## Procedimiento

1. Crear un commit local con las correcciones R01-R06.
2. Clonar el repositorio mediante git clone --no-local.
3. Comprobar ausencia de los insumos crudos y objeto Seurat.
4. Eliminar el HTML existente en el clon.
5. Ejecutar el script de renderizado con Rscript --vanilla.
6. Comparar los archivos original y regenerado mediante SHA256.

## Resultado

- Commit evaluado: 87ba48c50f3c68f11344eaf3227a5e481a38b99d.
- R: 4.5.3.
- Pandoc: 3.6.3.
- Codigo de salida: 0.
- Imagenes incrustadas: 4.
- Tamano original: 1316636 bytes.
- Tamano regenerado: 1316636 bytes.
- Identidad SHA256: confirmada.

## Conclusion

Se demostro la regeneracion exacta del informe HTML
desde una copia independiente del repositorio,
utilizando las tablas y figuras versionadas.

## Limitaciones

La prueba utiliza los paquetes previamente instalados
en la biblioteca personal de R en Windows.

No demuestra restauracion integral mediante renv,
reconstruccion desde datos crudos ni portabilidad
completa a Kutral.

## Evidencia

[Resultado de la prueba](01_resultado_prueba_clon.csv).
