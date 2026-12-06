# E/10 - QC completo de expresion TCGA-BRCA (1093 archivos)

- Fuente: manifiesto E/06 (una muestra tumoral primaria por paciente).
- Integridad: los 1093 archivos deben haber superado E/09 (MD5_OK).
- Datos: STAR Counts, columna unstranded (conteos crudos).
- Se excluyen solo las cuatro filas tecnicas N_ de la matriz genica.
- Los genes, su orden, sus anotaciones y el modelo deben ser identicos entre muestras.
- No se usa TPM/FPKM, no se normaliza, no se filtran muestras ni genes.
- No se estiman proporciones celulares ni asociaciones clinicas.
- Conteos genicos totales no equivalen a lecturas FASTQ secuenciadas.
- Las categorias STAR se conservan sin convertirlas a una tasa de mapeo.
- Metricas por muestra y matriz completa: data/processed/ (fuera de Git).
- Resumen y estadisticos agregados: docs/E_Analisis_Bulk/10_qc_completo/windows/.
- Figuras descriptivas: figures/E_Analisis_Bulk/10_qc_completo/windows/.
- La armonizacion con GSE176078 y los filtros para modelado quedan pendientes.
- Reproducibilidad: scripts/E_Analisis_Bulk/10_qc_expresion_1093_windows.R.
