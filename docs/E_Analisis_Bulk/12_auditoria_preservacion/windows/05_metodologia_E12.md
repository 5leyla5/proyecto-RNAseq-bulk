# E/12 - Auditoria descriptiva de alertas y preservacion

- Entradas: CSV locales E/11 y cohorte E/06 versionada.
- Analisis de 1093 muestras; 679 OCT y 414 Unknown, una por paciente.
- Regla de alertas heredada de E/11: 3*IQR (exploratoria, no exclusion).
- Se informa superposicion de flags y composicion gene_type del minimo protein_coding.
- Los identificadores individuales quedan exclusivamente en data/processed/.
- Unknown significa preservacion no especificada, no prueba de mala calidad.
- No se realiza inferencia causal ni se elimina ninguna muestra.
- No se recalculan los 1093 TSV ni se ejecuta deconvolucion.
