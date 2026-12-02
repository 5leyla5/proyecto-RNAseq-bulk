# E/11 - Auditoria exploratoria de valores atipicos

- Cohorte: 1093 muestras TCGA-BRCA completas, con E/09 y E/10 exitosos.
- Fuente: matriz cruda y metricas locales del E/10.
- Regla descriptiva: Q1 - 3*IQR y Q3 + 3*IQR.
- Conteos totales evaluados en escala log10(x+1); otras metricas en escala original.
- Las alertas NO constituyen umbrales predefinidos de exclusión.
- No se eliminan muestras, no se normaliza y no se realiza deconvolucion.
- Los detalles con File ID permanecen en data/processed/, fuera de Git.
- Se estudia la composicion gene_type de las muestras mas extremas.
- Despues se revisara si el patron se relaciona con OCT/Unknown, estadio o lote.
- La atribucion de causas tecnicas/biologicas requiere evidencia adicional.
