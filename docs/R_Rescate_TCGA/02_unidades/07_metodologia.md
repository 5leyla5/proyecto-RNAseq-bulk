# R02 - Auditoria de unidades TCGA
50 muestras originales E15; sin exclusion ni ajuste.
Se evalua identidad algebraica TPM/FPKM con denominadores de todos los genes y protein-coding. No se presupone cual es correcto.
C/T normalizado por ancla: proxy de longitud relativa, no longitud GENCODE verificada. Consistencia entre muestras no prueba exactitud de la anotacion.
No se estima GC ni se reconstruye TPM desde GTF en esta fase.
Documentacion: https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/
No se utilizan donantes TEST ni se modifican referencias.
