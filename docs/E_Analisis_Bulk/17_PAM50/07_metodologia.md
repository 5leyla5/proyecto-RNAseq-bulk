# E17: asociacion exploratoria PAM50
Fuente: https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix
Se usa exclusivamente PAM50Call_RNAseq. Cruce por sampleID primario (15 caracteres), sin fallback por paciente. Vial discordante conocido excluido; vial desconocido permitido en principal y excluido en sensibilidad exacta.
Cancer Epithelial MuSiC TPM y B+T NNLS425 TPM priorizados retrospectivamente por E16; no confirmatorio. Cuatro configuraciones conservadas. No se mezclan composiciones.
Resumen descriptivo de cinco subtipos; Kruskal-Wallis exploratorio de cuatro subtipos principales solo si cada uno tiene >=5 pacientes y respuesta variable. Umbral operativo, no calculo de potencia. BH sobre ocho comparaciones por subconjunto. No se imputan datos faltantes.
Edad, estadio e histologia: cobertura descriptiva, no ajuste multivariable por n limitado. PAM50 deriva de expresion, no es validacion independiente; asociaciones no causales. No se modifican modelos.
