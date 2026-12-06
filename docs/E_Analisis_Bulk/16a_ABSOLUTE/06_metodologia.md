# E16a: contraste exploratorio ABSOLUTE
Fuente: https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5
Cruce por vial primario (16 caracteres), no por paciente solamente. RNA y DNA pueden proceder de porciones distintas. Sin fallback ni seleccion arbitraria de duplicados.
Solo ABSOLUTE called, purity finita entre 0 y 1. Una observacion por paciente; los repetidos se excluyen del contraste.
Cuatro escenarios E15 congelados; no se reejecutan ni se ajustan. Correlaciones descriptivas, IC bootstrap por paciente, 2000 replicas, semilla 20261206.
Sensibilidad sin alertas QC, no exclusion primaria. No hay umbral universal de aceptacion. No se selecciona un ganador confirmatorio.
ABSOLUTE no es verdad celular directa; correlacion no demuestra exactitud. No extrapolar a 1093 muestras.
