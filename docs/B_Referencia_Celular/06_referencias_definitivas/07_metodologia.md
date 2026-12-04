# B06 - Referencias definitivas
18 TRAIN, 56093 celulas, nueve tipos. Ocho TEST reservados.
MuSiC principal por menor MAE interno; NNLS alternativo y basal comparador.
NNLS: U50_S4_N50, perfiles con >=50 celulas, seleccion S4, 50 marcadores por tipo.
NNLS: dividir bulk crudo por biblioteca completa antes de seleccionar genes; ajustar NNLS y normalizar coeficientes a suma uno.
MuSiC: SCE crudo completo TRAIN, parametros del piloto, genes compartidos elegibles.
El SCE se conserva en su ruta original; verificar hash antes de usar. MuSiC construye su base desde ese SCE al aplicar music_prop.
Basal: media de proporciones por donante, incluyendo ceros.
No modificar configuraciones a partir de resultados TEST.
LODO interno orienta la seleccion; no constituye validacion independiente.
Sesgo global no informativo por cierre composicional.
Wang et al. 2019 https://doi.org/10.1038/s41467-018-08023-x
