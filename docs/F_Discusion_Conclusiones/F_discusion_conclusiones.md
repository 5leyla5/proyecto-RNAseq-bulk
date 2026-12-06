# F. Discusión, limitaciones y conclusiones

## 1. Discusión

### Caracterización y referencia celular (A–B)

El análisis de GSE176078 comprendió 100.064 células de 26 donantes y nueve poblaciones anotadas. La solución exploratoria de 24 clústeres presentó una pureza global de 96,79 % respecto de las anotaciones originales. Esta concordancia no constituye una validación clínica ni una clasificación independiente. Se reservaron ocho donantes para TEST y se utilizaron 18 para desarrollar las referencias. La firma NNLS incluyó 450 marcadores; 396 de los 400 evaluables mediante contrastes DESeq2 tuvieron respaldo en al menos un contraste. Este resultado no implica especificidad frente a todas las poblaciones. La heterogeneidad entre donantes, la disponibilidad desigual de perfiles y la similitud de poblaciones limitan la identificabilidad.

### Evaluación independiente en pseudobulk (C–D)

Se evaluaron 248 mezclas de ocho donantes TEST, incluidas 240 simuladas y ocho naturales, construidas mediante suma de conteos UMI crudos. En las mezclas simuladas, el MAE fue 8,45 puntos porcentuales (pp) para el basal, 7,81 pp para MuSiC y 9,84 pp para NNLS450; los RMSE respectivos fueron 11,93, 12,34 y 16,82 pp. MuSiC redujo descriptivamente el MAE del basal en 0,64 pp (7,55 % relativo), pero la diferencia presentó un IC95 % bootstrap de −1,91 a 0,98 pp. No se demostró superioridad estadística ni mejora en RMSE. Las mezclas repetidas de un donante no representan pacientes independientes.

El diagnóstico retrospectivo de cuatro compartimentos (R03a) mostró que agregar las nueve predicciones no elimina los errores: MuSiC sobreestimó el compartimento linfoide y subestimó el estromal en los cuatro escenarios. No se entrenó una referencia directa de cuatro compartimentos. Este diagnóstico no constituye una segunda validación independiente.

### Transferencia a bulk real (E)

De una cohorte elegible de 1.093 tumores TCGA-BRCA se analizaron 50 muestras piloto. La armonización exacta conservó 20.288 genes compartidos y 425/450 marcadores NNLS. Se compararon MuSiC y NNLS425 con STAR Counts y TPM. Las diferencias composicionales entre unidades fueron importantes (mediana de distancia de variación total: 44,12 pp para MuSiC y 48,82 pp para NNLS425). La consistencia matemática FPKM–TPM y los controles de integridad no aportaron evidencia de corrupción de los archivos. Esto no demuestra que se hayan descartado todas las fuentes de sesgo.

La auditoría R02b mostró cambios diferenciales de abundancia relativa entre unidades para los marcadores de CAFs, células epiteliales malignas, mieloides y plasmablastos. Estos cambios son compatibles con parte de la sensibilidad observada, pero no demuestran causalidad. El filtrado estricto por biotipo protein_coding eliminaría 48 de los 50 marcadores mapeados de plasmablastos, incluidos 47 genes de inmunoglobulinas funcionales. Por ello no se adoptó ese filtro ni se modificaron las referencias congeladas.

### Contraste externo

| Configuración | ABSOLUTE: rho (IC95 %), n=48 | TILs: rho (IC95 %), n=42 |
|---|---|---|
| MuSiC Counts | 0,371 (0,069–0,626) | 0,236 (−0,134–0,519) |
| MuSiC TPM | 0,471 (0,163–0,718) | −0,004 (−0,277–0,263) |
| NNLS425 Counts | 0,396 (0,119–0,629) | 0,195 (−0,163–0,503) |
| NNLS425 TPM | 0,257 (−0,094–0,553) | 0,405 (0,098–0,674) |

MuSiC TPM presentó la mayor correlación observada con ABSOLUTE y una mediana tumoral de 57,71 %, frente a 61 % de ABSOLUTE. NNLS425 TPM presentó la mayor correlación observada con TILs histológicos para B-cells + T-cells. MuSiC TPM produjo 40/42 estimaciones linfocitarias iguales a cero y NNLS425 TPM, 11/42. Las correlaciones no miden acuerdo absoluto y los intervalos no demuestran superioridad entre métodos. ABSOLUTE y TILs representan mediciones complementarias, no una verdad completa de las nueve proporciones celulares. Los TILs se conservaron en la escala publicada.

### Asociación molecular exploratoria

Se obtuvo PAM50 para 35/50 muestras: Luminal A (16), Luminal B (8), Basal-like (7), HER2-enriched (3) y Normal-like (1). La mediana de B+T estimada por NNLS425 TPM fue 53,97 % en Basal-like, 45,84 % en HER2-enriched, 14,06 % en Luminal A y 0 % en Luminal B. Los patrones son descriptivos y dependientes del modelo. No se ejecutó Kruskal–Wallis porque no se cumplió el mínimo preestablecido de cinco pacientes por cada uno de los cuatro subtipos principales. No se imputaron datos faltantes ni se realizó ajuste multivariable. PAM50 deriva de expresión génica y no constituye una validación independiente.

## 2. Limitaciones

- Diferencias de captura, longitud transcriptómica, profundidad y cuantificación entre scRNA-seq 3′ UMI y bulk convencional; no se identificó una causa exclusiva de la discrepancia.
- Las fracciones de UMI o expresión no son necesariamente equivalentes a fracciones de células. Los perfiles single-cell pueden estar afectados por disociación y captura diferencial.
- Número limitado de donantes, heterogeneidad intratumoral, ausencia o escasez de algunas poblaciones y dependencia entre mezclas del mismo donante.
- Piloto de 50 muestras, sin extrapolación comprobada a los 1.093 tumores elegibles; datos externos faltantes y alertas exploratorias de QC.
- Contrastes externos con denominadores y procesos de medición distintos; no existe verdad de referencia para las nueve poblaciones en TCGA.
- Selección retrospectiva de las configuraciones preferentes en el mismo piloto; análisis de sensibilidad y asociaciones no confirmatorios. No se combinan proporciones de distintos métodos.
- Desarrollo inicial en Kutral y continuación en Windows tras dificultades de acceso al almacenamiento compartido; documentar versiones, rutas y diferencias de entorno.

## 3. Conclusiones

1. Se construyeron referencias celulares a partir de GSE176078 y se evaluaron en mezclas pseudobulk con donantes reservados, preservando la separación TRAIN–TEST original.
2. MuSiC mostró una mejora descriptiva del MAE frente al basal, sin superioridad estadística demostrada. El rendimiento dependió de la población y del escenario de mezcla.
3. La aplicación a TCGA-BRCA evidenció sensibilidad relevante al tipo de cuantificación. MuSiC TPM mostró la mayor correlación tumoral observada y NNLS425 TPM la mayor correlación linfocitaria observada, sin que una configuración dominara ambos contrastes.
4. La exploración PAM50 permitió describir patrones moleculares, pero la cobertura y el tamaño de los subgrupos impidieron realizar las pruebas previstas.
5. La deconvolución constituye una herramienta exploratoria para estudiar el microambiente tumoral, condicionada por la compatibilidad de tecnologías, la representatividad de la referencia y la validación específica de cada población. No se demostró una estimación fiable de las nueve poblaciones en bulk real ni utilidad clínica.

## 4. Trabajo futuro

Evaluar bulk y single-cell emparejados, correcciones entre plataformas, referencias jerárquicas y métodos alternativos mediante un diseño preespecificado y una cohorte de validación no utilizada para seleccionar modelos. Ampliar los contrastes independientes y estudiar la transferibilidad antes de extender la aplicación a la cohorte completa.

## 5. Trazabilidad

Esta síntesis narrativa utiliza las cifras registradas durante la ejecución de A–E y R02–R03a. No introduce nuevos cálculos experimentales. Las tablas integradas reproducibles se encuentran en `docs/E_Analisis_Bulk/18b_integracion/` y deben conservarse como fuente de los valores D–E. Antes de la entrega, contrastar las cifras de A–B y las métricas de sensibilidad con sus tablas originales y añadir las referencias bibliográficas verificadas del informe. Este documento no sustituye la documentación de métodos ni una ejecución completa del pipeline.
