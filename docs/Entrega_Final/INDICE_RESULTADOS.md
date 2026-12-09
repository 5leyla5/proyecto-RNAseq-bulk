# Proyecto 2 - Bioinformatica II

Universidad de Chile - Magister en Informatica Medica
Autora: Leyla Victoria Saavedra Quinteros

## Entrega final

Deconvolucion celular de RNA-seq bulk en cancer de mama
mediante una referencia scRNA-seq.

### Informe cientifico

- [Informe científico PDF](Informe_Final.pdf)
- [Informe final HTML](Informe_Final.html)
- [Codigo fuente R Markdown](Informe_Final.Rmd)
- [Instrucciones de reproduccion](LEEME_informe.md)

## A. Caracterizacion single-cell

Dataset GSE176078: 100.064 celulas, 26 donantes y nueve
poblaciones celulares.

### Resultados principales

- [Decision de filtrado QC](../A_Analisis_SingleCell/04_filtrado_qc/decision_filtrado.md)
- [Interpretacion del atlas](../A_Analisis_SingleCell/10_concordancia_final/08_interpretacion_A10.md)
- [UMAP por poblacion celular](../../figures/A_Analisis_SingleCell/10_concordancia_final/02_UMAP_tipos_originales.png)
- [Marcadores biologicos](../../figures/A_Analisis_SingleCell/10_concordancia_final/04_DotPlot_marcadores_biologicos.png)

## B. Construccion de la referencia celular

Separacion independiente de donantes TRAIN (18) y TEST (8).
Seleccion de configuraciones mediante validacion LODO en TRAIN.

### Resultados principales

- [Particion de donantes](../B_Referencia_Celular/02_particion/01_asignacion_26_donantes.csv)
- [Evaluacion interna LODO](../B_Referencia_Celular/06_referencias_definitivas/04_metricas_internas.csv)
- [Referencia celular y documentacion](../B_Referencia_Celular/06_referencias_definitivas/)
- [Respaldo biologico de marcadores](../../figures/B_Referencia_Celular/08_DESeq2/03_respaldo_marcadores/04_respaldo_completo_marcadores.png)

Metodo principal: MuSiC.
Metodo alternativo: NNLS450.
Comparador: composicion promedio de TRAIN.

## C. Construccion y deconvolucion de pseudobulk

Ocho donantes TEST, 248 mezclas de composicion conocida:
ocho naturales y 240 simuladas.

### Resultados principales

- [Composicion conocida de las mezclas naturales](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/01_composicion_natural.png)
- [Predicciones consolidadas TEST](../C_Pseudobulk_Deconvolucion/06_predicciones_consolidadas/01_predicciones_TEST_consolidadas.csv)

## D. Evaluacion independiente

Evaluacion frente a proporciones celulares conocidas,
sin reajustar las referencias utilizando TEST.

### Resultados principales

- [Metricas globales](../D_Evaluacion_Independiente/07_figuras_conclusiones/02_resultados_globales.csv)
- [Metricas por poblacion celular](../D_Evaluacion_Independiente/07_figuras_conclusiones/03_resultados_por_tipo_integrados.csv)
- [Error absoluto por poblacion](../../figures/D_Evaluacion_Independiente/07_figuras_conclusiones/02_heatmap_MAE_tipo.png)
- [Observado versus estimado](../../figures/D_Evaluacion_Independiente/07_figuras_conclusiones/03_observado_vs_estimado.png)
- [Contraste de hipotesis e intervalo de confianza](../../figures/D_Evaluacion_Independiente/06_bootstrap_donantes/03_contraste_IC95.png)
- [Conclusiones de la evaluacion independiente](../D_Evaluacion_Independiente/07_figuras_conclusiones/04_conclusiones_objetivo_D.md)

## E. Aplicacion a bulk real

Dataset principal: TCGA-BRCA.

Piloto original: 50 tumores.
Cohorte adicional: 1.037 pacientes.
Total analizado: 1.087 pacientes distintos.

### E1. Cohorte y composicion celular

- [Flujo de seleccion](../Revision_Final/REV04c_cobertura_clinica/03_flujo_cohorte.csv)
- [Disponibilidad de variables tumorales](../Revision_Final/REV04c_cobertura_clinica/01_cobertura_clinica.csv)
- [Proporciones celulares estimadas](../Revision_Final/REV05_TCGA_ampliado/04_resumen_proporciones.csv)
- [Composicion individual de nueve tipos](../Revision_Final/REV06cd_profundizacion/figuras/REV06cd_F04_composicion_individual.png)
- [Diagnostico computacional](../Revision_Final/REV05_TCGA_ampliado/06_diagnostico_global.csv)

### E2. Caracteristicas tumorales

- [Asociaciones ABSOLUTE y TILs](../Revision_Final/REV06ab_asociaciones/01_correlaciones_ABSOLUTE_TILs.csv)
- [Figura de pureza tumoral](../Revision_Final/REV06ab_asociaciones/figuras/REV06_F01_ABSOLUTE.png)
- [Figura de infiltracion linfocitaria](../Revision_Final/REV06ab_asociaciones/figuras/REV06_F02_TILs.png)
- [Composicion segun PAM50](../Revision_Final/REV06ab_asociaciones/figuras/REV06_F04_PAM50.png)
- [Pruebas PAM50 y tamanos del efecto](../Revision_Final/REV06cd_profundizacion/09_PAM50_tamano_efecto_corregido.csv)
- [Asociaciones ajustadas](../Revision_Final/REV06cd_profundizacion/02_correlaciones_ajustadas.csv)

## F. Discusion y conclusiones

La interpretacion integrada se presenta en el informe final.

Se distingue entre precision en pseudobulk, coherencia
biologica en bulk real y validez clinica.

La hipotesis original se conserva sin modificaciones
retrospectivas.

## Material complementario

Los siguientes analisis respaldan la interpretacion,
pero no constituyen el resultado principal.

- [Sensibilidad Counts/TPM del piloto TCGA](../E_Analisis_Bulk/15_piloto/02_deconvolucion/)
- [Transferibilidad a GSE255359](../R_Rescate_TCGA/05_integracion_final/)
- [Agrupacion por compartimentos](../Revision_Final/REV06cd_profundizacion/06_resumen_compartimentos.csv)
- [Estimaciones linfocitarias positivas](../Revision_Final/REV06cd_profundizacion/03_positivos_linfocitos_PAM50.csv)
- [Diagnostico de identificabilidad celular](../B_Referencia_Celular/)

## Reproducibilidad

- [README del proyecto](../../README.md)
- [Scripts del proyecto](../../scripts/)
- [Dependencias registradas](../../renv.lock)

Los datos originales y resultados individuales se
conservan localmente y se regeneran mediante los scripts.

El informe final se genera a partir de resultados
calculados previamente, sin reajustar los modelos.