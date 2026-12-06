$ErrorActionPreference = 'Stop'
Set-Location 'B:\proyecto-RNAseq-bulk'
$utf = [System.Text.UTF8Encoding]::new($false)
$paths = @('README.md','docs/REPRODUCCION_PIPELINE.md','docs/HISTORIAL_Y_TRAZABILIDAD.md','docs/DICCIONARIO_VARIABLES.csv','docs/DICCIONARIO_VARIABLES.md')
$orig = @{}
foreach($f in $paths){$orig[$f]=[IO.File]::ReadAllText((Join-Path (Get-Location).Path $f)).Replace("`r`n","`n")}
if($orig['README.md'].Contains('### E. Aplicación exploratoria a TCGA-BRCA')){throw 'Actualizacion ya aplicada; no se sobrescribe.'}
function Replace-Required([string]$s,[string]$old,[string]$new){if(-not $s.Contains($old)){throw "No se encontro ancla: $old"};return $s.Replace($old,$new)}
function Replace-Section([string]$s,[string]$start,[string]$end,[string]$new){$i=$s.IndexOf($start);$j=$s.IndexOf($end);if($i -lt 0 -or $j -le $i){throw "Anclas invalidas: $start"};return $s.Substring(0,$i)+$new+"`n"+$s.Substring($j)}
$esummary = @'
### E. Aplicación exploratoria a TCGA-BRCA

Se verificaron 1.093 archivos de tumores primarios mediante MD5 (679 OCT, 414 Unknown; 55 alertas QC, sin exclusión automática). Se armonizaron 20.288 símbolos génicos unívocos y 425 de 450 marcadores NNLS. La deconvolución se limitó a un piloto de 50 muestras, no a la cohorte completa. Se conservaron las cuatro combinaciones MuSiC/NNLS425 y Counts/TPM.

| Configuración | Spearman ABSOLUTE (n=48) | Spearman TILs (n=42) |
|---|---:|---:|
| MuSiC Counts | 0,371 | 0,236 |
| MuSiC TPM | 0,471 | -0,004 |
| NNLS425 Counts | 0,396 | 0,195 |
| NNLS425 TPM | 0,257 | 0,405 |

MuSiC TPM mostró la mayor correlación tumoral observada (IC95% 0,163–0,718); NNLS425 TPM la mayor correlación B+T con TILs (IC95% 0,098–0,674). No se demuestra superioridad entre métodos ni exactitud de las nueve poblaciones. MuSiC TPM estimó B+T igual a cero en 40/42 muestras. La sensibilidad a unidades es una limitación central.

PAM50 estuvo disponible en 35/50 muestras (LumA 16, LumB 8, Basal 7, Her2 3, Normal 1). No se ejecutó Kruskal-Wallis por no cumplir el mínimo predefinido de cinco pacientes por cada subtipo principal. Asociaciones descriptivas, sin ajuste multivariable ni interpretación causal.

Las auditorías R02, R02b y R03a documentaron consistencia FPKM/TPM, efectos diferenciales por marcador y limitaciones de agregación de compartimentos. No se modificaron las referencias congeladas. La selección retrospectiva de configuraciones en E16 es exploratoria.

[Resultados integrados E18b](docs/E_Analisis_Bulk/18b_integracion/) · [Auditorías](docs/R_Rescate_TCGA/).

![Pureza tumoral](figures/E_Analisis_Bulk/16a_ABSOLUTE/01_pureza.png)

![Infiltración linfocitaria](figures/E_Analisis_Bulk/16b_TILs/01_TILs.png)

![PAM50 descriptivo](figures/E_Analisis_Bulk/17_PAM50/01_PAM50.png)

### F. Discusión y conclusiones

[Discusión crítica](docs/F_Discusion_Conclusiones/F_discusion_conclusiones.md). La evidencia apoya el uso exploratorio, no clínico, de la deconvolución. El rendimiento depende de población, método y unidad; el contraste bootstrap de TEST no demuestra superioridad de MuSiC frente al basal. No se combinan fracciones de métodos diferentes.
'@
$repro = @'
## Actualización final — 6 de diciembre de 2026

Esta sección sustituye las afirmaciones de etapas pendientes de las secciones históricas anteriores. A–F se desarrollaron; E es un piloto de 50 muestras, no una deconvolución de 1.093. Tras problemas de acceso al montaje BeegFS de Kutral, la continuación y las auditorías finales se ejecutaron en Windows (R 4.5.3). Conservar los registros Slurm como evidencia histórica. No se ha demostrado restauración integral desde cero; R07 verificó únicamente regeneración del HTML Entrega 2 con entorno ya instalado.

Desde la raíz del proyecto, con las fuentes originales, dependencias y objetos B06 disponibles, ejecutar en orden los siguientes scripts mediante `Rscript --vanilla <ruta>`. Los scripts pueden bloquear la sobrescritura de resultados completados; para reproducir usar una copia de trabajo limpia y conservar respaldos.

| Orden | Script | Dependencia / resultado |
|---|---|---|
| 1 | [`10_qc_expresion_1093_windows.R`](../scripts/E_Analisis_Bulk/10_qc_expresion_1093_windows.R) | 1093 TSV y manifiesto |
| 2 | [`11_auditar_atipicos_TCGA_BRCA_windows.R`](../scripts/E_Analisis_Bulk/11_auditar_atipicos_TCGA_BRCA_windows.R) | E10 |
| 3 | [`12_auditar_flags_preservacion_windows.R`](../scripts/E_Analisis_Bulk/12_auditar_flags_preservacion_windows.R) | E11 |
| 4 | [`13_armonizacion_genica.R`](../scripts/E_Analisis_Bulk/13_armonizacion_genica.R) | E12 y referencia |
| 5 | [`14_cobertura_marcadores.R`](../scripts/E_Analisis_Bulk/14_cobertura_marcadores.R) | E13 y B06 |
| 6 | [`15a_preparar_piloto.R`](../scripts/E_Analisis_Bulk/15a_preparar_piloto.R) | E14 y manifiesto piloto |
| 7 | [`15c_deconvolucion_piloto.R`](../scripts/E_Analisis_Bulk/15c_deconvolucion_piloto.R) | E15a y B06 |
| 8 | [`15d_auditoria_piloto.R`](../scripts/E_Analisis_Bulk/15d_auditoria_piloto.R) | E15c |
| 9 | [`E16a_contraste_ABSOLUTE.R`](../scripts/E_Analisis_Bulk/E16a_contraste_ABSOLUTE.R) | E15c y ABSOLUTE; API GDC (jsonlite) |
| 10 | [`E16b_contraste_TILs.R`](../scripts/E_Analisis_Bulk/E16b_contraste_TILs.R) | E16a y suplemento 7 (readxl) |
| 11 | [`E17_asociacion_PAM50.R`](../scripts/E_Analisis_Bulk/E17_asociacion_PAM50.R) | E16a y Xena |
| 12 | [`E18b_integracion_resultados.R`](../scripts/E_Analisis_Bulk/E18b_integracion_resultados.R) | D y E16–E17 |

Auditorías complementarias (después de E15d): [R02](../scripts/R_Rescate_TCGA/R02_auditar_unidades_TCGA.R), [R02b](../scripts/R_Rescate_TCGA/R02b_auditar_marcadores_unidades.R), [R03a](../scripts/R_Rescate_TCGA/R03a_diagnostico_compartimentos.R). R03a usa predicciones TEST existentes de manera retrospectiva. No se ejecutó R03b.

Insumos locales en `data/raw/TCGA_BRCA/validacion_externa/`: `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` ([GDC](https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5)); `41467_2023_41385_MOESM10_ESM.xlsx` y `41467_2023_41385_MOESM3_ESM.pdf` ([Tran et al.](https://doi.org/10.1038/s41467-023-41385-5)); `BRCA_clinicalMatrix` ([Xena](https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix)). Verificar MD5 contra los registros de integridad de E16/E17. Los cruces individuales y JSON se regeneran localmente; no se publican. Las tablas agregadas y figuras se conservan en Git. No se afirma que renv haya sido restaurado íntegramente para E16–E18; consultar sessionInfo de cada ejecución.

E17 se reejecutó tras corregir un argumento gráfico: los cinco CSV científicos conservaron MD5 idéntico y el código de salida fue cero. E18b integra resultados sin ajustar modelos. La generación histórica del diccionario no incluye la extensión final; ejecutar el actualizador documental solo sobre una copia previa al cierre.
'@
$history = @'
## Actualización final — 5–6 de diciembre de 2026

Las entradas previas reflejan estados históricos, no tareas actuales. Se completó D sin reajustar referencias (MAE simulado BASE 8,4487; MuSiC 7,8110; NNLS 9,8403 pp; IC95% diferencia MuSiC–BASE [-1,9141; 0,9821] pp). Ante la interrupción de BeegFS se continuó en Windows. E10–E14 verificaron 1.093 muestras, 55 alertas QC, 20.288 genes compartidos y 425 marcadores mapeados. E15 evaluó 50 muestras y cuatro configuraciones. La sensibilidad Counts/TPM motivó R02 y R02b; el filtrado protein_coding estricto se descartó como corrección automática (solo 2/50 marcadores plasmablastos conservados). R03a agregó retrospectivamente las predicciones TEST en cuatro compartimentos; R03b y nuevos métodos quedaron como trabajo futuro.

E16a corrigió un cruce erróneo de código TCGA frente a UUID GDC; se obtuvieron 48 coincidencias por vial. E16b obtuvo 42 coincidencias, 41 con código RNA exacto. E17 cruzó 35 muestras PAM50; las pruebas no fueron evaluables por el mínimo de cinco por grupo. Se corrigió el warning de stripchart y se verificaron cinco CSV idénticos mediante MD5. E18b consolidó D y E. F documenta limitaciones y conclusiones. No se ejecutó la deconvolución masiva ni se modificaron las firmas congeladas.

La selección MuSiC TPM para contraste tumoral y NNLS425 TPM para contraste B+T se realizó retrospectivamente en el piloto. No se declara validación confirmatoria, superioridad estadística o proporciones clínicas verdaderas. Se mantiene la política de no publicar cruces individuales con datos clínicos o mediciones externas ni JSON de GDC. El estado de publicación se verificará mediante commit y push, no por esta actualización documental.
'@
$refs = @'
- Tran et al. (2023). Performance of tumour microenvironment deconvolution methods in breast cancer using single-cell simulated bulk mixtures. https://doi.org/10.1038/s41467-023-41385-5
- Carter et al. (2012). Absolute quantification of somatic DNA alterations in human cancer. https://doi.org/10.1038/nbt.2203
- Saltz et al. (2018). Spatial Organization and Molecular Correlation of Tumor-Infiltrating Lymphocytes Using Deep Learning on Pathology Images. https://doi.org/10.1016/j.celrep.2018.03.086
- UCSC Xena: https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix
'@
$csvadd = @'
"E13_armonizacion","gene_symbol","Gen","Texto","Simbolo compartido univoco","Simbolo exacto","Excluir ambiguos o ausentes","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","gene_id_GDC","Gen","Texto","Identificador Ensembl original GDC","Con version","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","gene_type_GDC","Gen","Categorica","Biotipo GENCODE v36","Etiqueta original","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","indice_single_cell","Gen","Entero","Posicion en matriz single-cell","Indice R desde 1","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","indice_bulk_original","Gen","Entero","Posicion en matriz bulk original","Indice R desde 1","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","marcador_NNLS450","Gen","Logico","Pertenece a firma congelada","TRUE/FALSE","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","n_muestras_detectado","Gen","Entero","Muestras bulk con conteo positivo","0 a 1093","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","porcentaje_muestras_detectado","Gen","Numerica","Porcentaje de muestras con deteccion","0 a 100","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","activo_TRAIN_elegible","Gen","Logico","Activo en perfiles TRAIN elegibles","TRUE/FALSE","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E13_armonizacion","activo_en_bulk","Gen","Logico","Activo en bulk","TRUE/FALSE","No permitido","E13; 01_mapeo_genes_compartidos.csv","Utilizada"
"E15_piloto","model","Configuracion","Categorica","Metodo y unidad de entrada","MuSiC_counts; MuSiC_tpm; NNLS425_counts; NNLS425_tpm","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","celltype_major","Tipo celular","Categorica","Tipo celular original del atlas","Nueve tipos","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","median","Modelo-tipo","Numerica","Mediana de proporcion estimada","0 a 1","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","mean","Modelo-tipo","Numerica","Media de proporcion estimada","0 a 1","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","min","Modelo-tipo","Numerica","Minimo estimado","0 a 1","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","max","Modelo-tipo","Numerica","Maximo estimado","0 a 1","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","zero","Modelo-tipo","Entero","Numero de predicciones exactamente cero","0 a 50","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","n","Modelo","Entero","Numero de muestras procesadas","50","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","seconds","Modelo","Numerica","Tiempo de ejecucion registrado","Segundos","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","genes_min","Modelo","Entero","Minimo de genes utilizados por muestra","Genes","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E15_piloto","genes_max","Modelo","Entero","Maximo de genes utilizados por muestra","Genes","No permitido","E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv","Utilizada"
"E16_contraste","model","Configuracion","Categorica","Metodo y unidad","Cuatro escenarios E15","No permitido","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","subset","Subconjunto","Categorica","Poblacion evaluada","all_matched; sin_alertas_QC; RNA_barcode_exacto (TILs)","No permitido","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","n","Modelo-subconjunto","Entero","Numero de pares evaluados","Pacientes/muestras","Cero si no hay pares","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","spearman","Modelo-subconjunto","Numerica","Correlacion por rangos","-1 a 1","NA si no estimable","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","IC95_low","Modelo-subconjunto","Numerica","Limite inferior bootstrap Spearman","-1 a 1","NA si no estimable","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","IC95_high","Modelo-subconjunto","Numerica","Limite superior bootstrap Spearman","-1 a 1","NA si no estimable","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","bootstrap_valid","Modelo-subconjunto","Entero","Remuestreos con correlacion estimable","0 a 2000","No permitido","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","pearson","Modelo-subconjunto","Numerica","Correlacion lineal","-1 a 1","NA si no estimable","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","median_prediction","Modelo-subconjunto","Numerica","Mediana de fraccion estimada","0 a 1","NA sin datos","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","median_purity","Modelo-subconjunto","Numerica","Mediana de pureza ABSOLUTE","0 a 1","NA sin datos","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","median_TIL_reported","Modelo-subconjunto","Numerica","Mediana TIL histologico","Escala original del suplemento; no equivale a fraccion celular","NA sin datos","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","n_zero","Modelo-subconjunto","Entero","Predicciones B+T iguales a cero","0 a n","No permitido","E16a; E16b; tablas de correlaciones","Utilizada"
"E16_contraste","status","Modelo-subconjunto","Categorica","Evaluabilidad de correlacion TIL","evaluado u otro estado registrado","No permitido","E16a; E16b; tablas de correlaciones","Utilizada"
"E17_PAM50","subset","Subconjunto","Categorica","Conjunto evaluado","all_matched; sin_alertas_QC; vial_exacto","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","model","Configuracion","Categorica","Metodo y unidad","Cuatro escenarios E15","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","outcome","Resultado","Categorica","Componente evaluado","Cancer_Epithelial; B_plus_T","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","PAM50","Muestra","Categorica","Subtipo intrinseco de PAM50Call_RNAseq","LumA; LumB; Her2; Basal; Normal","Sin imputacion; excluir de asociacion si falta","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","n","Grupo o contraste","Entero","Numero de muestras","Conteo","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","median","Grupo","Numerica","Mediana estimada","0 a 1","NA sin datos","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","q25","Grupo","Numerica","Primer cuartil","0 a 1","NA sin datos","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","q75","Grupo","Numerica","Tercer cuartil","0 a 1","NA sin datos","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","n_zero","Grupo","Entero","Predicciones iguales a cero","0 a n","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","min_group","Contraste","Entero","Menor tamano de los cuatro grupos principales","Pacientes","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","status","Contraste","Categorica","Estado de evaluabilidad","evaluado; no_evaluable","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","H","Contraste","Numerica","Estadistico Kruskal-Wallis","Sin unidad","NA si no evaluable","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","p","Contraste","Numerica","Valor p exploratorio","0 a 1","NA si no evaluable","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","p_BH","Contraste","Numerica","Valor p ajustado Benjamini-Hochberg","0 a 1","NA si no evaluable","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","age_available","Grupo","Entero","Pacientes con edad disponible","Conteo","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","age_median","Grupo","Numerica","Mediana de edad al diagnostico","Anos","NA sin datos","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","stage_available","Grupo","Entero","Pacientes con estadio disponible","Conteo","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","histology_available","Grupo","Entero","Pacientes con histologia disponible","Conteo","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E17_PAM50","QC_alerts","Grupo","Entero","Pacientes con alerta QC","Conteo","No permitido","E17; resumen, pruebas y cobertura","Utilizada"
"E18_integracion","n_ABSOLUTE","Configuracion","Entero","Pares con pureza","Pacientes","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","rho_ABSOLUTE","Configuracion","Numerica","Spearman pureza","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","low_ABSOLUTE","Configuracion","Numerica","IC95 inferior pureza","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","high_ABSOLUTE","Configuracion","Numerica","IC95 superior pureza","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","n_TIL","Configuracion","Entero","Pares con TILs","Pacientes","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","rho_TIL","Configuracion","Numerica","Spearman TILs","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","low_TIL","Configuracion","Numerica","IC95 inferior TILs","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
"E18_integracion","high_TIL","Configuracion","Numerica","IC95 superior TILs","-1 a 1","NA si no estimable","E18b; 02_contraste_externo.csv","Utilizada"
'@
$mdadd = @'
## Extensión final E13–E18 (6 de diciembre de 2026)

Los registros nuevos corresponden a encabezados comprobados. PAM50 ya se utilizó en el piloto; la entrada histórica prevista queda superada. No se imputan faltantes.

### E13_armonizacion

| Variable | Unidad | Tipo | Definición | Codificación | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `gene_symbol` | Gen | Texto | Simbolo compartido univoco | Simbolo exacto | Excluir ambiguos o ausentes | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `gene_id_GDC` | Gen | Texto | Identificador Ensembl original GDC | Con version | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `gene_type_GDC` | Gen | Categorica | Biotipo GENCODE v36 | Etiqueta original | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `indice_single_cell` | Gen | Entero | Posicion en matriz single-cell | Indice R desde 1 | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `indice_bulk_original` | Gen | Entero | Posicion en matriz bulk original | Indice R desde 1 | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `marcador_NNLS450` | Gen | Logico | Pertenece a firma congelada | TRUE/FALSE | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `n_muestras_detectado` | Gen | Entero | Muestras bulk con conteo positivo | 0 a 1093 | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `porcentaje_muestras_detectado` | Gen | Numerica | Porcentaje de muestras con deteccion | 0 a 100 | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `activo_TRAIN_elegible` | Gen | Logico | Activo en perfiles TRAIN elegibles | TRUE/FALSE | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |
| `activo_en_bulk` | Gen | Logico | Activo en bulk | TRUE/FALSE | No permitido | E13; 01_mapeo_genes_compartidos.csv | Utilizada |

### E15_piloto

| Variable | Unidad | Tipo | Definición | Codificación | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `model` | Configuracion | Categorica | Metodo y unidad de entrada | MuSiC_counts; MuSiC_tpm; NNLS425_counts; NNLS425_tpm | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `celltype_major` | Tipo celular | Categorica | Tipo celular original del atlas | Nueve tipos | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `median` | Modelo-tipo | Numerica | Mediana de proporcion estimada | 0 a 1 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `mean` | Modelo-tipo | Numerica | Media de proporcion estimada | 0 a 1 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `min` | Modelo-tipo | Numerica | Minimo estimado | 0 a 1 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `max` | Modelo-tipo | Numerica | Maximo estimado | 0 a 1 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `zero` | Modelo-tipo | Entero | Numero de predicciones exactamente cero | 0 a 50 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `n` | Modelo | Entero | Numero de muestras procesadas | 50 | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `seconds` | Modelo | Numerica | Tiempo de ejecucion registrado | Segundos | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `genes_min` | Modelo | Entero | Minimo de genes utilizados por muestra | Genes | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |
| `genes_max` | Modelo | Entero | Maximo de genes utilizados por muestra | Genes | No permitido | E15c; 01_resumen_proporciones.csv; 04_auditoria_modelos.csv | Utilizada |

### E16_contraste

| Variable | Unidad | Tipo | Definición | Codificación | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `model` | Configuracion | Categorica | Metodo y unidad | Cuatro escenarios E15 | No permitido | E16a; E16b; tablas de correlaciones | Utilizada |
| `subset` | Subconjunto | Categorica | Poblacion evaluada | all_matched; sin_alertas_QC; RNA_barcode_exacto (TILs) | No permitido | E16a; E16b; tablas de correlaciones | Utilizada |
| `n` | Modelo-subconjunto | Entero | Numero de pares evaluados | Pacientes/muestras | Cero si no hay pares | E16a; E16b; tablas de correlaciones | Utilizada |
| `spearman` | Modelo-subconjunto | Numerica | Correlacion por rangos | -1 a 1 | NA si no estimable | E16a; E16b; tablas de correlaciones | Utilizada |
| `IC95_low` | Modelo-subconjunto | Numerica | Limite inferior bootstrap Spearman | -1 a 1 | NA si no estimable | E16a; E16b; tablas de correlaciones | Utilizada |
| `IC95_high` | Modelo-subconjunto | Numerica | Limite superior bootstrap Spearman | -1 a 1 | NA si no estimable | E16a; E16b; tablas de correlaciones | Utilizada |
| `bootstrap_valid` | Modelo-subconjunto | Entero | Remuestreos con correlacion estimable | 0 a 2000 | No permitido | E16a; E16b; tablas de correlaciones | Utilizada |
| `pearson` | Modelo-subconjunto | Numerica | Correlacion lineal | -1 a 1 | NA si no estimable | E16a; E16b; tablas de correlaciones | Utilizada |
| `median_prediction` | Modelo-subconjunto | Numerica | Mediana de fraccion estimada | 0 a 1 | NA sin datos | E16a; E16b; tablas de correlaciones | Utilizada |
| `median_purity` | Modelo-subconjunto | Numerica | Mediana de pureza ABSOLUTE | 0 a 1 | NA sin datos | E16a; E16b; tablas de correlaciones | Utilizada |
| `median_TIL_reported` | Modelo-subconjunto | Numerica | Mediana TIL histologico | Escala original del suplemento; no equivale a fraccion celular | NA sin datos | E16a; E16b; tablas de correlaciones | Utilizada |
| `n_zero` | Modelo-subconjunto | Entero | Predicciones B+T iguales a cero | 0 a n | No permitido | E16a; E16b; tablas de correlaciones | Utilizada |
| `status` | Modelo-subconjunto | Categorica | Evaluabilidad de correlacion TIL | evaluado u otro estado registrado | No permitido | E16a; E16b; tablas de correlaciones | Utilizada |

### E17_PAM50

| Variable | Unidad | Tipo | Definición | Codificación | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `subset` | Subconjunto | Categorica | Conjunto evaluado | all_matched; sin_alertas_QC; vial_exacto | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `model` | Configuracion | Categorica | Metodo y unidad | Cuatro escenarios E15 | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `outcome` | Resultado | Categorica | Componente evaluado | Cancer_Epithelial; B_plus_T | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `PAM50` | Muestra | Categorica | Subtipo intrinseco de PAM50Call_RNAseq | LumA; LumB; Her2; Basal; Normal | Sin imputacion; excluir de asociacion si falta | E17; resumen, pruebas y cobertura | Utilizada |
| `n` | Grupo o contraste | Entero | Numero de muestras | Conteo | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `median` | Grupo | Numerica | Mediana estimada | 0 a 1 | NA sin datos | E17; resumen, pruebas y cobertura | Utilizada |
| `q25` | Grupo | Numerica | Primer cuartil | 0 a 1 | NA sin datos | E17; resumen, pruebas y cobertura | Utilizada |
| `q75` | Grupo | Numerica | Tercer cuartil | 0 a 1 | NA sin datos | E17; resumen, pruebas y cobertura | Utilizada |
| `n_zero` | Grupo | Entero | Predicciones iguales a cero | 0 a n | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `min_group` | Contraste | Entero | Menor tamano de los cuatro grupos principales | Pacientes | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `status` | Contraste | Categorica | Estado de evaluabilidad | evaluado; no_evaluable | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `H` | Contraste | Numerica | Estadistico Kruskal-Wallis | Sin unidad | NA si no evaluable | E17; resumen, pruebas y cobertura | Utilizada |
| `p` | Contraste | Numerica | Valor p exploratorio | 0 a 1 | NA si no evaluable | E17; resumen, pruebas y cobertura | Utilizada |
| `p_BH` | Contraste | Numerica | Valor p ajustado Benjamini-Hochberg | 0 a 1 | NA si no evaluable | E17; resumen, pruebas y cobertura | Utilizada |
| `age_available` | Grupo | Entero | Pacientes con edad disponible | Conteo | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `age_median` | Grupo | Numerica | Mediana de edad al diagnostico | Anos | NA sin datos | E17; resumen, pruebas y cobertura | Utilizada |
| `stage_available` | Grupo | Entero | Pacientes con estadio disponible | Conteo | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `histology_available` | Grupo | Entero | Pacientes con histologia disponible | Conteo | No permitido | E17; resumen, pruebas y cobertura | Utilizada |
| `QC_alerts` | Grupo | Entero | Pacientes con alerta QC | Conteo | No permitido | E17; resumen, pruebas y cobertura | Utilizada |

### E18_integracion

| Variable | Unidad | Tipo | Definición | Codificación | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `n_ABSOLUTE` | Configuracion | Entero | Pares con pureza | Pacientes | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `rho_ABSOLUTE` | Configuracion | Numerica | Spearman pureza | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `low_ABSOLUTE` | Configuracion | Numerica | IC95 inferior pureza | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `high_ABSOLUTE` | Configuracion | Numerica | IC95 superior pureza | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `n_TIL` | Configuracion | Entero | Pares con TILs | Pacientes | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `rho_TIL` | Configuracion | Numerica | Spearman TILs | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `low_TIL` | Configuracion | Numerica | IC95 inferior TILs | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
| `high_TIL` | Configuracion | Numerica | IC95 superior TILs | -1 a 1 | NA si no estimable | E18b; 02_contraste_externo.csv | Utilizada |
'@
$new=@{}
$s=$orig['README.md']
$s=Replace-Required $s '5 de diciembre de 2026' '6 de diciembre de 2026'
$s=Replace-Required $s '| E | Aplicación exploratoria a TCGA-BRCA | Preparación y QC completados |' '| E | Aplicación exploratoria a TCGA-BRCA | Completado: piloto de 50 muestras |'
$s=Replace-Required $s '| F | Discusión crítica y limitaciones | Pendiente |' '| F | Discusión crítica y limitaciones | Desarrollado |'
$s=Replace-Required $s '## 5. Resultados preliminares' '## 5. Resultados finales'
$s=Replace-Section $s '### E. Preparación y QC de TCGA-BRCA' '## 6. Diccionario de variables' $esummary
$s=Replace-Section $s '## 8. Plan de análisis final' '## 9. Referencias principales' "## 8. Alcance metodológico final`n`nA–D completados; E exploratorio y F desarrollado. Los resultados no constituyen validación clínica. Las ejecuciones finales se realizaron en Windows tras problemas de infraestructura Kutral. No se ejecutó la deconvolución masiva de TCGA.`n"
$s=Replace-Required $s '## 10. Alcance de la entrega' ($refs+"`n`n## 10. Alcance de la entrega")
$i=$s.IndexOf('## 10. Alcance de la entrega');$s=$s.Substring(0,$i)+"## 10. Alcance de la entrega`n`nEl repositorio conserva las entregas parciales y documenta los objetivos A–F. El piloto TCGA incluye 50 muestras; las asociaciones son descriptivas. No se distribuyen datos clínicos individuales. La publicación final y la restauración integral desde datos crudos requieren verificación.`n`n[Historial y trazabilidad](docs/HISTORIAL_Y_TRAZABILIDAD.md).`n"
$oldcsv=$orig['docs/DICCIONARIO_VARIABLES.csv'];$oldrows=@($oldcsv | ConvertFrom-Csv);$newrows=@((($oldcsv.Split("`n")[0])+"`n"+$csvadd)|ConvertFrom-Csv)
if($oldrows.Count -lt 95 -or $newrows.Count -ne 61){throw 'Conteo de diccionario inesperado'}
$all=@($oldrows)+@($newrows);$dup=@($all|Group-Object -Property grupo,variable|Where-Object Count -gt 1);if($dup.Count){throw 'Claves duplicadas en diccionario'}
$s=Replace-Required $s '95 registros distribuidos en 12 grupos.' ("$($all.Count) registros; extensión E13–E18 verificada por encabezados.")
$s=Replace-Required $s 'Se documentan las variables principales utilizadas en los objetivos A, B, C y E:' 'Se documentan variables principales de A, B, C y E, incluida la extensión final E13–E18:'
$new['README.md']=$s
$new['docs/REPRODUCCION_PIPELINE.md']=$orig['docs/REPRODUCCION_PIPELINE.md'].TrimEnd()+"`n`n"+$repro+"`n"
$new['docs/HISTORIAL_Y_TRAZABILIDAD.md']=$orig['docs/HISTORIAL_Y_TRAZABILIDAD.md'].TrimEnd()+"`n`n"+$history+"`n"
$new['docs/DICCIONARIO_VARIABLES.csv']=$oldcsv.TrimEnd()+"`n"+$csvadd+"`n"
$new['docs/DICCIONARIO_VARIABLES.md']=$orig['docs/DICCIONARIO_VARIABLES.md'].TrimEnd()+"`n`n"+$mdadd+"`n"
$backup=Join-Path $env:TEMP ('BioII_Cierre_'+(Get-Date -Format 'yyyyMMdd_HHmmss'));New-Item -ItemType Directory -Path $backup|Out-Null
foreach($f in $paths){Copy-Item -LiteralPath $f -Destination $backup}
foreach($f in $paths){[IO.File]::WriteAllText((Join-Path (Get-Location).Path $f),$new[$f],$utf)}
Write-Host "Diccionario: $($oldrows.Count) + $($newrows.Count) = $($all.Count) registros"
Write-Host "Respaldo: $backup"
git diff --stat
Write-Host 'CIERRE 02/03: documentos actualizados; revisar diff antes de publicar.'
