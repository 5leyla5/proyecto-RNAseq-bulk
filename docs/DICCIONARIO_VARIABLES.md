# Diccionario de variables

Proyecto RNA-seq bulk - Bioinformatica II.
Corte: 4 de diciembre de 2026.

Diccionario de las variables principales utilizadas
en los objetivos A, B, C y E.

La informacion se obtiene de los nombres de columnas
y las definiciones implementadas en los scripts.

Los campos previstos no se consideran disponibles
hasta comprobar su fuente, cobertura y codificacion.

## Convenciones

- UMI y conteos bulk no son unidades intercambiables.
- Las proporciones se expresan entre cero y uno.
- Los porcentajes se expresan entre cero y cien.
- Cero biologico u observado no equivale a NA.
- Las alertas de QC no son exclusiones automaticas.
- El donante y el paciente son las unidades independientes.
- Las mezclas de un mismo donante son dependientes.
- Los identificadores GDC de archivo, muestra y paciente
  representan entidades diferentes.

[Diccionario estructurado CSV](DICCIONARIO_VARIABLES.csv)

## scRNA_identificacion

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `NAME` | Celula | Texto | Identificador celular del atlas original. | Identificador unico, alineado con columnas de la matriz. | No permitido; detener si falta o se duplica. | GSE176078; A01 | Utilizada |
| `Patient` | Donante | Texto | Identificador del donante biologico. | Codigo CID del atlas. | No permitido para particion y referencia. | GSE176078; A01; B02 | Utilizada |
| `celltype_major` | Celula | Categorica nominal | Categoria celular principal publicada en el atlas. | B-cells; CAFs; Cancer Epithelial; Endothelial; Myeloid; Normal Epithelial; Plasmablasts; PVL; T-cells. | No permitido en la referencia y mezclas utilizadas. | GSE176078; A01; B03 | Utilizada |
| `subtype` | Donante | Categorica nominal | Subtipo de cancer mamario registrado en el atlas. | ER+; HER2+; TNBC. No equivale automaticamente a PAM50. | No permitido para estratificar B02. | GSE176078; B02 | Utilizada |

## scRNA_QC

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `nCount_RNA_original` | Celula | Numerica | Numero de conteos informado en los metadatos originales. | Conteos UMI. | No permitido en los metadatos requeridos. | GSE176078; A01 | Utilizada |
| `nFeature_RNA_original` | Celula | Numerica | Numero de genes detectados informado por el atlas. | Genes. | No permitido en los metadatos requeridos. | GSE176078; A01 | Utilizada |
| `nCount_RNA` | Celula | Numerica | Suma de conteos de la celula en el objeto Seurat. | UMI; valor no negativo. | No permitido. | A01; A02 | Utilizada |
| `nFeature_RNA` | Celula | Numerica | Numero de genes con conteo positivo en una celula. | Genes detectados. | No permitido. | A01; A02 | Utilizada |
| `Percent_mito` | Celula | Numerica continua | Porcentaje mitocondrial publicado en los metadatos. | Porcentaje. | No permitido en la auditoria inicial. | GSE176078; A01; A02 | Utilizada |
| `percent.mt` | Celula | Numerica continua | Porcentaje mitocondrial recalculado desde conteos crudos. | 100 * UMI de genes con prefijo MT- / UMI totales. | No permitido; biblioteca positiva requerida. | A02 | Utilizada |
| `library_size_UMI` | Celula | Numerica | Suma de conteos crudos por celula en matriz preparada. | UMI. | No permitido. | B03; C01 | Utilizada |

## Particion

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `conjunto` | Donante | Categorica nominal | Asignacion exclusiva de un donante a entrenamiento o prueba. | train; test. | No permitido; un conjunto por donante. | B02 | Utilizada |
| `n_cells` | Donante o perfil | Entero | Numero de celulas de la unidad resumida. | Celulas; cero o positivo segun tabla. | No imputar; ausencia de perfil no equivale a NA. | B02; B04 | Utilizada |
| `elegible_4_tipos_ge50` | Donante | Logico | Cumple cobertura minima de cuatro tipos prioritarios. | TRUE/FALSE; al menos 50 celulas en T-cells, Myeloid, CAFs y Cancer Epithelial. | No permitido. | B02 | Utilizada |

## Referencia

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `profile_id` | Donante-tipo celular | Texto | Identificador de un perfil celular agregado. | Patient__celltype_major. | No permitido; unico. | B04 | Utilizada |
| `total_UMI` | Perfil donante-tipo | Numerica | Suma de conteos crudos de todas las celulas del perfil. | UMI. | Perfil ausente no imputado artificialmente. | B04 | Utilizada |
| `mean_UMI_per_cell` | Perfil donante-tipo | Numerica continua | Promedio de conteos crudos por celula. | total_UMI / n_cells. | Solo calculado para perfiles observados. | B04 | Utilizada |
| `median_UMI_per_cell` | Perfil donante-tipo | Numerica continua | Mediana de tamanos de biblioteca de sus celulas. | UMI por celula. | Solo calculado para perfiles observados. | B04 | Utilizada |
| `n_genes_detected` | Perfil donante-tipo | Entero | Numero de genes con conteo positivo en perfil agregado. | Genes. | No permitido en perfiles observados. | B04 | Utilizada |
| `ge25` | Perfil donante-tipo | Logico | Perfil con al menos 25 celulas. | TRUE/FALSE. | No permitido. | B04 | Utilizada |
| `ge50` | Perfil donante-tipo | Logico | Perfil con al menos 50 celulas. | TRUE/FALSE. | No permitido. | B04 | Utilizada |
| `ge100` | Perfil donante-tipo | Logico | Perfil con al menos 100 celulas. | TRUE/FALSE. | No permitido. | B04 | Utilizada |

## Marcadores

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `gene` | Gen | Texto | Identificador genico de la firma candidata o congelada. | Simbolo/nombre del gen en GSE176078. | No permitido; armonizacion futura en E. | B05b; B06b | Utilizada |
| `celltype_major` | Marcador-tipo | Categorica nominal | Tipo celular para el cual se selecciono el marcador. | Nueve categorias originales. | No permitido. | B05b; B06b | Utilizada |
| `mean_relative` | Gen-tipo | Numerica continua | Expresion relativa media de perfiles elegibles del tipo. | Fraccion de biblioteca; promedio entre perfiles de donantes. | Requiere perfiles elegibles. | B05b | Utilizada |
| `max_other` | Gen-tipo | Numerica continua | Mayor expresion relativa media entre los otros tipos. | Fraccion de biblioteca. | Requiere perfiles elegibles. | B05b | Utilizada |
| `diferencia` | Gen-tipo | Numerica continua | Diferencia de expresion relativa frente al mayor competidor. | mean_relative - max_other. | Requiere estadisticas comparables. | B05b | Utilizada |
| `SecondFC` | Gen-tipo | Numerica continua | Contraste relativo de expresion frente al tipo competidor. | Razon de expresion; umbral S4 >= 2. | Segun tratamiento numerico de B05b. | B05b | Utilizada |
| `deteccion` | Gen-tipo | Numerica continua | Fraccion de perfiles elegibles con expresion positiva. | Proporcion entre 0 y 1. | Requiere perfiles elegibles. | B05b | Utilizada |
| `n_donantes` | Gen-tipo | Entero | Numero de donantes elegibles utilizados para el tipo. | Donantes. | No permitido en firma definitiva. | B05b | Utilizada |
| `mitocondrial` | Gen | Logico | Marca de gen mitocondrial mediante prefijo definido. | TRUE/FALSE; regla MT-. | No permitido. | B05b | Utilizada |
| `ribosomal` | Gen | Logico | Marca de gen ribosomal mediante prefijos definidos. | TRUE/FALSE; reglas RP del script. | No permitido. | B05b | Utilizada |
| `rank` | Gen-tipo | Entero | Orden del marcador dentro del tipo y configuracion. | 1 a 50 para la firma definitiva. | No permitido. | B05b; B06b | Utilizada |
| `config_id` | Configuracion | Texto | Identificador de la firma de referencia. | U50_S4_N50 para NNLS definitivo. | No permitido. | B05b; B06b | Utilizada |

## Pseudobulk

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `Patient` | Donante | Texto | Donante TEST de procedencia de la mezcla. | Ocho identificadores reservados en B02. | No permitido. | C01; C02; C06 | Utilizada |
| `subtype` | Donante | Categorica nominal | Subtipo del donante de procedencia. | ER+; HER2+; TNBC. | No permitido. | C06 | Utilizada |
| `mix_id` | Mezcla | Texto | Identificador unico de mezcla pseudobulk. | Combina donante, escenario y repeticion cuando corresponde. | No permitido. | C02; C06 | Utilizada |
| `scenario` | Mezcla | Categorica nominal | Estrategia de muestreo utilizada para construir la mezcla. | natural; uniform; balanced; variable. | No permitido. | C02; C06 | Utilizada |
| `celltype_major` | Mezcla-tipo celular | Categorica nominal | Tipo celular cuya proporcion conocida y estimada se registra. | Nueve categorias principales. | Se incluyen los nueve tipos, incluso con proporcion cero. | C06 | Utilizada |
| `n_cells_total` | Mezcla | Entero | Numero total de celulas incorporadas en la mezcla. | 500 en simuladas; todas las disponibles en naturales. | No permitido; estrictamente positivo. | C02; C06 | Utilizada |
| `n_cells_type` | Mezcla-tipo celular | Entero | Numero de celulas del tipo presente en la mezcla. | Desde cero hasta n_cells_total. | Cero es ausencia por construccion, no dato faltante. | C02; C06 | Utilizada |
| `total_UMI` | Mezcla | Numerica | Suma de conteos crudos de las celulas seleccionadas. | UMI totales. | No permitido. | C02; C06 | Utilizada |
| `truth` | Mezcla-tipo celular | Numerica continua | Proporcion celular conocida por construccion. | n_cells_type / n_cells_total; rango [0,1]. | No permitido; cero es una proporcion valida. | C02; C06 | Utilizada |
| `config_id` | Metodo | Categorica nominal | Metodo o configuracion aplicada a la mezcla. | BASE; U50_S4_N50; MuSiC. | No permitido. | C03; C04; C05; C06 | Utilizada |
| `prediction` | Metodo-mezcla-tipo | Numerica continua | Proporcion celular estimada por el metodo. | Rango [0,1]; suma unitaria por metodo y mezcla. | No permitido en el conjunto consolidado. | C03; C04; C05; C06 | Utilizada |
| `evaluation` | Mezcla | Categorica nominal | Agrupacion para separar mezclas naturales y simuladas. | natural; simulated. | No permitido. | C06 | Utilizada |

## TCGA_cohorte

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `Case ID` | Paciente | Texto | Identificador publico del paciente en Sample Sheet. | Codigo TCGA, unico en la cohorte seleccionada. | No permitido. | GDC; E01; E06 | Utilizada |
| `Sample ID` | Muestra | Texto | Identificador publico de muestra tumoral. | Codigo TCGA de muestra. | No permitido. | GDC; E01; E06 | Utilizada |
| `File ID` | Archivo | Texto | Identificador UUID del archivo STAR Counts. | UUID GDC. | No permitido. | GDC; E01; E06 | Utilizada |
| `File Name` | Archivo | Texto | Nombre original del archivo de expresion. | Archivo augmented_star_gene_counts.tsv. | No permitido. | GDC; E01; E06 | Utilizada |
| `Data Category` | Archivo | Categorica nominal | Categoria de datos seleccionada en GDC. | Transcriptome Profiling. | No permitido. | GDC; E01 | Utilizada |
| `Data Type` | Archivo | Categorica nominal | Tipo de archivo de expresion seleccionado. | Gene Expression Quantification. | No permitido. | GDC; E01 | Utilizada |
| `Project ID` | Archivo | Texto | Proyecto de procedencia de la muestra. | TCGA-BRCA. | No permitido; otros proyectos no son elegibles. | GDC; E01 | Utilizada |
| `Tissue Type` | Muestra | Categorica nominal | Tipo de tejido informado por GDC. | Tumor en la cohorte seleccionada. | No permitido para los criterios de seleccion. | GDC; E01 | Utilizada |
| `Tumor Descriptor` | Muestra | Categorica nominal | Descriptor del tumor. | Primary en la cohorte seleccionada. | No permitido para los criterios de seleccion. | GDC; E01 | Utilizada |
| `Specimen Type` | Muestra | Categorica nominal | Tipo de especimen registrado por GDC. | Categoria original, incluida Unknown. | Unknown no se interpreta como categoria biologica conocida. | GDC; E01; E06 | Utilizada |
| `Preservation Method` | Muestra | Categorica nominal | Metodo de preservacion registrado por GDC. | OCT; Unknown; FFPE en la seleccion inicial. | Unknown se conserva como preservacion no informada. | GDC; E01; E06 | Utilizada |
| `prioridad_preservacion` | Archivo | Entero ordinal | Prioridad de seleccion de archivo por paciente. | OCT=1; Unknown=2; FFPE=3; otras=99. | Categorias no reconocidas reciben prioridad 99. | E01 | Utilizada |
| `md5` | Archivo | Texto | Huella de integridad esperada del archivo. | MD5 hexadecimal. | No permitido. | Manifest GDC; E01; E06 | Utilizada |
| `size_bytes` | Archivo | Numerica | Tamano esperado del archivo. | Bytes. | No permitido. | Manifest GDC; E01; E06 | Utilizada |
| `state` | Archivo | Categorica nominal | Estado de publicacion del archivo GDC. | Valor original; released en los archivos seleccionados. | No permitido. | Manifest GDC; E01; E06 | Utilizada |

## TCGA_clinica

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `case_id` | Paciente | Texto | Identificador de paciente en tabla clinica consolidada. | Procede de cases.case_id; identificador GDC. | No permitido; una fila por paciente. | clinical.tsv; E02 | Utilizada |
| `paciente_tcga` | Paciente | Texto | Identificador publico de paciente TCGA en tabla clinica. | Procede de cases.submitter_id. | No imputar. | clinical.tsv; E02 | Utilizada |
| `diagnoses.diagnosis_is_primary_disease` | Diagnostico | Logico/categorico | Indica si el diagnostico corresponde a enfermedad primaria. | Se selecciona valor true para extraer estadio. | Diagnosticos no identificados como primarios no se utilizan. | clinical.tsv; E02 | Utilizada |
| `estadio_ajcc` | Paciente | Categorica ordinal | Estadio patologico AJCC de diagnostico primario concordante. | Estadios originales Stage I, IA, II, etc. | NA ante ausencia, Stage X o conflicto entre estadios. | diagnoses.ajcc_pathologic_stage; E02 | Utilizada |
| `estado_estadio` | Paciente | Categorica nominal | Motivo de disponibilidad o no disponibilidad del estadio. | Disponible; Sin dato; Stage X; Sin diagnostico primario; Conflicto entre estadios primarios. | Motivos conservados explicitamente. | E02 | Utilizada |
| `estadio_agrupado` | Paciente | Categorica ordinal | Agrupacion de estadios patologicos para resumen. | 0; I; II; III; IV; Sin estadio utilizable; Otro estadio: revisar. | No convertir Stage X a estadio IV; no imputar. | E02 | Utilizada |
| `edad_anos` | Paciente | Numerica continua | Edad al indice registrada en GDC. | Anos; demographic.age_at_index. | NA para valores no informados o no numericos. | clinical.tsv; E02 | Utilizada |
| `genero` | Paciente | Categorica nominal | Genero informado en los metadatos demograficos. | Valor original demographic.gender. | Variable condicional; no imputada. | clinical.tsv; E02 | Disponible si existe columna |

## TCGA_expresion

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `gene_id` | Gen | Texto | Identificador Ensembl del gen con version. | ENSG con sufijo de version; GENCODE v36. | No permitido; filas tecnicas tratadas por separado. | STAR Counts; E05; E10 | Utilizada |
| `gene_name` | Gen | Texto | Nombre o simbolo del gen informado por GDC. | Simbolo original; puede no ser unico. | No permitido en E10; duplicados requieren armonizacion. | STAR Counts; E05; E10 | Utilizada |
| `gene_type` | Gen | Categorica nominal | Biotipo genico anotado. | protein_coding, lncRNA, misc_RNA y otros. | No permitido en E10. | STAR Counts; E05; E10 | Utilizada |
| `unstranded` | Gen-muestra | Entero | Conteos crudos de expresion no dependientes de hebra. | Conteos no negativos. | NA, valores negativos y no enteros no aceptados. | STAR Counts; E05; E10 | Utilizada |
| `tpm_unstranded` | Gen-muestra | Numerica continua | Expresion normalizada por longitud y biblioteca. | Transcripts per million (TPM). | Validacion y tratamiento pendientes para E. | STAR Counts | Disponible; no utilizada |
| `stranded_first` | Gen-muestra | Numerica | Cuantificacion alternativa incluida en STAR Counts. | Conteos. | No evaluada para deconvolucion. | STAR Counts; cabecera validada en E10 | Disponible; no utilizada |
| `stranded_second` | Gen-muestra | Numerica | Cuantificacion alternativa incluida en STAR Counts. | Conteos. | No evaluada para deconvolucion. | STAR Counts; cabecera validada en E10 | Disponible; no utilizada |
| `fpkm_unstranded` | Gen-muestra | Numerica | Cuantificacion alternativa incluida en STAR Counts. | Expresion normalizada FPKM. | No evaluada para deconvolucion. | STAR Counts; cabecera validada en E10 | Disponible; no utilizada |
| `fpkm_uq_unstranded` | Gen-muestra | Numerica | Cuantificacion alternativa incluida en STAR Counts. | Expresion normalizada FPKM. | No evaluada para deconvolucion. | STAR Counts; cabecera validada en E10 | Disponible; no utilizada |

## TCGA_QC

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `file_id` | Archivo | Texto | Identificador de archivo en tablas locales de QC. | UUID equivalente al File ID del manifiesto. | No permitido. | E10; E11 | Utilizada |
| `total_conteos_genicos` | Muestra | Numerica | Suma de conteos unstranded de las filas genicas. | Conteos crudos; excluye cuatro filas tecnicas STAR. | Biblioteca nula no aceptada para auditoria E11. | E10 | Utilizada |
| `genes_con_conteos_positivos` | Muestra | Entero | Numero de genes con conteos mayores que cero. | Genes. | No permitido. | E10 | Utilizada |
| `genes_con_10_o_mas_conteos` | Muestra | Entero | Numero de genes con al menos diez conteos. | Genes; conteo >= 10. | No permitido. | E10 | Utilizada |
| `porcentaje_conteos_protein_coding` | Muestra | Numerica continua | Fraccion porcentual de conteos en genes protein_coding. | 100 * conteos protein_coding / conteos genicos totales. | NA si biblioteca nula; no observado en cohorte final. | E10 | Utilizada |
| `N_unmapped` | Muestra | Numerica | Lecturas no alineadas. | Conteos de fila tecnica STAR. | No incluido en matriz de expresion genica. | STAR Counts; E10 | Utilizada |
| `N_multimapping` | Muestra | Numerica | Lecturas con multiples alineamientos. | Conteos de fila tecnica STAR. | No incluido en matriz de expresion genica. | STAR Counts; E10 | Utilizada |
| `N_noFeature` | Muestra | Numerica | Lecturas sin asignacion a una caracteristica. | Conteos de fila tecnica STAR. | No incluido en matriz de expresion genica. | STAR Counts; E10 | Utilizada |
| `N_ambiguous` | Muestra | Numerica | Lecturas con asignacion ambigua. | Conteos de fila tecnica STAR. | No incluido en matriz de expresion genica. | STAR Counts; E10 | Utilizada |

## TCGA_alertas

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `flag_total_conteos_genicos` | Muestra | Logico | Alerta exploratoria de total_conteos_genicos | Fuera de Q1-3*IQR o Q3+3*IQR en log10(x+1). | No permitido en auditoria; no equivale a exclusion. | E11 | Utilizada |
| `flag_genes_con_conteos_positivos` | Muestra | Logico | Alerta exploratoria de genes_con_conteos_positivos | Fuera de Q1-3*IQR o Q3+3*IQR en escala original. | No permitido en auditoria; no equivale a exclusion. | E11 | Utilizada |
| `flag_genes_con_10_o_mas_conteos` | Muestra | Logico | Alerta exploratoria de genes_con_10_o_mas_conteos | Fuera de Q1-3*IQR o Q3+3*IQR en escala original. | No permitido en auditoria; no equivale a exclusion. | E11 | Utilizada |
| `flag_porcentaje_conteos_protein_coding` | Muestra | Logico | Alerta exploratoria de porcentaje_conteos_protein_coding | Fuera de Q1-3*IQR o Q3+3*IQR en escala original. | No permitido en auditoria; no equivale a exclusion. | E11 | Utilizada |
| `n_indicadores_atipicos` | Muestra | Entero | Numero de indicadores QC con alerta exploratoria. | 0 a 4. | No permitido. | E11 | Utilizada |
| `atipica_exploratoria` | Muestra | Logico | Muestra con al menos una alerta exploratoria. | TRUE si n_indicadores_atipicos > 0. | No permitido; no implica mala calidad confirmada. | E11 | Utilizada |

## TCGA_plan_futuro

| Variable | Unidad | Tipo | Definicion | Codificacion | Faltantes | Origen | Estado |
|---|---|---|---|---|---|---|---|
| `Subtipo molecular TCGA` | Paciente | Categorica nominal | Clasificacion molecular intrinseca, si existe fuente adecuada. | PAM50 u otra clasificacion documentada. | Pendiente auditar disponibilidad, codificacion y faltantes. | Fuente clinica/molecular por confirmar | Prevista; nombre de columna no confirmado |
| `ER/PR/HER2` | Paciente | Categorica nominal | Estado de receptores tumorales si existe informacion utilizable. | Codificacion original por verificar. | Pendiente auditar disponibilidad y valores faltantes. | Fuente clinica por confirmar | Prevista; nombres de columnas no confirmados |

## Alcance y limitaciones

Los esquemas publicos se verifican automaticamente
contra las tablas de particion, marcadores, pseudobulk
y cohorte TCGA-BRCA.

Los campos clinicos y las metricas locales se documentan
a partir de los scripts que los generan.
No se afirma haber auditado aqui todos sus valores locales.

La cobertura molecular y clinica de los 1093 pacientes
se revisara antes de realizar asociaciones en E.

No se publican nuevos datos clinicos individuales.

## Reproduccion

Desde la raiz del proyecto:

```r
source('scripts/00_Reproducibilidad/01_diccionario_variables.R')
```
