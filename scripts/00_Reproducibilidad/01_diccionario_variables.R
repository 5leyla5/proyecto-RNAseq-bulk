# ============================================================
# BIOINFORMATICA II - Proyecto RNA-seq bulk
# R01 - Diccionario de variables y validacion de esquemas
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n[R01] Generando diccionario de variables\n")

stopifnot(
  file.exists("README.md"),
  dir.exists("docs/B_Referencia_Celular"),
  dir.exists("docs/C_Pseudobulk_Deconvolucion"),
  dir.exists("docs/E_Analisis_Bulk")
)

# 1. Estructura del diccionario -----------------------------

filas <- list()

agregar <- function(
  grupo,
  variable,
  unidad,
  tipo,
  definicion,
  codificacion,
  faltantes,
  origen,
  estado = "Utilizada"
) {

  filas[[length(filas) + 1L]] <<- data.frame(
    grupo = grupo,
    variable = variable,
    unidad_analisis = unidad,
    tipo_dato = tipo,
    definicion = definicion,
    codificacion_unidades = codificacion,
    tratamiento_faltantes = faltantes,
    origen = origen,
    estado = estado
  )
}

# 2. GSE176078: identificacion y anotaciones ----------------

agregar(
  "scRNA_identificacion", "NAME", "Celula", "Texto",
  "Identificador celular del atlas original.",
  "Identificador unico, alineado con columnas de la matriz.",
  "No permitido; detener si falta o se duplica.",
  "GSE176078; A01"
)

agregar(
  "scRNA_identificacion", "Patient", "Donante", "Texto",
  "Identificador del donante biologico.",
  "Codigo CID del atlas.",
  "No permitido para particion y referencia.",
  "GSE176078; A01; B02"
)

agregar(
  "scRNA_identificacion", "celltype_major", "Celula", "Categorica nominal",
  "Categoria celular principal publicada en el atlas.",
  paste(
    "B-cells; CAFs; Cancer Epithelial; Endothelial;",
    "Myeloid; Normal Epithelial; Plasmablasts; PVL; T-cells."
  ),
  "No permitido en la referencia y mezclas utilizadas.",
  "GSE176078; A01; B03"
)

agregar(
  "scRNA_identificacion", "subtype", "Donante", "Categorica nominal",
  "Subtipo de cancer mamario registrado en el atlas.",
  "ER+; HER2+; TNBC. No equivale automaticamente a PAM50.",
  "No permitido para estratificar B02.",
  "GSE176078; B02"
)

# 3. QC single-cell ----------------------------------------

agregar(
  "scRNA_QC", "nCount_RNA_original", "Celula", "Numerica",
  "Numero de conteos informado en los metadatos originales.",
  "Conteos UMI.",
  "No permitido en los metadatos requeridos.",
  "GSE176078; A01"
)

agregar(
  "scRNA_QC", "nFeature_RNA_original", "Celula", "Numerica",
  "Numero de genes detectados informado por el atlas.",
  "Genes.",
  "No permitido en los metadatos requeridos.",
  "GSE176078; A01"
)

agregar(
  "scRNA_QC", "nCount_RNA", "Celula", "Numerica",
  "Suma de conteos de la celula en el objeto Seurat.",
  "UMI; valor no negativo.",
  "No permitido.",
  "A01; A02"
)

agregar(
  "scRNA_QC", "nFeature_RNA", "Celula", "Numerica",
  "Numero de genes con conteo positivo en una celula.",
  "Genes detectados.",
  "No permitido.",
  "A01; A02"
)

agregar(
  "scRNA_QC", "Percent_mito", "Celula", "Numerica continua",
  "Porcentaje mitocondrial publicado en los metadatos.",
  "Porcentaje.",
  "No permitido en la auditoria inicial.",
  "GSE176078; A01; A02"
)

agregar(
  "scRNA_QC", "percent.mt", "Celula", "Numerica continua",
  "Porcentaje mitocondrial recalculado desde conteos crudos.",
  "100 * UMI de genes con prefijo MT- / UMI totales.",
  "No permitido; biblioteca positiva requerida.",
  "A02"
)

agregar(
  "scRNA_QC", "library_size_UMI", "Celula", "Numerica",
  "Suma de conteos crudos por celula en matriz preparada.",
  "UMI.",
  "No permitido.",
  "B03; C01"
)

# 4. Particion y referencia --------------------------------

agregar(
  "Particion", "conjunto", "Donante", "Categorica nominal",
  "Asignacion exclusiva de un donante a entrenamiento o prueba.",
  "train; test.",
  "No permitido; un conjunto por donante.",
  "B02"
)

agregar(
  "Particion", "n_cells", "Donante o perfil", "Entero",
  "Numero de celulas de la unidad resumida.",
  "Celulas; cero o positivo segun tabla.",
  "No imputar; ausencia de perfil no equivale a NA.",
  "B02; B04"
)

agregar(
  "Particion", "elegible_4_tipos_ge50", "Donante", "Logico",
  "Cumple cobertura minima de cuatro tipos prioritarios.",
  paste(
    "TRUE/FALSE; al menos 50 celulas en T-cells,",
    "Myeloid, CAFs y Cancer Epithelial."
  ),
  "No permitido.",
  "B02"
)

agregar(
  "Referencia", "profile_id", "Donante-tipo celular", "Texto",
  "Identificador de un perfil celular agregado.",
  "Patient__celltype_major.",
  "No permitido; unico.",
  "B04"
)

agregar(
  "Referencia", "total_UMI", "Perfil donante-tipo", "Numerica",
  "Suma de conteos crudos de todas las celulas del perfil.",
  "UMI.",
  "Perfil ausente no imputado artificialmente.",
  "B04"
)

agregar(
  "Referencia", "mean_UMI_per_cell", "Perfil donante-tipo",
  "Numerica continua",
  "Promedio de conteos crudos por celula.",
  "total_UMI / n_cells.",
  "Solo calculado para perfiles observados.",
  "B04"
)

agregar(
  "Referencia", "median_UMI_per_cell", "Perfil donante-tipo",
  "Numerica continua",
  "Mediana de tamanos de biblioteca de sus celulas.",
  "UMI por celula.",
  "Solo calculado para perfiles observados.",
  "B04"
)

agregar(
  "Referencia", "n_genes_detected", "Perfil donante-tipo", "Entero",
  "Numero de genes con conteo positivo en perfil agregado.",
  "Genes.",
  "No permitido en perfiles observados.",
  "B04"
)

for (umbral in c(25, 50, 100)) {

  agregar(
    "Referencia",
    paste0("ge", umbral),
    "Perfil donante-tipo",
    "Logico",
    paste("Perfil con al menos", umbral, "celulas."),
    "TRUE/FALSE.",
    "No permitido.",
    "B04"
  )
}

# 5. Marcadores NNLS ---------------------------------------

agregar(
  "Marcadores", "gene", "Gen", "Texto",
  "Identificador genico de la firma candidata o congelada.",
  "Simbolo/nombre del gen en GSE176078.",
  "No permitido; armonizacion futura en E.",
  "B05b; B06b"
)

agregar(
  "Marcadores", "celltype_major", "Marcador-tipo",
  "Categorica nominal",
  "Tipo celular para el cual se selecciono el marcador.",
  "Nueve categorias originales.",
  "No permitido.",
  "B05b; B06b"
)

agregar(
  "Marcadores", "mean_relative", "Gen-tipo",
  "Numerica continua",
  "Expresion relativa media de perfiles elegibles del tipo.",
  "Fraccion de biblioteca; promedio entre perfiles de donantes.",
  "Requiere perfiles elegibles.",
  "B05b"
)

agregar(
  "Marcadores", "max_other", "Gen-tipo",
  "Numerica continua",
  "Mayor expresion relativa media entre los otros tipos.",
  "Fraccion de biblioteca.",
  "Requiere perfiles elegibles.",
  "B05b"
)

agregar(
  "Marcadores", "diferencia", "Gen-tipo",
  "Numerica continua",
  "Diferencia de expresion relativa frente al mayor competidor.",
  "mean_relative - max_other.",
  "Requiere estadisticas comparables.",
  "B05b"
)

agregar(
  "Marcadores", "SecondFC", "Gen-tipo",
  "Numerica continua",
  "Contraste relativo de expresion frente al tipo competidor.",
  "Razon de expresion; umbral S4 >= 2.",
  "Segun tratamiento numerico de B05b.",
  "B05b"
)

agregar(
  "Marcadores", "deteccion", "Gen-tipo",
  "Numerica continua",
  "Fraccion de perfiles elegibles con expresion positiva.",
  "Proporcion entre 0 y 1.",
  "Requiere perfiles elegibles.",
  "B05b"
)

agregar(
  "Marcadores", "n_donantes", "Gen-tipo",
  "Entero",
  "Numero de donantes elegibles utilizados para el tipo.",
  "Donantes.",
  "No permitido en firma definitiva.",
  "B05b"
)

agregar(
  "Marcadores", "mitocondrial", "Gen", "Logico",
  "Marca de gen mitocondrial mediante prefijo definido.",
  "TRUE/FALSE; regla MT-.",
  "No permitido.",
  "B05b"
)

agregar(
  "Marcadores", "ribosomal", "Gen", "Logico",
  "Marca de gen ribosomal mediante prefijos definidos.",
  "TRUE/FALSE; reglas RP del script.",
  "No permitido.",
  "B05b"
)

agregar(
  "Marcadores", "rank", "Gen-tipo", "Entero",
  "Orden del marcador dentro del tipo y configuracion.",
  "1 a 50 para la firma definitiva.",
  "No permitido.",
  "B05b; B06b"
)

agregar(
  "Marcadores", "config_id", "Configuracion", "Texto",
  "Identificador de la firma de referencia.",
  "U50_S4_N50 para NNLS definitivo.",
  "No permitido.",
  "B05b; B06b"
)

# 6. Pseudobulk TEST y predicciones -------------------------

agregar(
  "Pseudobulk", "Patient", "Donante", "Texto",
  "Donante TEST de procedencia de la mezcla.",
  "Ocho identificadores reservados en B02.",
  "No permitido.",
  "C01; C02; C06"
)

agregar(
  "Pseudobulk", "subtype", "Donante", "Categorica nominal",
  "Subtipo del donante de procedencia.",
  "ER+; HER2+; TNBC.",
  "No permitido.",
  "C06"
)

agregar(
  "Pseudobulk", "mix_id", "Mezcla", "Texto",
  "Identificador unico de mezcla pseudobulk.",
  "Combina donante, escenario y repeticion cuando corresponde.",
  "No permitido.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "scenario", "Mezcla", "Categorica nominal",
  "Estrategia de muestreo utilizada para construir la mezcla.",
  "natural; uniform; balanced; variable.",
  "No permitido.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "celltype_major", "Mezcla-tipo celular",
  "Categorica nominal",
  "Tipo celular cuya proporcion conocida y estimada se registra.",
  "Nueve categorias principales.",
  "Se incluyen los nueve tipos, incluso con proporcion cero.",
  "C06"
)

agregar(
  "Pseudobulk", "n_cells_total", "Mezcla", "Entero",
  "Numero total de celulas incorporadas en la mezcla.",
  "500 en simuladas; todas las disponibles en naturales.",
  "No permitido; estrictamente positivo.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "n_cells_type", "Mezcla-tipo celular", "Entero",
  "Numero de celulas del tipo presente en la mezcla.",
  "Desde cero hasta n_cells_total.",
  "Cero es ausencia por construccion, no dato faltante.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "total_UMI", "Mezcla", "Numerica",
  "Suma de conteos crudos de las celulas seleccionadas.",
  "UMI totales.",
  "No permitido.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "truth", "Mezcla-tipo celular",
  "Numerica continua",
  "Proporcion celular conocida por construccion.",
  "n_cells_type / n_cells_total; rango [0,1].",
  "No permitido; cero es una proporcion valida.",
  "C02; C06"
)

agregar(
  "Pseudobulk", "config_id", "Metodo", "Categorica nominal",
  "Metodo o configuracion aplicada a la mezcla.",
  "BASE; U50_S4_N50; MuSiC.",
  "No permitido.",
  "C03; C04; C05; C06"
)

agregar(
  "Pseudobulk", "prediction", "Metodo-mezcla-tipo",
  "Numerica continua",
  "Proporcion celular estimada por el metodo.",
  "Rango [0,1]; suma unitaria por metodo y mezcla.",
  "No permitido en el conjunto consolidado.",
  "C03; C04; C05; C06"
)

agregar(
  "Pseudobulk", "evaluation", "Mezcla", "Categorica nominal",
  "Agrupacion para separar mezclas naturales y simuladas.",
  "natural; simulated.",
  "No permitido.",
  "C06"
)

# 7. Identificacion de TCGA-BRCA ---------------------------

agregar(
  "TCGA_cohorte", "Case ID", "Paciente", "Texto",
  "Identificador publico del paciente en Sample Sheet.",
  "Codigo TCGA, unico en la cohorte seleccionada.",
  "No permitido.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "Sample ID", "Muestra", "Texto",
  "Identificador publico de muestra tumoral.",
  "Codigo TCGA de muestra.",
  "No permitido.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "File ID", "Archivo", "Texto",
  "Identificador UUID del archivo STAR Counts.",
  "UUID GDC.",
  "No permitido.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "File Name", "Archivo", "Texto",
  "Nombre original del archivo de expresion.",
  "Archivo augmented_star_gene_counts.tsv.",
  "No permitido.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "Data Category", "Archivo", "Categorica nominal",
  "Categoria de datos seleccionada en GDC.",
  "Transcriptome Profiling.",
  "No permitido.",
  "GDC; E01"
)

agregar(
  "TCGA_cohorte", "Data Type", "Archivo", "Categorica nominal",
  "Tipo de archivo de expresion seleccionado.",
  "Gene Expression Quantification.",
  "No permitido.",
  "GDC; E01"
)

agregar(
  "TCGA_cohorte", "Project ID", "Archivo", "Texto",
  "Proyecto de procedencia de la muestra.",
  "TCGA-BRCA.",
  "No permitido; otros proyectos no son elegibles.",
  "GDC; E01"
)

agregar(
  "TCGA_cohorte", "Tissue Type", "Muestra", "Categorica nominal",
  "Tipo de tejido informado por GDC.",
  "Tumor en la cohorte seleccionada.",
  "No permitido para los criterios de seleccion.",
  "GDC; E01"
)

agregar(
  "TCGA_cohorte", "Tumor Descriptor", "Muestra",
  "Categorica nominal",
  "Descriptor del tumor.",
  "Primary en la cohorte seleccionada.",
  "No permitido para los criterios de seleccion.",
  "GDC; E01"
)

agregar(
  "TCGA_cohorte", "Specimen Type", "Muestra",
  "Categorica nominal",
  "Tipo de especimen registrado por GDC.",
  "Categoria original, incluida Unknown.",
  "Unknown no se interpreta como categoria biologica conocida.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "Preservation Method", "Muestra",
  "Categorica nominal",
  "Metodo de preservacion registrado por GDC.",
  "OCT; Unknown; FFPE en la seleccion inicial.",
  "Unknown se conserva como preservacion no informada.",
  "GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "prioridad_preservacion", "Archivo",
  "Entero ordinal",
  "Prioridad de seleccion de archivo por paciente.",
  "OCT=1; Unknown=2; FFPE=3; otras=99.",
  "Categorias no reconocidas reciben prioridad 99.",
  "E01"
)

agregar(
  "TCGA_cohorte", "md5", "Archivo", "Texto",
  "Huella de integridad esperada del archivo.",
  "MD5 hexadecimal.",
  "No permitido.",
  "Manifest GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "size_bytes", "Archivo", "Numerica",
  "Tamano esperado del archivo.",
  "Bytes.",
  "No permitido.",
  "Manifest GDC; E01; E06"
)

agregar(
  "TCGA_cohorte", "state", "Archivo", "Categorica nominal",
  "Estado de publicacion del archivo GDC.",
  "Valor original; released en los archivos seleccionados.",
  "No permitido.",
  "Manifest GDC; E01; E06"
)

# 8. Variables clinicas TCGA -------------------------------

agregar(
  "TCGA_clinica", "case_id", "Paciente", "Texto",
  "Identificador de paciente en tabla clinica consolidada.",
  "Procede de cases.case_id; identificador GDC.",
  "No permitido; una fila por paciente.",
  "clinical.tsv; E02"
)

agregar(
  "TCGA_clinica", "paciente_tcga", "Paciente", "Texto",
  "Identificador publico de paciente TCGA en tabla clinica.",
  "Procede de cases.submitter_id.",
  "No imputar.",
  "clinical.tsv; E02"
)

agregar(
  "TCGA_clinica", "diagnoses.diagnosis_is_primary_disease",
  "Diagnostico", "Logico/categorico",
  "Indica si el diagnostico corresponde a enfermedad primaria.",
  "Se selecciona valor true para extraer estadio.",
  "Diagnosticos no identificados como primarios no se utilizan.",
  "clinical.tsv; E02"
)

agregar(
  "TCGA_clinica", "estadio_ajcc", "Paciente",
  "Categorica ordinal",
  "Estadio patologico AJCC de diagnostico primario concordante.",
  "Estadios originales Stage I, IA, II, etc.",
  "NA ante ausencia, Stage X o conflicto entre estadios.",
  "diagnoses.ajcc_pathologic_stage; E02"
)

agregar(
  "TCGA_clinica", "estado_estadio", "Paciente",
  "Categorica nominal",
  "Motivo de disponibilidad o no disponibilidad del estadio.",
  paste(
    "Disponible; Sin dato; Stage X;",
    "Sin diagnostico primario;",
    "Conflicto entre estadios primarios."
  ),
  "Motivos conservados explicitamente.",
  "E02"
)

agregar(
  "TCGA_clinica", "estadio_agrupado", "Paciente",
  "Categorica ordinal",
  "Agrupacion de estadios patologicos para resumen.",
  "0; I; II; III; IV; Sin estadio utilizable; Otro estadio: revisar.",
  "No convertir Stage X a estadio IV; no imputar.",
  "E02"
)

agregar(
  "TCGA_clinica", "edad_anos", "Paciente",
  "Numerica continua",
  "Edad al indice registrada en GDC.",
  "Anos; demographic.age_at_index.",
  "NA para valores no informados o no numericos.",
  "clinical.tsv; E02"
)

agregar(
  "TCGA_clinica", "genero", "Paciente",
  "Categorica nominal",
  "Genero informado en los metadatos demograficos.",
  "Valor original demographic.gender.",
  "Variable condicional; no imputada.",
  "clinical.tsv; E02",
  "Disponible si existe columna"
)

# 9. Expresion STAR Counts ---------------------------------

agregar(
  "TCGA_expresion", "gene_id", "Gen", "Texto",
  "Identificador Ensembl del gen con version.",
  "ENSG con sufijo de version; GENCODE v36.",
  "No permitido; filas tecnicas tratadas por separado.",
  "STAR Counts; E05; E10"
)

agregar(
  "TCGA_expresion", "gene_name", "Gen", "Texto",
  "Nombre o simbolo del gen informado por GDC.",
  "Simbolo original; puede no ser unico.",
  "No permitido en E10; duplicados requieren armonizacion.",
  "STAR Counts; E05; E10"
)

agregar(
  "TCGA_expresion", "gene_type", "Gen", "Categorica nominal",
  "Biotipo genico anotado.",
  "protein_coding, lncRNA, misc_RNA y otros.",
  "No permitido en E10.",
  "STAR Counts; E05; E10"
)

agregar(
  "TCGA_expresion", "unstranded", "Gen-muestra",
  "Entero",
  "Conteos crudos de expresion no dependientes de hebra.",
  "Conteos no negativos.",
  "NA, valores negativos y no enteros no aceptados.",
  "STAR Counts; E05; E10"
)

agregar(
  "TCGA_expresion", "tpm_unstranded", "Gen-muestra",
  "Numerica continua",
  "Expresion normalizada por longitud y biblioteca.",
  "Transcripts per million (TPM).",
  "Validacion y tratamiento pendientes para E.",
  "STAR Counts",
  "Disponible; no utilizada"
)

for (variable in c(
  "stranded_first",
  "stranded_second",
  "fpkm_unstranded",
  "fpkm_uq_unstranded"
)) {

  agregar(
    "TCGA_expresion",
    variable,
    "Gen-muestra",
    "Numerica",
    "Cuantificacion alternativa incluida en STAR Counts.",
    if (grepl("^stranded", variable)) "Conteos."
      else "Expresion normalizada FPKM.",
    "No evaluada para deconvolucion.",
    "STAR Counts; cabecera validada en E10",
    "Disponible; no utilizada"
  )
}

# 10. QC bulk y alertas ------------------------------------

agregar(
  "TCGA_QC", "file_id", "Archivo", "Texto",
  "Identificador de archivo en tablas locales de QC.",
  "UUID equivalente al File ID del manifiesto.",
  "No permitido.",
  "E10; E11"
)

agregar(
  "TCGA_QC", "total_conteos_genicos", "Muestra", "Numerica",
  "Suma de conteos unstranded de las filas genicas.",
  "Conteos crudos; excluye cuatro filas tecnicas STAR.",
  "Biblioteca nula no aceptada para auditoria E11.",
  "E10"
)

agregar(
  "TCGA_QC", "genes_con_conteos_positivos", "Muestra",
  "Entero",
  "Numero de genes con conteos mayores que cero.",
  "Genes.",
  "No permitido.",
  "E10"
)

agregar(
  "TCGA_QC", "genes_con_10_o_mas_conteos", "Muestra",
  "Entero",
  "Numero de genes con al menos diez conteos.",
  "Genes; conteo >= 10.",
  "No permitido.",
  "E10"
)

agregar(
  "TCGA_QC", "porcentaje_conteos_protein_coding",
  "Muestra", "Numerica continua",
  "Fraccion porcentual de conteos en genes protein_coding.",
  "100 * conteos protein_coding / conteos genicos totales.",
  "NA si biblioteca nula; no observado en cohorte final.",
  "E10"
)

tecnicos <- c(
  N_unmapped = "Lecturas no alineadas.",
  N_multimapping = "Lecturas con multiples alineamientos.",
  N_noFeature = "Lecturas sin asignacion a una caracteristica.",
  N_ambiguous = "Lecturas con asignacion ambigua."
)

for (nm in names(tecnicos)) {

  agregar(
    "TCGA_QC", nm, "Muestra", "Numerica",
    tecnicos[[nm]],
    "Conteos de fila tecnica STAR.",
    "No incluido en matriz de expresion genica.",
    "STAR Counts; E10"
  )
}

metricas_qc <- c(
  "total_conteos_genicos",
  "genes_con_conteos_positivos",
  "genes_con_10_o_mas_conteos",
  "porcentaje_conteos_protein_coding"
)

for (nm in metricas_qc) {

  agregar(
    "TCGA_alertas",
    paste0("flag_", nm),
    "Muestra",
    "Logico",
    paste("Alerta exploratoria de", nm),
    if (nm == "total_conteos_genicos") {
      "Fuera de Q1-3*IQR o Q3+3*IQR en log10(x+1)."
    } else {
      "Fuera de Q1-3*IQR o Q3+3*IQR en escala original."
    },
    "No permitido en auditoria; no equivale a exclusion.",
    "E11"
  )
}

agregar(
  "TCGA_alertas", "n_indicadores_atipicos", "Muestra",
  "Entero",
  "Numero de indicadores QC con alerta exploratoria.",
  "0 a 4.",
  "No permitido.",
  "E11"
)

agregar(
  "TCGA_alertas", "atipica_exploratoria", "Muestra",
  "Logico",
  "Muestra con al menos una alerta exploratoria.",
  "TRUE si n_indicadores_atipicos > 0.",
  "No permitido; no implica mala calidad confirmada.",
  "E11"
)

# 11. Variables previstas, no incorporadas ------------------

agregar(
  "TCGA_plan_futuro", "Subtipo molecular TCGA",
  "Paciente", "Categorica nominal",
  "Clasificacion molecular intrinseca, si existe fuente adecuada.",
  "PAM50 u otra clasificacion documentada.",
  "Pendiente auditar disponibilidad, codificacion y faltantes.",
  "Fuente clinica/molecular por confirmar",
  "Prevista; nombre de columna no confirmado"
)

agregar(
  "TCGA_plan_futuro", "ER/PR/HER2",
  "Paciente", "Categorica nominal",
  "Estado de receptores tumorales si existe informacion utilizable.",
  "Codificacion original por verificar.",
  "Pendiente auditar disponibilidad y valores faltantes.",
  "Fuente clinica por confirmar",
  "Prevista; nombres de columnas no confirmados"
)

# 12. Construir y validar diccionario -----------------------

dic <- do.call(rbind, filas)

rownames(dic) <- NULL

stopifnot(
  nrow(dic) > 0,
  !anyNA(dic),
  !anyDuplicated(dic[, c("grupo", "variable")]),
  all(nzchar(dic$definicion)),
  all(nzchar(dic$origen)),
  all(nzchar(dic$tratamiento_faltantes))
)

# 13. Verificar esquemas publicados -------------------------

archivos <- list(
  particion = list(
    path = paste0(
      "docs/B_Referencia_Celular/02_particion/",
      "01_asignacion_26_donantes.csv"
    ),
    grupos = c("Particion", "scRNA_identificacion")
  ),
  marcadores = list(
    path = paste0(
      "docs/B_Referencia_Celular/06_referencias_definitivas/",
      "03_marcadores_NNLS.csv"
    ),
    grupos = "Marcadores"
  ),
  pseudobulk = list(
    path = paste0(
      "docs/C_Pseudobulk_Deconvolucion/",
      "06_predicciones_consolidadas/",
      "01_predicciones_TEST_consolidadas.csv"
    ),
    grupos = "Pseudobulk"
  ),
  cohorte_TCGA = list(
    path = paste0(
      "docs/E_Analisis_Bulk/06_cohorte_completa/",
      "cohorte_1093_seleccionada.csv"
    ),
    grupos = "TCGA_cohorte"
  )
)

auditoria <- lapply(
  names(archivos),
  function(nm) {

    z <- archivos[[nm]]

    stopifnot(file.exists(z$path))

    x <- read.csv(
      z$path,
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM",
      nrows = 1
    )

    documentadas <- dic$variable[
      dic$grupo %in% z$grupos
    ]

    data.frame(
      tabla = nm,
      variable = names(x),
      documentada = names(x) %in% documentadas,
      archivo = z$path
    )
  }
)

auditoria <- do.call(rbind, auditoria)

stopifnot(
  all(auditoria$documentada)
)

# 14. Guardar CSV ------------------------------------------

write.csv(
  dic,
  "docs/DICCIONARIO_VARIABLES.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# 15. Generar Markdown -------------------------------------

escape_md <- function(x) {
  gsub("|", "/", x, fixed = TRUE)
}

md <- c(
  "# Diccionario de variables",
  "",
  "Proyecto RNA-seq bulk - Bioinformatica II.",
  "Corte: 4 de diciembre de 2026.",
  "",
  "Diccionario de las variables principales utilizadas",
  "en los objetivos A, B, C y E.",
  "",
  "La informacion se obtiene de los nombres de columnas",
  "y las definiciones implementadas en los scripts.",
  "",
  "Los campos previstos no se consideran disponibles",
  "hasta comprobar su fuente, cobertura y codificacion.",
  "",
  "## Convenciones",
  "",
  "- UMI y conteos bulk no son unidades intercambiables.",
  "- Las proporciones se expresan entre cero y uno.",
  "- Los porcentajes se expresan entre cero y cien.",
  "- Cero biologico u observado no equivale a NA.",
  "- Las alertas de QC no son exclusiones automaticas.",
  "- El donante y el paciente son las unidades independientes.",
  "- Las mezclas de un mismo donante son dependientes.",
  "- Los identificadores GDC de archivo, muestra y paciente",
  "  representan entidades diferentes.",
  "",
  "[Diccionario estructurado CSV](DICCIONARIO_VARIABLES.csv)",
  ""
)

for (grupo in unique(dic$grupo)) {

  z <- dic[
    dic$grupo == grupo,
    ,
    drop = FALSE
  ]

  md <- c(
    md,
    paste0("## ", grupo),
    "",
    paste(
      "| Variable | Unidad | Tipo | Definicion |",
      "Codificacion | Faltantes | Origen | Estado |"
    ),
    "|---|---|---|---|---|---|---|---|"
  )

  for (i in seq_len(nrow(z))) {

    campos <- c(
      paste0("`", z$variable[i], "`"),
      z$unidad_analisis[i],
      z$tipo_dato[i],
      z$definicion[i],
      z$codificacion_unidades[i],
      z$tratamiento_faltantes[i],
      z$origen[i],
      z$estado[i]
    )

    md <- c(
      md,
      paste0(
        "| ",
        paste(escape_md(campos), collapse = " | "),
        " |"
      )
    )
  }

  md <- c(md, "")
}

md <- c(
  md,
  "## Alcance y limitaciones",
  "",
  "Los esquemas publicos se verifican automaticamente",
  "contra las tablas de particion, marcadores, pseudobulk",
  "y cohorte TCGA-BRCA.",
  "",
  "Los campos clinicos y las metricas locales se documentan",
  "a partir de los scripts que los generan.",
  "No se afirma haber auditado aqui todos sus valores locales.",
  "",
  "La cobertura molecular y clinica de los 1093 pacientes",
  "se revisara antes de realizar asociaciones en E.",
  "",
  "No se publican nuevos datos clinicos individuales.",
  "",
  "## Reproduccion",
  "",
  "Desde la raiz del proyecto:",
  "",
  "```r",
  "source('scripts/00_Reproducibilidad/01_diccionario_variables.R')",
  "```"
)

writeLines(
  enc2utf8(md),
  "docs/DICCIONARIO_VARIABLES.md",
  useBytes = TRUE
)

# 16. Auditoria y evidencia --------------------------------

salida <- "docs/00_Reproducibilidad/01_diccionario"

dir.create(
  salida,
  recursive = TRUE,
  showWarnings = FALSE
)

write.csv(
  auditoria,
  file.path(salida, "01_validacion_esquemas.csv"),
  row.names = FALSE
)

resumen <- as.data.frame(
  table(dic$grupo),
  stringsAsFactors = FALSE
)

names(resumen) <- c("grupo", "n_variables")

write.csv(
  resumen,
  file.path(salida, "02_resumen_diccionario.csv"),
  row.names = FALSE
)

fuentes <- unique(vapply(
  archivos,
  function(x) x$path,
  character(1)
))

write.csv(
  data.frame(
    archivo = fuentes,
    md5 = unname(tools::md5sum(fuentes))
  ),
  file.path(salida, "03_integridad_fuentes.csv"),
  row.names = FALSE
)

writeLines(
  trimws(
    capture.output(sessionInfo()),
    which = "right"
  ),
  file.path(salida, "04_sessionInfo.txt")
)

cat("\n=== RESUMEN R01 ===\n")

print(resumen, row.names = FALSE)

cat("\nRegistros documentados:", nrow(dic), "\n")
cat("Grupos:", length(unique(dic$grupo)), "\n")
cat("Tablas publicas auditadas:", length(archivos), "\n")
cat("Columnas verificadas:", nrow(auditoria), "\n")
cat("Columnas sin documentar:", sum(!auditoria$documentada), "\n")

writeLines(
  "OK",
  file.path(salida, "R01_OK.txt")
)

cat("\n[R01] COMPLETADO\n")
