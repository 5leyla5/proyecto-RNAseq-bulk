# Reproducción del pipeline RNA-seq bulk

**Proyecto:** Bioinformática II, Magíster en Informática Médica.  
**Fecha de actualización:** 4 de diciembre de 2026.  
**Etapa:** Entrega Parcial 2.

## 1. Alcance

Este documento describe los entornos utilizados,
las ejecuciones realizadas y las condiciones
necesarias para reproducir los análisis.

Se distingue entre:

- Código publicado.
- Ejecución realizada con resultados disponibles.
- Registro de dependencias.
- Restauración integral desde un entorno limpio.

Estas condiciones no son equivalentes.

## 2. Entornos computacionales

| Componente | Windows | Kutral |
|---|---|---|
| Sistema | Windows 11 x64 | AlmaLinux 9.5 |
| R | 4.5.3 | 4.5.1 |
| Seurat | 5.6.0 | 6.0.0 |
| SeuratObject | 5.4.0 | 5.4.0 |
| Matrix | 1.7-4 | 1.7-3 |
| BPCells | 0.3.1 | 0.3.1 |
| Ejecución | Rscript / Positron | Rscript / Slurm |

Las versiones completas están registradas en los
archivos sessionInfo de cada etapa.

El archivo [renv.lock](../renv.lock) corresponde
al entorno Windows utilizado para A08, B y C.

## 3. Estado de ejecución

| Etapa | Entorno | Estado |
|---|---|---|
| A01-A04 | Kutral | Ejecutada |
| A05-A07 | Kutral | Ejecuciones históricas |
| Reconstrucción A05-A06 | Windows | Ejecutada |
| A08 | Windows | Configuración final |
| B01-B06b | Windows | Ejecutada |
| C01-C06b | Windows | Ejecutada |
| E01-E08 | Windows | Preparación y transferencia |
| E09-E12 | Kutral | Ejecutada |
| Informe Entrega 2 | Windows | Generado |
| D | Pendiente | No ejecutada |
| Aplicación bulk de E | Pendiente | No ejecutada |

La contingencia Windows permitió continuar el
análisis durante la indisponibilidad de Kutral.

No se afirma que el pipeline completo haya sido
ejecutado en ambos sistemas.

## 4. Insumos originales

### GSE176078

Archivos requeridos:

- data/raw/GSE176078/Allcells_raw_count_out.zip
- data/raw/GSE176078/Whole_miniatlas_meta.csv

Origen: GEO GSE176078 y Broad SCP1039.

Los tamaños y MD5 están registrados en:

- [Registro de datos](01_registro_datos.csv).

### TCGA-BRCA

Se utilizan los manifiestos y exportaciones GDC
correspondientes al corte del 16 de noviembre de 2026.

La cohorte seleccionada contiene 1093 pacientes.

Manifiesto:

- [Manifest TCGA-BRCA](E_Analisis_Bulk/06_cohorte_completa/manifest_1093_TCGA_BRCA.txt).

La descarga fue realizada en Windows.

Los 1093 archivos fueron posteriormente transferidos
a Kutral y verificados nuevamente mediante E09.

No deben sustituirse los archivos originales
por una nueva selección sin registrar el cambio.

## 5. Entorno Windows

### Dependencias

R02 registró 196 paquetes en renv.lock.

- R 4.5.3.
- Bioconductor 3.22.
- MuSiC 1.0.0.
- nnls 1.6.
- SingleCellExperiment 1.32.0.
- SummarizedExperiment 1.40.0.

MuSiC procede del repositorio xuranw/MuSiC,
commit:

f21fe67f5670d5e9fca0ad7550abaae3423eb59c

Las fuentes incluyen CRAN, R-Universe y GitHub.

Se incorporaron 40 dependencias conservando
las versiones de los 156 paquetes anteriores.

Evidencia:

- [Auditoría R02](00_Reproducibilidad/02_entorno/).

Los análisis originales se ejecutaron mediante
la biblioteca personal de R.

La biblioteca aislada del proyecto aún requiere
una prueba de restauración desde un clon limpio.

No ejecutar una actualización indiscriminada
de los paquetes del entorno original.

## 6. Ejecución en Kutral

### Configuración observada

- Partición Slurm: ngen-ko.
- Sistema operativo: AlmaLinux 9.5.
- Ejecutable R: /mnt/beegfs/apps/r-4.5.1/bin/Rscript.
- Biblioteca personal: $HOME/R/x86_64-pc-linux-gnu-library/4.5.

Los scripts Slurm establecen el directorio de
trabajo desde SLURM_SUBMIT_DIR.

Los análisis deben ejecutarse en nodos de cómputo,
no directamente en el nodo de acceso.

### Preparación

Desde la raíz del repositorio:

    bash scripts/00_preparar_logs_slurm.sh

### Objetivo A: ejecuciones iniciales

    sbatch scripts/A_Analisis_SingleCell/01_crear_objeto_seurat.sbatch
    sbatch scripts/A_Analisis_SingleCell/02_qc_inicial.sbatch
    sbatch scripts/A_Analisis_SingleCell/03_comparar_qc_grupos.sbatch
    sbatch scripts/A_Analisis_SingleCell/04_documentar_decision_qc.sbatch

Los trabajos deben enviarse secuencialmente,
verificando que el anterior haya finalizado.

Evidencia histórica:

- [Reproducción Entrega 1](Entrega_1/REPRODUCCION_KUTRAL.md).
- [Resultados objetivo A](A_Analisis_SingleCell/).

## 7. TCGA-BRCA: procesamiento completo en Kutral

E09-E12 se ejecutaron el 1 de diciembre de 2026.

### Recursos solicitados en los scripts Slurm

| Etapa | CPU | RAM | Tiempo máximo |
|---|---:|---:|---:|
| E09 Integridad | 1 | 4 GB | 02:00:00 |
| E10 Matriz y QC | 1 | 8 GB | 04:00:00 |
| E11 Alertas | 1 | 6 GB | 00:40:00 |
| E12 Preservación | 1 | 2 GB | 00:30:00 |

Estos son recursos solicitados, no mediciones
del consumo efectivo de memoria o duración.

### Preparar directorios de registros

    mkdir -p logs/E_Analisis_Bulk/09_integridad_hpc
    mkdir -p logs/E_Analisis_Bulk/10_qc_completo
    mkdir -p logs/E_Analisis_Bulk/11_auditoria_atipicos
    mkdir -p logs/E_Analisis_Bulk/12_auditoria_preservacion

### Orden de ejecución

    sbatch scripts/E_Analisis_Bulk/09_verificar_integridad_1093_HPC.sbatch

    sbatch scripts/E_Analisis_Bulk/10_qc_expresion_1093_HPC.sbatch

    sbatch scripts/E_Analisis_Bulk/11_auditar_atipicos_TCGA_BRCA_HPC.sbatch

    sbatch scripts/E_Analisis_Bulk/12_auditar_flags_preservacion_HPC.sbatch

No enviar simultáneamente etapas dependientes.

Verificar cada trabajo mediante:

    sacct -j JOB_ID --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS

Sustituir JOB_ID por el identificador real.

### Resultados disponibles

- 1093 archivos presentes.
- 1093 archivos con tamaño correcto.
- 1093 archivos con MD5 correcto.
- 4.637.682.942 bytes verificados.
- 60.660 genes por muestra.
- 55 muestras con alertas exploratorias.
- 1038 muestras sin alertas.
- 0 exclusiones adicionales por QC.

Evidencias:

- [Integridad E09](E_Analisis_Bulk/09_integridad_hpc/).
- [QC E10](E_Analisis_Bulk/10_qc_completo/).
- [Alertas E11](E_Analisis_Bulk/11_auditoria_atipicos/).
- [Preservación E12](E_Analisis_Bulk/12_auditoria_preservacion/).
- [Decisiones de conservación](00_Reproducibilidad/04_decisiones_QC/DECISION_FINAL_QC_TCGA_BRCA.md).

## 8. Reconstrucción de objetos BPCells

Los objetos RDS asociados a BPCells pueden
depender de almacenes externos de matrices.

Los archivos RDS no deben considerarse
objetos completamente autónomos.

Para trasladar los análisis a otro entorno:

1. Obtener y validar los insumos originales.
2. Reconstruir el almacén BPCells desde conteos crudos.
3. Generar nuevamente los objetos correspondientes.
4. Verificar dimensiones y nombres de genes y células.
5. Validar los conteos y metadatos.
6. Continuar únicamente después de superar controles.

No utilizar rutas absolutas Windows dentro de Kutral.

La equivalencia completa de los objetos entre
ambos sistemas no ha sido demostrada.

Las configuraciones históricas deben mantenerse
separadas de la configuración final de A08.

## 9. Referencia y pseudobulk

La referencia predictiva se construye exclusivamente
con 18 donantes TRAIN.

Los ocho donantes TEST permanecen reservados
durante la selección de marcadores y configuraciones.

B06 establece la referencia congelada.

C genera mezclas TEST y aplica:

- Comparador basal.
- NNLS U50_S4_N50.
- MuSiC.

La evaluación cuantitativa independiente corresponde
al objetivo D.

Los resultados de B y C están documentados en:

- [Objetivo B](B_Referencia_Celular/).
- [Objetivo C](C_Pseudobulk_Deconvolucion/).

La ejecución de estos objetivos en Kutral
sigue pendiente de comprobación.

## 10. Reproducción del informe Entrega 2

El informe utiliza resultados tabulares y figuras
previamente ejecutados y versionados.

No requiere reconstruir las matrices de expresión.

Requisitos:

- R.
- rmarkdown.
- knitr.
- ggplot2.
- base64enc.
- Pandoc 2.8 o superior.

Desde la raíz del proyecto:

    Rscript --vanilla scripts/00_render_informe_entrega2.R

Si se utiliza Positron en Windows, puede ser
necesario configurar la ubicación de Pandoc.

Consultar:

- [Instrucciones Entrega 2](Entrega_2/LEEME_informe.md).

## 11. Prueba desde un clon limpio

Se realizará una comprobación independiente
de la regeneración del informe.

La restauración completa de renv y la reconstrucción
de los análisis desde datos crudos requieren
pruebas adicionales.

Los resultados se registrarán en R07.

## 12. Limitaciones vigentes

- El lockfile actualizado representa Windows.
- No existe todavía un entorno Kutral completamente
  restaurado desde el lockfile actual.
- No se ha verificado la portabilidad integral
  de los objetos BPCells.
- Los archivos de datos originales y procesados
  permanecen fuera de Git.
- La deconvolución bulk real continúa pendiente.
- La evaluación independiente TEST continúa pendiente.

La publicación del código y el registro de paquetes
mejoran la reproducibilidad, pero no sustituyen
la ejecución independiente del pipeline.

## 13. Documentación histórica

Los documentos anteriores conservan el estado
de cada etapa cuando fueron elaborados.

No deben interpretarse como descripciones
actualizadas del proyecto completo.

- [README principal](../README.md).
- [Historial y trazabilidad](HISTORIAL_Y_TRAZABILIDAD.md).
- [Diccionario de variables](DICCIONARIO_VARIABLES.md).
