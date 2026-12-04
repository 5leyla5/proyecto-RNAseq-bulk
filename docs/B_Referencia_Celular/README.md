# Objetivo B - Construccion de la referencia celular

Estado: COMPLETADO.
Fecha: 2026-12-04.

## 1. Objetivo

Separar los donantes de referencia y evaluacion antes
de seleccionar los marcadores utilizados en la deconvolucion.
Construir referencias celulares utilizando exclusivamente
los donantes TRAIN.

## 2. Datos utilizados

Dataset: GSE176078.

- 29.733 genes.
- 100.064 celulas originales.
- 26 donantes.
- 9 tipos celulares.
- TRAIN: 18 donantes y 56.093 celulas.
- TEST: 8 donantes y 43.971 celulas.

La particion se realizo por donante, estratificada
por subtipo molecular, con semilla 20261204.

Los donantes TEST no participaron en la seleccion
predictiva de marcadores ni en la construccion
de las referencias.

## 3. Pipeline reproducible

| Paso | Descripcion |
|---|---|
| B01 | Auditoria de cobertura celular |
| B02 | Particion de donantes TRAIN/TEST |
| B03 | Preparacion de conteos crudos TRAIN |
| B04 | Agregacion de perfiles donante-tipo |
| B04b | Figuras de cobertura y bibliotecas |
| B05a | Caracterizacion de genes |
| B05b | Construccion de 51 firmas candidatas |
| B05c | Validacion interna NNLS mediante LODO |
| B05d | Diagnostico de errores NNLS |
| B05e | Analisis adicional NNLS omitido |
| B05f1 | Instalacion de MuSiC |
| B05f2 | Construccion de SingleCellExperiment |
| B05f3 | Piloto MuSiC |
| B05f4 | Validacion interna completa MuSiC |
| B05f5 | Comparacion de metodos |
| B06 | Congelacion de referencias definitivas |
| B06b | Exportacion y validacion de los 450 marcadores definitivos |

## 4. Cobertura de la referencia

Se identificaron 133 perfiles donante-tipo observados.
De ellos, 103 contienen al menos 50 celulas.

Los perfiles ausentes no fueron reemplazados por
perfiles de expresion artificiales.

Se mantuvieron los nueve tipos celulares:

- B-cells
- CAFs
- Cancer Epithelial
- Endothelial
- Myeloid
- Normal Epithelial
- Plasmablasts
- PVL
- T-cells

## 5. Validacion interna

Se utilizo Leave-One-Donor-Out (LODO) con 18 folds.

En cada fold se excluyo un donante y se utilizaron
los 17 restantes para construir la referencia.

Se evaluaron 558 mezclas:

- 18 naturales.
- 180 uniformes.
- 180 equilibradas.
- 180 variables.

Las mezclas se construyeron sumando conteos crudos.
Las proporciones reales se calcularon mediante
el numero de celulas de cada tipo.

Las mezclas de un mismo donante no constituyen
replicas biologicas independientes.

## 6. Resultados globales

Errores expresados en puntos porcentuales.

| Metodo | MAE simulado | RMSE simulado | MAE natural | RMSE natural |
|---|---:|---:|---:|---:|
| Basal | 8.30 | 11.79 | 9.28 | 13.63 |
| NNLS | 8.44 | 14.38 | 8.11 | 15.13 |
| MuSiC | 6.40 | 10.13 | 5.66 | 9.56 |

MuSiC redujo el MAE simulado un 22.86% respecto
al comparador basal y un 24.17% respecto a NNLS.

Estos resultados corresponden exclusivamente
a la validacion interna TRAIN.

## 7. Resultados por escenario

| Escenario | Basal | NNLS | MuSiC |
|---|---:|---:|---:|
| Natural | 9.28 | 8.11 | 5.66 |
| Uniforme | 9.33 | 8.16 | 5.73 |
| Variable | 8.65 | 8.42 | 6.59 |
| Equilibrada | 6.93 | 8.75 | 6.89 |

MuSiC obtuvo el menor MAE en los cuatro escenarios.
En las mezclas equilibradas su ventaja sobre el basal
fue minima y su RMSE fue superior al basal.

## 8. Limitaciones observadas

- Variabilidad del desempeno entre donantes.
- Diferencias en tamanos de biblioteca entre tipos.
- Representacion desigual de poblaciones celulares.
- Posible confusion entre epiteliales normales y tumorales.
- Sobreestimacion de celulas B mediante MuSiC.
- Subestimacion tumoral importante mediante NNLS.
- El sesgo global cercano a cero no implica ausencia
  de sesgo por tipo celular.
- La superioridad interna de MuSiC no demuestra
  superioridad en donantes TEST ni en bulk real.

## 9. Referencias definitivas congeladas

Metodo principal: MuSiC 1.0.0.

Commit MuSiC:
f21fe67f5670d5e9fca0ad7550abaae3423eb59c

Referencia SingleCellExperiment:

- 29.733 genes de entrada.
- 56.093 celulas.
- 18 donantes TRAIN.
- 9 tipos celulares.
- Conteos crudos en formato disperso.
- markers = NULL.
- cell_size = NULL.
- ct.cov = FALSE.
- iter.max = 1000.
- nu = 0.0001.
- eps = 0.01.
- centered = FALSE.
- normalize = FALSE.

Metodo alternativo: NNLS.

- Configuracion U50_S4_N50.
- Minimo 50 celulas por perfil elegible.
- SecondFC >= 2.
- Deteccion en al menos 50% de perfiles elegibles.
- Exclusion de genes con prefijos MT/RP definidos
  en el script de seleccion.
- 50 marcadores por tipo.
- 450 genes en la firma definitiva.
- Matriz de referencia 450 x 9.
- Rango matricial 9.

Comparador basal:

Promedio de las proporciones celulares de los
18 donantes TRAIN, con igual peso por donante.

## 10. Reproducibilidad

Los scripts se encuentran en:

scripts/B_Referencia_Celular/

Las figuras se encuentran en:

figures/B_Referencia_Celular/

Las matrices procesadas y objetos RDS permanecen
fuera del repositorio mediante .gitignore.

Los archivos de configuracion, sessionInfo,
auditorias y manifiestos de integridad documentan
las referencias y su reconstruccion.

B06 debe ejecutarse antes de B06b.
B06b corrige la exportacion de la tabla de marcadores
sin modificar las referencias congeladas.

La reconstruccion integral desde un clon limpio
y la restauracion completa del entorno renv
siguen pendientes de verificacion.

## 11. Continuidad del proyecto

Objetivo C: COMPLETADO.

Se construyeron 248 mezclas pseudobulk utilizando
exclusivamente los ocho donantes TEST reservados.

Se aplicaron las referencias congeladas sin reajustes
y se consolidaron 6696 predicciones de los tres metodos.

Consultar [Objetivo C](../C_Pseudobulk_Deconvolucion/README.md).

Objetivo D: PENDIENTE.

Evaluar las proporciones estimadas frente a las
conocidas sin reajustar las referencias.

## 12. Referencias bibliograficas

Wang et al. (2019).
Bulk tissue cell type deconvolution with
multi-subject single-cell expression reference.
Nature Communications, 10, 380.
https://doi.org/10.1038/s41467-018-08023-x

Avila Cobos et al. (2020).
Benchmarking of cell type deconvolution pipelines
for transcriptomics data.
Nature Communications, 11, 5650.
https://doi.org/10.1038/s41467-020-19015-1

Tran et al. (2023).
Performance of tumour microenvironment deconvolution
methods in breast cancer using single-cell
simulated bulk mixtures.
Nature Communications, 14, 5758.
https://doi.org/10.1038/s41467-023-41385-5
