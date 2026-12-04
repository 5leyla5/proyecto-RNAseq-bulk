# Objetivo C - Pseudobulk y deconvolucion

Estado: COMPLETADO.
Fecha: 2026-12-04.

## 1. Objetivo academico

Construir mezclas pseudobulk de prueba sumando
conteos crudos de celulas de donantes reservados,
registrando proporciones conocidas y numero de
celulas. Aplicar metodos de deconvolucion con
las transformaciones requeridas.

## 2. Datos de prueba

Dataset: GSE176078.

- 8 donantes TEST independientes de TRAIN.
- 43.971 celulas.
- 29.733 genes originales.
- 9 tipos celulares.
- 302.336.350 UMI totales.
- 176 bloques de conteos validados.
- Ningun donante TRAIN incluido en las mezclas.

## 3. Pipeline reproducible

| Paso | Descripcion | Estado |
|---|---|---|
| C01 | Preparacion exclusiva TEST | OK |
| C02 | Construccion de mezclas pseudobulk | OK |
| C02b | Fundamentacion bibliografica | OK |
| C03 | Aplicacion del comparador basal | OK |
| C04 | Deconvolucion NNLS | OK |
| C05 | Deconvolucion MuSiC | OK |
| C06 | Consolidacion de predicciones | OK |
| C06b | Figuras descriptivas y conclusiones | OK |

## 4. Construccion de mezclas

Se mantiene el diseno experimental utilizado
durante la validacion interna B05c.

Semilla TEST: 20261205.

| Escenario | Mezclas por donante | Total |
|---|---:|---:|
| Natural | 1 | 8 |
| Uniforme | 10 | 80 |
| Equilibrado | 10 | 80 |
| Variable | 10 | 80 |
| Total | 31 | 248 |

Cada mezcla simulada contiene 500 celulas.

Las mezclas naturales contienen todas las
celulas disponibles del donante correspondiente.

Se utiliza muestreo sin reemplazo dentro de
cada mezcla. Puede existir reutilizacion
de celulas entre mezclas diferentes.

No se generan celulas sinteticas.

Las proporciones conocidas se calculan
dividiendo el numero de celulas de cada tipo
por el total de celulas de la mezcla.

## 5. Fundamento metodologico

El procedimiento es una adaptacion experimental
fundamentada en antecedentes publicados.

La particion por donantes y las mezclas de
500 celulas tienen antecedentes en Tran et al.

La agregacion natural por individuo tiene
antecedentes en Wang et al.

Los cuatro escenarios especificos, los pesos
de muestreo y las diez repeticiones constituyen
decisiones experimentales propias.

No se afirma que sean valores optimos
establecidos por la literatura.

Consultar:

[Fundamentacion bibliografica](02_mezclas_pseudobulk/09_fundamentacion_bibliografica.md)

## 6. Metodos aplicados

### Comparador basal

Promedio de proporciones de los 18 donantes
TRAIN, con igual peso por donante.

No utiliza expresion ni proporciones reales TEST.

### NNLS

Configuracion congelada U50_S4_N50.

- 450 genes.
- 9 tipos celulares.
- Rango matricial 9.
- Normalizacion por biblioteca UMI completa.
- Ajuste NNLS en escala lineal.
- Coeficientes normalizados a suma uno.
- 248 soluciones con controles KKT aprobados.

### MuSiC

- Version 1.0.0.
- 18 donantes TRAIN.
- 56.093 celulas de referencia.
- 29.733 genes compartidos de entrada.
- Conteos crudos como entrada.
- Parametros recuperados desde B06.
- Estimador Est.prop.weighted.
- 248 mezclas procesadas correctamente.

Se utiliza el mismo agrupamiento por donante
implementado durante la validacion interna.

No se reajustan parametros con TEST.

## 7. Resultados tecnicos

| Indicador | Basal | NNLS | MuSiC |
|---|---:|---:|---:|
| Mezclas | 248 | 248 | 248 |
| Tipos celulares | 9 | 9 | 9 |
| Predicciones | 2232 | 2232 | 2232 |
| Predicciones faltantes | 0 | 0 | 0 |

Total consolidado: 6696 registros.

Todos los metodos presentan proporciones
no negativas y suma unitaria por mezcla
dentro de las tolerancias numericas definidas.

Las referencias y mezclas permanecen intactas.

## 8. Factibilidad computacional

Tiempos observados de ejecucion:

- C04 NNLS: aproximadamente 1.67 segundos.
- C05 MuSiC: aproximadamente 8.32 minutos.

Los tiempos son descriptivos del entorno
Windows utilizado y de nuestra implementacion.

No constituyen un benchmark computacional
estandarizado entre los algoritmos.

## 9. Resultados y reproducibilidad

Las tablas de resultados se encuentran en:

docs/C_Pseudobulk_Deconvolucion/

Los scripts se encuentran en:

scripts/C_Pseudobulk_Deconvolucion/

Los objetos RDS, matrices de expresion y
membresias celula-nivel permanecen fuera de Git
bajo data/processed/.

Los manifiestos MD5 permiten verificar
la integridad de las entradas y resultados.

## 10. Limitaciones

- Solo ocho donantes biologicamente independientes.
- Las mezclas de un mismo donante estan correlacionadas.
- Las composiciones simuladas no necesariamente
  representan tumores clinicos reales.
- El exito numerico no demuestra precision predictiva.
- Los resultados no se extrapolan automaticamente
  a muestras bulk de TCGA-BRCA.
- La reconstruccion integral desde un clon limpio
  sigue pendiente de prueba.

## 11. Siguiente objetivo

D - Evaluacion independiente.

Comparar las proporciones estimadas con las reales
mediante MAE, RMSE, sesgo, figuras y analisis
por tipo celular y donante.

No se modificaran referencias ni predicciones
en funcion de los resultados de evaluacion.

## 12. Referencias

Wang et al. (2019).
https://doi.org/10.1038/s41467-018-08023-x

Avila Cobos et al. (2020).
https://doi.org/10.1038/s41467-020-19015-1

Tran et al. (2023).
https://doi.org/10.1038/s41467-023-41385-5

CATD (2024).
https://doi.org/10.1093/bioadv/vbae048

Documentacion oficial MuSiC:
https://xuranw.github.io/MuSiC/reference/music_prop.html


## 13. Figuras descriptivas

### Composicion celular natural

![Composicion natural](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/01_composicion_natural.png)

### Proporciones reales por escenario

![Proporciones por escenario](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/02_proporciones_por_escenario.png)

### Variabilidad de bibliotecas UMI

![Distribucion UMI](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/03_distribucion_UMI.png)

### Mapa de calor de composiciones

![Heatmap](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/04_heatmap_composiciones.png)

### Cobertura de marcadores NNLS

![Cobertura NNLS](../../figures/C_Pseudobulk_Deconvolucion/06b_figuras_conclusiones/05_cobertura_marcadores_NNLS.png)

## 14. Conclusiones

Las 248 mezclas fueron construidas exitosamente
con conteos crudos de ocho donantes independientes.

Las estrategias de muestreo generaron diferentes
composiciones celulares y permitieron representar
poblaciones minoritarias y ausentes.

Las mezclas simuladas de 500 celulas presentaron
bibliotecas entre 1.04 y 7.45 millones de UMI.

La firma NNLS alcanzo una mediana de cobertura
genica de 95.78%, equivalente a 431 de 450 genes.

NNLS y MuSiC procesaron todas las mezclas sin
predicciones faltantes ni modificaciones de
las referencias congeladas.

Se demuestra la factibilidad tecnica del procedimiento.
La precision predictiva se evaluara en el objetivo D.

[Conclusiones detalladas](06b_figuras_conclusiones/03_conclusiones_objetivo_C.md)

[Metodologia de figuras](06b_figuras_conclusiones/04_metodologia_figuras.md)
