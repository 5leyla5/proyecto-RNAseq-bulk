# Objetivo D - Evaluacion independiente

## 1. Diseno

Se evaluaron 248 mezclas pseudobulk de ocho donantes TEST independientes: 240 simuladas y ocho naturales.
Los metodos y referencias se congelaron antes de calcular los errores TEST.
La verdad primaria fue la fraccion celular.
Se utilizo igual ponderacion por donante.

## 2. Resultado primario

- MAE MuSiC: 7.8110 pp.
- MAE basal: 8.4487 pp.
- MAE NNLS: 9.8403 pp.
- Reduccion relativa del MAE MuSiC: 7.55%.
- RMSE MuSiC: 12.3355 pp.
- RMSE basal: 11.9258 pp.
- RMSE NNLS: 16.8169 pp.

MuSiC obtiene menor MAE, aunque el basal presenta menor RMSE en mezclas simuladas.

## 3. Contraste de hipotesis

Delta MAE MuSiC menos basal: -0.6377 pp.
IC95% bootstrap: [-1.9141, 0.9821] pp.
Donantes favorables a MuSiC: 6 de 8.

La hipotesis recibe apoyo descriptivo, pero el resultado es inconcluso respecto de la superioridad de MuSiC.

Un intervalo que incluye cero no demuestra equivalencia entre los metodos.
La direccion de la diferencia descriptiva se mantiene favorable a MuSiC al omitir individualmente cualquiera de los ocho donantes.

## 4. Mezclas naturales

MAE MuSiC: 6.6186 pp.
MAE basal: 8.8282 pp.
MAE NNLS: 9.2892 pp.

Las mezclas naturales mantienen la composicion de las celulas observadas de cada donante.
No corresponden a muestras bulk reales.

## 5. Desempeno por tipo celular

Cancer Epithelial: MAE MuSiC 7.26 pp; Spearman 0.864.
T-cells: MAE MuSiC 8.80 pp; Spearman 0.766.
B-cells: MAE MuSiC 22.24 pp; sesgo 21.46 pp.
B-cells contribuyen con 57.34% del MSE MuSiC.

## 6. Poblaciones ausentes y omisiones

En 30 mezclas simuladas de 1 donante, sin B-cells observadas, MuSiC estimo una proporcion media de 34.41%.
Para Plasmablasts con verdad superior al 1%, MuSiC presento 56.33% de omisiones segun el umbral exploratorio.

Estos resultados sugieren dificultades de discriminacion celular que deben investigarse. No identifican por si solos una causa.

## 7. Fraccion celular y UMI

D02 documento diferencias sistematicas entre abundancia celular y contribucion de UMI.
Los UMI representan RNA capturado, no una medicion absoluta del RNA biologico.
D03 mostro menor MAE respecto de la fraccion celular que respecto de la fraccion UMI para los tres metodos.

## 8. Limitaciones

- Solo ocho donantes TEST independientes.
- Mezclas repetidas y dependientes dentro de donante.
- Intervalo bootstrap aproximado y exploratorio.
- Validacion pseudobulk dentro de la misma plataforma.
- Diferencias entre contenido UMI y abundancia celular.
- Desempeno heterogeneo entre tipos celulares.
- Posible dificultad de discriminacion entre poblaciones.
- Correlaciones descriptivas, no pruebas inferenciales.

## 9. Implicancias para el objetivo E

MuSiC conserva su rol de metodo principal predefinido.
NNLS se mantiene como comparador secundario.
El comparador basal representa la composicion promedio TRAIN.
La aplicacion a TCGA-BRCA requiere armonizacion genica y evaluacion de compatibilidad de unidades.
Las proporciones de B-cells y Plasmablasts deben interpretarse con especial cautela.
No se asumira que el desempeno pseudobulk garantiza precision en muestras bulk reales.

## 10. Conclusion

MuSiC presenta la mejor estimacion global segun la metrica primaria MAE, pero no domina todos los escenarios, tipos celulares ni metricas.
La hipotesis recibe apoyo descriptivo, pero el resultado es inconcluso respecto de la superioridad de MuSiC.
Los resultados justifican continuar con una aplicacion exploratoria en TCGA-BRCA, sin reajustar los modelos utilizando TEST.
