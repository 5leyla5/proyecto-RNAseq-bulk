# B08a - Diseno estadistico pseudobulk

Se reutilizan los conteos crudos agregados en B04.
Solo se consideran los 18 donantes TRAIN.
Se incluyen perfiles con al menos 50 celulas.
Se evaluan 36 pares de tipos celulares.

Cada comparacion incluye un perfil de cada
tipo celular por donante compartido.
El diseno controla diferencias entre donantes:
~ Patient + celltype_major.

Se exigen cuatro donantes pareados como minimo
y un diseno de rango completo.
Este umbral es operativo y exploratorio.
No garantiza potencia estadistica suficiente.

El analisis posterior utiliza conteos crudos,
filtrado de baja expresion y DESeq2.
Los umbrales no se optimizan utilizando TEST.

La firma de 450 genes permanece congelada.
MuSiC y las predicciones TEST permanecen intactos.
El analisis es complementario y post-hoc.
