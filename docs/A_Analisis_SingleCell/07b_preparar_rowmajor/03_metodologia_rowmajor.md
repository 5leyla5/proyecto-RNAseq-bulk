# Objetivo A/07b01 - Preparacion BPCells row-major

- Origen: data/processed/GSE176078/seurat_a06_hvg2000.rds (intacto).
- Se reordena solo almacenamiento fisico de RNA/data con BPCells::transpose_storage_order().
- No se aplica t(); las filas siguen siendo genes y las columnas celulas.
- Se preservan las identidades de 32 clusters y la capa RNA/counts.
- Se verifican dimensiones, nombres y 25 valores de expresion antes/despues.
- El nuevo objeto apunta a un directorio BPCells persistente; NO mover ni borrar ese directorio.
- No se ejecuta expresion diferencial: es preparacion para FindAllMarkers() en A/07b02.
- La referencia predictiva del objetivo B usara donantes TRAIN, sin leakage.
