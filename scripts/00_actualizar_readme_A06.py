#!/usr/bin/env python3
"""Actualizar README con el cierre A/06; no modifica datos ni ejecuta cálculos."""
from pathlib import Path

p = Path("README.md")
s = p.read_text(encoding="utf-8")

if "### 4.4 Cierre exploratorio scRNA-seq A/05–A/06" in s:
    print("El README ya documenta A/06; no se duplica.")
    raise SystemExit(0)

old = "**Estado actualizado al 1 de diciembre de 2026:** objetivo A (acceso y QC inicial) y E/01–E/05 (cohorte, clínica, piloto, descarga verificada y QC descriptivo bulk) ejecutados. **La deconvolución celular no se ha ejecutado.**"
new = "**Estado actualizado al 2 de diciembre de 2026:** A/01–A/06 ejecutados (QC, normalización, PCA/UMAP y comparación HVG/PC); A/07 (marcadores) pendiente. E/01–E/12 ejecutados para la cohorte TCGA-BRCA. **La deconvolución celular no se ha ejecutado.**"

row_old = "| **A. scRNA-seq** | Acceso, carga, controles y QC inicial GSE176078 | **Ejecutado:** QC descriptivo inicial |"
row_new = "| **A. scRNA-seq** | QC, normalización, PCA y UMAP; comparación de 2.000/3.000 HVG y 12/20 PC | **A/01–A/06 ejecutados; A/07 pendiente** |"

mark = "## 5. Entorno de trabajo y reproducibilidad"
section = """### 4.4 Cierre exploratorio scRNA-seq A/05–A/06 (2 de diciembre de 2026)

Se compararon **2.000 y 3.000 HVG** y **12 frente a 20 PC**. La configuración principal es **2.000 HVG + 20 PC**: 100.064 células, 32 clústeres y 96,779 % de concordancia descriptiva con el tipo dominante de cada clúster. Con 12 PC la concordancia bajó a 93,786 % y 2.977 B-cells quedaron en un clúster dominado por T-cells; las diferencias de 2.000 a 3.000 HVG fueron pequeñas. Estos valores **no miden precisión de deconvolución**.

La justificación y el inventario reproducible se documentan en [DECISION_FINAL_A06.md](docs/A_Analisis_SingleCell/06_pca_umap_comparacion/DECISION_FINAL_A06.md). Las figuras finales están en `figures/A_Analisis_SingleCell/06c_figuras_finales_hvg2000/`. A/07 (marcadores celulares) sigue pendiente.

"""
for a,b in ((old,new),(row_old,row_new),(mark,section+mark)):
    if s.count(a) != 1:
        raise SystemExit(f"README inesperado: coincidencias={s.count(a)} para {a[:75]!r}. No se modificó.")
    s=s.replace(a,b)
s=s.replace("| Objetivo | Trabajo | Estado al 19-11-2026 |", "| Objetivo | Trabajo | Estado al 02-12-2026 |")
p.write_text(s, encoding="utf-8")
print("README actualizado con cierre A/06.")
