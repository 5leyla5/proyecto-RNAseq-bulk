#!/usr/bin/env python3
"""Audita y prepara SOLO A/07 para Git sin incluir datos, logs ni ZIPs.
Ejecutar desde la raíz de proyecto-RNAseq-bulk en Kutral.
No crea commits ni hace push; siempre revisar antes de confirmar.
"""
from __future__ import annotations
import csv
import hashlib
import subprocess
from pathlib import Path
from datetime import date

ROOT = Path.cwd()
SCRIPTS = Path('scripts/A_Analisis_SingleCell')
DOCS = Path('docs/A_Analisis_SingleCell')
FIGS = Path('figures/A_Analisis_SingleCell')
CLOSE = DOCS / '07_cierre'

REQUIRED = [
    SCRIPTS / '07a_revision_marcadores_conocidos.R',
    SCRIPTS / '07b_00_diagnosticar_capa_BPCells.R',
    SCRIPTS / '07b_01_preparar_rowmajor.R',
    SCRIPTS / '07b_02_marcadores_diferenciales.R',
    SCRIPTS / '07b_03_heatmap_conocidos.R',
    SCRIPTS / '07b_03b_heatmap_marcadores_diferenciales.R',
    SCRIPTS / '07c_volcano_clusters.R',
    SCRIPTS / '07c_03_reexportar_volcanes_auto.R',
    DOCS / '07b_marcadores_diferenciales/02_marcadores_completos.csv',
    DOCS / '07b_marcadores_diferenciales/06_top3_por_cluster.csv',
    DOCS / '07c_volcano_plots/02_resumen_volcanes.csv',
    FIGS / '07a_revision_marcadores/01_dotplot_tipos_celulares.png',
    FIGS / '07b_heatmap_conocidos/01_heatmap_27_marcadores_32_clusters.png',
    FIGS / '07c_volcano_plots_auto/01_volcano_cluster_09_auto.png',
    FIGS / '07c_volcano_plots_auto/01_volcano_cluster_11_auto.png',
    FIGS / '07c_volcano_plots_auto/01_volcano_cluster_19_auto.png',
    FIGS / '07c_volcano_plots_auto/01_volcano_cluster_23_auto.png',
    FIGS / '07c_volcano_plots_auto/01_volcano_cluster_26_auto.png',
    CLOSE / 'DECISION_FINAL_A07.md',
]
DOC_FOLDERS = [
    '07a_revision_marcadores',
    '07b_preflight_BPCells',
    '07b_preparar_rowmajor',
    '07b_marcadores_diferenciales',
    '07b_heatmap_conocidos',
    '07b_heatmap_diferenciales',
    '07c_volcano_plots',
    '07c_volcano_plots_auto',
    '07_cierre',
]
FIG_FOLDERS = [
    '07a_revision_marcadores',
    '07b_heatmap_conocidos',
    '07b_heatmap_diferenciales',
    '07c_volcano_plots_auto',
]


def run(*cmd: str) -> str:
    return subprocess.check_output(list(cmd), text=True, stderr=subprocess.STDOUT).strip()


def valid_relative(path: Path) -> bool:
    return not path.is_symlink() and path.is_file() and path.stat().st_size <= 25 * 1024 * 1024


def main() -> None:
    if not (ROOT / '.git').exists() or not (ROOT / 'README.md').exists():
        raise SystemExit('ERROR: ejecutar desde la raíz del repositorio, con .git y README.md.')
    if run('git', 'branch', '--show-current') != 'main':
        raise SystemExit('ERROR: se esperaba la rama main. Revisar manualmente.')
    if run('git', 'diff', '--cached', '--name-only'):
        raise SystemExit('ERROR: ya hay cambios staged. Revisarlos y resolverlos antes de preparar A/07.')
    missing = [str(p) for p in REQUIRED if not valid_relative(ROOT / p)]
    if missing:
        raise SystemExit('ERROR: faltan archivos A/07 esperados; no se ha modificado README ni Git:\n' + '\n'.join(missing))
    for a in ['09', '11', '19', '23', '26']:
        if not valid_relative(ROOT / DOCS / '07c_volcano_plots' / f'01_diferencial_cluster_{a}.csv'):
            raise SystemExit(f'ERROR: falta CSV diferencial del cluster {a}.')
    for a in ['01_heatmap_top3_32_clusters.png', '02_heatmap_promedio_muestra_por_cluster.png']:
        if not valid_relative(ROOT / FIGS / '07b_heatmap_diferenciales' / a):
            raise SystemExit(f'ERROR: falta figura de heatmap diferencial {a}.')

    readme = ROOT / 'README.md'
    before = readme.read_text(encoding='utf-8')
    old = ('**Estado actualizado al 2 de diciembre de 2026:** A/01–A/06 ejecutados '
           '(QC, normalización, PCA/UMAP y comparación HVG/PC); A/07 (marcadores) pendiente. '
           'E/01–E/12 ejecutados para la cohorte TCGA-BRCA. '
           '**La deconvolución celular no se ha ejecutado.**')
    new = ('**Estado actualizado al 3 de diciembre de 2026:** A/01–A/07 ejecutados '
           '(QC, normalización, PCA/UMAP, marcadores, heatmaps y volcano plots); '
           'A/08 (evaluación de resolución de clustering) pendiente. '
           'E/01–E/12 ejecutados para la cohorte TCGA-BRCA. '
           '**La partición definitiva por donantes, la referencia, el pseudobulk, '
           'NNLS/MuSiC y la validación no se han ejecutado.**')
    if old not in before and new not in before:
        raise SystemExit('ERROR: el texto del estado en README ha cambiado; editarlo manualmente, no sobrescribir.')

    # Solo tipos seguros de archivos, nunca objetos RDS, datos crudos, logs, ZIP ni copias .bak.
    files: set[Path] = set()
    for f in (ROOT / SCRIPTS).glob('07*'):
        if f.suffix in {'.R', '.sbatch'} and valid_relative(f):
            files.add(f.relative_to(ROOT))
    for folder in DOC_FOLDERS:
        for f in (ROOT / DOCS / folder).rglob('*'):
            if f.suffix.lower() in {'.csv', '.md', '.txt'} and valid_relative(f):
                files.add(f.relative_to(ROOT))
    for folder in FIG_FOLDERS:
        for f in (ROOT / FIGS / folder).rglob('*'):
            if f.suffix.lower() == '.png' and valid_relative(f):
                files.add(f.relative_to(ROOT))
    if len(files) < 45:
        raise SystemExit(f'ERROR: solo se detectaron {len(files)} archivos A07. Revisar rutas antes de publicar.')

    CLOSE.mkdir(parents=True, exist_ok=True)
    # Manifest de los archivos ya existentes (no incluye a sí mismo para evitar recursión).
    manifest = CLOSE / '01_manifest_SHA256.csv'
    with (ROOT / manifest).open('w', newline='', encoding='utf-8') as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(['archivo_relativo', 'bytes', 'sha256'])
        for p in sorted(files, key=str):
            raw = (ROOT / p).read_bytes()
            writer.writerow([p.as_posix(), len(raw), hashlib.sha256(raw).hexdigest()])
    files.add(manifest)
    if old in before:
        readme.write_text(before.replace(old, new, 1), encoding='utf-8')
    files.add(Path('README.md'))

    # Incorporar el script de preparación y esta documentación al historial.
    files.add(Path('scripts/00_preparar_publicacion_A07.py'))
    for p in files:
        if not valid_relative(ROOT / p):
            raise SystemExit(f'ERROR: archivo no seguro: {p}')
    subprocess.run(['git', 'add', '--', *map(str, sorted(files, key=str))], check=True)
    subprocess.run(['git', 'diff', '--cached', '--check'], check=True)
    print(f'[A07] {len(files)} archivos preparados en Git; NO se ha creado commit.')
    print('[A07] No se agregaron logs/, data/, ZIP, RDS ni copias .bak.')
    print('\n===== RESUMEN DE CAMBIOS =====')
    print(run('git', 'diff', '--cached', '--stat'))
    print('\n===== REVISAR ANTES DEL COMMIT =====')
    print('git diff --cached --name-only')
    print('git diff --cached --check')
    print('git status --short')


if __name__ == '__main__':
    main()
