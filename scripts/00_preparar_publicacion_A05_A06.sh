#!/usr/bin/env bash
# Preparar un staging Git estricto de A/05–A/06. NO hace commit ni push.
# Ejecutar desde la raíz de proyecto-RNAseq-bulk en Kutral (host04).
set -euo pipefail
if [[ ! -f README.md ]] || [[ ! -d .git ]]; then
  echo "ERROR: ejecutar desde la raíz del repositorio" >&2; exit 1
fi
python3 scripts/00_actualizar_readme_A06.py
script_dir='scripts/A_Analisis_SingleCell'
docs_dir='docs/A_Analisis_SingleCell'
fig_dir='figures/A_Analisis_SingleCell'
required=(
 "$script_dir/05_comparar_hvg_2000_3000.R"
 "$script_dir/05_comparar_hvg_2000_3000.sbatch"
 "$script_dir/06_pca_umap_hvg.R"
 "$script_dir/06_pca_umap_hvg.sbatch"
 "$script_dir/06b_reexportar_figuras_legibles.R"
 "$script_dir/06b_reexportar_figuras_legibles.sbatch"
 "$script_dir/06c_figuras_finales_hvg2000.R"
 "$script_dir/06c_figuras_finales_hvg2000.sbatch"
 "$script_dir/06d_pc12_hvg2000.R"
 "$script_dir/06d_pc12_hvg2000.sbatch"
 "$docs_dir/05_comparacion_hvg"
 "$docs_dir/06_pca_umap_comparacion/hvg2000"
 "$docs_dir/06_pca_umap_comparacion/hvg3000"
 "$docs_dir/06_pca_umap_comparacion/DECISION_FINAL_A06.md"
 "$docs_dir/06c_figuras_finales_hvg2000"
 "$docs_dir/06d_pc12_hvg2000"
 "$fig_dir/06c_figuras_finales_hvg2000"
 "scripts/00_actualizar_readme_A06.py"
 "scripts/00_preparar_publicacion_A05_A06.sh"
 "README.md"
)
optional=(
 "$script_dir/06e_comparar_tipos_pc12_pc20.py"
 "$fig_dir/05_comparacion_hvg_mejorados"
)
for ruta in "${required[@]}"; do
 if [[ ! -e "$ruta" ]]; then echo "ERROR: falta $ruta; no se añadió nada" >&2; exit 2; fi
done
# Evita subir accidentalmente objetos grandes bajo carpetas de figuras/docs.
for dir in "$docs_dir/05_comparacion_hvg" "$docs_dir/06_pca_umap_comparacion"  "$docs_dir/06c_figuras_finales_hvg2000" "$docs_dir/06d_pc12_hvg2000"  "$fig_dir/06c_figuras_finales_hvg2000"; do
 if find "$dir" -type f \( -name '*.rds' -o -name '*.zip' -o -name '*.bundle' -o -name '*.tsv' \) -print | grep -q .; then
    echo "ERROR: datos inesperados en $dir: revisar antes de versionar" >&2; exit 3
 fi
done
paths=("${required[@]}")
for ruta in "${optional[@]}"; do
 [[ -e "$ruta" ]] && paths+=("$ruta")
done

git add -- "${paths[@]}"
if ! git diff --cached --check; then
  echo "ATENCIÓN: git diff --cached --check detectó problemas. Corrige antes de commit." >&2
  exit 4
fi
echo '=== ARCHIVOS PREPARADOS ==='
GIT_PAGER=cat git diff --cached --stat
printf '\n=== ARCHIVOS CON MÁS DE 20 MB (si aparecen, revisar) ===\n'
git diff --cached --name-only -z | xargs -0 -r -I '{}' sh -c 'test -f "$1" && test "$(wc -c < "$1")" -gt 20000000 && echo "$1" || true' sh '{}'
echo '
NO se ha creado commit ni se ha ejecutado push.'
