import csv
from pathlib import Path
from collections import defaultdict, Counter

base = Path("docs/A_Analisis_SingleCell")
archivos = {
    "PC20": base / "06_pca_umap_comparacion/hvg2000/01_clusters_por_tipo.csv",
    "PC12": base / "06d_pc12_hvg2000/02_clusters_por_tipo_pc12.csv"
}

resultados = {}

for configuracion, ruta in archivos.items():
    grupos = defaultdict(Counter)

    with ruta.open(newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            grupos[fila["Cluster"]][fila["Tipo"]] += int(fila["Freq"])

    total = Counter()
    concordantes = Counter()

    for conteos in grupos.values():
        dominante = sorted(conteos, key=lambda t: (-conteos[t], t))[0]

        for tipo, cantidad in conteos.items():
            total[tipo] += cantidad
            if tipo == dominante:
                concordantes[tipo] += cantidad

    assert sum(total.values()) == 100064

    resultados[configuracion] = {
        tipo: 100 * concordantes[tipo] / total[tipo]
        for tipo in total
    }

salida = base / "06d_pc12_hvg2000/08_concordancia_por_tipo_pc12_pc20.csv"
filas = []

print(f'{"Tipo celular":24} {"20 PC":>9} {"12 PC":>9} {"Cambio":>10}')

for tipo in sorted(resultados["PC20"]):
    a = resultados["PC20"][tipo]
    b = resultados["PC12"][tipo]

    print(f"{tipo:24} {a:8.2f}% {b:8.2f}% {b-a:+9.2f} pp")

    filas.append({
        "tipo_celular": tipo,
        "concordancia_pc20_pct": round(a, 3),
        "concordancia_pc12_pct": round(b, 3),
        "diferencia_puntos_porcentuales": round(b-a, 3)
    })

with salida.open("w", newline="", encoding="utf-8") as f:
    escritor = csv.DictWriter(f, fieldnames=filas[0].keys())
    escritor.writeheader()
    escritor.writerows(filas)

print("\nResultado guardado en:", salida)
