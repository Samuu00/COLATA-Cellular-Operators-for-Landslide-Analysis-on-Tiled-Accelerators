#!/usr/bin/env bash
# Misura OpenMP (M2): tempo di calcolo della zona di regressione per numero di thread, mediana di N corse.
# Una corsa sola non basta: sotto WSL basta che l'host sospenda un thread per bloccare la barriera di ogni passo.
#
# Uso: tools/bench_omp.sh [corse=7] [thread...=1 2 4 6 8 12]   (dalla radice, dopo la build cpu-release)
# Uscita: results/m2.csv; l'hash di h_final deve essere uguale su tutte le righe.
# Variabili OMP_* dell'ambiente passano al programma (es. OMP_PLACES=cores tools/bench_omp.sh).
set -euo pipefail

cd "$(dirname "$0")/.."
runs=${1:-7}; shift || true
threads=("$@"); (( ${#threads[@]} )) || threads=(1 2 4 6 8 12)
bin=build/cpu-release/colata
out=$(mktemp -d); trap 'rm -rf "$out"' EXIT
mkdir -p results

csv=results/m2.csv
echo "threads,runs,seconds_median,seconds_min,seconds_max,speedup_median,omp_places,h_final_sha256" > "$csv"
base=
for t in "${threads[@]}"; do
    times=()
    for ((i = 0; i < runs; ++i)); do
        times+=("$("$bin" run --config config/reference.cfg --threads "$t" --output_dir "$out" |
                   sed -n 's/.*tempo di calcolo \([0-9.e+-]*\) s.*/\1/p')")
    done
    read -r med min max < <(printf '%s\n' "${times[@]}" | sort -g |
                            awk '{v[NR]=$1} END{printf "%s %s %s\n", (NR%2 ? v[(NR+1)/2] : (v[NR/2]+v[NR/2+1])/2), v[1], v[NR]}')
    base=${base:-$med}
    hash=$(sha256sum "$out/h_final.asc" | cut -c1-16)
    printf '%s,%s,%.4f,%.4f,%.4f,%.2f,%s,%s\n' "$t" "$runs" "$med" "$min" "$max" \
        "$(awk -v b="$base" -v m="$med" 'BEGIN{print b/m}')" "${OMP_PLACES:-}" "$hash" | tee -a "$csv"
done
