#!/usr/bin/env bash
# Checkpoint M3 sull'eseguibile vero: con mpirun -np 1..4 le griglie in uscita sono identiche byte per byte, e i CSV
# lo sono tolte le colonne dei tempi (che cambiano a ogni corsa). Modo dominio e modo scenari, golden sintetico 40 × 40
# (40 righe: con 3 rank le strisce sono 14, 13, 13).
# Uso (lo lancia ctest): cli_np.sh <colata> <mpiexec> <cartella del golden sintetico>
set -euo pipefail
bin=$1 mpiexec=$2 golden=$3
out=$(mktemp -d); trap 'rm -rf "$out"' EXIT

# Centri delle celle del sintetico: x = 5 + 10c, y = 395 - 10r. Id in disordine, 7 scenari (non divisibili per 2, 3, 4).
cat > "$out/scenarios.csv" <<'EOF'
id,x,y,radius,thickness,p_r,p_epsilon
4,205,335,20,2,,
1,205,335,10,1,,
3,105,305,15,1.5,0.7,
0,305,305,15,1.5,,0.01
2,205,255,25,3,,
6,155,365,12,1,,
5,255,365,12,1,,
EOF
awk 'NR <= 6 {print; next} {for (i = 1; i <= NF; ++i) printf "%s%s", (i == 20 || i == 21) ? 1 : 0, i < NF ? " " : "\n"}' \
    "$golden/dem.asc" > "$out/trails.asc"  # sentieri: due colonne della griglia

printf 'dem = x\n' > "$out/empty.cfg"  # le chiavi vere arrivano dalla riga di comando
common=(--dem "$golden/dem.asc" --steps 60 --p_r 0.5 --p_epsilon 0.001 --reduce_every 5)
for np in 1 2 3 4; do
    d="$out/np$np"
    "$mpiexec" -n "$np" --oversubscribe --bind-to none "$bin" run --config "$out/empty.cfg" "${common[@]}" \
        --mode domain --source "$golden/source.asc" --stop_outflow_epsilon 1e-6 --snapshot_every 20 \
        --output_dir "$d/domain" > "$d.domain.log"
    "$mpiexec" -n "$np" --oversubscribe --bind-to none "$bin" run --config "$out/empty.cfg" "${common[@]}" \
        --mode scenarios --scenarios "$out/scenarios.csv" --trails "$out/trails.asc" --reach_threshold 0.01 \
        --output_dir "$d/scen" > "$d.scen.log"
    cut -d, -f1-4 "$d/domain/steps.csv" > "$d/domain/steps.notime"
    cut -d, -f1-6 "$d/scen/scenarios.csv" > "$d/scen/scenarios.notime"
done

status=0
for f in domain/h_final.asc domain/h_max.asc domain/h_000020.asc domain/steps.notime \
         scen/reach_count.asc scen/h_max_all.asc scen/scenarios.notime; do
    for np in 2 3 4; do
        cmp -s "$out/np1/$f" "$out/np$np/$f" || { echo "DIVERSO con -np $np: $f"; status=1; }
    done
done
# Il caso non è banale: 7 scenari in ordine di id, almeno una cella raggiunta da più scenari.
[[ $(cut -d, -f1 "$out/np1/scen/scenarios.notime" | tr '\n' ' ') == "id 0 1 2 3 4 5 6 " ]] || { echo "ordine degli id"; status=1; }
awk 'NR > 6 {for (i = 1; i <= NF; ++i) if ($i > m) m = $i} END {exit !(m >= 2)}' "$out/np1/scen/reach_count.asc" ||
    { echo "nessuna sovrapposizione tra scenari"; status=1; }

# I file li legge solo il rank 0: il rank 1 parte da una cartella dove scenarios.csv (percorso relativo) non esiste.
mkdir "$out/other"
scen=("$bin" run --config "$out/empty.cfg" "${common[@]}" --mode scenarios --scenarios scenarios.csv --output_dir "$out/mpmd")
timeout 30 "$mpiexec" --oversubscribe --bind-to none -n 1 --wdir "$out" "${scen[@]}" : -n 1 --wdir "$out/other" "${scen[@]}" \
    > "$out/mpmd.log" 2>&1 || { echo "scenari letti anche fuori dal rank 0:"; cat "$out/mpmd.log"; status=1; }

# Errore sul solo rank 0: tutti si fermano (124 = timeout, cioè gli altri rank sono rimasti in attesa).
code=0
timeout 30 "$mpiexec" -n 2 --oversubscribe --bind-to none "$bin" run --config "$out/empty.cfg" "${common[@]}" \
    --source "$out/assente.asc" --output_dir "$out/err" > "$out/err.log" 2>&1 || code=$?
(( code != 0 && code != 124 )) && grep -q assente.asc "$out/err.log" || { echo "errore sul rank 0: uscita $code"; status=1; }

(( status == 0 )) && echo "identico con -np 1, 2, 3, 4 (dominio e scenari)"
exit $status
