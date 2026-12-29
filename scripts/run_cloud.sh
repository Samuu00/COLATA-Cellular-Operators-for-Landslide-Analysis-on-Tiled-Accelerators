#!/usr/bin/env bash
# Sessione su una macchina con GPU NVIDIA, driver e nvidia-container-toolkit. Dalla radice del repository, con
# data/reference/aspromonte/ copiato dal PC. Uso: scripts/run_cloud.sh [CUDA_ARCH]   (es. 89 per una L4)
set -euo pipefail
cd "$(dirname "$0")/.."

ARCH=${1:-$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | sed -n 1p | tr -d '. ')}
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | sed -n 1p)
echo "GPU: $GPU, architettura CUDA $ARCH"

docker build -f docker/Dockerfile --build-arg CUDA_ARCH="$ARCH" --target build -t colata-build .
docker build -f docker/Dockerfile --build-arg CUDA_ARCH="$ARCH" --target run -t colata-run .

mkdir -p results/m4

echo "== test GPU contro CPU con 1-4 rank sulla stessa GPU"
docker run --rm --gpus all colata-build ctest --preset cuda-verify -L '^gpu$' | tee results/m4/ctest.txt
if grep -qi skipped results/m4/ctest.txt; then echo "la GPU non è visibile nel container"; exit 1; fi

# Utente dell'host, così i risultati non restano di un altro utente; HOME serve a OpenMPI.
DOCKER=(docker run --rm --gpus all --user "$(id -u):$(id -g)" -e HOME=/tmp
        -v "$PWD/config:/work/config:ro" -v "$PWD/data:/work/data:ro" -v "$PWD/results:/work/results")
RUN=(run --config config/reference.cfg)

echo "== correttezza: GPU uguale alla CPU (build di verifica)"
for backend in cpu cuda; do
    "${DOCKER[@]}" --entrypoint colata-verify colata-run "${RUN[@]}" --backend "$backend" --output_dir "results/m4/$backend"
done
cmp results/m4/cpu/h_final.asc results/m4/cuda/h_final.asc
cmp results/m4/cpu/h_max.asc results/m4/cuda/h_max.asc
cmp <(cut -d, -f1-4 results/m4/cpu/steps.csv) <(cut -d, -f1-4 results/m4/cuda/steps.csv)
echo "CPU e GPU identiche"

echo "== compute-sanitizer (memcheck, racecheck), 50 passi"
for tool in memcheck racecheck; do
    "${DOCKER[@]}" -w /work colata-build \
        /usr/local/cuda/bin/compute-sanitizer --tool "$tool" --error-exitcode 1 \
        /src/build/cuda-release/colata "${RUN[@]}" --backend cuda --steps 50 --output_dir results/m4/sanitizer \
        | tee "results/m4/$tool.txt"
done

echo "== prestazioni (build veloce)"
[ -f results/m4.csv ] || echo "gpu,backend,cells,steps,reduce_every,seconds_compute,mcups" > results/m4.csv
CELLS=$(awk 'NR<=2 { p = p ? p * $2 : $2 } END { print p }' data/reference/aspromonte/dem.asc)
# reduce_every 1 e 100: la differenza è il costo della riduzione (un thread per riga).
for backend in cpu cuda; do for every in 1 100; do
    "${DOCKER[@]}" colata-run "${RUN[@]}" --backend "$backend" --reduce_every "$every" --output_dir "results/m4/perf-$backend"
    awk -F, -v gpu="$GPU" -v backend="$backend" -v cells="$CELLS" -v every="$every" \
        'NR > 1 { steps = $1; s += $5 } END { printf "%s,%s,%d,%d,%d,%.6f,%.1f\n", gpu, backend, cells, steps, every, s, cells * steps / s / 1e6 }' \
        "results/m4/perf-$backend/steps.csv" >> results/m4.csv
done; done
cat results/m4.csv
echo "Copia results/ sul PC e spegni la macchina."