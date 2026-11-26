# COLATA

**Cellular Operators for Landslide Analysis on Tiled Accelerators**: simulatore di colate per il territorio
calabrese, costruito per [GeoSentinel](#integrazione-con-geosentinel), l'app per i sentieri montani della Calabria.

Per ogni zona di sentieri COLATA simula molte colate possibili che partono dai versanti a monte e calcola **quali
tratti di sentiero possono essere raggiunti**, da quante sorgenti e con che spessore di materiale. Il modello è un
automa cellulare ispirato alla famiglia **SCIDDICA** (Università della Calabria). Il calcolo è distribuito su più
processi MPI, usa OpenMP sui core della CPU e delega le celle a una o più GPU CUDA.

> **Stato:** M0 (ambiente, build e dati) quasi chiusa. Il simulatore non è ancora scritto; la roadmap è
> [più sotto](#roadmap).

---

## Cosa fa, e cosa non fa

| Fa | Non fa |
|---|---|
| Propaga colate su un DEM reale, passo dopo passo | **Non è un sistema di allerta** né una previsione: non dice *quando* o *se* una colata avverrà |
| Per ogni cella conta quanti scenari la raggiungono (raggiungibilità) | **Non dà probabilità**: il conteggio dipende da come si scelgono le sorgenti, e le ipotesi sono dichiarate |
| Calibra i parametri su colate reali calabresi | Non modella l'innesco (suscettibilità, piogge): le sorgenti si scelgono con regole geometriche |

Per un'app di sicurezza il rischio maggiore è leggere male il risultato. GeoSentinel deve presentarlo come
**raggiungibilità sotto ipotesi dichiarate**.

## Il modello

Si parte dallo schema di **SCIDDICA-T**: griglia quadrata alla risoluzione del DEM e vicinato di von Neumann. Per
ogni cella ci sono quota `z`, spessore del detrito `h` e deflussi verso i 4 vicini. A ogni passo agiscono due
processi elementari:

1. **σ1 – deflussi:** il materiale oltre lo spessore di aderenza `p_ε` si distribuisce verso i vicini più bassi con
   l'algoritmo di minimizzazione delle differenze (Di Gregorio e Serra), smorzato dal rilassamento `p_r`;
2. **σ2 – spessore:** `h' = h − Σ uscenti + Σ entranti`.

La massa si conserva esattamente. Il risultato è **deterministico**: stesso output con 1 o più processi, e su CPU e
GPU nella build di verifica. Lo garantiscono somme in ordine fisso, niente operazioni atomiche e niente FMA. I
parametri `p_r` e `p_ε` si calibrano confrontando le impronte simulate con quelle di colate reali (Scilla 2001 e
2005). Equazioni e fonti saranno in `docs/model.md`.

## Architettura

```
                     mpirun -np P   (P = numero di GPU; in locale P processi CPU)
   ┌──────────────────────────┬──────────────────────────┬─────────────┐
   │ rank 0                   │ rank 1                   │ … rank P-1  │
   │ OpenMP: I/O, backend CPU │                          │             │
   │ CUDA:   GPU locale       │ GPU locale               │ GPU locale  │
   └──────────────────────────┴──────────────────────────┴─────────────┘
     modo scenari:  ogni rank simula scenari diversi sulla zona intera → somma dei conteggi a fine corsa
     modo dominio:  ogni rank ha una striscia di righe + 1 riga di halo → scambio MPI a ogni passo
```

- **Il modello si scrive una sola volta.** Ogni processo è una funzione `__host__ __device__` su una cella, eseguita
  da due lanciatori sottili: un ciclo OpenMP e un kernel CUDA. Lo stesso codice si prova sulla CPU di sviluppo e
  gira sulla GPU.
- **Due modi di parallelismo.** Il modo *scenari* (ensemble) è il caso d'uso principale: centinaia di colate
  indipendenti, nessuna comunicazione durante il calcolo, scala quasi linearmente. Il modo *dominio* divide una
  simulazione troppo grande per una GPU: la Calabria a 10 m sono circa 150 milioni di celle.
- **Un rank MPI per GPU.** I bordi si scambiano passando dalla memoria dell'host; MPI CUDA-aware è un interruttore che
  si accende dove c'è.

## Stack tecnologico

| Ambito | Tecnologia |
|---|---|
| Linguaggi | **C++20**, **CUDA 13** |
| Parallelismo | **MPI** (OpenMPI) tra processi, **OpenMP** sui core, **CUDA** sulle GPU NVIDIA |
| Build | **CMake ≥ 3.28** con il linguaggio CUDA nativo, **Ninja**, preset in `CMakePresets.json` |
| Test | **GoogleTest** (versione e hash fissati), **CTest** con etichette `unit`, `mpi`, `gpu`, `regression` |
| Ambiente | **WSL2 Ubuntu 24.04** + GCC 13 in locale; **Docker** (`nvidia/cuda` 13.3) uguale in locale e in cloud |
| Profilazione | Nsight Systems, Nsight Compute, `compute-sanitizer` (sulle GPU in cloud) |
| Dati geografici | **GDAL** 3.11 (immagine ufficiale, solo negli strumenti), Python 3 + numpy; il simulatore legge solo griglie ESRI ASCII |
| CI | GitHub Actions: build e test CPU, build dell'immagine Docker con compilazione CUDA |
| Integrazione | PostgreSQL/PostGIS di GeoSentinel (da M9) |

## Compilare e provare

Lo sviluppo si fa in **WSL2 Ubuntu** (o nel container `dev`), con lo stesso stack del cloud. La GPU locale può
mancare: CUDA si compila anche senza.

```bash
# dipendenze (Ubuntu 24.04)
sudo apt install build-essential cmake ninja-build openmpi-bin libopenmpi-dev python3-numpy
# toolkit CUDA solo per compilare: cuda-nvcc-13-3 e cuda-cudart-dev-13-3 dal repository NVIDIA

cmake --preset cpu-debug && cmake --build --preset cpu-debug && ctest --preset cpu-debug
cmake --preset cuda-release && cmake --build --preset cuda-release
```

| Preset | A cosa serve |
|---|---|
| `cpu-debug`, `cpu-release` | sviluppo e misure su CPU |
| `cpu-verify`, `cuda-verify` | build di verifica: niente FMA, confronto CPU/GPU byte per byte |
| `cuda-release` | backend CUDA (`CMAKE_CUDA_ARCHITECTURES` va fissato sulla GPU di destinazione) |

Con Docker (lo stage `build` esegue i test CPU e compila CUDA; `run` è l'immagine per le macchine con GPU):

```bash
docker build -f docker/Dockerfile --target run -t colata-run .
docker run --rm --gpus all -v "$PWD/data:/work/data" colata-run --config …   # su una macchina con GPU NVIDIA
```

## Dati

Solo dati aperti, fuori dal repository (`data/` è in `.gitignore`). Ogni dataset è descritto in
[`docs/data.md`](docs/data.md) con fonte, licenza, sistema di riferimento e comandi per riprodurlo.

- **DEM:** [TINITALY 1.1](https://doi.org/10.13127/tinitaly/1.1), 10 m (INGV, CC BY 4.0), riproiettato in EPSG:32633.
- **Sentieri:** relazioni `route=hiking` di OpenStreetMap, esportate da GeoSentinel (© OpenStreetMap contributors, ODbL).
- **Frane reali:** inventario IFFI di ISPRA e letteratura sulle colate di Scilla.

La zona pilota è l'**Aspromonte** attorno a Montalto: 26 sentieri, 6,8 milioni di celle. Per prepararla:

```bash
python3 tools/export_trails.py <R__calabria_osm.sql> data/trails/aspromonte.geojson 15.92 38.16 12
cd data && ../tools/make_zone.sh aspromonte trails/aspromonte.geojson 1500 dem/tinitaly/e4*/e4*_s10/e4*_s10.tif
```

## Roadmap

| | Milestone |
|---|---|
| M0 | Ambiente, build, Docker, CI, dati e zona pilota |
| M1 | Versione seriale su CPU, corretta (casi a mano, conservazione della massa, casi sintetici) |
| M2 | OpenMP |
| M3 | MPI: modo scenari e modo dominio, determinismo con 1–4 processi |
| M4 | Prima GPU (cloud): stesso risultato della CPU, `compute-sanitizer` pulito |
| M5 | Più GPU: staging dell'halo, CUDA-aware MPI, sovrapposizione calcolo/comunicazione |
| M6 | Ottimizzazioni misurate (rettangolo attivo, fusione dei kernel, `float` contro `double`) |
| M7 | Calibrazione su colate reali calabresi |
| M8 | Scenari sui sentieri e mappe di raggiungibilità |
| M9 | Integrazione con GeoSentinel |
| M10 | Scalabilità in cloud e relazione sulle prestazioni |
| M11 | Estensioni del modello (facoltative) |

Decisioni, architettura e checkpoint sono in [`docs/MASTER_PLAN.md`](docs/MASTER_PLAN.md). Struttura, contratti e
fasi di lavoro sono in [`docs/PIANO_OPERATIVO.md`](docs/PIANO_OPERATIVO.md).

## Integrazione con GeoSentinel

GeoSentinel inserisce un job (zona, versione dei sentieri, parametri). COLATA lo esegue e restituisce le mappe di
raggiungibilità e i tratti di sentiero raggiunti. L'incrocio con i sentieri avviene in PostGIS. Il contratto si
definisce in M9.

## Riconoscimenti

- Lo schema del modello si ispira a SCIDDICA (Università della Calabria) e all'algoritmo di minimizzazione delle
  differenze di Di Gregorio e Serra.
- DEM: Tarquini S. et al. (2023), *TINITALY, a digital elevation model of Italy with a 10 meters cell size
  (Version 1.1)*, INGV, [doi:10.13127/tinitaly/1.1](https://doi.org/10.13127/tinitaly/1.1), CC BY 4.0.
- Sentieri: © OpenStreetMap contributors, ODbL.

## Licenza

Da definire.
