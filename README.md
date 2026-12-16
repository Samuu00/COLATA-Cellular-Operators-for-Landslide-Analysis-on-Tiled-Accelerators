# COLATA

Cellular Operators for Landslide Analysis on Tiled Accelerators: un simulatore di colate per il territorio
calabrese, costruito per [GeoSentinel](#integrazione-con-geosentinel), l'app per i sentieri montani della Calabria.

Dai a COLATA una zona (un DEM e i sentieri rasterizzati sulla stessa griglia) e un elenco di scenari, cioè possibili
sorgenti di colata. Lui le fa scorrere sul terreno e ti dice quali celle, e quindi quali tratti di sentiero,
vengono raggiunte, da quanti scenari e con quale spessore massimo di materiale. Il modello è un automa cellulare
della famiglia SCIDDICA (Università della Calabria). Il calcolo si distribuisce su più processi MPI, usa OpenMP sui
core della CPU e manda le celle su una o più GPU CUDA.

```mermaid
flowchart LR
    A[Segnalazione su GeoSentinel<br/>punto lon, lat] --> B[tools/: finestra dal DEM regionale<br/>+ sentieri rasterizzati]
    B --> C[scenari.csv<br/>classi di raggio e spessore]
    B --> D[dem.asc · trails.asc]
    C --> E((colata run))
    D --> E
    E --> F[reach_count.asc<br/>h_max_all.asc]
    E --> G[scenarios.csv<br/>sentieri toccati per scenario]
    F --> H[PostGIS di GeoSentinel]
    G --> H
```

**Indice:** [Cosa fa e cosa non fa](#cosa-fa-e-cosa-non-fa) · [Avvio rapido](#avvio-rapido) ·
[Il modello](#il-modello) · [Un passo a mano](#un-passo-di-calcolo-fatto-a-mano) · [Architettura](#architettura) ·
[Configurazione](#configurazione) · [Output](#output) · [Dati](#dati) · [Test](#test) ·
[Struttura del repository](#struttura-del-repository) · [GeoSentinel](#integrazione-con-geosentinel)

---

## Cosa fa e cosa non fa

| Fa | Non fa |
|---|---|
| Propaga colate su un DEM reale, passo dopo passo | Non è un sistema di allerta e non fa previsioni: non dice *quando* o *se* una colata avverrà |
| Per ogni cella conta quanti scenari la raggiungono (raggiungibilità) | Non dà probabilità: il conteggio dipende da come si scelgono le sorgenti, e le ipotesi sono dichiarate |
| Usa parametri calibrati su colate reali calabresi | Non modella l'innesco (suscettibilità, piogge): le sorgenti si scelgono con regole geometriche |

In un'app di sicurezza il rischio più grosso è leggere male il risultato. Per questo GeoSentinel lo presenta come
raggiungibilità sotto ipotesi dichiarate, mai come probabilità.

## Avvio rapido

Serve Linux: WSL2 Ubuntu 24.04 in locale, oppure il container `dev`. Lo stack è lo stesso del cloud. La GPU locale
può mancare, perché CUDA si compila anche senza.

```bash
# dipendenze (Ubuntu 24.04)
sudo apt install build-essential cmake ninja-build openmpi-bin libopenmpi-dev python3-numpy
# per compilare CUDA: cuda-nvcc-13-3 e cuda-cudart-dev-13-3 dal repository NVIDIA

# build e test su CPU
cmake --preset cpu-release && cmake --build --preset cpu-release && ctest --preset cpu-release

# caso di regressione (zona pilota) con 4 processi da 3 thread su CPU; senza --bind-to none OpenMPI lega
# ogni processo a un core e i suoi thread se lo contendono
mpirun -np 4 --bind-to none build/cpu-release/colata run --config config/reference.cfg --threads 3
```

Su una macchina con GPU NVIDIA (un processo per GPU):

```bash
docker build -f docker/Dockerfile --target run -t colata-run .
docker run --rm --gpus all -v "$PWD/data:/work/data" colata-run \
    mpirun -np <numero_gpu> colata run --config config/pilota.cfg --backend cuda --mode scenarios
```

<details>
<summary><b>Quale preset uso?</b></summary>

| Preset | A cosa serve |
|---|---|
| `cpu-debug` | sviluppo quotidiano, asserzioni attive |
| `cpu-release` | misure e corse su CPU |
| `cpu-verify`, `cuda-verify` | build di verifica: niente FMA, somme in ordine fisso, confronto CPU/GPU byte per byte |
| `cuda-release` | backend CUDA veloce; `CMAKE_CUDA_ARCHITECTURES` va fissato sulla GPU di destinazione (niente `native`) |

Opzioni CMake utili: `COLATA_REAL=double|float` (default `double`), `COLATA_CUDA_AWARE_MPI=ON` per passare i buffer
della GPU direttamente a MPI dove l'installazione lo supporta.
</details>

## Il modello

La griglia è quadrata, alla risoluzione del DEM, con vicinato di von Neumann (la cella e i suoi 4 vicini). Ogni
cella ha la quota `z`, lo spessore del detrito `h` e i deflussi `o[0..3]` verso nord, ovest, est e sud. A ogni passo
agiscono due processi elementari:

1. σ1, deflussi: il materiale oltre lo spessore di aderenza `p_ε` si distribuisce verso i vicini più bassi con
   l'algoritmo di minimizzazione delle differenze di Di Gregorio e Serra, smorzato dal rilassamento `p_r`.
2. σ2, spessore: `h' = h − Σ uscenti + Σ entranti`.

```mermaid
flowchart TD
    S0[stato al passo t: z, h] --> S1["σ1 computeOutflows<br/>ogni cella scrive sempre i suoi 4 deflussi"]
    S1 --> S2["σ2 updateThickness<br/>ogni cella legge gli entranti dai vicini (gather)"]
    S2 --> S3[aggiorna hMax · swap h, hNext]
    S3 --> Q{deflusso totale < ε<br/>o passi finiti?}
    Q -- no --> S0
    Q -- sì --> OUT[mappa di invasione hMax]
```

Lo spessore della sorgente si sottrae dalla quota all'inizio. Le celle fuori dal dominio o `nodata` sono vicini non
validi: il dominio non è toroidale, e una colata che tocca il bordo della zona viene segnalata.

La massa si conserva esattamente. Il risultato è deterministico: stesso output con 1 o più processi e, nella build
di verifica, su CPU e GPU. Lo garantiscono tre scelte: σ1 scrive sempre tutti i deflussi (zeri compresi), σ2 somma
gli entranti in un ordine fisso senza operazioni atomiche, e la build di verifica spegne le FMA. I parametri `p_r` e
`p_ε` vengono dalla calibrazione sulle colate di Scilla; equazioni e fonti sono in `docs/model.md`, calibrazione e
limiti in `docs/validation.md`.

<details>
<summary><b>L'algoritmo di minimizzazione, passo per passo</b></summary>

1. `m = h₀ − p_ε` è il materiale che può uscire; `u₀ = z₀ + p_ε` per il centro e `uₙ = zₙ + hₙ` per i vicini.
2. All'inizio tutte le celle valide sono candidate. Si calcola `media = (m + Σ uᵢ delle candidate) / numero di
   candidate` e si eliminano le candidate con `uᵢ ≥ media`. Si ripete finché un giro non elimina nessuno.
3. Ogni vicino rimasto riceve `fₙ = (media − uₙ) · p_r`; gli eliminati ricevono zero. Se per arrotondamento il totale
   supera `m`, i deflussi si scalano per non superarlo.

Se `h₀ ≤ p_ε` la cella non perde niente. Il codice è `computeOutflows` in
[`include/colata/Model.hpp`](include/colata/Model.hpp): una funzione `COLATA_HD` pura, la stessa per CPU e GPU.
</details>

## Un passo di calcolo fatto a mano

Prima di fidarti del simulatore, prova a fare un passo da solo. Cella centrale con `z₀ = 10`, `h₀ = 2`, e parametri
`p_ε = 0,5`, `p_r = 0,5`.

```
              N: z=11, h=0
                  │
 W: z=9, h=0 ── [ z=10, h=2 ] ── E: z=8, h=0,5
                  │
              S: fuori dal dominio (non valido)
```

Quanto materiale va a ovest e quanto a est? Fai il conto, poi apri la soluzione.

<details>
<summary><b>Soluzione</b></summary>

- `m = 2 − 0,5 = 1,5`; `u₀ = 10,5`, `u_N = 11`, `u_W = 9`, `u_E = 8,5`. Sud non è candidato.
- Giro 1: `media = (1,5 + 10,5 + 11 + 9 + 8,5) / 4 = 10,125`. Escono centro (10,5) e nord (11).
- Giro 2: `media = (1,5 + 9 + 8,5) / 2 = 9,5`. Nessuno ha `u ≥ 9,5`: ci si ferma.
- Deflussi: `f_W = (9,5 − 9) · 0,5 = 0,25`, `f_E = (9,5 − 8,5) · 0,5 = 0,5`, nord e sud zero.
- σ2: la cella scende a `h = 2 − 0,75 = 1,25`, più quello che le arriva dai vicini.

Questo è uno dei casi calcolati a mano in `tests/unit/minimization_test.cpp`.
</details>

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

Il modello si scrive una volta sola. Ogni processo elementare è una funzione `__host__ __device__` su una cella, e
due lanciatori sottili la eseguono: un ciclo OpenMP e un kernel CUDA. Il backend si sceglie a tempo di compilazione
con un concept C++20 (`ModelBackend`), senza funzioni virtuali. Così lo stesso codice si prova sul portatile e gira
sulla GPU.

Ci sono due modi di parallelismo, per due problemi diversi:

<details>
<summary><b>Modo scenari (ensemble): il caso d'uso principale</b></summary>

Il rank `r` prende gli scenari con `i % P == r` e li simula tutti sulla zona intera. Non c'è halo e non c'è
comunicazione durante il calcolo, quindi scala quasi linearmente. Per ogni scenario la quota resta sulla GPU e si
ricarica solo lo spessore iniziale. Alla fine:

- `MPI_Reduce(MPI_SUM)` di `reach_count`: sono interi, quindi la somma è esatta e deterministica;
- `MPI_Reduce(MPI_MAX)` di `h_max_all`;
- `MPI_Gatherv` delle righe del CSV per scenario, ordinate per `id` sul rank 0.

Serve per le segnalazioni (poche classi di raggio e spessore) e per la calibrazione (una griglia di `p_r` e `p_ε`).
</details>

<details>
<summary><b>Modo dominio: una simulazione troppo grande per una GPU</b></summary>

Il dominio si taglia a strisce di righe, una per rank, con una riga di halo sopra e sotto. In row-major le righe di
halo sono contigue, quindi non serve impacchettarle. A ogni passo:

```mermaid
sequenceDiagram
    participant A as rank r-1
    participant B as rank r
    participant C as rank r+1
    B->>A: halo di h (MPI_Sendrecv)
    B->>C: halo di h
    Note over B: σ1 su tutte le righe locali
    B->>A: deflussi verso nord della prima riga
    B->>C: deflussi verso sud dell'ultima riga
    Note over B: σ2, hMax, swap(h, hNext)
    Note over A,C: ogni reduceEvery passi: MPI_Allreduce di massa e deflusso totale
```

La quota `z` si scambia una volta sola all'inizio. Con più GPU le righe di bordo si calcolano su uno stream mentre
l'interno va su un altro e MPI scambia l'halo. Il percorso standard passa dalla memoria dell'host (pinned); con
`COLATA_CUDA_AWARE_MPI=ON` MPI riceve direttamente i puntatori della GPU.

Il caso tipico è la Calabria intera a 10 m: un riquadro di 337 milioni di celle, 164 milioni valide, circa 2,7 GB
per ogni griglia in `double`.
</details>

Ogni processo MPI usa una GPU, scelta con il rank locale al nodo (`MPI_Comm_split_type` con
`MPI_COMM_TYPE_SHARED`) prima di qualsiasi altra chiamata CUDA.

## Configurazione

Un file `chiave = valore` (`#` inizia un commento); gli argomenti `--chiave=valore` sulla riga di comando vincono
sul file. I percorsi relativi del file si risolvono rispetto alla sua cartella, quelli da riga di comando rispetto
alla cartella corrente. Chiavi sconosciute, numeri non validi o chiavi obbligatorie mancanti fermano la corsa con un
errore che dice quale chiave.

```ini
# config/pilota.cfg
dem        = ../data/zones/aspromonte/dem.asc
trails     = ../data/zones/aspromonte/trails.asc
mode       = scenarios
scenarios  = ../data/zones/aspromonte/scenarios.csv
output_dir = ../results/aspromonte
steps      = 4000
p_r        = <dalla calibrazione>
p_epsilon  = <dalla calibrazione>
```

Gli scenari sono un CSV nel sistema di riferimento del DEM. Se `p_r` e `p_epsilon` sono vuoti si usano quelli della
configurazione (i numeri qui sotto, come `steps` sopra, sono solo di esempio):

```csv
id,x,y,radius,thickness,p_r,p_epsilon
0,580120,4227350,20,1.0,,
1,580120,4227350,40,2.0,,
```

<details>
<summary><b>Tutte le opzioni</b></summary>

| Chiave | Significato |
|---|---|
| `dem` | griglia ESRI ASCII delle quote |
| `trails` | griglia 0/1 dei sentieri, allineata al DEM |
| `mode` | `scenarios` oppure `domain` |
| `scenarios` | solo modo scenari: CSV degli scenari |
| `source` | solo modo dominio: griglia dello spessore iniziale |
| `output_dir` | dove scrivere griglie e CSV |
| `steps` | numero massimo di passi |
| `stop_outflow_epsilon` | ci si ferma prima se il deflusso totale di un passo scende sotto questa soglia |
| `reduce_every` | ogni quanti passi si calcolano massa, deflusso e celle attive |
| `snapshot_every` | ogni quanti passi si salva lo stato (0 = mai) |
| `threads` | thread OpenMP per processo (0 = default del runtime: `OMP_NUM_THREADS` o tutti i core; massimo 1024). Con `mpirun -np P` conviene P × threads ≤ core e `--bind-to none`. Con tutti i thread SMT conviene `OMP_PLACES=cores`; evitare `OMP_WAIT_POLICY=passive` |
| `reach_threshold` | una cella è raggiunta se `hMax` supera questa soglia |
| `p_r`, `p_epsilon` | parametri del modello |
</details>

## Output

| File | Modo | Contenuto |
|---|---|---|
| `reach_count.asc` | scenari | per ogni cella, quanti scenari la raggiungono |
| `h_max_all.asc` | scenari | spessore massimo su tutti gli scenari |
| `scenarios.csv` | scenari | `id, steps, final_mass, invaded_cells, trail_cells_hit, touched_border, seconds` |
| `steps.csv` | dominio | `step, mass, total_outflow, active_cells, seconds_compute, seconds_halo` |
| `h_final.asc`, `h_max.asc` | dominio | spessore finale e massimo per cella (nodata sempre -9999) |
| `h_NNNNNN.asc` | dominio | lo spessore ogni `snapshot_every` passi |

Se uno scenario ha `touched_border = 1`, la finestra era troppo stretta: si allarga e si rilancia. Per aprire le
griglie in QGIS con il sistema di riferimento giusto c'è `tools/to_geotiff.sh`.

## Dati

Solo dati aperti, fuori dal repository (`data/` è in `.gitignore`). Ogni dataset è descritto in
[`docs/data.md`](docs/data.md) con fonte, licenza, sistema di riferimento e comandi per riprodurlo. Tutto sta in
EPSG:32633 (UTM 33N, celle quadrate in metri), così il simulatore non riproietta mai.

- DEM: [TINITALY 1.1](https://doi.org/10.13127/tinitaly/1.1), 10 m (INGV, CC BY 4.0), riproiettato una volta in un
  DEM regionale della Calabria.
- Sentieri: relazioni `route=hiking` di OpenStreetMap, esportate da GeoSentinel (© OpenStreetMap contributors, ODbL).
- Frane reali: inventario IFFI di ISPRA e letteratura sulle colate di Scilla.

Il simulatore legge solo griglie ESRI ASCII e un CSV. Tutta la geografia (ritagli, riproiezioni, rasterizzazione dei
sentieri) sta negli strumenti in `tools/`, che usano GDAL dentro un container.

<details>
<summary><b>Preparare la zona pilota (Aspromonte, 26 sentieri, 6,8 milioni di celle)</b></summary>

```bash
python3 tools/export_trails.py <R__calabria_osm.sql> data/trails/aspromonte.geojson 15.92 38.16 12
cd data && ../tools/make_zone.sh aspromonte trails/aspromonte.geojson 1500 dem/tinitaly/e4*/e4*_s10/e4*_s10.tif
```

`export_trails.py` prende i sentieri entro 12 km dal punto (15,92 E, 38,16 N). `make_zone.sh` ritaglia il DEM sul
riquadro dei sentieri allargato di 1500 m, allineato alla griglia di 10 m, e scrive `dem.asc` e `trails.asc` in
`data/zones/aspromonte/`.
</details>

<details>
<summary><b>Simulare una segnalazione</b></summary>

1. `tools/make_window.sh` ritaglia dal DEM regionale una finestra attorno al punto segnalato, più larga verso valle,
   e rasterizza i sentieri sulla stessa griglia.
2. `tools/make_scenarios.py` genera le classi di raggio e spessore centrate sul punto. Se la segnalazione porta
   un'estensione, il raggio si prende da lì.
3. `colata run --mode scenarios` produce i conteggi e la tabella dei sentieri toccati.
</details>

## Test

La correttezza del modello si controlla prima delle prestazioni. CTest raggruppa i test per etichetta:

| Etichetta | Cosa controlla | Dove gira |
|---|---|---|
| `unit` | minimizzazione su 6 casi calcolati a mano; massa conservata (errore relativo < 1e-12 a ogni passo); piano inclinato (la colata scende e non risale); conca (il materiale si ferma dentro); simmetria; I/O ESRI ASCII; configurazione | ovunque |
| `mpi` | halo, determinismo con 1, 2, 3 e 4 processi (uguale al seriale bit per bit), conteggi degli scenari uguali con qualsiasi numero di rank, uscite dell'eseguibile identiche con `-np 1..4` | ovunque, via `mpirun` (OpenMPI) |
| `gpu` | CPU e GPU danno lo stesso risultato; `compute-sanitizer` pulito | solo dove c'è una GPU |
| `regression` | un caso sintetico contro il golden versionato in `tests/regression/synthetic/`; la zona pilota contro quello in `data/reference/`, saltata se i dati mancano | ovunque; la zona pilota dove ci sono i dati |

```bash
ctest --preset cpu-debug -L unit        # solo i test veloci
ctest --preset cpu-verify               # tutto, nella build deterministica
```

La CI su GitHub Actions compila e lancia i test nei preset `cpu-debug` e `cpu-verify`, e costruisce l'immagine
Docker compilando anche CUDA.

## Struttura del repository

<details>
<summary><b>Dove sta cosa</b></summary>

```
include/colata/
  Real.hpp           Real (double o float da CMake), COLATA_HD
  Grid.hpp           striscia locale con halo, indice di cella
  Neighborhood.hpp   ordine fisso dei vicini: 0 nord, 1 ovest, 2 est, 3 sud; opposite(n) = 3 - n
  Model.hpp          il modello: computeOutflows (σ1), updateThickness (σ2)
  Backend.hpp        concept ModelBackend; CpuBackend.hpp, CudaBackend.cuh
  Decomposition.hpp  strisce di righe per rank
  Halo.hpp           scambio dell'halo (host staging o CUDA-aware)
  AsciiGrid.hpp      lettura e scrittura ESRI ASCII
  Config.hpp         chiave = valore + argomenti
  Scenario.hpp       CSV degli scenari, sorgente → spessore iniziale
  Metrics.hpp        massa, deflusso, celle attive, tempi → CSV
  Simulation.hpp     runDomain e runScenarios, template sul backend
src/                 implementazioni, CudaBackend.cu, main.cpp
tests/               unit/, mpi/, gpu/, regression/
tools/               preparazione dei dati, confronto di griglie, metrica delle impronte, grafici
config/              pilota.cfg, calibrazione.cfg
docker/              immagini dev, build e run
docs/                MASTER_PLAN, PIANO_OPERATIVO, data, model, validation, performance, adr/
```
</details>

| Ambito | Tecnologia |
|---|---|
| Linguaggi | C++20, CUDA 13 |
| Parallelismo | MPI (OpenMPI) tra processi, OpenMP sui core, CUDA sulle GPU NVIDIA |
| Build | CMake ≥ 3.28 con il linguaggio CUDA nativo, Ninja, preset in `CMakePresets.json` |
| Test | GoogleTest (versione e hash fissati), CTest |
| Ambiente | WSL2 Ubuntu 24.04 + GCC 13 in locale; Docker (`nvidia/cuda` 13.3) uguale in locale e in cloud |
| Profilazione | Nsight Systems, Nsight Compute, `compute-sanitizer` |
| Dati geografici | GDAL 3.11 (solo negli strumenti), Python 3 + numpy |
| Integrazione | PostgreSQL/PostGIS di GeoSentinel |

Le misure di scalabilità (speedup, efficienza, macchine, costi) sono in `docs/performance.md`. Le decisioni di
progetto sono numerate (D1, D2, …) in [`docs/MASTER_PLAN.md`](docs/MASTER_PLAN.md); quelle nuove diventano un ADR in
`docs/adr/`. Contratti e fasi di lavoro sono in [`docs/PIANO_OPERATIVO.md`](docs/PIANO_OPERATIVO.md).

## Integrazione con GeoSentinel

GeoSentinel inserisce un job con zona, versione dei sentieri e parametri. COLATA lo esegue e restituisce le mappe
di raggiungibilità e i tratti di sentiero raggiunti; l'incrocio con i sentieri si fa in PostGIS. Una segnalazione è
utile se la risposta arriva in secondi o minuti, e il tempo di risposta si misura.

## Riconoscimenti

- Lo schema del modello si ispira a SCIDDICA (Università della Calabria) e all'algoritmo di minimizzazione delle
  differenze di Di Gregorio e Serra.
- DEM: Tarquini S. et al. (2023), *TINITALY, a digital elevation model of Italy with a 10 meters cell size
  (Version 1.1)*, INGV, [doi:10.13127/tinitaly/1.1](https://doi.org/10.13127/tinitaly/1.1), CC BY 4.0.
- Sentieri: © OpenStreetMap contributors, ODbL.
- Frane: inventario IFFI, ISPRA, CC BY-SA 4.0.

## Licenza

Da definire.
