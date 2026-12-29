# COLATA — Piano operativo

Struttura del progetto, file con i contratti (firme) e fasi di lavoro. Decisioni e milestone sono nel
[`MASTER_PLAN.md`](MASTER_PLAN.md); qui la numerazione delle fasi segue le milestone (M0–M11).
**Il codice lo scrivi tu**; le firme sono contratti, i nomi si possono cambiare se si aggiorna il piano.

---

## 1. Struttura del repository

```
COLATA/
├── CMakeLists.txt              # ✅ project(COLATA LANGUAGES CXX [CUDA]), opzioni, target, CTest
├── CMakePresets.json           # ✅ cpu-debug, cpu-release, cpu-verify, cuda-release, cuda-verify
├── README.md                   # cos'è, come si compila e si lancia (in locale e in cloud)
├── .gitignore                  # ✅ build/, data/, results/
├── .github/workflows/ci.yml    # ✅ cpu: preset debug e verify con ctest; docker: immagine run (test CPU + build CUDA)
├── .dockerignore               # ✅ build/, data/, results/, .git/
├── docker/
│   ├── Dockerfile              # ✅ stage "dev" (CUDA devel + GCC + OpenMPI), "build" (test), "run" (CUDA runtime)
│   └── README.md               # come costruire e lanciare le immagini, in locale e in cloud
├── config/
│   ├── pilota.cfg              # zona pilota: dem, trails, scenarios, steps, p_r, p_epsilon, output…
│   ├── reference.cfg           # ✅ caso di regressione (golden di M1)
│   └── calibrazione.cfg        # evento di calibrazione: dem, source, griglia di parametri
├── include/colata/
│   ├── Real.hpp                # using Real (double/float da CMake), COLATA_HD = __host__ __device__ o vuoto
│   ├── Grid.hpp                # dimensioni, halo, indice di cella, offset delle righe del rank
│   ├── Params.hpp              # struct ModelParams { Real p_r, p_epsilon; }
│   ├── Neighborhood.hpp        # von Neumann: offset dei 4 vicini, indice del deflusso opposto
│   ├── Model.hpp               # funzioni di cella COLATA_HD: computeOutflows, updateThickness
│   ├── Fields.hpp              # puntatori grezzi ai campi (z, h, h_next, o[4], hMax) passati ai lanciatori
│   ├── Backend.hpp             # requisiti dei backend (concept C++20)
│   ├── CpuBackend.hpp          # buffer std::vector + lanciatori OpenMP
│   ├── CudaBackend.cuh         # buffer device + lanciatori CUDA (solo se COLATA_WITH_CUDA)
│   ├── Decomposition.hpp       # strisce di righe per rank; scenari per rank
│   ├── Halo.hpp                # scambio dell'halo (host staging / CUDA-aware)
│   ├── DeviceSelect.hpp        # rank locale → GPU
│   ├── AsciiGrid.hpp           # lettura/scrittura ESRI ASCII grid
│   ├── Config.hpp              # parsing key=value + argomenti
│   ├── Scenario.hpp            # scenario (sorgente + parametri), lettura del CSV, sorgente → spessore iniziale
│   ├── Metrics.hpp             # massa, deflusso totale, celle attive, tempi → CSV
│   └── Simulation.hpp          # ciclo dei passi, runDomain e runScenarios, template sul backend
├── src/
│   ├── AsciiGrid.cpp
│   ├── Config.cpp
│   ├── Scenario.cpp
│   ├── Decomposition.cpp
│   ├── Halo.cpp                # MPI_Sendrecv sulle righe di bordo
│   ├── DeviceSelect.cpp
│   ├── CudaBackend.cu          # kernel σ1, σ2, riduzioni, copie dell'halo
│   ├── Metrics.cpp
│   └── main.cpp                # ✅ colata run --config … (mode = domain) → --backend cpu|cuda in M4, mode = scenarios in M3
├── tests/
│   ├── unit/                   # GoogleTest, senza MPI né GPU
│   │   ├── minimization_test.cpp
│   │   ├── model_cell_test.cpp
│   │   ├── synthetic_test.cpp  # piano inclinato, conca, simmetria (su griglie piccole generate nel test)
│   │   ├── ascii_grid_test.cpp
│   │   ├── scenario_test.cpp
│   │   ├── decomposition_test.cpp
│   │   ├── config_test.cpp
│   │   └── cli_test.cpp        # l'eseguibile vero, dal config alle griglie
│   ├── mpi/                    # lanciati da CTest con mpirun -np 1, 2, 3, 4
│   │   ├── halo_test.cpp
│   │   ├── determinism_test.cpp
│   │   └── scenarios_test.cpp  # conteggi uguali con qualsiasi numero di rank
│   ├── gpu/host_cuda/          # finto runtime CUDA: CudaBackend.cu provato senza GPU (etichetta "gpu_host");
│   │                           # i test "gpu" (GPU vera) sono mpi/mpi_test.cpp compilato con COLATA_TEST_CUDA
│   └── regression/
│       └── pilota_test.cpp     # confronto con il golden in data/reference/ (saltato se i dati mancano)
├── tools/
│   ├── make_reference.py       # ✅ ritaglio del DEM + sorgente a disco per il golden
│   ├── make_synthetic.py       # piano inclinato, cono, conca, dominio grande per lo scaling
│   ├── compare_grids.py        # differenza massima, celle diverse, uguaglianza byte per byte
│   ├── footprint_score.py      # impronta simulata contro impronta reale (metrica di M7)
│   ├── export_trails.py        # ✅ sentieri dal seed di GeoSentinel (entro un raggio da un punto) → GeoJSON
│   ├── make_zone.sh            # ✅ ritaglio del DEM attorno ai sentieri + margine, riproiezione, raster dei sentieri
│   ├── make_window.sh          # punto segnalato → finestra dal DEM regionale + sentieri rasterizzati (M8)
│   ├── make_scenarios.py       # classi di raggio e spessore sul punto segnalato → CSV di scenari
│   ├── dem_prep.sh             # GeoTIFF → ESRI ASCII con gdal_translate in un container
│   ├── to_geotiff.sh           # output → GeoTIFF con il sistema di riferimento del DEM
│   └── plot_scaling.py         # grafici di speedup ed efficienza da results/*.csv
├── scripts/
│   ├── run_local.sh            # build + mpirun sul Ryzen (backend CPU)
│   ├── run_cloud.sh            # su una macchina GPU: docker run --gpus all … mpirun -np <GPU>
│   └── bench.sh                # serie di esecuzioni per le misure (M10)
├── data/                       # NON in git: dem/, iffi/, trails/, zones/, events/, reference/, synthetic/
├── results/                    # NON in git: CSV delle metriche, profili Nsight, output
└── docs/
    ├── MASTER_PLAN.md          # (questo piano e il master plan si spostano qui alla creazione del repo)
    ├── PIANO_OPERATIVO.md
    ├── data.md                 # ogni dataset: fonte, licenza, data di download, risoluzione, sistema di riferimento
    ├── model.md                # equazioni del modello e delle estensioni, con le fonti
    ├── validation.md           # test, calibrazione, metrica, limiti dichiarati
    ├── performance.md          # misure, grafici, macchine, costi
    └── adr/                    # una decisione nuova → un ADR
```

**Target CMake:**
| Target | Tipo | Dipende da | Note |
|---|---|---|---|
| `colata_core` | libreria statica | OpenMP, MPI::MPI_CXX | tutto tranne `CudaBackend.cu` e `main.cpp` |
| `colata_cuda` | libreria statica | `colata_core`, runtime CUDA | solo con `COLATA_WITH_CUDA=ON` |
| `colata` | eseguibile | `colata_core` (+ `colata_cuda`) | `main.cpp` |
| `colata_tests_*` | eseguibili di test | GoogleTest (FetchContent) | registrati in CTest con etichette `unit`, `mpi`, `gpu`, `regression` |

**Opzioni CMake:** `COLATA_WITH_CUDA` (OFF in locale), `COLATA_REAL=double|float`, `COLATA_VERIFY` (accende
`-ffp-contract=off` e `--fmad=false`), `COLATA_CUDA_AWARE_MPI` (OFF), `CMAKE_CUDA_ARCHITECTURES` (obbligatoria con CUDA,
nessun default `native`; oggi `80` come segnaposto).

---

## 2. Contratti

### 2.1 Tipi di base
```cpp
// Real.hpp
#if defined(__CUDACC__)
  #define COLATA_HD __host__ __device__ inline
#else
  #define COLATA_HD inline
#endif
using Real = COLATA_REAL_TYPE;                      // double di default

// Grid.hpp: dimensioni della striscia locale con 1 riga di halo sopra e sotto
struct Grid {
    int globalRows, cols;          // dominio intero
    int firstRow, localRows;       // righe di proprietà del rank (modo scenari: tutto il dominio)
    Real cellSize, nodata;         // nodata interno = lowest(Real), non quello del DEM (z − sorgente non può raggiungerlo)
    COLATA_HD int idx(int localRow, int col) const;  // localRow in [-1, localRows], memoria row-major con halo
    COLATA_HD bool isInside(int globalRow, int col) const;
};

// Params.hpp
struct ModelParams { Real p_r; Real p_epsilon; };   // valori dalla calibrazione (M7)

// Neighborhood.hpp: von Neumann, ordine fisso usato ovunque
//   0 = (-1,0) nord, 1 = (0,-1) ovest, 2 = (0,1) est, 3 = (1,0) sud
//   opposite(n) = 3 - n   (il deflusso del vicino n verso di me sta in o[opposite(n)] del vicino)
```

### 2.2 Funzioni di cella (il modello)
```cpp
// Model.hpp: pure, senza memoria globale; le usano sia la CPU sia la GPU
struct CellView { Real z0, h0; Real zN[4], hN[4]; bool validN[4]; };   // vicini fuori dominio o nodata → non validi
struct Outflows { Real o[4]; };

COLATA_HD Outflows computeOutflows(const CellView& c, const ModelParams& p);
//   h0 ≤ p_epsilon → tutti zero; altrimenti minimizzazione delle differenze (MASTER_PLAN §2.1), poi * p_r.
//   Scrive SEMPRE i 4 valori (D7): niente reset.

COLATA_HD Real updateThickness(Real h0, const Real outgoing[4], const Real incoming[4]);
//   h0 - Σ outgoing + Σ incoming, sommati nell'ordine 0,1,2,3 (determinismo).
```

### 2.3 Campi e backend
```cpp
// Fields.hpp: puntatori grezzi, validi sull'host (CPU) o sul device (CUDA)
struct Fields { const Real* z; const Real* h; Real* hNext; Real* o[4]; Real* hMax; };

// Backend.hpp
template <class B>
concept ModelBackend = requires(B b, const Grid& g, const ModelParams& p) {
    { b.upload(/*z, h host*/) };
    { b.computeOutflows(g, p, /*rowBegin*/0, /*rowEnd*/0) };  // σ1 su un intervallo di righe locali
    { b.updateThickness(g, 0, 0) };                           // σ2 su un intervallo di righe; aggiorna hMax; poi swap(h, hNext)
    { b.haloRows() };                                         // puntatori alle righe da mandare/ricevere
    { b.reduce(g) } -> std::same_as<StepTotals>;              // massa, deflusso totale, celle con h > p_epsilon
    { b.download(/*h, hMax host*/) };
    { b.resetScenario(/*h iniziale host*/) };                 // modo scenari: z resta sul device, si ricarica solo h
};
// Gli intervalli di righe servono alla sovrapposizione: prima i bordi, poi l'interno (M5).
```
- `CpuBackend`: `std::vector<Real>` con halo; `#pragma omp parallel for` sulle righe; σ1 somma già i deflussi per riga (`rowOut_`); le riduzioni con
  `reduction(+:...)` **solo** nelle build veloci; nella build di verifica la somma della massa si fa in ordine fisso
  (per riga, poi tra le righe) per avere lo stesso risultato con qualsiasi numero di thread.
- `CudaBackend`: un thread per cella, blocchi 2D (es. 32×8); i kernel chiamano le stesse funzioni di cella;
  riduzione a due passaggi (per blocco, poi finale) in ordine fisso nella build di verifica; due stream (bordi,
  interno) da M5. Un solo runtime CUDA collegato (statico o condiviso, non entrambi).

### 2.4 Parallelismo
```cpp
// Decomposition.hpp
struct Strip { int firstRow, rows; };
Strip stripOf(int rank, int size, int globalRows);   // le prime (globalRows % size) strisce hanno una riga in più
// modo scenari: il rank r simula gli scenari i con i % size == r (nessuna funzione: è un ciclo)

// DeviceSelect.hpp
int localRank(MPI_Comm world);                       // MPI_Comm_split_type(..., MPI_COMM_TYPE_SHARED, ...)
void selectDevice(int localRank);                    // cudaSetDevice(localRank % deviceCount), PRIMA di ogni altra chiamata CUDA

// Halo.hpp
enum class HaloField { Thickness, OutflowsSouthNorth };
void exchangeHalo(Grid& g, HaloRows rows, HaloField f, MPI_Comm comm);
//   MPI_Sendrecv con il rank sopra e sotto (MPI_PROC_NULL ai bordi del dominio).
//   Host staging: cudaMemcpyAsync device→pinned, MPI, pinned→device. CUDA-aware: puntatori device direttamente.
//   Deflussi: al rank sopra serve o[nord] della mia prima riga, al rank sotto o[sud] della mia ultima riga.
```

### 2.5 I/O, configurazione, scenari, metriche
```cpp
// AsciiGrid.hpp: ESRI ASCII grid (ncols, nrows, xllcorner, yllcorner, cellsize, [NODATA_value] + valori)
//   NODATA_value è facoltativo (trails.asc non lo ha); xllcenter/yllcenter non servono (GDAL scrive corner)
struct AsciiGrid { int rows, cols; double xll, yll, cellSize, nodata; std::vector<Real> values; };
AsciiGrid readAsciiGrid(const std::filesystem::path&);          // errore chiaro su header incompleto o valori mancanti
void writeAsciiGrid(const std::filesystem::path&, const AsciiGrid&);
// Modo dominio: lettura sul rank 0 + MPI_Scatterv delle strisce; scrittura con MPI_Gatherv. Modo scenari: ogni rank
// riceve la zona intera con MPI_Bcast. MPI-IO solo se le misure lo chiedono.

// Config.hpp
struct RunConfig {
    std::filesystem::path dem, trails, outputDir;   // trails: griglia 0/1 allineata al DEM (da make_zone.sh)
    int steps; int snapshotEvery; Real stopOutflowEpsilon; int reduceEvery;
    Real reachThreshold;                            // h_soglia: una cella è raggiunta se hMax > reachThreshold
    ModelParams params;                             // default; lo scenario può sovrascriverli
    enum class Mode { Domain, Scenarios } mode;
    std::filesystem::path source;                   // solo Domain: griglia dello spessore iniziale
    std::filesystem::path scenarios;                // solo Scenarios: CSV (sotto)
};
RunConfig loadConfig(const std::filesystem::path&, const KeyValues& overrides);   // overrides: argomenti, vincono sul file

// Scenario.hpp
struct Scenario { int id; double x, y; Real radius, thickness; ModelParams params; };   // x, y nel sistema del DEM (D15)
std::vector<Scenario> readScenarios(const std::filesystem::path&);
// CSV: id,x,y,radius,thickness,p_r,p_epsilon  (p_r e p_epsilon vuoti → quelli di RunConfig)
void applySource(const Scenario&, const Grid&, Real* h /*host*/);   // celle entro radius dal centro: h = thickness; poi z -= h (MASTER_PLAN §2.1)

// Metrics.hpp
struct StepTotals { double mass; double totalOutflow; long activeCells; };
// CSV per passo (modo dominio): step, mass, total_outflow, active_cells, seconds_compute, seconds_halo
// CSV per scenario (modo scenari): id, steps, final_mass, invaded_cells, trail_cells_hit, touched_border, seconds
// Griglie aggregate (modo scenari): reach_count (int, numero di scenari che raggiungono la cella),
//                                    h_max_all (massimo di hMax su tutti gli scenari)
```

### 2.6 Ciclo della simulazione
```cpp
// Simulation.hpp
template <ModelBackend B>
RunResult runDomain(B& backend, Grid& g, const RunConfig& cfg, MPI_Comm comm);
// all'inizio: halo di z (una volta), halo di h
// per ogni passo:
//   1. exchangeHalo(h)
//   2. σ1 computeOutflows su tutte le righe locali
//   3. exchangeHalo(deflussi di bordo)
//   4. σ2 updateThickness; swap(h, hNext); aggiorna hMax (mappa di invasione)
//   5. ogni reduceEvery passi: reduce + MPI_Allreduce in ordine fisso → metriche, arresto se totalOutflow < ε
//   6. ogni snapshotEvery passi: gather e scrittura

template <ModelBackend B>
RunResult runScenarios(B& backend, const Grid& g, const RunConfig& cfg, std::span<const Scenario>, MPI_Comm comm);
// ogni rank: scenari i ≡ rank (mod size), zona intera, nessun halo
// per ogni scenario: applySource → resetScenario → passi come sopra senza halo → hMax → conteggi locali
// alla fine: MPI_Reduce(MPI_SUM) di reach_count (interi: esatto), MPI_Reduce(MPI_MAX) di h_max_all,
//            MPI_Gatherv delle righe del CSV per scenario, ordinate per id sul rank 0
```

---

## 3. Fasi di lavoro

### M0 — Ambiente e dati
1. **WSL2 Ubuntu:** `build-essential`, `cmake`, `ninja-build`, `openmpi-bin libopenmpi-dev`, `cuda-nvcc-13-3` e
   `cuda-cudart-dev-13-3` (repository NVIDIA per WSL-Ubuntu), `python3-numpy`. ✅
2. **Docker:** integrazione WSL di Docker Desktop attiva ✅. **Problema noto:** da WSL l'helper delle credenziali
   (`docker-credential-desktop.exe`) dà `exec format error`; per immagini pubbliche si usa
   `DOCKER_CONFIG=~/.docker-anon` con un `config.json` vuoto (lo fa già `tools/make_zone.sh`), oppure `docker.exe`.
3. **`docker/Dockerfile`:** stage `dev` (base `nvidia/cuda:13.3.1-devel-ubuntu24.04`), `build` (preset CPU con ctest +
   preset CUDA) e `run` (base `-runtime-`, utente non root, entrypoint `colata`); `.dockerignore` esclude build, dati e
   risultati. GDAL per gli strumenti nell'immagine ufficiale `ghcr.io/osgeo/gdal:ubuntu-small-3.11.4`.
4. **`CMakeLists.txt` + `CMakePresets.json`** con un test vuoto e un kernel vuoto. ✅ Correzioni della review fatte:
   un solo runtime CUDA (statico), `MPI_CXX_SKIP_MPICXX`, `URL_HASH` per GoogleTest, preset solo su Linux, variabili
   `OMPI_ALLOW_RUN_AS_ROOT*` nei preset di test (in WSL si è root). Resta per M4: `DISCOVERY_MODE PRE_TEST` sui test GPU.
5. **Repository git** ✅ in `/root/COLATA` (filesystem Linux; da Windows `\\wsl.localhost\Ubuntu\root\COLATA`), ramo
   `main`, piani in `docs/`. Primo commit e repository GitHub: li fai tu. Motivo dello spostamento: su `/mnt/c`
   FetchContent falliva circa una volta su due (`file RENAME ... Permission denied`, file appena estratti bloccati da
   Windows).
6. **CI** (`.github/workflows/ci.yml`): job `cpu` (preset `cpu-debug` e `cpu-verify` con ctest) e job `docker` (build
   dell'immagine `run`, che passa dallo stage `build`: test CPU + compilazione CUDA). ✅ verde al primo push.
7. **Dati** (tutto in `data/`, tutto annotato in `docs/data.md`, fonti verificate il 27/11):
   - DEM: **TINITALY 1.1** (10 m, CC BY 4.0) ✅ scelto; GLO-30 scartato perché DSM; DTM LiDAR regionale da verificare;
   - sistema di riferimento comune (D15): **EPSG:32633** ✅;
   - **DEM regionale** (D18): i 17 tile TINITALY della Calabria in un solo GeoTIFF EPSG:32633 a 10 m,
     `data/dem/calabria/dem.tif` ✅ (comando in `docs/data.md`);
   - inventario IFFI di ISPRA per la Calabria (poligoni e tipologia) ✅, CC BY-SA 4.0;
   - sentieri: il seed OSM di GeoSentinel (351 `LineString` EPSG:4326, ODbL);
   - zona pilota: **Aspromonte** ✅ (26 sentieri attorno a Montalto, 6,8 milioni di celle), preparata con
     `tools/export_trails.py` e `tools/make_zone.sh` ✅ (comandi e hash in `docs/data.md`);
   - 1–2 eventi di calibrazione: colate (non scivolamenti) con l'area di deposito mappata e una stima della zona di
     distacco. **Scilla 2001 e 2005** (Ciurleo et al., *Landslides* 2021) come candidati principali; Maierato e
     Cavallerizzo scartati (frane complesse, vedi `docs/data.md`). In M0 c'è la zona d'evento `scilla` con l'impronta
     IFFI ✅; i poligoni dell'articolo sono prerequisito di M7.
- **Checkpoint:** come in MASTER_PLAN M0.

### M1 — Seriale su CPU
- **File:** `Real.hpp`, `Grid.hpp`, `Params.hpp`, `Neighborhood.hpp`, `Model.hpp`, `AsciiGrid.*`, `Config.*`,
  `Metrics.*`, `CpuBackend.hpp` (senza OpenMP), `Simulation.hpp` (solo `runDomain` con un rank), `main.cpp`.
- **Test:**
  - `minimization_test`: sei casi a mano (cella piatta: nessun deflusso; un vicino più basso: tutto verso di lui
    meno l'aderenza; due vicini uguali: deflusso simmetrico; vicino nodata: ignorato; `h ≤ p_ε`: zero; cella in una
    conca: zero);
  - `model_cell_test`: σ2 conserva la massa su un 3×3;
  - `synthetic_test`: piano inclinato (il fronte scende, la massa a monte della sorgente resta zero), conca (alla fine
    tutto il materiale è dentro), DEM e sorgente simmetrici (risultato simmetrico a meno dell'ordine delle somme);
  - `ascii_grid_test`: lettura e riscrittura identiche, header incompleto → errore;
  - `regression/pilota_test`: la prima esecuzione verificata della zona pilota (una sorgente scelta a mano) si salva
    in `data/reference/` con il comando usato (D17); da lì il test confronta (`compare_grids.py` per i dettagli).
    Su un **ritaglio piccolo** attorno alla sorgente (qualche centinaio di celle per lato), non sulla zona intera:
    6,8 milioni di celle per migliaia di passi in seriale renderebbero il test troppo lento.
- **Trappole:** la sorgente si sottrae dalla quota **prima** del primo passo; bordi e `nodata` come vicini non
  validi; il golden si rigenera solo con un motivo scritto (cambio voluto del modello).
- **Checkpoint:** come in MASTER_PLAN M1. ✅

### M2 — OpenMP
- **File:** `CpuBackend.hpp` (pragma sui due processi), opzione per il numero di thread.
- **Checkpoint:** output identico con `OMP_NUM_THREADS` = 1, 6, 12 (build di verifica); tempo per passo in
  `results/m2.csv`. ✅ (identico bit per bit anche fuori dalla build di verifica: test
  `OpenMP.SameResultWith1_6_12Threads`, con `omp_set_dynamic(0)`; chiave `threads` in [0, 1024]; misure con
  `tools/bench_omp.sh`, mediana di più corse, tabella in `docs/performance.md`)

### M3 — MPI (scenari e strisce)
- **File:** `Scenario.*`, `Decomposition.*`, `Halo.*` (solo host), `Simulation.hpp` (`runScenarios`; in `runDomain`
  scatter, halo, allreduce, gather), `tests/unit/scenario_test.cpp` (CSV, `applySource` su griglia piccola),
  `tests/mpi/scenarios_test.cpp` (10 scenari su un sintetico, `-np 1..4`, conteggi e CSV identici),
  `tests/mpi/halo_test.cpp` (campo = indice globale della cella: dopo lo scambio ogni halo contiene gli indici
  attesi), `tests/mpi/determinism_test.cpp` (zona pilota ridotta o sintetico, `-np 1..4`, confronto byte per byte).
- **Trappole:** `MPI_PROC_NULL` ai bordi; righe e scenari non divisibili per P; l'arresto lo decide il valore
  ridotto, uguale su tutti; nel modo scenari l'ordine del CSV si fissa per id, non per rank.
- **Checkpoint:** come in MASTER_PLAN M3. ✅ (16/12) Come è stato fatto, diverso da sopra dove indicato:
  - `applySource` è `sourceCells` (indici delle celle della sorgente); z si ripristina copiando l'originale.
  - I totali tra i rank non usano `MPI_Allreduce`: ogni rank dà le somme per riga e tutti le sommano con
    `MPI_Allgatherv` nell'ordine delle righe, così i bit sono gli stessi con ogni P (anche fuori dalla build di verifica).
  - I test MPI sono un solo eseguibile, `tests/mpi/mpi_test.cpp` (halo con il campo degli indici, scatter/gather,
    dominio di 37 righe uguale al seriale bit per bit, arresto e istantanee, 10 scenari), lanciato da ctest con
    `-np 1, 2, 3, 4`; più `tests/mpi/cli_np.sh`, che confronta le uscite dell'eseguibile vero con `-np 1..4` in
    entrambi i modi. I CSV si confrontano senza le colonne dei tempi. Etichetta ctest `mpi`.
  - Zona pilota con `-np 1..4`: `h_final` e `h_max` identici e uguali al golden. Tempi in `docs/performance.md`.

### M4 — Una GPU
- **File:** `CudaBackend.cuh`, `CudaBackend.cu`, `DeviceSelect.*`, `tests/mpi/mpi_test.cpp` (con `COLATA_TEST_CUDA`), `tests/gpu/host_cuda/`,
  `scripts/run_cloud.sh`, stage `run` del Dockerfile.
- **Contratto dei kernel:** un thread per cella, controllo dei limiti; il kernel σ1 legge `z`, `h` del centro e dei
  4 vicini e scrive `o[0..3]`; il kernel σ2 legge `o` propri e i `o[opposite]` dei vicini e scrive `hNext` e `hMax`.
  Ogni chiamata CUDA controllata con una macro che stampa file, riga ed errore.
- **Sessione cloud (prima):** macchina con una GPU, `docker run --gpus all`, `ctest -L gpu`, zona pilota in verifica,
  `compute-sanitizer --tool memcheck` e `racecheck`, MCUPS in `results/m4.csv`. Spegnere la macchina dopo aver
  copiato `results/`.
- **Checkpoint:** come in MASTER_PLAN M4.

### M5 — Più GPU
- **File:** `Halo.cpp` (staging con buffer pinned `cudaMallocHost`, poi ramo `COLATA_CUDA_AWARE_MPI`), stream in
  `CudaBackend` (bordi su uno stream, interno su un altro, evento prima dello scambio).
- **Passi:** (a) scenari su 1, 2, 4 GPU; (b) dominio con staging sincrono; (c) staging con stream e memoria pinned;
  (d) CUDA-aware; (e) sovrapposizione. Ognuno misurato sulla stessa macchina.
- **Checkpoint:** come in MASTER_PLAN M5; tabella delle varianti in `docs/performance.md`.

### M6 — Ottimizzazioni misurate
- **Rettangolo attivo:** righe e colonne con `h > p_ε`, allargato di 1 per passo e ricalcolato con una riduzione ogni
  N passi; i kernel lavorano solo lì, l'halo si scambia sempre. Fuori dal rettangolo `h` e `hNext` vanno tenuti uguali
  (oggi lo sono perché σ2 riscrive tutte le celle) e i deflussi azzerati (D7). Nel modo scenari è la prima da provare.
- **Più scenari per GPU:** se una colata usa poco della GPU, più scenari in parallelo (stream diversi o un indice di
  scenario nel kernel). Solo se il profilo mostra la GPU poco occupata.
- **Fusione σ1+σ2:** tile in shared memory con 2 celle di bordo; ogni thread ricalcola i deflussi dei vicini verso
  di sé. Da tenere solo se Nsight Compute la mostra più veloce.
- **`float`:** confronto di massa, invasione e `reach_count` con `double` sulla zona pilota; si adotta solo se le
  differenze sono dichiarate accettabili in `docs/validation.md`.
- **Checkpoint:** prima/dopo per ognuna in `docs/performance.md`.

### M7 — Calibrazione
- **File:** `config/calibrazione.cfg`, scenari generati come griglia di `p_r` e `p_ε` (stessa sorgente),
  `tools/footprint_score.py` (impronta simulata da `hMax > reachThreshold` contro poligono reale rasterizzato).
- **Metrica:** dichiarata e citata in `docs/validation.md` (es. Jaccard); stessa risoluzione e stesso sistema di
  riferimento per le due impronte.
- **Checkpoint:** come in MASTER_PLAN M7.

### M8 — Simulazione di una segnalazione
- **File:** `tools/make_window.sh`, `tools/make_scenarios.py`, `config/pilota.cfg`, uscita GeoTIFF con
  `to_geotiff.sh`.
- **`make_window.sh <lon> <lat> <lato_m>`:** riproietta il punto in EPSG:32633, ritaglia `data/dem/calabria/dem.tif`
  (`gdal_translate -projwin`, allineato a 10 m, più largo verso valle se serve) e rasterizza i sentieri sulla stessa
  griglia; stesse uscite di `make_zone.sh` (`dem.asc`, `trails.asc`). Si può scrivere riusando `make_zone.sh`.
- **`make_scenarios.py`:** input finestra e punto; una sorgente centrata sul punto per ogni classe di raggio e
  spessore dichiarata (fonte in `docs/model.md`), o il raggio della segnalazione se c'è. Scrive il CSV di §2.5.
- **Trappole:** scenari che toccano il bordo della finestra (`touched_border`) → finestra da raddoppiare e rilanciare,
  non da ignorare; un punto in mare o su `nodata` → errore chiaro, non una mappa vuota.
- **Checkpoint:** come in MASTER_PLAN M8.

### M9 — Integrazione con GeoSentinel
- **Prima:** leggere lo schema attuale di GeoSentinel e l'ex ADR-0022 (commit `592bad9`); scrivere un ADR con il
  contratto (tabella dei job, stati, dove finiscono le mappe, come si incrociano i tratti di sentiero in PostGIS).
- **File:** un lanciatore che prende un job di segnalazione, prepara la finestra (`make_window.sh`,
  `make_scenarios.py`), lancia `colata` e scrive il risultato con il tempo impiegato; il testo di D16 concordato con
  l'app.
- **Checkpoint:** come in MASTER_PLAN M9.

### M10 — Scalabilità e relazione
- **File:** `scripts/bench.sh` (serie: CPU 1–12 thread; 1, 2, 4, 8 GPU; strong e weak scaling; scenari all'ora),
  `tools/plot_scaling.py`, `docs/performance.md`.
- **Domini:** Calabria a 30 m o a 10 m (dal DEM di M0) e domini sintetici grandi da `make_synthetic.py`.
- **Checkpoint:** come in MASTER_PLAN M10.

### M11 — Estensioni del modello
- Nuovi sottostati e processi come nuove funzioni di cella in un header proprio, stessi backend, stessi test di
  conservazione. Una griglia esagonale cambierebbe `Grid` e `Neighborhood`: in quel caso serve un ADR.

---

## 4. Da decidere o verificare (prima della fase indicata)

| Prima di | Cosa | Come |
|---|---|---|
| M0 | DEM: TINITALY o GLO-30 (o DTM regionale), licenza e copertura | pagine ufficiali dei dataset; annotare in `docs/data.md` |
| M0 | Sistema di riferimento comune | quello del DEM scelto, se metrico |
| M0 | Zona pilota | un gruppo di sentieri di GeoSentinel con versanti ripidi a monte |
| M0 | Eventi di calibrazione: sono colate? c'è l'area di deposito? | IFFI, PAI, articoli sugli eventi |
| M4 | Provider cloud e GPU (fp64), architettura CUDA → `CMAKE_CUDA_ARCHITECTURES` | prezzi orari; note di rilascio di CUDA 13 |
| M1 | Dettagli dell'algoritmo di minimizzazione (il centro resta candidato?) | ✅ il centro **può** essere eliminato, come nel piano: così fa un'implementazione pubblica di SCIDDICA-T ([teledon, `sciddicaT_naive.cu`](https://github.com/teledon/Tiled_Algorithms_for_Flow-based_Stencil_Computation/blob/main/code/sciddicaT_naive.cu)). È codice, non l'articolo di Di Gregorio e Serra (1999), ancora da leggere per `docs/model.md` |
| M7 | Metrica di confronto delle impronte | letteratura sulla calibrazione dei modelli di colata |
| M8 | Classi di raggio e spessore della sorgente, lato iniziale della finestra, `reachThreshold` | letteratura sulle colate; dichiarati in `docs/model.md` |
| M9 | Schema dei job di segnalazione e dei risultati in GeoSentinel; tempo di risposta accettabile | codice di GeoSentinel; ADR |
| M11 | Quali estensioni | i limiti emersi in M7 |
