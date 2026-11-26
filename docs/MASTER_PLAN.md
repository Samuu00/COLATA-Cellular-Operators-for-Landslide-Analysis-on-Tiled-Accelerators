# COLATA — Master plan

**COLATA** = *Cellular Operators for Landslide Analysis on Tiled Accelerators*.
Simulatore di colate per il territorio calabrese, al servizio di **GeoSentinel** (app per i sentieri montani).
Il modello è nostro, **ispirato** agli automi cellulari della famiglia **SCIDDICA** (Università della Calabria), e
non deve coincidere con loro. Gira in parallelo su più CPU (MPI + OpenMP) che delegano il calcolo a più GPU (CUDA).
Usa solo dati aperti raccolti da noi.

> Ruolo di Claude: mentore, architetto e reviewer. **Il codice lo scrivi tu.** Qui ci sono decisioni, architettura,
> milestone e checkpoint; il dettaglio di cartelle, file e firme è in [`PIANO_OPERATIVO.md`](PIANO_OPERATIVO.md).
> Un task si chiude quando passano tutti i suoi checkpoint; poi chiedi la review ("review <task>").
>
> **Stato (27/11/2026):** M0 quasi chiusa. Fatti: scheletro CMake con le correzioni della review, toolkit CUDA 13.3,
> Docker (Dockerfile e CI scritti), repository git in `/root/COLATA`, DEM TINITALY e zona pilota Aspromonte in `data/`.
> Mancano: primo commit e push (CI mai eseguita), poligoni degli eventi di calibrazione (Scilla 2001/2005), IFFI.
> Nato dalla vecchia M10 di GeoSentinel (C++ con MPI + pthread, ritirata il 26/11), ripensato per GPU.

---

## 0. Il vincolo che decide l'ordine del lavoro

**Il PC di sviluppo ha una GPU AMD (Radeon RX 6650 XT): CUDA qui si compila ma non gira.** In WSL2 Ubuntu 24.04 ci
sono GCC 13, CMake 3.28, Ninja, OpenMPI 4.1, `nvcc` 13.3 (solo compilatore e runtime), Python con numpy; su Windows
Docker Desktop. CPU: Ryzen 5 5600 (6 core, 12 thread). Quindi:

1. **Ogni processo elementare si scrive una volta sola**, come funzione `__host__ __device__` che lavora su una cella.
   Due lanciatori sottili la eseguono: un ciclo OpenMP (CPU) e un kernel CUDA (GPU). I test sul Ryzen provano lo
   stesso codice di transizione che girerà sulla GPU.
2. **La prima esecuzione su GPU vera arriva presto** (M4), subito dopo che la versione CPU è corretta, su un'istanza
   cloud economica con una sola GPU NVIDIA. Lasciarla alla fine accumulerebbe errori CUDA che nessuno vede.
3. **Lo scambio dei bordi passando dalla memoria dell'host è obbligatorio** ed è quello che si prova in locale. MPI
   "CUDA-aware" (buffer GPU passati direttamente a MPI) è un interruttore che si accende solo in cloud.
4. **Si sviluppa in WSL2 Ubuntu con OpenMPI**, lo stesso stack del cloud. MS-MPI non è CUDA-aware e non corrisponde al
   cloud: non si usa. Stessa immagine Docker in locale e in cloud.
5. `CMAKE_CUDA_ARCHITECTURES` è fissato a mano (`native` non trova una GPU qui). Oggi vale `80` come segnaposto: si
   sceglie sulla GPU del cloud. CUDA 13 non supporta più le architetture fino a Volta.

---

## 1. Obiettivo e cosa non è

**Obiettivo:** per una zona di sentieri, simulare molte colate possibili che partono dai versanti a monte e dire
**quali celle, e quindi quali tratti di sentiero, possono essere raggiunte**, da quante sorgenti e con che spessore.
Il risultato va a GeoSentinel. Per ogni simulazione: spessore finale, spessore massimo per cella (invasione),
metriche (massa, deflusso totale, celle attive, tempi). Il tutto deve essere:
- **corretto**: supera i test del modello (casi a mano, conservazione della massa, casi sintetici, simmetria) e
  riproduce in modo misurato le impronte di colate reali calabresi usate per la calibrazione;
- **deterministico**: stesso risultato con 1, 2 o 4 processi e (nella build di verifica) su CPU e GPU;
- **misurato**: speedup e scalabilità documentati.

**Non è:**
- **un sistema di allerta** né una previsione: non dice *quando* né *se* una colata avverrà;
- **una probabilità**: la frazione di scenari che raggiunge un tratto dipende da come si scelgono le sorgenti. È un
  indice di **raggiungibilità sotto ipotesi dichiarate** e GeoSentinel deve presentarlo così (D16);
- **un modello d'innesco** (suscettibilità): le sorgenti si scelgono con regole geometriche semplici e dichiarate (§2.2).

---

## 2. Il modello

### 2.1 Punto di partenza: lo schema di SCIDDICA-T
Si parte dallo schema di **SCIDDICA-T**, descritto nella guida utente di OpenCAL e nelle pubblicazioni del gruppo
dell'Università della Calabria (da citare in `docs/model.md`). Lo prendiamo come base e lo modifichiamo dove serve:
il confronto non è con il loro codice ma con i test e con le colate reali.

| Elemento | Scelta iniziale di COLATA |
|---|---|
| Spazio | griglia quadrata, celle uguali, la risoluzione del DEM |
| Vicinato | von Neumann, 5 celle: centro, (-1,0), (0,-1), (0,1), (1,0) |
| Sottostati | `z` quota, `h` spessore del detrito, `o[0..3]` deflussi verso i 4 vicini |
| Parametri | `p_ε` (spessore che resta per aderenza), `p_r` ∈ ]0,1] (rilassamento): **dalla calibrazione** (M7) |
| σ1: deflussi | se `h ≤ p_ε` nessun deflusso; altrimenti minimizzazione delle differenze, poi `o = f · p_r` |
| σ2: spessore | `h' = h + Σ_m (entrante_m − uscente_m)` |
| Condizione iniziale | lo spessore della sorgente si **sottrae** dalla quota |
| Bordi | celle fuori dal dominio o `nodata`: vicini non validi (nessun dominio toroidale). Una colata che tocca il bordo della zona si segnala (§2.2) |
| Aderenza | il materiale sotto `p_ε` resta nella cella: la massa totale si conserva esattamente |

**Algoritmo di minimizzazione delle differenze** (Di Gregorio e Serra, pubblicato: **citarlo** in `docs/model.md`):
1. `m = h₀ − p_ε` (materiale che può uscire); `u₀ = z₀ + p_ε`; per i vicini `uₙ = zₙ + hₙ`.
2. Tutte le celle candidate; si ripete: `media = (m + Σ uᵢ candidate) / numero di candidate`; si eliminano le
   candidate con `uᵢ ≥ media`; finché non se ne elimina nessuna.
3. Per ogni vicino rimasto: `fₙ = (media − uₙ) · p_r`; per gli eliminati `fₙ = 0`.

Da verificare sulla pubblicazione prima di scriverlo: se il centro resta sempre tra le candidate. Ogni modifica al
modello (energia, run-up, erosione…) si fa in M11, con equazioni e fonte in `docs/model.md`.

**Scelta di COLATA (D7):** σ1 scrive sempre tutti e 4 i deflussi, zeri compresi, così il reset diventa superfluo;
σ2 legge gli entranti dai vicini (gather) in un ordine fisso, senza operazioni atomiche.

### 2.2 Scenari sui sentieri (il caso d'uso)
- **Zona di studio:** un ritaglio del DEM attorno a un gruppo di sentieri di GeoSentinel, con un margine a monte
  abbastanza largo da contenere le sorgenti e la loro corsa. Gli strumenti la preparano (D14); il simulatore vede solo
  griglie.
- **Sorgenti candidate** (regole geometriche, non suscettibilità): celle con pendenza in un intervallo dichiarato,
  più in alto del sentiero ed entro una distanza orizzontale massima a monte, campionate su una griglia regolare
  per limitarne il numero. Soglie di pendenza da **letteratura sulle colate, citata**, non inventate.
- **Scenario** = sorgente (centro, raggio, spessore iniziale) + parametri (`p_r`, `p_ε` dalla calibrazione). Poche
  classi di spessore e raggio, dichiarate come ipotesi.
- **Risultato aggregato** sulla zona: per ogni cella il **numero di scenari** che la raggiungono (`hMax > h_soglia`)
  e lo spessore massimo su tutti gli scenari; per ogni scenario: se tocca il sentiero, quante celle di sentiero, se
  ha raggiunto il bordo della zona (allora il margine era troppo stretto: si allarga e si rilancia).
- I conteggi sono interi: la somma tra i rank è esatta e deterministica.

### 2.3 Calibrazione su colate reali
- Eventi calabresi documentati come **colate** con l'area di deposito mappata (inventario IFFI di ISPRA, PAI,
  letteratura). Candidati da verificare: Maierato (2010), Cavallerizzo (2005).
- Per ogni evento: sorgente dalla mappa (zona di distacco e spessore stimato), ensemble su una griglia di `p_r` e
  `p_ε`, confronto tra impronta simulata e impronta reale con una **metrica dichiarata e citata** (per esempio
  l'indice di Jaccard `|S∩R| / |S∪R|`).
- Si calibra su un evento e si controlla sull'altro: se i parametri valgono su uno solo, si scrive.

---

## 3. Architettura

```
                    mpirun -np P   (P = numero di GPU; in locale P processi CPU)
   ┌───────────────────────────────┬───────────────────────────────┐
   │ rank 0                        │ rank 1          …   rank P-1  │
   │ OpenMP: I/O, preparazione,    │                               │
   │         backend CPU           │                               │
   │ CUDA:   GPU (rank locale)     │ GPU (rank locale)             │
   └──────────────┬────────────────┴──────────────┬────────────────┘
        modo scenari:  ogni rank simula scenari diversi sulla zona intera,
                       alla fine MPI_Reduce dei conteggi per cella
        modo dominio:  ogni rank ha una striscia di righe + halo,
                       a ogni passo MPI scambia l'halo di h e dei deflussi
```

- **Due modi di parallelismo:**
  - **scenari (ensemble)**: ogni rank prende gli scenari `i ≡ rank (mod P)` e li simula sulla zona intera; nessun
    halo. È il caso d'uso principale (sentieri e calibrazione) e scala quasi perfettamente.
  - **dominio**: una simulazione grande divisa tra le GPU, a strisce di righe. Serve quando la zona non sta in una
    GPU (Calabria a 10 m: circa 150 milioni di celle, quasi 10 GB in `double`) e per le misure di scalabilità.
- **Un processo MPI per GPU.** GPU scelta con il rank locale (`MPI_Comm_split_type(MPI_COMM_TYPE_SHARED)`),
  `cudaSetDevice` prima di qualsiasi altra chiamata CUDA.
- **Decomposizione a strisce di righe:** in row-major le righe di halo sono contigue, niente impacchettamento. Halo
  di 1 riga (von Neumann). Due scambi per passo: `h` prima di σ1, i deflussi di bordo prima di σ2. `z` si scambia
  una volta all'inizio.
- **Backend a tempo di compilazione** (template, nessuna funzione virtuale): `CpuBackend` (OpenMP) e `CudaBackend`.
- **Sovrapposizione di calcolo e comunicazione** (M5): prima le righe di bordo su uno stream, poi l'interno su un
  altro mentre MPI scambia l'halo.

---

## 4. Decisioni

| # | Decisione | Motivo |
|---|---|---|
| D1 | **C++20 + CUDA 13**, CMake ≥ 3.28 con il linguaggio `CUDA` nativo | Lo stack di WSL (nvcc 13.3, CMake 3.28) |
| D2 | **Linux (WSL2 Ubuntu) + OpenMPI + GCC**, stessa immagine Docker in locale e in cloud | Uguale al cloud; MS-MPI non è CUDA-aware |
| D3 | **Funzioni di cella `__host__ __device__` + due lanciatori** (OpenMP, CUDA) | Un solo codice del modello, testabile sul Ryzen |
| D4 | **Un rank MPI per GPU**, strisce di righe, halo di 1 riga | Semplice, contiguo, adatto a von Neumann |
| D5 | **Host staging obbligatorio, CUDA-aware facoltativo** (`COLATA_CUDA_AWARE_MPI`) | L'unico percorso provabile in locale |
| D6 | **`double` di default**, tipo reale come parametro (`Real`) | Molte GPU economiche vanno piano in fp64: `float` solo dopo una misura (M6) |
| D7 | **Gather in ordine fisso, nessun atomic**; σ1 scrive sempre i 4 deflussi | Risultato deterministico e indipendente dal numero di processi |
| D8 | **Build di verifica con `--fmad=false`** (e `-ffp-contract=off` su CPU) | Confronto CPU/GPU byte per byte solo lì; nelle build veloci con tolleranza dichiarata |
| D9 | **I/O del nucleo: ESRI ASCII grid + binario grezzo**; GDAL solo negli strumenti (in un container) | Il simulatore non dipende da GDAL |
| D10 | **Solo dati aperti nostri**, fuori dal repository (`data/` ignorata da git); fonte e licenza di ogni dataset in `docs/data.md` | Dimensioni; obblighi di attribuzione (es. CC BY) |
| D11 | **Ottimizzazioni solo dopo una misura** (Nsight Systems/Compute in cloud) | Ognuna con prima/dopo documentato |
| D12 | **Configurazione `key=value` e argomenti a riga di comando scritti a mano** | Poche opzioni |
| D13 | **GoogleTest con `FetchContent` a versione fissa** (con hash) | Stessa versione in locale, in CI e in cloud |
| D14 | **Zone di studio e sorgenti preparate dagli strumenti** (`tools/`), il simulatore legge solo griglie e un CSV di scenari | Il nucleo resta piccolo; la geografia (sentieri, pendenze, ritagli) sta in Python/GDAL |
| D15 | **Un solo sistema di riferimento metrico** per tutti i dati (da fissare in M0, es. EPSG:32633) | Celle quadrate in metri; niente riproiezioni nel simulatore |
| D16 | **I risultati sono raggiungibilità sotto ipotesi, mai probabilità né allerta** | È un'app per la sicurezza: l'interpretazione sbagliata è il rischio maggiore |
| D17 | **Golden test nostro**: la prima esecuzione verificata della zona pilota diventa il riferimento di regressione | Non c'è un codice esterno da eguagliare |

---

## 5. Milestone

Ogni milestone ha checkpoint; il dettaglio dei file è nel piano operativo (stessa numerazione).

### M0 — Ambiente e dati (gate)
- WSL2 Ubuntu con GCC, CMake, OpenMPI, CUDA toolkit (solo per compilare), Python con numpy. ✅
- Scheletro CMake con preset CPU e CUDA. ✅
- Integrazione WSL di Docker Desktop; immagine di sviluppo e immagine di esecuzione su base `nvidia/cuda` 13.3.
- Repository git in `/root/COLATA` ✅ (piani in `docs/`); CI scritta, eseguita al primo push (da fare).
- **Dati:** DEM TINITALY 1.1 ✅ (CC BY 4.0); sistema di riferimento EPSG:32633 ✅; sentieri da GeoSentinel ✅;
  **zona pilota Aspromonte** ✅; inventario IFFI (licenza e download da verificare); **eventi di calibrazione**: Scilla
  2001 e 2005 scelti, poligoni di innesco e deposito ancora da recuperare.
- **Checkpoint:** `cmake --preset cpu-debug && cmake --build --preset cpu-debug && ctest --preset cpu-debug` verde ✅;
  il preset CUDA compila ✅; `docker run` funziona da WSL ✅; `docs/data.md` elenca ogni dataset con fonte, licenza,
  risoluzione e sistema di riferimento (manca la licenza IFFI); DEM della zona pilota in `data/` in ESRI ASCII ✅, DEM
  degli eventi (aspetta i poligoni di Scilla).

### M1 — Versione seriale su CPU, corretta
- Griglia, lettura e scrittura ESRI ASCII, funzioni di cella σ1/σ2, ciclo dei passi, metriche.
- **Checkpoint:** minimizzazione su 6 casi calcolati a mano; massa conservata (errore relativo < 1e-12 a ogni
  passo); piano inclinato: la colata scende e non risale; conca: il materiale si ferma dentro; sorgente simmetrica
  su DEM simmetrico: risultato simmetrico; zona pilota con una sorgente: output salvato come golden (D17).

### M2 — Multi-core: OpenMP
- Lanciatore OpenMP sui due processi; nessuna modifica alle funzioni di cella.
- **Checkpoint:** risultato identico a M1 con 1, 6 e 12 thread; speedup misurato sul Ryzen.

### M3 — Più processi: MPI (scenari e strisce, ancora su CPU)
- Modo scenari: distribuzione degli scenari, `MPI_Reduce` dei conteggi. Modo dominio: decomposizione, halo di `h`
  e dei deflussi con host staging, riduzioni, raccolta dell'output sul rank 0.
- **Checkpoint:** risultato identico con `-np 1, 2, 3, 4` in entrambi i modi (anche con righe o scenari non
  divisibili per P); test dell'halo con un campo di indici; arresto per deflusso totale < ε uguale su tutti i rank.

### M4 — Una GPU (cloud)
- `CudaBackend`: buffer sul device, i due kernel, copia dell'halo verso l'host, riduzioni.
- Prima sessione su GPU vera: istanza con una GPU NVIDIA a ore, immagine Docker, script di avvio.
- **Checkpoint:** build di verifica: GPU uguale alla CPU sulla zona pilota; `compute-sanitizer` pulito (memcheck,
  racecheck); tempo per passo e celle aggiornate al secondo (MCUPS) misurati.

### M5 — Più GPU
- Un rank per GPU; scenari su più GPU; nel modo dominio staging dell'halo con memoria pinned, poi CUDA-aware MPI,
  poi sovrapposizione con gli stream.
- **Checkpoint:** risultato identico con 1, 2 e 4 GPU; le varianti dello scambio confrontate sulla stessa macchina;
  Nsight Systems mostra la sovrapposizione.

### M6 — Ottimizzazioni misurate
- Candidate, nell'ordine: rettangolo attivo (si lancia solo dove `h > p_ε`, allargato di 1 per passo, ricalcolato
  ogni N passi; nel modo scenari è il guadagno maggiore, perché una colata occupa poco della zona), più scenari
  per GPU in parallelo, fusione σ1+σ2 con tile in shared memory, `float` contro `double`, blocchi 2D.
- **Checkpoint:** per ognuna un prima/dopo su Nsight Compute; si tiene solo ciò che migliora e resta corretto.

### M7 — Calibrazione su colate reali
- Ensemble su una griglia di `p_r`, `p_ε` (e spessore della sorgente se incerto) per gli eventi di M0; metrica di
  confronto dichiarata e citata (§2.3).
- **Checkpoint:** parametri scelti su un evento e controllati sull'altro; valori, metrica e limiti in
  `docs/validation.md`.

### M8 — Scenari sui sentieri
- `tools/make_scenarios.py` (sorgenti candidate sulla zona, §2.2), modo scenari con conteggi per cella, mappe di
  raggiungibilità, elenco dei tratti di sentiero raggiunti.
- **Checkpoint:** zona pilota con tutte le sorgenti candidate; nessuno scenario tocca il bordo della zona; mappa
  di raggiungibilità in GeoTIFF; il risultato non cambia (nei conteggi) raddoppiando la densità delle sorgenti oltre
  una soglia dichiarata, oppure il limite è scritto.

### M9 — Integrazione con GeoSentinel
- Il database come contratto: GeoSentinel inserisce un job (zona, versione dei sentieri, parametri), COLATA lo esegue
  e scrive mappe e tratti raggiunti, GeoSentinel incrocia con i sentieri in PostGIS. Base: ex ADR-0022 di
  GeoSentinel (commit `592bad9`). Schema da definire con quello reale di GeoSentinel.
- **Checkpoint:** un job della zona pilota passa da GeoSentinel a COLATA e ritorno senza passi a mano; l'app mostra il
  risultato con il testo di D16.

### M10 — Scalabilità in cloud e relazione
- Strong scaling (dominio fisso grande: Calabria a 30 m, circa 16,7 milioni di celle, o a 10 m, oppure un dominio
  sintetico) e weak scaling su una macchina con più GPU; throughput del modo scenari (scenari all'ora per GPU);
  confronto tra CPU, una GPU e più GPU; legge di Amdahl.
- **Checkpoint:** `docs/performance.md` con tabelle, grafici, configurazione delle macchine e costo delle ore usate.

### M11 — Estensioni del modello (facoltative)
- Energia e run-up, erosione o mobilizzazione, eventualmente griglia esagonale: dalle pubblicazioni, **non da
  memoria**, e solo se la calibrazione (M7) mostra un limite che l'estensione risolve.
- **Checkpoint:** ogni processo nuovo con test proprio e conservazione della massa dove vale; la metrica di M7
  migliora sugli eventi di calibrazione.

**Ordine:** M0 → M1 → M2 → M3 → M4 → M5 → M6 → M7 → M8 → M9 → M10 → M11. M4 non si rimanda: è la prima prova di CUDA.

---

## 6. Dove il multi-GPU conviene

- **Il modo scenari è il caso in cui più GPU rendono davvero**: centinaia o migliaia di colate indipendenti sulla
  stessa zona, nessuna comunicazione durante il calcolo. È anche quello che serve a GeoSentinel e alla calibrazione.
- **Una colata occupa una parte piccola del dominio:** con strisce fisse la maggior parte dei rank resta senza lavoro.
  Il rettangolo attivo (M6) riduce il lavoro ma non lo bilancia; un ribilanciamento dinamico è da valutare dopo le
  misure.
- **La decomposizione si misura su domini grandi** (Calabria intera o domini sintetici); una zona di sentieri di
  qualche km² sta comodamente in una GPU.

---

## 7. Ambiente di esecuzione

| | Locale | Cloud |
|---|---|---|
| Sistema | WSL2 Ubuntu (o container) | Linux con driver NVIDIA + `nvidia-container-toolkit` |
| Calcolo | backend CPU (OpenMP), più rank MPI sul Ryzen | backend CUDA, un rank per GPU |
| MPI | OpenMPI, host staging | OpenMPI con UCX, CUDA-aware se disponibile |
| Uso | sviluppo, test, determinismo | M4–M10: correttezza GPU, profili, calibrazione, scenari, scalabilità |
| Immagine | `colata-dev` | `colata-run` (stesso Dockerfile, base `nvidia/cuda`) |

- **GPU per il cloud:** scegliere tenendo conto della **fp64** (D6). Per M4 basta una GPU singola economica; per
  M5 e M10 una macchina con 2–8 GPU sullo stesso nodo. Il multi-nodo si valuta solo dopo.
- Costi: ogni sessione cloud ha uno scopo scritto prima e i risultati salvati in `results/` prima di spegnere la
  macchina.
- In produzione (M9) si valuta se GeoSentinel lancia i job su una GPU a richiesta o se le mappe si precalcolano.

---

## 8. Lavoro futuro (non pianificato)

- Modello d'innesco (suscettibilità, piogge) per pesare le sorgenti invece di trattarle tutte uguali.
- Aggiornamento automatico delle mappe quando cambiano i sentieri o il DEM.

---

## 9. Review dopo ogni milestone

| Milestone | Catena di sola review |
|---|---|
| M0 | `ecc:cpp-build-resolver,ecc:code-reviewer` |
| M1–M3 | `ecc:cpp-reviewer,ecc:performance-optimizer` |
| M4–M6 | `ecc:cpp-reviewer,ecc:performance-optimizer` |
| M7–M8 | `ecc:cpp-reviewer,ecc:python-reviewer` |
| M9 | `ecc:code-reviewer,ecc:database-reviewer` |
| M10–M11 | `ecc:cpp-reviewer,ecc:code-reviewer` |

## 10. Come lavoriamo
1. Prendi il task successivo del piano operativo.
2. Scrivi il codice. Se un contratto non regge, dimmelo prima di cambiarlo: si aggiorna il piano.
3. Chiedimi "review <task>": leggo i file e segnalo i problemi con file e riga, senza riscrivere il codice.
4. Spunta i checkpoint.
