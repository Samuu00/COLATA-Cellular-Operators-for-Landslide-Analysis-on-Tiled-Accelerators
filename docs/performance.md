# Prestazioni

## M2 — OpenMP sul Ryzen (06/12/2026)

Macchina: Ryzen 5 5600 (6 core, 12 thread), WSL2 Ubuntu 24.04, GCC 13, build `cpu-release`. Caso:
`config/reference.cfg` (ritaglio della zona pilota, 300 × 300, 1000 passi). Tempo di calcolo riportato da `colata`,
**mediana di 9 corse** per riga; comando `tools/bench_omp.sh 9` (uscita in `results/m2.csv`, fuori dal repository).
`h_final` è identico in tutte le corse (sha256 `72a70743c7469b17…`).

| thread | default: mediana [s] (min–max) | speedup | `OMP_PLACES=cores`: mediana [s] (min–max) | speedup |
|---:|---:|---:|---:|---:|
| 1  | 0,2952 (0,2924–0,3075) | 1,00 | 0,2941 (0,2893–0,3217) | 1,00 |
| 2  | 0,1723 (0,1514–0,1907) | 1,71 | 0,1557 (0,1519–0,1682) | 1,89 |
| 4  | 0,0970 (0,0936–0,1245) | 3,04 | 0,1015 (0,0882–0,1302) | 2,90 |
| 6  | 0,0962 (0,0892–0,1199) | 3,07 | 0,0932 (0,0840–0,1043) | 3,16 |
| 8  | 0,0862 (0,0839–0,0908) | 3,43 | 0,0853 (0,0810–0,1022) | 3,45 |
| 12 | 0,0992 (0,0702–0,1758) | 2,98 | 0,0822 (0,0691–0,1891) | 3,58 |

Lettura:
- Oltre 4 thread si guadagna poco: un passo dura circa 0,1 ms e ne contiene tre regioni parallele (σ1, σ2,
  riduzione), quindi le barriere pesano quanto il calcolo. La griglia è piccola e quasi tutta vuota.
- A 12 thread la dispersione è grande (0,07–0,19 s): con tutti i processori logici occupati basta che Windows
  sospenda un thread per fermare la barriera. La prima misura di M2 (0,53×, una corsa sola) era un caso di questo
  tipo: per questo ora si usa la mediana.
- `OMP_PLACES=cores` dà una mediana migliore a 12 thread (3,58× contro 2,98×). `OMP_WAIT_POLICY=passive` peggiora
  molto (circa 1 s a 12 thread): ogni barriera passa dal kernel. `OMP_PROC_BIND=true` con `OMP_PLACES=cores`
  rallenta di un ordine di grandezza il test `OpenMP.*` (2,6 s contro 0,1 s): da non usare.
- Candidate per M6: una sola regione parallela per passo e il rettangolo attivo, che toglie quasi tutto il lavoro
  sulle celle vuote.

## M3 — MPI sul Ryzen (16/12/2026)

Stessa macchina e stesso caso di M2, OpenMPI 4.1.6, `mpirun -n P --bind-to none -x OMP_NUM_THREADS=T`. Tempo di
calcolo + halo del rank 0, **mediana di 7 corse** (min–max). `h_final` identico in tutte le corse e uguale a M2
(sha256 `72a70743c7469b17…`).

| rank × thread | totale [s] | di cui halo [s] | speedup su 1 × 1 |
|---|---:|---:|---:|
| 1 × 1 | 0,3196 (0,3098–0,3306) | 0,0002 | 1,00 |
| 2 × 1 | 0,1735 (0,1666–0,1931) | 0,0087 | 1,84 |
| 4 × 1 | 0,1308 (0,1251–0,1840) | 0,0177 | 2,44 |
| 6 × 1 | 0,1199 (0,1031–0,1221) | 0,0151 | 2,67 |
| 1 × 6 | 0,1091 (0,0941–0,1131) | 0,0002 | 2,93 |
| 2 × 3 | 0,1167 (0,1111–0,1264) | 0,0078 | 2,74 |
| 4 × 3 | 0,1528 (0,1139–0,2093) | 0,0294 | 2,09 |
| 2 × 6 | 0,1998 (0,1250–1,8253) | 0,0410 | 1,60 |

Lettura:
- Su una griglia di 300 × 300 il modo dominio non batte OpenMP da solo: ogni passo ha due scambi e una
  `MPI_Allgatherv` dei totali per riga (necessaria per avere gli stessi bit con ogni P), e le strisce sono sbilanciate
  (la colata sta in poche righe). Il tempo di "halo" del rank 0 contiene anche l'attesa dei rank più lenti.
- Oltre i 6 core fisici (2 × 6, 4 × 3) si peggiora, come a 12 thread in M2.
- Il modo dominio è pensato per domini grandi (MASTER_PLAN §6); su questa zona conviene il modo scenari o
  OpenMP. Con più rank serve `--bind-to none` (o `--map-by slot:PE=T`): con il binding di default OpenMPI lega ogni
  rank a un core e i suoi T thread se lo contendono.

## Backend CPU: righe senza deflussi (27/12/2026)

Stessa macchina, stesso caso e stesso comando di M3, prima e dopo, **mediana di 7 corse** (calcolo + halo, in secondi).
Le tabelle di M2 e M3 qui sopra sono precedenti. `h_final` e `h_max` identici al golden byte per byte.

| rank × thread | prima | dopo | guadagno |
|---|---:|---:|---:|
| 1 × 1 | 0,2942 | 0,1963 | 1,50× |
| 2 × 1 | 0,1886 | 0,1201 | 1,57× |
| 4 × 1 | 0,1272 | 0,0962 | 1,32× |
| 6 × 1 | 0,1173 | 0,0918 | 1,28× |
| 1 × 6 | 0,1028 | 0,0762 | 1,35× |
| 2 × 3 | 0,1087 | 0,0844 | 1,29× |

σ1 non riscrive i deflussi delle righe già a zero; σ2 copia `h` dove né la riga né le due vicine hanno deflussi, e
altrove ha un ciclo interno vettorizzato. Il guadagno dipende da quante righe sono vuote. Il rettangolo attivo (M6)
resta utile: `h` si copia e si somma ancora su tutta la griglia.
