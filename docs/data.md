# Dati

Ogni dataset usato da COLATA: fonte, licenza, risoluzione, sistema di riferimento, data di accesso. I file stanno in
`data/` (fuori da git, D10). **Stato:** fonti verificate il 27/11/2026; DEM regionale della Calabria, DEM e sentieri della zona pilota
(Aspromonte) pronti; zona d'evento Scilla pronta con l'impronta IFFI; poligoni pubblicati di Scilla 2001/2005
rimandati a prima di M7.

## Sistema di riferimento (D15)

**EPSG:32633 (WGS 84 / UTM 33N)**: la Calabria (circa 15,6°–17,2° E) sta nel fuso 33. TINITALY è distribuito nel fuso
32: usarlo così in Calabria dà un errore di scala di circa 0,5 % (7° dal meridiano centrale). Si riproietta **una
volta**, con `gdalwarp -t_srs EPSG:32633 -r bilinear -tr 10 10`, e il comando si annota qui accanto al file prodotto.

## DEM

| Dataset | Scelta | Note |
|---|---|---|
| **TINITALY 1.1** (INGV, gennaio 2023) | **scelto** | 10 m, GeoTIFF, UTM 32N WGS 84, **CC BY 4.0**: va citato. DOI [10.13127/tinitaly/1.1](https://doi.org/10.13127/tinitaly/1.1). Tile scaricabili direttamente: `https://tinitaly.pi.ingv.it/data_1.1/<tile>/<tile>.zip` ([pagina](https://tinitaly.pi.ingv.it/Download_Area1_1.html)). Ricavato da dati vettoriali (curve di livello, punti quotati): rappresenta il terreno, non la vegetazione (nota allegata ai tile). Nodata -9999. Il disclaimer INGV avverte sull'uso per decisioni di sicurezza: coerente con D16 |
| Copernicus GLO-30 | scartato come base | 30 m, licenza gratuita con obbligo di citazione, ma è un **DSM** (include vegetazione ed edifici, [Copernicus Data Space](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM)): sotto il bosco devierebbe i percorsi della colata. Utile solo come confronto |
| DTM LiDAR 2 m Regione Calabria | da verificare | esiste un record sul [geoportale INSPIRE](https://inspire-geoportal.ec.europa.eu/srv/api/records/m_amte:299FN3:05e19f0b-ee0d-4444-dd6c-0f72f2bfc092/formatters/xml), licenza e copertura non trovate. Se libero, è il candidato per la zona pilota (M8) |

## Frane reali

| Dataset | Note |
|---|---|
| **IFFI** (ISPRA) | inventario nazionale, scala 1:10.000 ([metadati INSPIRE](https://inspire-geoportal.ec.europa.eu/srv/api/records/ispra_rm:IFFI_DT), [pagina ISPRA](https://www.isprambiente.gov.it/it/attivita/suolo-e-territorio/dissesto-idrogeologico/le-frane-1/iffi)). **Licenza: CC BY-SA 4.0** secondo il record INSPIRE e la [licenza IdroGEO](https://idrogeo.isprambiente.it/cms/wp-content/uploads/2020/05/Licenza_Condizioni_Uso_Inventario_IFFI_ISPRA_Regione_Valle_Aosta.pdf) (citare la fonte; i dati derivati vanno con la stessa licenza). Verificata il 27/11 sul PDF di licenza IdroGEO (link a `creativecommons.org/licenses/by-sa/4.0`); il documento è quello pubblicato per la Valle d'Aosta, la licenza nazionale coincide secondo il record INSPIRE. **Download diretto per regione:** `https://idrogeo.isprambiente.it/opendata/frane/<strato>_<regione>_opendata.zip` (o `.json.zip` per GeoJSON), strati `frane_poly`, `frane_piff` (punti), `frane_line`, `aree_poly`, `dgpv_poly`; regione `calabria`, o `ispra` per l'Italia. Shapefile in **EPSG:32632**, ISO-8859-1. Campi: `id_frana`, `tipo_movim`, `nome_tipo` (es. "Colamento rapido"), regione, provincia, comune, distretto. **Senza data dell'evento**: la scheda completa non sta negli open data |

## Eventi di calibrazione (M7)

| Evento | Esito della verifica | Fonte |
|---|---|---|
| **Scilla (RC), colate detritiche del 2001 e del 2005** | **candidato principale**: colate vere, già validate in letteratura su aree d'innesco e conoidi con due indici adimensionali (`Itrig`, `Idep`). Evento del 12/05/2001: due inneschi in testa al Vallone Favagreca (circa 567 e 558 m s.l.m.) che si uniscono verso i 300 m; le colate del 2001 e del 2005 hanno raggiunto la SS18 e la ferrovia | Ciurleo, Mandaglio, Moraci, *Landslides* 2021, [doi:10.1007/s10346-021-01630-8](https://link.springer.com/article/10.1007/s10346-021-01630-8) (a pagamento, non letto). **Poligoni non pubblici.** In IFFI, a Scilla, solo 2 poligoni "Colamento rapido" (`0800420800`, 1,09 ha; `0801268300`, 0,66 ha), adiacenti, centroidi a 15,7635° E e 38,2553°/38,2543° N, senza data: non si sa se siano il 2001 o il 2005. L'impronta IFFI va da 143 a 376 m (TINITALY): **non** è l'evento 2001 di Ciurleo (inneschi a circa 560 m). Scelta di M0: i due poligoni IFFI sono la zona d'evento `scilla`, usata come impronta reale per collaudare la pipeline; i poligoni dell'articolo (PDF con accesso universitario, o shapefile chiesti agli autori, Università Mediterranea di Reggio Calabria) sono prerequisito di M7 |
| Maierato (VV), 15/02/2010 | scartato come principale: frana complessa (scivolamento rapido + colata), circa 8–10 milioni di m³, fuori scala per il modello di partenza | Borrelli et al. 2014; Gattinoni et al., *Landslides* 2012 ([doi:10.1007/s10346-011-0296-2](https://link.springer.com/doi/10.1007/s10346-011-0296-2)) |
| Cavallerizzo di Cerzeto (CS), 07/03/2005 | scartato come principale: "debris slide – earth flow" complesso; non trovata una mappa del deposito pubblica | Iovine et al., IAEG 2006 ([pdf](https://media.geolsoc.org.uk/iaeg2006/PAPERS/IAEG_785.PDF)) |

## Sentieri

| Dataset | Note |
|---|---|
| Sentieri di GeoSentinel | 351 relazioni OSM `route=hiking` in Calabria, `LineString` EPSG:4326, nel seed `GeoSentinel-Backend/src/main/resources/db/seed/R__calabria_osm.sql` (prodotto da `tools/osm-import/`). Dati © OpenStreetMap contributors, **ODbL**: attribuzione obbligatoria, e i dati derivati dai sentieri seguono la ODbL |

## File prodotti

Tile TINITALY: circa 50 × 40 km in UTM 32N, con 50 m di sovrapposizione. Verificato con `gdalinfo`: `e42010` va da
E 1.099.950 a 1.150.050 m e da N 4.210.000 a 4.250.050 m (5010 × 4005 celle). La regola dei nomi non è documentata:
per scegliere i tile di una zona controllare gli angoli con `gdalinfo`, non dedurli dal nome. Di solito il nome è
`e<N in km/10><E in km/50>` (`e42505`: N 4.250–4.300 km, E 1.050–1.100 km), ma i bordi dei tile costieri variano
(`e43010` parte da E 1.094.950) e i tile tutti in mare non esistono (`e43005`).

| File in `data/` | Da | Comando / verifica |
|---|---|---|
| `dem/tinitaly/e42005_s10.zip`, `e42010`, `e42505`, `e42510` | TINITALY 1.1, scaricati il 26/11/2026 (UTC) | `wget https://tinitaly.pi.ingv.it/data_1.1/<tile>_s10/<tile>_s10.zip`; SHA-256: e42005 `3b02d709…b178b7`, e42010 `032116d8…3942d`, e42505 `ff45f3f6…38838b`, e42510 `00ef8090…5e2b82` |
| altri 13 tile: `e42515`, `e43010`, `e43015`, `e43020`, `e43510`, `e43515`, `e44005`, `e44010`, `e44015`, `e44505`, `e44510`, `e44515`, `e44520` | TINITALY 1.1, scaricati il 27/11/2026 | stesso `wget`; tile cercati provando i nomi da `e415..e450` × `00..25` e tenendo quelli nel riquadro della Calabria. SHA-256 di tutti i 17 in `dem/tinitaly/SHA256SUMS` |
| `dem/calabria/dem.tif` (D18) | i 17 tile, EPSG:32633, 10 m, bilineare | `gdalbuildvrt /tmp/src.vrt dem/tinitaly/e4*/e4*_s10/e4*_s10.tif` e `gdalwarp -t_srs EPSG:32633 -te 554090 4195260 690030 4443490 -tr 10 10 -r bilinear -srcnodata -9999 -dstnodata -9999 -co TILED=YES -co COMPRESS=DEFLATE -co PREDICTOR=3 -co BIGTIFF=IF_SAFER` (riquadro: estensione IFFI Calabria in EPSG:32633 + 2 km). 13594 × 24823 celle (337 milioni, 48,6 % valide: il resto è mare), quote 0–2264 m, 376 MB. Verifica: tutte le 8589 frane IFFI (un punto interno per poligono) cadono su celle valide. SHA-256 `b3f4dbddcf27c38c15d6d98d9cb66efa67395c22664f6b72d83b4a068d884815` |
| `iffi/frane_poly_calabria_opendata.zip`, `iffi/frane_piff_calabria_opendata.zip` | IFFI open data, file del 26/11/2026, scaricati il 27/11/2026 | `curl -O https://idrogeo.isprambiente.it/opendata/frane/<file>`; 8589 poligoni; SHA-256: poly `92a86f03…717dad`, piff `ada8a794…9f7847`. Scilla sta nel tile `e42505` |
| `events/scilla_iffi.geojson` | i 2 colamenti rapidi IFFI di Scilla (EPSG:32632) | `ogr2ogr -f GeoJSON events/scilla_iffi.geojson iffi/poly/frane_poly_opendataPolygon.shp -where "id_frana IN ('0800420800','0801268300')"` (dopo `unzip -d iffi/poly`) |
| `zones/scilla/dem.asc`, `footprint.asc` (+ `.tif`) | `e42505`, EPSG:32633, 10 m, bilineare; impronta rasterizzata sulla stessa griglia | `tools/make_zone.sh scilla events/scilla_iffi.geojson 1500 dem/tinitaly/e42505/e42505_s10/e42505_s10.tif` (da `data/`), poi `trails.*` rinominati `footprint.*`. 322 × 332 celle, `-te 565200 4232670 568420 4235990`, quote 0–683 m, 81,5 % celle valide (il resto è mare, nodata -9999); impronta di 248 celle, senza `NODATA_value`. SHA-256: `dem.asc` `0aae0a1d7534b168c8d2c1e7cf10f069965540e61628884860570e7770c72890`, `footprint.asc` `7f50bf66f00634ad783faf078c1bd7fd91b1333fac17f72dfe59df90bb8d969c` |
| `trails/aspromonte.geojson` | seed GeoSentinel, 26 sentieri entro 12 km da Montalto (15,92° E, 38,16° N) | `python3 -I tools/export_trails.py <seed> trails/aspromonte.geojson 15.92 38.16 12` |
| `zones/aspromonte/dem.asc` (+ `.tif`) | i 4 tile, EPSG:32633, 10 m, bilineare | `tools/make_zone.sh aspromonte trails/aspromonte.geojson 1500 dem/tinitaly/e4*/e4*_s10/e4*_s10.tif` (da `data/`). 2667 × 2564 celle (6,8 milioni), quote 84–1954 m, nessuna cella nodata, `-te 567810 4209910 594480 4235550`. Hash sotto la tabella |
| `zones/aspromonte/trails.asc` (+ `.tif`) | sentieri rasterizzati sulla stessa griglia (`-at`: ogni cella toccata) | stesso comando. 28.606 celle di sentiero; **senza riga `NODATA_value`** (0 = non sentiero): il lettore ESRI ASCII deve trattarla come facoltativa |
| `reference/aspromonte/dem.asc`, `source.asc` | ritaglio 300 × 300 di `zones/aspromonte/dem.asc` con una sorgente scelta a mano (versante ripido, 13 celle × 2 m = 2600 m³) | `python3 -I tools/make_reference.py data/zones/aspromonte/dem.asc data/reference/aspromonte 1080 1800 300 300 1316 1884 2 2.0` (dalla radice) |
| `reference/aspromonte/h_final.asc`, `h_max.asc` (golden, D17) | prima esecuzione verificata di M1 (01/12/2026), build `cpu-verify`, 1000 passi, `p_r` e `p_epsilon` d'esempio **non calibrati** | `build/cpu-verify/colata run --config config/reference.cfg`, poi `cp results/reference/aspromonte/h_{final,max}.asc data/reference/aspromonte/`. Verifica: massa 26 m·celle costante, bordo del ritaglio mai toccato. Si rigenera solo per un cambio voluto del modello, scrivendone qui il motivo |

Golden sintetico versionato (gira anche in CI): `tests/regression/synthetic/`, 40 × 40, vallone con 2 celle nodata, 30 passi. `dem.asc`: `1500 − 4r + 0,25(c − 20)² + 0,125((7r + 13c) mod 11)`, nodata in (16, 20) e (16, 21); `source.asc`: 2 m nel disco di raggio 2 attorno a (6, 20). Comando: `build/cpu-verify/colata run --config config/reference.cfg --dem tests/regression/synthetic/dem.asc --source tests/regression/synthetic/source.asc --steps 30 --output_dir <out>`. Controllato con una riscrittura indipendente del modello in Python (differenza massima < 1e-12 m).

Hash completi del caso di riferimento: `dem.asc` `9fe480dae2aff3f9cc2d6d1654e393aafdd9d5709985806c90fe9b8013e35faa`, `source.asc` `11bec6f4b59d87ee324a394fc3c1db1647a9db16d95bccd52b6951f027e86720`, `h_final.asc` `72a70743c7469b17667f28c9621630b4d160540568b312bce45f01cdacbc88c6`, `h_max.asc` `b817e1f80d617b7f8182b1aabce8d146a5382b179c5eb3eb136987824f26cf80`.

Hash completi della zona pilota: `dem.asc` `c709579381ed2e7bc15b68932a7c5f8d629c24c300ab9abdb968894255b9d725`,
`trails.asc` `6dd2f0193ba79d66aa32bcd48b0202f65ef5c35379c4ed2b52f2a85708fd04ae` (riprodotti identici da `make_zone.sh`).
