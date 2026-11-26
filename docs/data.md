# Dati

Ogni dataset usato da COLATA: fonte, licenza, risoluzione, sistema di riferimento, data di accesso. I file stanno in
`data/` (fuori da git, D10). **Stato:** fonti verificate il 27/11/2026; DEM e sentieri della zona pilota
(Aspromonte) pronti; eventi di calibrazione ancora senza poligoni.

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
| **IFFI** (ISPRA) | inventario nazionale, scala 1:10.000, shapefile e GeoPackage ([metadati INSPIRE](https://inspire-geoportal.ec.europa.eu/srv/api/records/ispra_rm:IFFI_DT), [pagina ISPRA](https://www.isprambiente.gov.it/it/attivita/suolo-e-territorio/dissesto-idrogeologico/le-frane-1/iffi)). **Da verificare:** licenza (i metadati XML INSPIRE, letti il 27/11, non la riportano), link di download per la Calabria, campo della tipologia di movimento (colamento rapido) |

## Eventi di calibrazione (M7)

| Evento | Esito della verifica | Fonte |
|---|---|---|
| **Scilla (RC), colate detritiche del 2001 e del 2005** | **candidato principale**: colate vere, già validate in letteratura su aree d'innesco e conoidi con due indici adimensionali (`Itrig`, `Idep`) | Ciurleo, Mandaglio, Moraci, *Landslides* 2021, [doi:10.1007/s10346-021-01630-8](https://link.springer.com/article/10.1007/s10346-021-01630-8). Da recuperare: poligoni di innesco e deposito |
| Maierato (VV), 15/02/2010 | scartato come principale: frana complessa (scivolamento rapido + colata), circa 8–10 milioni di m³, fuori scala per il modello di partenza | Borrelli et al. 2014; Gattinoni et al., *Landslides* 2012 ([doi:10.1007/s10346-011-0296-2](https://link.springer.com/doi/10.1007/s10346-011-0296-2)) |
| Cavallerizzo di Cerzeto (CS), 07/03/2005 | scartato come principale: "debris slide – earth flow" complesso; non trovata una mappa del deposito pubblica | Iovine et al., IAEG 2006 ([pdf](https://media.geolsoc.org.uk/iaeg2006/PAPERS/IAEG_785.PDF)) |

## Sentieri

| Dataset | Note |
|---|---|
| Sentieri di GeoSentinel | 351 relazioni OSM `route=hiking` in Calabria, `LineString` EPSG:4326, nel seed `GeoSentinel-Backend/src/main/resources/db/seed/R__calabria_osm.sql` (prodotto da `tools/osm-import/`). Dati © OpenStreetMap contributors, **ODbL**: attribuzione obbligatoria, e i dati derivati dai sentieri seguono la ODbL |

## File prodotti

Tile TINITALY: circa 50 × 40 km in UTM 32N, con 50 m di sovrapposizione. Verificato con `gdalinfo`: `e42010` va da
E 1.099.950 a 1.150.050 m e da N 4.210.000 a 4.250.050 m (5010 × 4005 celle). La regola dei nomi non è documentata:
per scegliere i tile di una zona controllare gli angoli con `gdalinfo`, non dedurli dal nome.

| File in `data/` | Da | Comando / verifica |
|---|---|---|
| `dem/tinitaly/e42005_s10.zip`, `e42010`, `e42505`, `e42510` | TINITALY 1.1, scaricati il 26/11/2026 (UTC) | `wget https://tinitaly.pi.ingv.it/data_1.1/<tile>_s10/<tile>_s10.zip`; SHA-256: e42005 `3b02d709…b178b7`, e42010 `032116d8…3942d`, e42505 `ff45f3f6…38838b`, e42510 `00ef8090…5e2b82` |
| `trails/aspromonte.geojson` | seed GeoSentinel, 26 sentieri entro 12 km da Montalto (15,92° E, 38,16° N) | `python3 -I tools/export_trails.py <seed> trails/aspromonte.geojson 15.92 38.16 12` |
| `zones/aspromonte/dem.asc` (+ `.tif`) | i 4 tile, EPSG:32633, 10 m, bilineare | `tools/make_zone.sh aspromonte trails/aspromonte.geojson 1500 dem/tinitaly/e4*/e4*_s10/e4*_s10.tif` (da `data/`). 2667 × 2564 celle (6,8 milioni), quote 84–1954 m, nessuna cella nodata, `-te 567810 4209910 594480 4235550`. Hash sotto la tabella |
| `zones/aspromonte/trails.asc` (+ `.tif`) | sentieri rasterizzati sulla stessa griglia (`-at`: ogni cella toccata) | stesso comando. 28.606 celle di sentiero; **senza riga `NODATA_value`** (0 = non sentiero): il lettore ESRI ASCII deve trattarla come facoltativa |

Hash completi della zona pilota: `dem.asc` `c709579381ed2e7bc15b68932a7c5f8d629c24c300ab9abdb968894255b9d725`,
`trails.asc` `6dd2f0193ba79d66aa32bcd48b0202f65ef5c35379c4ed2b52f2a85708fd04ae` (riprodotti identici da `make_zone.sh`).
