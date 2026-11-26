#!/usr/bin/env python3
"""Estrae dal seed SQL di GeoSentinel i sentieri vicini a un punto e li scrive in GeoJSON (EPSG:4326).

Uso: export_trails.py <R__calabria_osm.sql> <out.geojson> <lon> <lat> <raggio_km>
Un sentiero è incluso se il baricentro dei suoi vertici dista meno di <raggio_km> dal punto.
Dati © OpenStreetMap contributors (ODbL): l'attribuzione resta nel file prodotto.
"""
import json
import math
import re
import sys

TRAIL = re.compile(
    r"INSERT INTO trails \(id, name.*?VALUES \('([^']+)', '((?:[^']|'')*)'.*?LINESTRING\(([^)]*)\)", re.S)


def main(seed, out, lon0, lat0, rkm):
    feats = []
    for m in TRAIL.finditer(open(seed, encoding="utf-8").read()):
        pts = [list(map(float, p.split())) for p in m.group(3).split(",")]
        lon = sum(p[0] for p in pts) / len(pts)
        lat = sum(p[1] for p in pts) / len(pts)
        # ponytail: distanza equirettangolare, basta per scegliere sentieri entro qualche decina di km
        if math.hypot((lon - lon0) * 111.32 * math.cos(math.radians(lat0)), (lat - lat0) * 110.57) < rkm:
            feats.append({"type": "Feature",
                          "properties": {"id": m.group(1), "name": m.group(2).replace("''", "'")},
                          "geometry": {"type": "LineString", "coordinates": pts}})
    if not feats:
        sys.exit("nessun sentiero trovato: controlla il seed e il punto")
    json.dump({"type": "FeatureCollection",
               "attribution": "© OpenStreetMap contributors (ODbL), via GeoSentinel",
               "features": feats}, open(out, "w", encoding="utf-8"), ensure_ascii=False)
    print(len(feats), "sentieri ->", out)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
