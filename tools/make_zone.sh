#!/usr/bin/env bash
# Prepara una zona di studio: DEM e raster dei sentieri sulla stessa griglia, in ESRI ASCII (D9, D14, D15).
#
# Uso: tools/make_zone.sh <nome_zona> <sentieri.geojson> <margine_m> <tile.tif>...
#   - i percorsi sono relativi a data/ (montata nel container GDAL come /data)
#   - la zona è il riquadro dei sentieri in EPSG:32633 allargato di <margine_m>, allineato alla griglia di 10 m
#   - uscita in data/zones/<nome_zona>/: dem.asc (nodata -9999), trails.asc (0/1, senza nodata), più i GeoTIFF
# Esempio (da data/): ../tools/make_zone.sh aspromonte trails/aspromonte.geojson 1500 dem/tinitaly/e4*/e4*_s10/e4*_s10.tif
set -euo pipefail

GDAL_IMAGE=ghcr.io/osgeo/gdal:ubuntu-small-3.11.4
DATA=$(cd "$(dirname "$0")/../data" && pwd)
zone=$1 trails=$2 margin=$3; shift 3
(( $# > 0 )) || { echo "servono i tile del DEM" >&2; exit 1; }

# Da WSL l'helper delle credenziali di Docker Desktop (.exe) non parte: per immagini pubbliche basta una config vuota.
export DOCKER_CONFIG=${DOCKER_CONFIG:-$HOME/.docker-anon}
mkdir -p "$DOCKER_CONFIG"; [[ -f $DOCKER_CONFIG/config.json ]] || echo '{}' > "$DOCKER_CONFIG/config.json"

mkdir -p "$DATA/zones/$zone"
docker run --rm -u "$(id -u):$(id -g)" -v "$DATA:/data" -w /data "$GDAL_IMAGE" bash -euo pipefail -c '
zone=$1 trails=$2 margin=$3; shift 3
out=zones/$zone
ogr2ogr -overwrite -t_srs EPSG:32633 $out/trails_32633.geojson "$trails"
# riquadro dei sentieri + margine, arrotondato verso l esterno alla griglia di 10 m
read -r xmin ymin xmax ymax < <(ogrinfo -so -al $out/trails_32633.geojson |
    sed -n "s/^Extent: (\(.*\), \(.*\)) - (\(.*\), \(.*\))/\1 \2 \3 \4/p" |
    awk -v m="$margin" "{ printf \"%d %d %d %d\n\", int((\$1-m)/10)*10, int((\$2-m)/10)*10, int((\$3+m)/10+0.9999)*10, int((\$4+m)/10+0.9999)*10 }")
te="$xmin $ymin $xmax $ymax"
gdalbuildvrt -q -overwrite $out/dem_src.vrt "$@"
gdalwarp -q -overwrite -t_srs EPSG:32633 -te $te -tr 10 10 -r bilinear -srcnodata -9999 -dstnodata -9999 $out/dem_src.vrt $out/dem.tif
gdal_rasterize -q -burn 1 -init 0 -ot Byte -at -te $te -tr 10 10 $out/trails_32633.geojson $out/trails.tif
gdal_translate -q -of AAIGrid $out/dem.tif $out/dem.asc
gdal_translate -q -a_nodata none -of AAIGrid $out/trails.tif $out/trails.asc
rm -f $out/*.aux.xml $out/dem_src.vrt
echo "zona $zone: -te $te"
gdalinfo -stats $out/dem.tif | grep -E "Size is|Minimum=|VALID_PERCENT"
rm -f $out/*.aux.xml
' _ "$zone" "$trails" "$margin" "$@"
