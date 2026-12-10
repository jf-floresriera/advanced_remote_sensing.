#!/bin/zsh
# Descarga los 3 mapas base de una vez (47 tiles en total). Requiere PL_API_KEY en el entorno (ver instrucciones).
cd "$(dirname "$0")/.." || exit 1
[ -z "$PL_API_KEY" ] && { echo "Falta PL_API_KEY: ejecute primero  export PL_API_KEY=<su clave>"; exit 1; }
PY=.venv/bin/python
$PY scripts/planet_basemap_mapa.py --mosaico global_monthly_2024_08_mosaic --zoom 17 --sitios PPAC:2024 --descargar --si
$PY scripts/planet_basemap_mapa.py --mosaico global_quarterly_2021q3_mosaic --zoom 17 --sitios RSP:2021,SWPAC:2021 --descargar --si
$PY scripts/planet_basemap_mapa.py --mosaico global_quarterly_2022q3_mosaic --zoom 17 --sitios SEPAC:2022 --descargar --si
ls imagenes_planet/basemap
