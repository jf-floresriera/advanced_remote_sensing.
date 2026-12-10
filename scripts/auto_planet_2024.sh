#!/bin/zsh
# Pide PPAC 2024 a Planet, descarga, extrae por celda y genera Fig08/Fig09 de 2024. Registro: resultados/auto_2024.log
cd "$(dirname "$0")/.." || exit 1
PY=/private/tmp/claude-501/s/958839831094/scratchpad/venv/bin/python
{
echo "$(date +%H:%M:%S) inicio"
echo SI | .venv/bin/python -W ignore scripts/planet_pedido.py --centro 41.4536,-86.9412 --area-km2 100 --minimo-km2 100 --lotes grillas/PPAC_2024_gps.geojson --aceptar-parcial --salida imagenes_planet/pedido_PPAC2024 --items 20240726_164657_93_24e5,20240803_164553_79_24d7,20240819_165951_89_2498,20240902_160021_04_24cc,20240904_165243_20_2516,20240912_160337_54_24ab --pedir 2>&1 | grep -v -i -E "warn|NotOpenSSL"
echo "$(date +%H:%M:%S) extraccion por celda"; ANIO=2024 $PY -I scripts/planet_celdas.py 2>&1 | grep -v -i warn
echo "$(date +%H:%M:%S) analisis y modelos"; ANIO=2024 $PY -I scripts/planet_celdas_analisis.py 2>&1 | grep -v -i warn | tail -40
echo "$(date +%H:%M:%S) TERMINADO"
} >> resultados/auto_2024.log 2>&1
