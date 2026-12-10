#!/bin/zsh
cd "$(dirname "$0")/.." || exit 1
PY=/private/tmp/claude-501/s/958839831094/scratchpad/venv/bin/python
until grep -q "Listo. Revise" resultados/auto_rice.log 2>/dev/null; do sleep 20; done
{ echo "$(date +%H:%M:%S) extraccion RICE"; SITIO=RSP ANIO=2021 $PY -I scripts/planet_celdas.py 2>&1 | grep -v -i warn
  echo "$(date +%H:%M:%S) analisis RICE"; SITIO=RSP ANIO=2021 $PY -I scripts/planet_celdas_analisis.py 2>&1 | grep -v -i warn | tail -40
  echo "$(date +%H:%M:%S) TERMINADO RICE"; } >> resultados/auto_rice.log 2>&1
