#!/usr/bin/env bash
# Reproduce el estudio en orden. Pasos marcados [CAMPO] requieren la base de datos de campo (privada, por solicitud);
# pasos [PLANET] requieren PL_API_KEY y descargan imágenes con cuota de Planet. Los demás usan solo datos abiertos.
set -e
PY=${PY:-python}
echo "1) Clima NASA POWER (libre)";                         $PY scripts/clima_todos.py
echo "2) Serie Sentinel-2 por lote (libre, ~30 min)";       SALIDA=resultados/s2_serie_v3.csv LOGF=resultados/progreso_s2.log $PY scripts/s2_serie_v2.py
echo "3) Sentinel-2 por celda [CAMPO]";                     $PY scripts/s2_celdas.py
echo "4) Análisis Sentinel-2, fenología y modelos [CAMPO]"; $PY scripts/analisis_s2_variables.py; $PY scripts/s2_celdas_analisis.py; $PY scripts/fenologia_s2.py; $PY scripts/ml_lote_clima_s2.py
if [ -n "$PL_API_KEY" ]; then
  echo "5) PlanetScope por celda [PLANET][CAMPO] (las imágenes deben estar en imagenes_planet/)"
  for e in "PPAC 2021" "PPAC 2024" "RSP 2021"; do set -- $e; SITIO=$1 ANIO=$2 $PY scripts/planet_celdas.py; SITIO=$1 ANIO=$2 $PY scripts/planet_celdas_analisis.py; done
  ANIO=2021 $PY scripts/planet_clima_fenologia.py; ANIO=2021 $PY scripts/planet_mejoras.py; $PY scripts/calibracion_planet_s2.py; $PY scripts/tuning_anidado.py
fi
echo "6) Figuras [CAMPO para las de severidad]";             $PY scripts/fig01_area_estudio.py; $PY scripts/fig04_localidades.py; $PY scripts/fig_ppac2024_paneles.py; $PY scripts/gifs_readme.py
echo "7) Manuscrito y material suplementario";             $PY scripts/manuscrito_plantilla.py; $PY scripts/material_suplementario.py
echo "Listo."
