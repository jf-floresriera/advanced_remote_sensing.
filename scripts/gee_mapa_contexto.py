"""Mapa de contexto alternativo con Google Earth Engine (opcional; requiere cuenta y proyecto de GEE)."""
# ============================================================
# MAPA DE CONTEXTO CON GOOGLE EARTH ENGINE (ejecutar en Colab o Jupyter)
# Capas: condados (TIGER), maiz (USDA CDL), NAIP, Sentinel-2, y los lotes.
# PRIVACIDAD: el archivo tablas_privadas/lotes_privado.geojson (coordenadas de los lotes) NO se sube a GitHub.
# ============================================================
# 0. INSTALACION Y CONEXION A EARTH ENGINE
# !pip -q install geemap
import ee, json
PROYECTO_GEE = 'tu-proyecto-gee'  # <- CAMBIA por el ID de tu proyecto de Google Cloud
try:
    ee.Initialize(project=PROYECTO_GEE)
except Exception:
    ee.Authenticate(); ee.Initialize(project=PROYECTO_GEE)
print('Earth Engine listo')

# 1. Lotes (poligonos dibujados) y sitios
lotes = ee.FeatureCollection(json.load(open('tablas_privadas/lotes_privado.geojson')))
SITIOS = {'PPAC': ('Porter', '18127', 2024), 'RSP': ('LaPorte', '18091', 2021), 'SWPAC': ('Knox', '18083', 2021), 'SEPAC': ('Jennings', '18079', 2022)}

# 2. Capas
condados = ee.FeatureCollection('TIGER/2018/Counties').filter(ee.Filter.eq('STATEFP', '18'))
resaltados = condados.filter(ee.Filter.inList('GEOID', [v[1] for v in SITIOS.values()]))
cdl = ee.Image('USDA/NASS/CDL/2023').select('cropland'); maiz = cdl.eq(1).selfMask()                 # clase 1 = maiz
def naip(geom): return ee.ImageCollection('USDA/NAIP/DOQQ').filterBounds(geom).filterDate('2020-01-01', '2024-12-31').sort('system:time_start', False).mosaic()
def s2(geom, ini, fin): return (ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED').filterBounds(geom).filterDate(ini, fin)
                                 .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30)).median())

# 3. Mapa interactivo
import geemap
Mapa = geemap.Map(center=[40.0, -86.3], zoom=7)
Mapa.addLayer(maiz, {'palette': ['E06A00']}, 'Maiz 2023 (CDL)')
Mapa.addLayer(condados.style(color='555555', fillColor='00000000', width=0.5), {}, 'Condados')
Mapa.addLayer(resaltados.style(color='d62728', fillColor='00000000', width=2), {}, 'Condados de los sitios')
Mapa.addLayer(lotes.style(color='FFFF00', fillColor='00000000', width=2), {}, 'Lotes')
Mapa

# 4. Figuras estaticas por sitio (miniaturas): NAIP y Sentinel-2 con el lote encima, 100 m de margen
import requests
def miniatura(cod, anio, fuente='naip', salida=None, margen=150):
    lote = lotes.filter(ee.Filter.And(ee.Filter.eq('sitio', cod), ee.Filter.eq('anio', anio))).geometry()
    caja = lote.buffer(margen).bounds()
    if fuente == 'naip': img = naip(caja).visualize(bands=['R', 'G', 'B'], min=0, max=255)
    else: img = s2(caja, f'{anio}-07-15', f'{anio}-08-31').visualize(bands=['B4', 'B3', 'B2'], min=0, max=3000)
    borde = ee.Image().byte().paint(ee.FeatureCollection([ee.Feature(lote)]), 1, 2).visualize(palette=['FFFF00'])
    url = img.blend(borde).getThumbURL({'region': caja, 'dimensions': 900, 'format': 'png'})
    salida = salida or f'resultados/gee_{cod}_{anio}_{fuente}.png'
    open(salida, 'wb').write(requests.get(url, timeout=120).content); print('guardado', salida)
for cod, (_, _, anio) in SITIOS.items():
    miniatura(cod, anio, 'naip'); miniatura(cod, anio, 's2')
