# Guía 02: Adquisición y preprocesamiento de imágenes (Sentinel-2 y PlanetScope)

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Obtener reflectancia de superficie limpia (sin nubes, sombras ni errores de escala) sobre el lote |
| Dificultad | Intermedio |
| Insumos | Polígono del lote, fechas de siembra y de muestreo |
| Productos | Reflectancia por banda y píxel con máscara, por fecha |
| Librerías | `pystac-client`, `planetary-computer`, `rasterio`, `shapely`, `numpy` |

## Contexto

La reflectancia debe ser comparable entre fechas. Dos errores frecuentes bajan la calidad: (1) nubes y sombras que simulan caídas de índice y (2) el desplazamiento de reflectancia (*offset*) de −0.1 que se aplica a escenas Sentinel-2 L2A posteriores a enero de 2022; sin corregirlo, el NDVI queda sesgado a la baja. Por eso se lee el `scale` y el `offset` de cada banda en los metadatos STAC.

## Requisitos
```bash
pip install pystac-client planetary-computer rasterio shapely numpy pandas
```

## Procedimiento

### 1. Buscar escenas
```python
import planetary_computer as pc, pandas as pd
from pystac_client import Client
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
bbox = [lon_min, lat_min, lon_max, lat_max]            # caja del lote
items = list(cat.search(collections=["sentinel-2-l2a"], bbox=bbox,
                        datetime="2024-05-10/2024-10-15",
                        query={"eo:cloud_cover": {"lt": 50}}).items())
```

### 2. Lectura por ventana, escala/offset y máscara
```python
import numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.enums import Resampling
from rasterio.warp import transform_bounds

def leer(item, banda, bbox_wgs84, forma=None):
    with rasterio.open(item.assets[banda].href) as r:
        b = transform_bounds("EPSG:4326", r.crs, *bbox_wgs84)
        w = from_bounds(*b, r.transform)
        a = r.read(1, window=w, out_shape=forma, resampling=Resampling.nearest)
    rb = item.assets[banda].extra_fields.get("raster:bands", [{}])[0]
    return a.astype(float) * rb.get("scale", 1e-4) + rb.get("offset", 0.0)   # corrige el offset

scl = leer(item, "SCL", bbox)                          # clasificación de escena
claro = np.isin(scl, [4, 5])                           # solo vegetación (4) y suelo (5)
```
Las bandas de 20 m (B05, B06, B8A, B11, B12) se remuestrean a la malla de 10 m con `out_shape`.

### 3. Criterio de fecha utilizable
Aceptar la fecha si al menos 70 % de los píxeles del lote están claros. Registrar el porcentaje en la tabla.

### 4. PlanetScope (8 bandas)
- Producto: `analytic_8b_sr_udm2` (reflectancia de superficie + máscara de calidad UDM2).
- Ordenar con la API de pedidos y la herramienta `clip` al polígono del lote para no gastar cuota.
- Aplicar UDM2: conservar píxeles `clear` y descartar `cloud`, `shadow`, `haze`.
- La cuota se cobra por área del recorte, con posible mínimo por escena; hacer primero una prueba sin pedir (*dry run*) y confirmar el costo.

## Validación
- La mediana del NDVI en cultivo pleno debería estar en 0.7 a 0.9. Valores en 0.6 en años posteriores a 2022 indican offset sin corregir.
- Graficar la serie del lote por fecha: no debe haber caídas bruscas aisladas sin explicación (nubes).
- Comparar Sentinel-2 y Planet el mismo día: correlación alta (>0.9) del NDVI.

## Respaldo
Guardar las lecturas como COG en `rasteres/` y la tabla de fechas aceptadas en `tablas/`. No subir imágenes a GitHub.
