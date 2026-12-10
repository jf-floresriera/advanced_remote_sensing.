# Guía 01: Arquitectura de datos y carga de información (tar spot en maíz)

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Organizar carpetas, formatos y alojamiento de datos de campo y teledetección sin exponer datos privados |
| Dificultad | Básico |
| Insumos | CSV de evaluaciones de campo (severidad, incidencia, fenología), polígonos de lotes, imágenes |
| Productos | Estructura de proyecto, `campo.gpkg`, rásteres en COG |
| Librerías | `geopandas`, `pandas`, `rasterio`, `rio-cogeo`, `pyarrow` |

## Contexto

La severidad de *Phyllachora maydis* se mide por planta y hoja en celdas de una grilla; el sensor integra el dosel completo. Antes de modelar hay que fijar una geometría única (lote, celda) que une ambos mundos. Un formato espacial (GeoPackage) evita perder el CRS y los atributos.

## Requisitos

```bash
pip install geopandas pandas rasterio rio-cogeo pyarrow
```

```text
proyecto/
├── codigo/            # scripts y cuadernos limpios (único contenido que va a GitHub)
├── datos_privados/    # campo.gpkg, polígonos, CSV originales (NO se versionan)
├── rasteres/          # COG por sitio, fecha y sensor
├── tablas/            # parquet de variables extraídas
├── resultados/        # figuras, mapas, modelos
└── guias/             # estas guías
```

## Procedimiento

### 1. Campo a GeoPackage
```python
import pandas as pd, geopandas as gpd
from shapely.geometry import box

campo = pd.read_csv("datos_privados/campo.csv", parse_dates=["Date"])
# celdas: una fila por celda y fecha; 'poligono' = geometría de la celda (WGS84)
celdas = gpd.read_file("datos_privados/celdas.gpkg")            # id_celda, geometry
g = celdas.merge(campo, on="id_celda")                          # une atributos por celda
g.to_file("datos_privados/campo.gpkg", layer="severidad", driver="GPKG")
```
Ajuste: `id_celda` debe coincidir con la clave de su base (por ejemplo sitio + fila + columna).

### 2. Ráster a COG
```python
from rio_cogeo.cogeo import cog_translate
from rio_cogeo.profiles import cog_profiles
cog_translate("entrada.tif", "rasteres/PPAC_2024-08-01_S2.tif", cog_profiles.get("deflate"), in_memory=False)
```

### 3. Dónde alojar cada cosa

| Tipo | Lugar | Regla |
|---|---|---|
| Código y cuadernos limpios | GitHub **privado** | Limpiar salidas de celdas; nunca claves |
| Datos de campo y coordenadas | Disco local + Drive restringido | Acceso general "Restringido" |
| Rásteres grandes | Drive/Colab | Descargar solo lo necesario |
| Publicación final | Zenodo | Con embargo hasta publicar |

## Validación
- `gpd.read_file(...).crs` debe ser el esperado y las geometrías válidas (`g.is_valid.all()`).
- Todas las celdas de la base de campo deben tener geometría (`g.geometry.isna().sum() == 0`).

## Respaldo
GitHub privado para código, Drive restringido para datos, Zenodo con embargo al final. Agregar un `.gitignore` que excluya `datos_privados/`, `rasteres/`, `resultados/`, `*.ipynb` con salidas y llaves.
