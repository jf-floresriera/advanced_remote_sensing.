# Guía 04: Verdad de campo y tabla maestra

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Unir severidad, incidencia y fenología con los valores espectrales por celda o lote |
| Dificultad | Intermedio |
| Insumos | `campo.gpkg` (Guía 01), rásteres de índices (Guía 03) |
| Productos | `tabla_maestra.parquet` |
| Librerías | `geopandas`, `rasterstats`, `pandas`, `pyarrow` |

## Contexto

La unidad de análisis debe ser la celda de muestreo, no el píxel, porque píxeles vecinos de la misma celda comparten la misma observación de campo (pseudo-replicación). Se resume cada celda con la **mediana** de sus píxeles (más robusta a bordes y píxeles anómalos que la media) y se guarda también la media y el número de píxeles para comparar.

Definiciones de severidad que se prueban, porque el sensor ve toda la planta: dosel superior, hoja de mazorca, máximo de 3 hojas, suma de 3 hojas y promedio de 3 hojas. La incidencia es el porcentaje de plantas con tar spot > 0.

## Requisitos
```bash
pip install geopandas rasterstats pandas pyarrow
```

## Procedimiento

### 1. Extraer estadísticos por celda
```python
import geopandas as gpd, pandas as pd
from rasterstats import zonal_stats

celdas = gpd.read_file("datos_privados/campo.gpkg", layer="celdas")
st = zonal_stats(celdas, "rasteres/PPAC_2024-08-01_NDVI.tif",
                 stats=["median", "mean", "count"], nodata=-9999)
celdas[["NDVI_med", "NDVI_media", "n_pix"]] = pd.DataFrame(st)[["median", "mean", "count"]].values
```
Descarte celdas con pocos píxeles (por ejemplo `n_pix < 4` en Planet de 3 m).

### 2. Alinear fechas
```python
# cada muestreo se une con la imagen limpia más cercana, tolerancia de 3 días
campo = campo.sort_values("fecha"); img = img.sort_values("fecha")
m = pd.merge_asof(campo, img, on="fecha", by="id_celda",
                  tolerance=pd.Timedelta("3D"), direction="nearest")
```

### 4. Variables derivadas
```python
m["dap"] = (m.fecha - m.siembra).dt.days                 # control de madurez
for c in [c for c in m if c.endswith("_med")]:
    m[c + "_anom"] = m[c] - m.groupby("fecha")[c].transform("median")   # anomalía vs lote
m.to_parquet("tablas/tabla_maestra.parquet")
```

## Validación
- Una fila por celda y fecha, sin duplicados (`m.duplicated(["id_celda","fecha"]).sum() == 0`).
- Mostrar cuántas celdas y fechas se pierden por nubes.
- Revisar que ninguna celda de borde o zona excluida (agua, parche salino) entre a la tabla.

## Respaldo
Parquet en `tablas/` (local y Drive restringido). No va a GitHub: contiene datos de campo.
