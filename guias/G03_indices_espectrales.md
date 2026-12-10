# Guía 03: Índices espectrales para tar spot

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Calcular índices de vigor, clorofila/borde rojo, senescencia y humedad por píxel |
| Dificultad | Básico |
| Insumos | Reflectancia por banda (Guía 02) |
| Productos | Rásteres o arrays de índices |
| Librerías | `spyndex`, `numpy`, `xarray` |

## Contexto

*Phyllachora maydis* forma estromas negros que reducen clorofila y aceleran la senescencia. Los índices de borde rojo (NDRE, CIre) responden al contenido de clorofila; PSRI responde a la relación carotenoides/clorofila; NDMI y NBR responden a humedad y daño. Como la madurez natural también cambia estos índices, siempre se analizan controlando el tiempo (días después de siembra) o como anomalía respecto al lote en cada fecha.

## Requisitos
```bash
pip install spyndex numpy xarray
```

## Catálogo

| Grupo | Índice | Fórmula |
|---|---|---|
| Vigor | NDVI | $NDVI = \frac{NIR - Red}{NIR + Red}$ |
| Vigor | SAVI | $SAVI = \frac{NIR - Red}{NIR + Red + L}(1+L),\; L = 0.5$ |
| Clorofila | NDRE | $NDRE = \frac{NIR - RE}{NIR + RE}$ |
| Clorofila | CIre | $CI_{re} = \frac{NIR}{RE} - 1$ |
| Clorofila | GNDVI | $GNDVI = \frac{NIR - Green}{NIR + Green}$ |
| Senescencia | PSRI | $PSRI = \frac{Red - Blue}{RE}$ |
| Humedad | NDMI | $NDMI = \frac{NIR - SWIR1}{NIR + SWIR1}$ |

## Procedimiento

### 1. Con spyndex
```python
import spyndex, numpy as np
# bandas en reflectancia 0-1 (Sentinel-2: B02=B, B03=G, B04=R, B05=RE1, B08=N, B11=S1)
params = dict(B=b02, G=b03, R=b04, RE1=b05, N=b08, S1=b11, L=0.5)
idx = spyndex.computeIndex(["NDVI", "SAVI", "GNDVI", "NDMI"], params)
```
Verifique con `spyndex.indices["PSRI"].formula` qué banda de borde rojo usa cada índice antes de reportarlo: la definición varía entre autores y debe quedar escrita en el método del artículo.

### 2. Implementación manual (control total)
```python
def nd(a, b): return (a - b) / (a + b + 1e-9)
ndvi = nd(b08, b04); ndre = nd(b08, b05); gndvi = nd(b08, b03)
cire = b08 / b05 - 1
psri = (b04 - b02) / b06            # borde rojo 2 (B06, 740 nm), cercano al PSRI original
```

### 3. Bandas según sensor
- Sentinel-2: borde rojo B05, B06, B07; B8A; SWIR B11, B12 (20 m).
- PlanetScope 8 bandas: costal, azul, verde I, verde II, amarillo, rojo, borde rojo, NIR; **sin SWIR**, por lo que NDMI y NBR no existen.

## Validación
- Los índices deben quedar en sus rangos (NDVI en [-1, 1]); revisar infinitos por divisiones entre cero.
- Graficar la curva del lote por días después de siembra: forma de campana esperada.

## Respaldo
Tabla de índices por lote y fecha en `tablas/` (parquet); no es necesario guardar el ráster de cada índice.
