# Guía 06: Mapas de severidad y preparación para publicación

## Ficha técnica

| Campo | Contenido |
|---|---|
| Objetivo | Generar mapas predictivos en GeoTIFF y figuras multipanel a 300 DPI |
| Dificultad | Intermedio |
| Insumos | Modelo entrenado (Guía 05), rásteres de índices (Guía 03) |
| Productos | GeoTIFF de severidad, figuras con paneles a), b), c)... |
| Librerías | `rasterio`, `matplotlib`, `numpy` |

## Contexto

El mapa de severidad convierte el modelo en una herramienta de manejo. Para publicar, cada figura necesita paneles rotulados, escalas de color consistentes y resolución de 300 DPI.

## Requisitos
```bash
pip install rasterio matplotlib numpy
```

## Procedimiento

### 1. Predecir en cada píxel y guardar COG/GeoTIFF
```python
import rasterio, numpy as np
with rasterio.open("rasteres/features.tif") as src:          # una banda por variable, en el orden de X_cols
    X = src.read().reshape(src.count, -1).T
    ok = np.isfinite(X).all(axis=1)
    pred = np.full(X.shape[0], np.nan, "float32")
    pred[ok] = np.expm1(mod.predict(X[ok]))
    perfil = src.profile | dict(count=1, dtype="float32", nodata=np.nan, compress="deflate")
    with rasterio.open("resultados/severidad_pred.tif", "w", **perfil) as dst:
        dst.write(pred.reshape(src.height, src.width), 1)
```

### 2. Figura multipanel con letras
```python
import matplotlib.pyplot as plt, string
fig, axs = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
for a, letra in zip(axs.ravel(), string.ascii_lowercase):
    a.text(0.02, 0.97, f"({letra})", transform=a.transAxes, fontweight="bold", va="top")
# a) mapa de severidad observada  b) predicha  c) serie de tiempo  d) dispersión observada vs predicha
fig.savefig("resultados/Fig4.png", dpi=300)
```

### 3. Tablas
Exportar con `DataFrame.to_csv` y `to_latex`. Incluir: sitios y fechas (T1), resumen de la epidemia (T2), mejores índices (T3), desempeño de modelos (T4).

### 4. Normas de figura
- Escala de color igual entre paneles comparables; paleta apta para daltónicos.
- Unidades y fechas en los ejes; barra de escala y norte en mapas.
- Describir en el pie de figura el estadístico (mediana) y el tamaño de muestra.

## Validación
- Superponer el mapa con la grilla de campo: la severidad predicha en cada celda debe acercarse a la observada.
- Verificar que las zonas excluidas (bordes, agua) salen enmascaradas.

## Respaldo
Figuras y GeoTIFF: Drive restringido y, al aceptarse el artículo, Zenodo. Los datos de campo y coordenadas no se publican hasta entonces.
