"""Dos fechas (mitad y final de cultivo) del lote, sin grilla: RGB y NDVI Sentinel-2."""
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds
from pystac_client import Client
import planetary_computer as pc
sitio_lat, sitio_lon, radio = 41.3192, -86.8011, 900.0
fechas = sys.argv[1:3]
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
fig, ax = plt.subplots(2, 2, figsize=(11, 11))
for col, f in enumerate(fechas):
    it = sorted(cat.search(collections=["sentinel-2-l2a"], bbox=[sitio_lon-.003, sitio_lat-.003, sitio_lon+.003, sitio_lat+.003],
        datetime=f"{f}/{f}").items(), key=lambda i: i.properties["eo:cloud_cover"])[0]
    dl, dn = radio/111080, radio/(111080*np.cos(np.radians(sitio_lat))); B = {}
    for k in ["B04", "B03", "B02", "B08"]:
        with rasterio.open(it.assets[k].href) as s:
            bb = transform_bounds("EPSG:4326", s.crs, sitio_lon-dn, sitio_lat-dl, sitio_lon+dn, sitio_lat+dl)
            B[k] = s.read(1, window=from_bounds(*bb, s.transform)).astype(float)
    n = min(v.shape for v in B.values()); B = {k: v[:n[0], :n[1]] for k, v in B.items()}
    rgb = np.clip(np.dstack([B["B04"], B["B03"], B["B02"]]) / 3000, 0, 1) ** 0.8
    ndvi = (B["B08"]-B["B04"]) / (B["B08"]+B["B04"] + 1e-9)
    ax[0, col].imshow(rgb); ax[0, col].set_title(f"{it.datetime.date()} · color real")
    im = ax[1, col].imshow(ndvi, cmap="RdYlGn", vmin=0, vmax=0.95); ax[1, col].set_title("NDVI")
    for r in (0, 1): ax[r, col].set_xticks([]); ax[r, col].set_yticks([])
fig.colorbar(im, ax=ax[1, :], shrink=0.6, label="NDVI"); fig.suptitle("RICE 2021 · lote sin grilla (cuadro de 1,8 km)")
fig.savefig("resultados/RICE_2021_lote_sin_grilla.png", dpi=120, bbox_inches="tight"); print("ok")
