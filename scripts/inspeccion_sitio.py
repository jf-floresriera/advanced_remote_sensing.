"""Imagen Sentinel-2 del sitio SIN y CON la grilla reconstruida del preprint, en mitad y final de cultivo.
Cruz roja = centro dado por el preprint; cruz cian = coordenada del cuaderno de inventario (para ver la discrepancia)."""
import os, sys, warnings; warnings.filterwarnings("ignore")
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif")
import numpy as np, rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds, transform
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES
anio, cod, lat, lon, radio, mid, tarde, nota_lat, nota_lon = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6], sys.argv[7], sys.argv[8], sys.argv[9]
poly = LOTES[(anio, cod)][0]; cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
def escena(rango):
    it = list(cat.search(collections=["sentinel-2-l2a"], bbox=[lon-.003, lat-.003, lon+.003, lat+.003], datetime=rango).items())
    return sorted(it, key=lambda i: i.properties["eo:cloud_cover"])[0]
dl, dn = radio/111080, radio/(111080*np.cos(np.radians(lat))); fig, axs = plt.subplots(2, 2, figsize=(13, 13))
for fila, rango in enumerate([mid, tarde]):
    it = escena(rango); B = []
    for k in ["B04", "B03", "B02"]:
        with rasterio.open(it.assets[k].href) as s:
            bb = transform_bounds("EPSG:4326", s.crs, lon-dn, lat-dl, lon+dn, lat+dl); a = s.read(1, window=from_bounds(*bb, s.transform)).astype(float)
            off = it.assets[k].extra_fields.get("raster:bands", [{}])[0].get("offset", 0.0); B.append(a*1e-4 + off); crs, tr = s.crs, s.window_transform(from_bounds(*bb, s.transform))
    n = min(x.shape for x in B); rgb = np.clip(np.dstack([x[:n[0], :n[1]] for x in B]) / 0.3, 0, 1) ** 0.8
    ext = [tr.c, tr.c + tr.a*n[1], tr.f + tr.e*n[0], tr.f]
    for col in (0, 1):
        a = axs[fila, col]; a.imshow(rgb, extent=ext)
        if col == 1:
            xs, ys = transform("EPSG:4326", crs, [p[0] for p in poly] + [poly[0][0]], [p[1] for p in poly] + [poly[0][1]]); a.plot(xs, ys, color="yellow", lw=1.5)
        x0, y0 = transform("EPSG:4326", crs, [lon], [lat]); a.plot(x0, y0, "r+", ms=14, mew=2)
        x1, y1 = transform("EPSG:4326", crs, [float(nota_lon)], [float(nota_lat)]); a.plot(x1, y1, "c+", ms=14, mew=2)
        a.set_xlim(ext[0], ext[1]); a.set_ylim(ext[2], ext[3]); a.set_xticks([]); a.set_yticks([])
        a.set_title(f"{cod} {anio} · {it.datetime.date()} · nube {it.properties['eo:cloud_cover']:.0f}% · " + ("con grilla (amarillo)" if col else "sin grilla"), fontsize=9)
fig.suptitle(f"{cod} {anio}: ¿cae la grilla del preprint sobre un lote de maíz? (+ roja = preprint, + cian = cuaderno de inventario)\nCuadro de {2*radio/1000:.1f} km", y=.995)
fig.tight_layout(); fig.savefig(f"resultados/inspeccion_{cod}_{anio}.png", dpi=105); print("ok", cod, anio)
