"""Dibuja una grilla (GeoJSON) sobre una imagen Sentinel-2 RGB gratuita. Uso:
python mapa_grilla.py SITIO FECHA GEOJSON SALIDA.png RADIO_M"""
import sys, json, warnings; warnings.filterwarnings("ignore")
import numpy as np, rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds, transform
from pystac_client import Client
import planetary_computer as pc
sitios = {"PPAC": (41.4536, -86.9412), "RICE": (41.3192, -86.8011)}
sitio, fecha, gj, out, radio = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
lat, lon = sitios[sitio]; b = 0.003
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
it = [i for i in cat.search(collections=["sentinel-2-l2a"], bbox=[lon-b, lat-b, lon+b, lat+b],
      datetime=f"{fecha}/{fecha}").items()]
it.sort(key=lambda i: i.properties["eo:cloud_cover"]); it = it[0]
dl, dn = radio/111080, radio/(111080*np.cos(np.radians(lat)))
bandas = []
for k in ["B04", "B03", "B02"]:
    with rasterio.open(it.assets[k].href) as s:
        bb = transform_bounds("EPSG:4326", s.crs, lon-dn, lat-dl, lon+dn, lat+dl)
        w = from_bounds(*bb, s.transform); bandas.append(s.read(1, window=w).astype(float)); crs, tr = s.crs, s.window_transform(w)
n = min(x.shape for x in bandas); rgb = np.dstack([x[:n[0], :n[1]] for x in bandas])
rgb = np.clip(rgb / 3000, 0, 1) ** 0.8
ext = [tr.c, tr.c + tr.a * n[1], tr.f + tr.e * n[0], tr.f]
fig, ax = plt.subplots(figsize=(8, 8)); ax.imshow(rgb, extent=ext)
for f in json.load(open(gj))["features"]:
    xy = np.array(f["geometry"]["coordinates"][0]); X, Y = transform("EPSG:4326", crs, xy[:, 0], xy[:, 1])
    ax.plot(X, Y, color="yellow", lw=0.7)
ax.set_title(f"{sitio} · Sentinel-2 {it.datetime.date()} · nube {it.properties['eo:cloud_cover']:.0f}%\n(grilla amarilla; píxel = 10 m)")
ax.set_xticks([]); ax.set_yticks([]); fig.savefig(out, dpi=130, bbox_inches="tight"); print("guardado", out)
