"""Figura de contexto: (a) ubicacion de los 4 sitios, (b-e) lote sobre imagen aerea de alta resolucion (NAIP/Esri), con area y escala."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, math
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="25", VSI_CACHE="TRUE")
import io, requests
from PIL import Image
import numpy as np, pandas as pd, rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.warp import transform
from rasterio.enums import Resampling
from shapely.geometry import Polygon
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES, RICE_ZONA_ANOMALA; from estilo_mdpi import ANCHO
M = 111080.0
SIT = [("PPAC", 2024, "PPAC (Porter Co.)"), ("RSP", 2021, "RICE (LaPorte Co.)"), ("SWPAC", 2021, "SWPAC (Knox Co.)"), ("SEPAC", 2022, "SEPAC (Jennings Co.)")]
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha", "siembra"]); cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
fig = plt.figure(figsize=(ANCHO, ANCHO*.78)); gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1]); axA = fig.add_subplot(gs[0, 0]); axs = [fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
def area_ha(poly):
    la = np.mean([p[1] for p in poly]); return Polygon([(x*M*math.cos(math.radians(la)), y*M) for x, y in poly]).area / 1e4
cen = {}
for (cod, anio, nombre), a in zip(SIT, axs):
    poly = LOTES[(anio, cod)][0]; xs, ys = zip(*poly); cen[nombre] = (np.mean(xs), np.mean(ys)); ha = area_ha(poly)
    pad = 0.0012; bb = [min(xs)-pad*1.3, min(ys)-pad, max(xs)+pad*1.3, max(ys)+pad]; W = 1400; H = int(W*(bb[3]-bb[1])/((bb[2]-bb[0])*math.cos(math.radians(np.mean(ys)))))
    img = None
    for u in ["https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPImagery/ImageServer/exportImage", "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/export"]:
        try:
            rq = requests.get(u, params=dict(bbox=",".join(map(str, bb)), bboxSR=4326, imageSR=4326, size=f"{W},{H}", format="jpg", f="image"), timeout=60)
            if "image" in rq.headers.get("content-type", ""): img = np.asarray(Image.open(io.BytesIO(rq.content)).convert("RGB")); fuente = "USGS NAIP" if "nationalmap" in u else "Esri World Imagery"; break
        except Exception: pass
    a.imshow(img, extent=[bb[0], bb[2], bb[1], bb[3]], aspect=1/math.cos(math.radians(np.mean(ys))))
    a.plot(list(xs) + [xs[0]], list(ys) + [ys[0]], "y-", lw=1.2)
    if cod == "RSP": zx, zy = zip(*RICE_ZONA_ANOMALA); a.plot(list(zx) + [zx[0]], list(zy) + [zy[0]], "c--", lw=.9)
    k = M*math.cos(math.radians(np.mean(ys))); a.plot([bb[0]+.0002, bb[0]+.0002+100/k], [bb[1]+.0003]*2, "w-", lw=2); a.text(bb[0]+.0002, bb[1]+.0005, "100 m", color="w", fontsize=7)
    a.set_title(f"{nombre}\n{ha:.1f} ha · {fuente}", fontsize=7); a.set_xticks([]); a.set_yticks([])
for a, l in zip([axA] + axs, "abcde"): a.text(.02, .97, f"({l})", transform=a.transAxes, fontweight="bold", va="top", color="k" if a is axA else "w", fontsize=9)
for n, (x, y) in cen.items(): axA.plot(x, y, "ro"); axA.annotate(n.split(" (")[0], (x, y), textcoords="offset points", xytext=(4, 4), fontsize=7)
axA.set_xlabel("longitud"); axA.set_ylabel("latitud"); axA.set_title("Indiana (EE. UU.): sitios de estudio", fontsize=7); axA.grid(alpha=.3); axA.set_aspect(1/math.cos(math.radians(40)))
fig.tight_layout(); fig.savefig("resultados/FigC_contexto_lotes.png", dpi=300); print("ok")
