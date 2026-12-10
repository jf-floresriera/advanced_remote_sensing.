"""Mapa de contexto: Indiana, condados, maiz (USDA NASS Cropland Data Layer) y los 4 sitios de estudio."""
import warnings; warnings.filterwarnings("ignore")
import sys, io, json, requests, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
BB = (-88.2, 37.7, -84.7, 41.8); W, H = 1400, 1640
cond = requests.get("https://raw.githubusercontent.com/plotly/datasets/master/geojson-counties-fips.json", timeout=90).json()["features"]; cond = [f for f in cond if f["id"].startswith("18")]
SITIOS = {"PPAC": (41.4536, -86.9412, "Porter", "18127"), "RICE": (41.3192, -86.8011, "LaPorte", "18091"), "SEPAC": (39.0601, -85.5299, "Jennings", "18079"), "SWPAC": (38.7484, -87.4843, "Knox", "18083")}
def cdl(anio):
    r = requests.get("https://nassgeodata.gmu.edu/CropScapeService/wms_cdlall.cgi", params=dict(service="WMS", request="GetMap", version="1.1.1", layers=f"cdl_{anio}", styles="", format="image/png", srs="EPSG:4326", bbox=",".join(map(str, BB)), width=W, height=H), timeout=180)
    return np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")).astype(int)
def maiz(a): return (abs(a[..., 0]-255) < 6) & (abs(a[..., 1]-211) < 8) & (a[..., 2] < 30)      # amarillo CDL = maiz
def rings(f):
    g = f["geometry"]; P = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]; return [np.array(p[0]) for p in P]
from shapely.geometry import shape
from shapely.ops import unary_union
from rasterio.features import rasterize
from rasterio.transform import from_bounds
IN = unary_union([shape(f["geometry"]) for f in cond])
def cdl_bb(anio, bb, w, h):
    r = requests.get("https://nassgeodata.gmu.edu/CropScapeService/wms_cdlall.cgi", params=dict(service="WMS", request="GetMap", version="1.1.1", layers=f"cdl_{anio}", styles="", format="image/png", srs="EPSG:4326", bbox=",".join(map(str, bb)), width=w, height=h), timeout=180)
    return np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")).astype(int)
def panel(a, anio, bb, w, h, etiquetas, lw):
    m = maiz(cdl_bb(anio, bb, w, h)); dentro = rasterize([(IN, 1)], out_shape=(h, w), transform=from_bounds(*bb, w, h), fill=0).astype(bool)
    img = np.where(m & dentro, 1.0, np.nan); a.imshow(np.where(dentro & ~m, 1.0, np.nan), extent=[bb[0], bb[2], bb[1], bb[3]], cmap="Greys", vmin=0, vmax=8, aspect=1/np.cos(np.radians((bb[1]+bb[3])/2)), interpolation="nearest")
    a.imshow(img, extent=[bb[0], bb[2], bb[1], bb[3]], cmap="YlOrBr", vmin=0, vmax=1.6, aspect=1/np.cos(np.radians((bb[1]+bb[3])/2)), interpolation="nearest")
    for f in cond:
        for r_ in rings(f): a.plot(r_[:, 0], r_[:, 1], color="0.25", lw=lw)
    for n, (la, lo, c, fips) in SITIOS.items():
        if not (bb[0] < lo < bb[2] and bb[1] < la < bb[3]): continue
        for f in cond:
            if f["id"] == fips:
                for r_ in rings(f): a.plot(r_[:, 0], r_[:, 1], color="tab:red", lw=1.3)
        a.plot(lo, la, "o", ms=5, mfc="w", mec="k", zorder=5); a.annotate(f"{n} ({c} Co.)", (lo, la), textcoords="offset points", xytext=etiquetas[n], fontsize=6, fontweight="bold", zorder=6, bbox=dict(fc="w", ec="none", alpha=.8, pad=.6))
    a.set_xlim(bb[0], bb[2]); a.set_ylim(bb[1], bb[3]); a.set_xlabel("longitud"); a.set_ylabel("latitud")
fig, axs = plt.subplots(1, 2, figsize=(ANCHO, ANCHO*.58), constrained_layout=True, gridspec_kw={"width_ratios": [1, 1.25]})
panel(axs[0], 2023, BB, 1100, 1290, {"PPAC": (-4, 8), "RICE": (6, -9), "SEPAC": (6, -2), "SWPAC": (6, -2)}, .35); axs[0].set_title("Indiana: maíz 2023 (USDA NASS CDL) y condados de los sitios", fontsize=7)
ZB = (-87.35, 41.2, -86.55, 41.6); panel(axs[1], 2023, ZB, 1500, 750, {"PPAC": (-60, 8), "RICE": (6, -10)}, .6); axs[1].set_title("Detalle del noroeste: PPAC y RICE", fontsize=7)
axs[0].plot([], [], "s", color="#E06A00", label="maíz"); axs[0].plot([], [], "s", color="0.6", label="otros usos"); axs[0].legend(loc="lower left", fontsize=6)
for a, l in zip(axs, "ab"): a.text(.02, .97, f"({l})", transform=a.transAxes, fontweight="bold", va="top", fontsize=9, bbox=dict(fc="w", ec="none", pad=1))
fig.savefig("resultados/FigE_mapa_indiana_maiz.png", dpi=300); print("ok")
