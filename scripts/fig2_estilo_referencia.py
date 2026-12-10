"""Figura estilo 'Figure 2' del proyecto: (a) EE.UU. con Indiana (Albers), (b) sitios en Indiana, (c) lote enfatizado sobre Planet,
(d,e) Planet RGB vegetativo / reproductivo, (f,g) NDVI Sentinel-2 vegetativo / reproductivo (mediana de fechas claras). Sitio focal: PPAC 2024."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, io, json, glob, math, requests, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="25", VSI_CACHE="TRUE")
import matplotlib.pyplot as plt, rasterio
from matplotlib.patches import Polygon as MP, Rectangle
from PIL import Image
from pyproj import Transformer
from rasterio.windows import from_bounds
from rasterio.warp import transform
from rasterio.enums import Resampling
from scipy.ndimage import binary_dilation
from shapely.geometry import shape
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES; from estilo_mdpi import ANCHO
M = 111080.0; COD, ANIO = "PPAC", 2024; poly = LOTES[(ANIO, COD)][0]; xs, ys = zip(*poly); lc = (np.mean(xs), np.mean(ys))
SIT = {"PPAC": (41.4536, -86.9412, "o", "#1f77b4", "Pinney Purdue AC · Porter Co. · 225 m"), "RICE": (41.3192, -86.8011, "s", "#d62728", "Purdue Mary S. Rice Farm · LaPorte Co. · 204 m"),
       "SEPAC": (39.0601, -85.5299, "^", "#2ca02c", "Southeast Purdue AC · Jennings Co. · 244 m"), "SWPAC": (38.7484, -87.4843, "D", "#ff7f0e", "Southwest Purdue AC · Knox Co. · 154 m")}
cond = [f for f in requests.get("https://raw.githubusercontent.com/plotly/datasets/master/geojson-counties-fips.json", timeout=90).json()["features"] if f["id"].startswith("18")]
estados = json.load(open("/private/tmp/claude-501/s/958839831094/scratchpad/us.json"))["features"]; tr = Transformer.from_crs(4326, 5070, always_xy=True)
def rings(g): P = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]; return [np.array(p[0]) for p in P]
fig = plt.figure(figsize=(ANCHO, ANCHO*.64)); gs = fig.add_gridspec(2, 12, left=.03, right=.99, top=.945, bottom=.2, wspace=1.4, hspace=.16, height_ratios=[1.1, 1])
# (a) EE.UU. Albers
a = fig.add_subplot(gs[0, 0:5])
for f in estados:
    nm = f["properties"]["name"]
    if nm in ("Alaska", "Hawaii", "Puerto Rico"): continue
    for r in rings(f["geometry"]):
        x, y = tr.transform(r[:, 0], r[:, 1]); a.fill(x, y, fc="#c9d9a6" if nm == "Indiana" else "#f1f1ee", ec="0.55", lw=.3)
x0, y0 = tr.transform(-88.5, 37.4); x1, y1 = tr.transform(-84.4, 42.0); a.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fc="none", ec="k", lw=.8))
a.annotate("Indiana", (x0, y1), textcoords="offset points", xytext=(-6, 8), fontsize=6, fontweight="bold", ha="right"); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); a.set_facecolor("#dbe9f4")
a.set_title("Ubicación en Estados Unidos", fontsize=6.5, loc="left", pad=2)
# (b) sitios en Indiana
b = fig.add_subplot(gs[0, 5:8]); ar = 1/math.cos(math.radians(39.8))
for f in cond:
    for r in rings(f["geometry"]): b.plot(r[:, 0], r[:, 1], color="0.6", lw=.3)
b.set_aspect(ar); b.set_xlim(-88.2, -84.7); b.set_ylim(37.7, 41.85)
for n, (la, lo, mk, col, _) in SIT.items():
    b.plot(lo, la, mk, color=col, ms=5 if n != COD else 7, mec="k", mew=.5, zorder=5); b.annotate(n, (lo, la), textcoords="offset points", xytext=(5, 2) if n not in ("PPAC",) else (-4, 5), ha="left" if n != "PPAC" else "right", fontsize=5.5, fontweight="bold" if n == COD else "normal")
b.tick_params(labelsize=4.5, length=2); b.set_title("Sitios de estudio en Indiana", fontsize=6.5, loc="left", pad=2)
# ventana del lote
k = M*math.cos(math.radians(lc[1])); half_w, half_h = 330, 220; bb = [lc[0]-half_w/k, lc[1]-half_h/M, lc[0]+half_w/k, lc[1]+half_h/M]; arl = 1/math.cos(math.radians(lc[1]))
def planet(mos):
    f = glob.glob(f"imagenes_planet/basemap/{COD}_{ANIO}_{mos}_z17.png")[0]; m = json.load(open(f.replace(".png", ".json"))); return np.asarray(Image.open(f)), [m["oeste"], m["este"], m["sur"], m["norte"]]
def enfatizar(ax, atenuar=True):
    P = np.array(poly); ax.add_patch(MP(P, closed=True, fc="none", ec="#FFEB3B", lw=1.6, zorder=6))
    if atenuar:
        outer = np.array([[bb[0], bb[1]], [bb[2], bb[1]], [bb[2], bb[3]], [bb[0], bb[3]]]); ax.add_patch(MP(np.vstack([outer, outer[0], P[::-1], P[-1]]), closed=True, fc="k", ec="none", alpha=.45, zorder=5))
    ax.set_xlim(bb[0], bb[2]); ax.set_ylim(bb[1], bb[3]); ax.set_xticks([]); ax.set_yticks([])
def escala(ax, c="w"): ax.plot([bb[0]+.0002, bb[0]+.0002+100/k], [bb[1]+.00028]*2, "-", color=c, lw=2, zorder=7); ax.text(bb[0]+.0002, bb[1]+.0005, "100 m", color=c, fontsize=5, zorder=7)
# (c) lote enfatizado
c = fig.add_subplot(gs[0, 8:12]); img, e = planet("global_monthly_2024_08_mosaic"); c.imshow(img, extent=[e[0], e[1], e[2], e[3]], aspect=arl); enfatizar(c); escala(c)
c.set_title("PPAC: lote de estudio · Planet ago-2024", fontsize=6.5, loc="left", pad=2)
# (d,e) Planet RGB por etapa
for col, (mos, tit) in enumerate([("global_monthly_2024_06_mosaic", "Planet RGB · vegetativo (jun-2024)"), ("global_monthly_2024_08_mosaic", "Planet RGB · reproductivo (ago-2024)")]):
    ax = fig.add_subplot(gs[1, 0+col*3:3+col*3]); img, e = planet(mos); ax.imshow(img, extent=[e[0], e[1], e[2], e[3]], aspect=arl); enfatizar(ax, False); escala(ax); ax.set_title(tit, fontsize=6, loc="left", pad=2)
# (f,g) NDVI Sentinel-2, mediana de fechas claras
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
def ndvi(ini, fin):
    its = list(cat.search(collections=["sentinel-2-l2a"], bbox=bb, datetime=f"{ini}/{fin}").items()); pil = []; X, Y = None, None
    for it in its:
        with rasterio.open(it.assets["B04"].href) as r: crs = r.crs
        X, Y = transform("EPSG:4326", crs, [bb[0], bb[2]], [bb[1], bb[3]]); sh = (int((Y[1]-Y[0])/10), int((X[1]-X[0])/10)); bd = {}
        for b in ["B04", "B08", "SCL"]:
            with rasterio.open(it.assets[b].href) as r2: bd[b] = r2.read(1, window=from_bounds(X[0], Y[0], X[1], Y[1], r2.transform), out_shape=sh, resampling=Resampling.nearest)
        rb = it.assets["B04"].extra_fields.get("raster:bands", [{}])[0]; off = rb.get("offset", -0.1 if float(it.properties.get("s2:processing_baseline", "0")) >= 4 else 0.0); sc = rb.get("scale", 1e-4)
        red = bd["B04"]*sc+off; nir = bd["B08"]*sc+off; ok = np.isin(bd["SCL"], [4, 5]) & ~binary_dilation(np.isin(bd["SCL"], [1, 3, 8, 9, 10]), iterations=1) & (bd["B08"] > 0)
        if ok.mean() < .9: continue
        v = (nir-red)/(nir+red+1e-9); v[~ok] = np.nan; pil.append(v)
    return np.nanmedian(np.stack(pil), axis=0), len(pil)
for col, (ini, fin, tit) in enumerate([("2024-06-15", "2024-07-10", "NDVI Sentinel-2 · vegetativo"), ("2024-08-05", "2024-09-05", "NDVI Sentinel-2 · reproductivo")]):
    nd, n = ndvi(ini, fin); ax = fig.add_subplot(gs[1, 6+col*3:9+col*3] if col == 0 else gs[1, 9:12]); im = ax.imshow(nd, extent=[bb[0], bb[2], bb[1], bb[3]], aspect=arl, cmap="YlGn", vmin=0, vmax=.9, interpolation="nearest")
    enfatizar(ax, False); escala(ax, "k"); ax.set_title(f"{tit} ({n} fechas)", fontsize=6, loc="left", pad=2); last = im
cax = fig.add_axes([.54, .135, .42, .012]); cb = fig.colorbar(last, cax=cax, orientation="horizontal"); cb.ax.tick_params(labelsize=5); cb.set_label("NDVI = (B8 − B4)/(B8 + B4)", fontsize=5.5, labelpad=1)
for ax, l in zip(fig.axes, "abcdefg"): ax.text(.02, .96, f"({l})", transform=ax.transAxes, fontweight="bold", va="top", fontsize=8, bbox=dict(fc="w", ec="none", pad=.6, alpha=.8), zorder=10)
fig.text(.03, .14, "● PPAC: Pinney Purdue AC (Porter Co., 225 m)\n■ RICE: Purdue Mary S. Rice Farm (LaPorte Co., 204 m)\n▲ SEPAC: Southeast Purdue AC (Jennings Co., 244 m)\n◆ SWPAC: Southwest Purdue AC (Knox Co., 154 m)", fontsize=5, color="0.2", va="top", linespacing=1.35)
fig.text(.03, .012, "Planet basemap (Planet Labs PBC); Sentinel-2 L2A (Copernicus/ESA), mediana de fechas claras (máscara SCL); condados: U.S. Census Bureau; Albers (EPSG:5070).", fontsize=4.6, color="0.35")
fig.savefig("resultados/Fig2_estilo_referencia.png", dpi=300); print("ok")
