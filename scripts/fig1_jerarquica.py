"""Figura 1 jerarquica: ESTADO (a) -> CONDADOS (b-d) -> LOTES (e-t: NAIP | Planet | NDVI | NDRE de Sentinel-2). Todos los sitios y indices en una sola figura."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, io, json, glob, math, requests, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="25", VSI_CACHE="TRUE")
import matplotlib.pyplot as plt, rasterio
from PIL import Image
from rasterio.windows import from_bounds
from rasterio.warp import transform
from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.transform import from_bounds as fb
from shapely.geometry import shape, Polygon
from shapely.ops import unary_union
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES, RICE_ZONA_ANOMALA; from estilo_mdpi import ANCHO
M = 111080.0; BB = (-88.2, 37.7, -84.7, 41.8); ASP = 1.5
SIT = [("PPAC", 2024, "PPAC", "Porter", "18127"), ("RSP", 2021, "RICE", "LaPorte", "18091"), ("SWPAC", 2021, "SWPAC", "Knox", "18083"), ("SEPAC", 2022, "SEPAC", "Jennings", "18079")]
cond = [f for f in requests.get("https://raw.githubusercontent.com/plotly/datasets/master/geojson-counties-fips.json", timeout=90).json()["features"] if f["id"].startswith("18")]; IN = unary_union([shape(f["geometry"]) for f in cond])
def rings(f): g = f["geometry"]; P = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]; return [np.array(p[0]) for p in P]
def cdl(bb, w, h):
    r = requests.get("https://nassgeodata.gmu.edu/CropScapeService/wms_cdlall.cgi", params=dict(service="WMS", request="GetMap", version="1.1.1", layers="cdl_2023", styles="", format="image/png", srs="EPSG:4326", bbox=",".join(map(str, bb)), width=w, height=h), timeout=180)
    c = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")).astype(int); m = (abs(c[..., 0]-255) < 6) & (abs(c[..., 1]-211) < 8) & (c[..., 2] < 30)
    return m & rasterize([(IN, 1)], out_shape=(h, w), transform=fb(*bb, w, h), fill=0).astype(bool), rasterize([(IN, 1)], out_shape=(h, w), transform=fb(*bb, w, h), fill=0).astype(bool)
def mapa(a, bb, w, h, lw, resaltar=True):
    m, d = cdl(bb, w, h); ext = [bb[0], bb[2], bb[1], bb[3]]; ar = 1/math.cos(math.radians((bb[1]+bb[3])/2))
    a.imshow(np.where(d & ~m, 1.0, np.nan), extent=ext, cmap="Greys", vmin=0, vmax=8, aspect=ar); a.imshow(np.where(m, 1.0, np.nan), extent=ext, cmap="YlOrBr", vmin=0, vmax=1.6, aspect=ar, interpolation="nearest")
    for f in cond:
        for q in rings(f): a.plot(q[:, 0], q[:, 1], color="0.3", lw=lw)
    if resaltar:
        for *_, fips in SIT:
            for f in cond:
                if f["id"] == fips:
                    for q in rings(f): a.plot(q[:, 0], q[:, 1], color="tab:red", lw=min(lw*3, 1.0))
    a.set_xlim(bb[0], bb[2]); a.set_ylim(bb[1], bb[3]); a.tick_params(labelsize=5, length=2)
def cen(cod, anio): xs, ys = zip(*LOTES[(anio, cod)][0]); return np.mean(xs), np.mean(ys)
def area_ha(p): la = np.mean([q[1] for q in p]); return Polygon([(x*M*math.cos(math.radians(la)), y*M) for x, y in p]).area/1e4
def ventana(poly, margen=60):
    xs, ys = zip(*poly); la = np.mean(ys); k = M*math.cos(math.radians(la)); w = (max(xs)-min(xs))*k+2*margen; h = (max(ys)-min(ys))*M+2*margen
    if w/h < ASP: w = h*ASP
    else: h = w/ASP
    cx, cy = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2; return [cx-w/2/k, cy-h/2/M, cx+w/2/k, cy+h/2/M]
fig = plt.figure(figsize=(ANCHO, ANCHO*1.12)); top = fig.add_gridspec(2, 3, left=.055, right=.995, top=.975, bottom=.605, wspace=.2, hspace=.22, width_ratios=[.9, 1, 1])
bot = fig.add_gridspec(4, 4, left=.075, right=.995, top=.575, bottom=.05, wspace=.03, hspace=.05)
# ---- (a) estado ----
a = fig.add_subplot(top[:, 0]); mapa(a, BB, 1000, 1170, .2); off = {"PPAC": (-30, 5), "RICE": (3, -8), "SWPAC": (5, -3), "SEPAC": (-26, 6)}
for cod, anio, nom, cn, _ in SIT:
    x, y = cen(cod, anio); a.plot(x, y, "o", ms=3, mfc="w", mec="k", mew=.7, zorder=5); a.annotate(nom, (x, y), textcoords="offset points", xytext=off[nom], fontsize=5, fontweight="bold", zorder=6, bbox=dict(fc="w", ec="none", alpha=.85, pad=.3))
a.set_title("Estado: Indiana · maíz 2023", fontsize=6.5, pad=2); a.text(.04, .97, "(a)", transform=a.transAxes, fontweight="bold", va="top", fontsize=8)
a.plot([], [], "s", color="#E06A00", label="maíz (CDL)"); a.plot([], [], "s", color="0.8", label="otros usos"); a.plot([], [], "-", color="tab:red", label="condado del sitio"); a.legend(loc="lower left", fontsize=4.8, borderpad=.3, handlelength=1)
# ---- (b-d) condados ----
ZON = [("Noroeste: Porter y LaPorte", (-87.35, 41.19, -86.55, 41.62), ["PPAC", "RSP"]), ("Suroeste: Knox", (-87.9, 38.55, -87.1, 38.98), ["SWPAC"]), ("Sureste: Jennings", (-85.95, 38.85, -85.15, 39.28), ["SEPAC"])]
for (tit, bb, cods), pos, l in zip(ZON, [(0, 1), (0, 2), (1, 1)], "bcd"):
    a = fig.add_subplot(top[pos]); mapa(a, bb, 900, 470, .5)
    for cod, anio, nom, cn, _ in SIT:
        if cod in cods:
            x, y = cen(cod, anio); a.plot(x, y, "s", ms=4, mfc="none", mec="yellow", mew=1, zorder=5); a.annotate(nom, (x, y), textcoords="offset points", xytext=(5, -2) if nom != "PPAC" else (-5, 5), ha="left" if nom != "PPAC" else "right", fontsize=5.5, fontweight="bold", bbox=dict(fc="w", ec="none", alpha=.85, pad=.3), zorder=6)
    a.set_title(f"Condado: {tit}", fontsize=6, pad=2); a.text(.03, .95, f"({l})", transform=a.transAxes, fontweight="bold", va="top", fontsize=7.5, bbox=dict(fc="w", ec="none", pad=.5))
al = fig.add_subplot(top[1, 2]); al.axis("off"); al.text(0, .9, "Niveles de la figura\n(a) estado → (b-d) condados\n→ (e-t) lotes\n\nCuadro amarillo = ubicación\ndel lote. Columnas de lote:\nNAIP · Planet · NDVI · NDRE\n(Sentinel-2, 10 m).", fontsize=5.5, va="top", linespacing=1.3)
# ---- (e-t) lotes ----
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha", "siembra"]); cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
ult = {}; letras = iter("efghijklmnopqrst"); ims = {}
for i, (cod, anio, nom, cn, _) in enumerate(SIT):
    poly = LOTES[(anio, cod)][0]; xs, ys = zip(*poly); bb = ventana(poly); la = np.mean(ys); k = M*math.cos(math.radians(la)); ar = 1/math.cos(math.radians(la)); Wp = 1100; Hp = int(Wp*(bb[3]-bb[1])*M/((bb[2]-bb[0])*k))
    try:
        rq = requests.get("https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPImagery/ImageServer/exportImage", params=dict(bbox=",".join(map(str, bb)), bboxSR=4326, imageSR=4326, size=f"{Wp},{Hp}", format="jpg", f="image"), timeout=60); naip = np.asarray(Image.open(io.BytesIO(rq.content)).convert("RGB"))
    except Exception: naip = None
    fp = glob.glob(f"imagenes_planet/basemap/{cod}_{anio}_*_z17.png")[0]; meta = json.load(open(fp.replace(".png", ".json"))); pl = np.asarray(Image.open(fp)); epl = [meta["oeste"], meta["este"], meta["sur"], meta["norte"]]
    g = v3[(v3.anio == anio) & (v3.sitio == cod) & (v3.pct_claro_lote >= 95)].copy(); g["dap"] = (g.fecha - g.siembra).dt.days; f2 = pd.Timestamp(g.iloc[(g.dap-75).abs().argmin()].fecha)
    it = min(cat.search(collections=["sentinel-2-l2a"], bbox=bb, datetime=f"{f2:%Y-%m-%d}/{f2:%Y-%m-%d}").items(), key=lambda x: x.properties["eo:cloud_cover"])
    with rasterio.open(it.assets["B04"].href) as r: crs = r.crs
    X, Y = transform("EPSG:4326", crs, [bb[0], bb[2]], [bb[1], bb[3]]); bd = {}
    for b in ["B04", "B05", "B08"]:
        with rasterio.open(it.assets[b].href) as r2: arr = r2.read(1, window=from_bounds(X[0], Y[0], X[1], Y[1], r2.transform), out_shape=(int((Y[1]-Y[0])/10), int((X[1]-X[0])/10)), resampling=Resampling.nearest).astype(float)
        rb = it.assets[b].extra_fields.get("raster:bands", [{}])[0]; bd[b] = arr*rb.get("scale", 1e-4) + rb.get("offset", -0.1 if float(it.properties.get("s2:processing_baseline", "0")) >= 4 else 0.0)
    ndvi = (bd["B08"]-bd["B04"])/(bd["B08"]+bd["B04"]+1e-9); ndre = (bd["B08"]-bd["B05"])/(bd["B08"]+bd["B05"]+1e-9)
    paneles = [(naip, [bb[0], bb[2], bb[1], bb[3]], None, None, "NAIP (USGS)"), (pl, epl, None, None, "Planet basemap"), (ndvi, [bb[0], bb[2], bb[1], bb[3]], (.2, .95), "RdYlGn", f"NDVI · S2 {f2:%d-%b-%y}"), (ndre, [bb[0], bb[2], bb[1], bb[3]], (.1, .75), "RdYlGn", "NDRE · Sentinel-2")]
    for j, (img, ext, vr, cm, tit) in enumerate(paneles):
        ax = fig.add_subplot(bot[i, j])
        if img is not None: im = ax.imshow(img, extent=ext, aspect=ar, cmap=cm, vmin=vr[0] if vr else None, vmax=vr[1] if vr else None, interpolation="nearest" if vr else "antialiased")
        ims[j] = im if vr else ims.get(j)
        ax.set_xlim(bb[0], bb[2]); ax.set_ylim(bb[1], bb[3]); ax.plot(list(xs)+[xs[0]], list(ys)+[ys[0]], "-", color="#FFEB3B" if j < 2 else "k", lw=.8)
        if cod == "RSP": zx, zy = zip(*RICE_ZONA_ANOMALA); ax.plot(list(zx)+[zx[0]], list(zy)+[zy[0]], "--", color="cyan" if j < 2 else "k", lw=.6)
        ax.plot([bb[0]+.0001, bb[0]+.0001+100/k], [bb[1]+.0002]*2, "w-" if j < 2 else "k-", lw=1.6); ax.text(bb[0]+.0001, bb[1]+.00035, "100 m", color="w" if j < 2 else "k", fontsize=4.5)
        ax.set_xticks([]); ax.set_yticks([]); ax.text(.03, .95, f"({next(letras)})", transform=ax.transAxes, fontweight="bold", va="top", color="w" if j < 2 else "k", fontsize=6.5)
        if i == 0: ax.set_title(tit if j != 2 else "NDVI · Sentinel-2", fontsize=5.8, pad=2)
        if j == 0: ax.set_ylabel(f"{nom}\n{cn} Co.\n{area_ha(poly):.1f} ha", fontsize=5.8)
        if i == 3 and j >= 2: ult[j] = (ax, im)
    print(cod, f2.date(), flush=True)
for j, (ax, im) in ult.items():
    pos = ax.get_position(); cax = fig.add_axes([pos.x0 + pos.width*.1, .022, pos.width*.8, .008]); cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.ax.tick_params(labelsize=4.5); cb.set_label(["NDVI", "NDRE"][j-2], fontsize=5, labelpad=1)
fig.savefig("resultados/Fig1_jerarquica.png", dpi=300); print("ok")
