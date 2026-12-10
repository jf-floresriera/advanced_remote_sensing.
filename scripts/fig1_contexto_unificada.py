"""Figura 1 unificada: (a) Indiana con maiz y sitios; (b-e) lotes en NAIP; (f-i) mismos lotes en mapa base Planet. Alturas iguales, anchos segun la forma de cada lote."""
import warnings; warnings.filterwarnings("ignore")
import sys, io, json, glob, math, requests, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from shapely.geometry import shape, Polygon
from shapely.ops import unary_union
from rasterio.features import rasterize
from rasterio.transform import from_bounds
sys.path.insert(0, "scripts"); from lotes import LOTES, RICE_ZONA_ANOMALA; from estilo_mdpi import ANCHO
M = 111080.0; BB = (-88.2, 37.7, -84.7, 41.8)
SIT = [("PPAC", 2024, "PPAC", "Porter", "18127"), ("RSP", 2021, "RICE", "LaPorte", "18091"), ("SWPAC", 2021, "SWPAC", "Knox", "18083"), ("SEPAC", 2022, "SEPAC", "Jennings", "18079")]
cond = [f for f in requests.get("https://raw.githubusercontent.com/plotly/datasets/master/geojson-counties-fips.json", timeout=90).json()["features"] if f["id"].startswith("18")]
IN = unary_union([shape(f["geometry"]) for f in cond])
def rings(f): g = f["geometry"]; P = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]; return [np.array(p[0]) for p in P]
def area_ha(p): la = np.mean([q[1] for q in p]); return Polygon([(x*M*math.cos(math.radians(la)), y*M) for x, y in p]).area/1e4
def ventana(poly, pad=.0008):
    xs, ys = zip(*poly); return [min(xs)-pad*1.3, min(ys)-pad, max(xs)+pad*1.3, max(ys)+pad]
VB = [ventana(LOTES[(a, c)][0]) for c, a, *_ in SIT]; asp = [(b[2]-b[0])*math.cos(math.radians(np.mean([b[1], b[3]])))/(b[3]-b[1]) for b in VB]
fig = plt.figure(figsize=(ANCHO, ANCHO*.43)); gs = fig.add_gridspec(2, 5, width_ratios=[1.25] + [x*.9 for x in asp], wspace=.04, hspace=.16, left=.06, right=.995, top=.93, bottom=.04)
# (a) Indiana
a = fig.add_subplot(gs[:, 0]); W, H = 1100, 1290
r = requests.get("https://nassgeodata.gmu.edu/CropScapeService/wms_cdlall.cgi", params=dict(service="WMS", request="GetMap", version="1.1.1", layers="cdl_2023", styles="", format="image/png", srs="EPSG:4326", bbox=",".join(map(str, BB)), width=W, height=H), timeout=180)
c = np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")).astype(int); m = (abs(c[..., 0]-255) < 6) & (abs(c[..., 1]-211) < 8) & (c[..., 2] < 30)
dentro = rasterize([(IN, 1)], out_shape=(H, W), transform=from_bounds(*BB, W, H), fill=0).astype(bool); ext = [BB[0], BB[2], BB[1], BB[3]]; ar = 1/np.cos(np.radians(39.8))
a.imshow(np.where(dentro & ~m, 1.0, np.nan), extent=ext, cmap="Greys", vmin=0, vmax=8, aspect=ar); a.imshow(np.where(m & dentro, 1.0, np.nan), extent=ext, cmap="YlOrBr", vmin=0, vmax=1.6, aspect=ar, interpolation="nearest")
for f in cond:
    for q in rings(f): a.plot(q[:, 0], q[:, 1], color="0.3", lw=.2)
off = {"PPAC": (-34, 5), "RICE": (3, -8), "SWPAC": (5, -3), "SEPAC": (-30, 6)}
for cod, anio, nom, cn, fips in SIT:
    for f in cond:
        if f["id"] == fips:
            for q in rings(f): a.plot(q[:, 0], q[:, 1], color="tab:red", lw=.9)
    xs, ys = zip(*LOTES[(anio, cod)][0]); a.plot(np.mean(xs), np.mean(ys), "o", ms=3.5, mfc="w", mec="k", mew=.8, zorder=5)
    a.annotate(nom, (np.mean(xs), np.mean(ys)), textcoords="offset points", xytext=off[nom], fontsize=5.5, fontweight="bold", zorder=6, bbox=dict(fc="w", ec="none", alpha=.85, pad=.4))
a.set_xlim(BB[0], BB[2]); a.set_ylim(BB[1], BB[3]); a.tick_params(labelsize=5.5); a.set_title("Indiana · maíz 2023", fontsize=7, pad=2)
a.plot([], [], "s", color="#E06A00", label="maíz"); a.plot([], [], "s", color="0.8", label="otros usos"); a.plot([], [], "-", color="tab:red", label="condado del sitio"); a.legend(loc="lower left", fontsize=5, frameon=True, borderpad=.3, handlelength=1)
a.text(.04, .97, "(a)", transform=a.transAxes, fontweight="bold", va="top", fontsize=9)
# (b-e) NAIP, (f-i) Planet
for j, ((cod, anio, nom, cn, fips), bb) in enumerate(zip(SIT, VB)):
    poly = LOTES[(anio, cod)][0]; xs, ys = zip(*poly); la = np.mean(ys); k = M*math.cos(math.radians(la)); Wp = 1200; Hp = int(Wp*(bb[3]-bb[1])/((bb[2]-bb[0])*math.cos(math.radians(la))))
    try:
        rq = requests.get("https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPImagery/ImageServer/exportImage", params=dict(bbox=",".join(map(str, bb)), bboxSR=4326, imageSR=4326, size=f"{Wp},{Hp}", format="jpg", f="image"), timeout=60); naip = np.asarray(Image.open(io.BytesIO(rq.content)).convert("RGB"))
    except Exception: naip = None
    fp = glob.glob(f"imagenes_planet/basemap/{cod}_{anio}_*_z17.png")[0]; meta = json.load(open(fp.replace(".png", ".json"))); pl = np.asarray(Image.open(fp))
    for i, (img, ext2) in enumerate([(naip, bb), (pl, [meta["oeste"], meta["sur"], meta["este"], meta["norte"]])]):
        ax = fig.add_subplot(gs[i, j+1])
        if img is not None: ax.imshow(img, extent=[ext2[0], ext2[2], ext2[1], ext2[3]], aspect=1/math.cos(math.radians(la)))
        ax.set_xlim(bb[0], bb[2]); ax.set_ylim(bb[1], bb[3]); ax.plot(list(xs)+[xs[0]], list(ys)+[ys[0]], "-", color="#FFEB3B", lw=.9)
        if cod == "RSP": zx, zy = zip(*RICE_ZONA_ANOMALA); ax.plot(list(zx)+[zx[0]], list(zy)+[zy[0]], "--", color="cyan", lw=.7)
        ax.plot([bb[0]+.0001, bb[0]+.0001+100/k], [bb[1]+.00022]*2, "w-", lw=1.8); ax.text(bb[0]+.0001, bb[1]+.0004, "100 m", color="w", fontsize=5)
        ax.set_xticks([]); ax.set_yticks([]); ax.text(.04, .96, f"({'bcdefghi'[i*4+j]})", transform=ax.transAxes, fontweight="bold", va="top", color="w", fontsize=7.5, path_effects=None)
        if i == 0: ax.set_title(f"{nom} ({cn} Co.) · {area_ha(poly):.1f} ha", fontsize=6, pad=2)
        if j == 0: ax.set_ylabel(["NAIP (USGS)", "Planet basemap"][i], fontsize=6.5)
fig.text(.065, .005, "Maíz: USDA NASS CDL 2023. Lote en amarillo; zona excluida de RICE en cian punteado. Planet: mosaico mensual (PPAC, ago-2024) o trimestral (jul-sep) en los demás.", fontsize=5, color="0.3")
fig.savefig("resultados/Fig1_contexto_unificada.png", dpi=300); print("ok")
