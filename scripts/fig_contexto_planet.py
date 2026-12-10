"""Figura de contexto: fila superior = NAIP (alta resolucion), fila inferior = mapa base Planet (misma temporada). Lotes y escala."""
import warnings; warnings.filterwarnings("ignore")
import sys, io, math, json, glob, requests, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from shapely.geometry import Polygon
sys.path.insert(0, "scripts"); from lotes import LOTES, RICE_ZONA_ANOMALA; from estilo_mdpi import ANCHO
M = 111080.0
SIT = [("PPAC", 2024, "PPAC 2024"), ("RSP", 2021, "RICE 2021"), ("SWPAC", 2021, "SWPAC 2021"), ("SEPAC", 2022, "SEPAC 2022")]
fig, axs = plt.subplots(2, 4, figsize=(ANCHO, ANCHO*.5), constrained_layout=True)
def area_ha(p): la = np.mean([q[1] for q in p]); return Polygon([(x*M*math.cos(math.radians(la)), y*M) for x, y in p]).area/1e4
for j, (cod, anio, nombre) in enumerate(SIT):
    poly = LOTES[(anio, cod)][0]; xs, ys = zip(*poly); pad = 0.0010; bb = [min(xs)-pad*1.3, min(ys)-pad, max(xs)+pad*1.3, max(ys)+pad]; la = np.mean(ys); asp = 1/math.cos(math.radians(la))
    W = 1200; H = int(W*(bb[3]-bb[1])/((bb[2]-bb[0])*math.cos(math.radians(la)))); naip = None
    try:
        rq = requests.get("https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPImagery/ImageServer/exportImage", params=dict(bbox=",".join(map(str, bb)), bboxSR=4326, imageSR=4326, size=f"{W},{H}", format="jpg", f="image"), timeout=60)
        naip = np.asarray(Image.open(io.BytesIO(rq.content)).convert("RGB"))
    except Exception: pass
    f = glob.glob(f"imagenes_planet/basemap/{cod}_{anio}_*_z17.png")[0]; meta = json.load(open(f.replace(".png", ".json"))); pl = np.asarray(Image.open(f))
    for i, (a, img, ext, tit) in enumerate([(axs[0, j], naip, bb, "NAIP (USGS)"), (axs[1, j], pl, [meta["oeste"], meta["sur"], meta["este"], meta["norte"]], "Planet " + meta["mosaico"].replace("global_", "").replace("_mosaic", "").replace("_", " "))]):
        if img is None: a.axis("off"); continue
        a.imshow(img, extent=[ext[0], ext[2], ext[1], ext[3]], aspect=asp); a.set_xlim(bb[0], bb[2]); a.set_ylim(bb[1], bb[3])
        a.plot(list(xs)+[xs[0]], list(ys)+[ys[0]], "y-", lw=1)
        if cod == "RSP": zx, zy = zip(*RICE_ZONA_ANOMALA); a.plot(list(zx)+[zx[0]], list(zy)+[zy[0]], "c--", lw=.8)
        k = M*math.cos(math.radians(la)); a.plot([bb[0]+.0002, bb[0]+.0002+100/k], [bb[1]+.0003]*2, "w-", lw=2); a.text(bb[0]+.0002, bb[1]+.0005, "100 m", color="w", fontsize=6)
        a.set_xticks([]); a.set_yticks([]); a.set_title(f"{nombre} · {area_ha(poly):.1f} ha\n{tit}", fontsize=6)
        a.text(.03, .95, f"({'abcdefgh'[i*4+j]})", transform=a.transAxes, fontweight="bold", va="top", color="w", fontsize=8)
fig.savefig("resultados/FigC2_contexto_planet.png", dpi=300); print("ok")
