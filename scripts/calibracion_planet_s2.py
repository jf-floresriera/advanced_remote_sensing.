"""Intercalibracion Planet SuperDove -> Sentinel-2 L2A con pares del mismo dia o de 1 dia de diferencia (PPAC 2021: 28-ago mismo dia; 04/03-ago; 16/15-ago).
Planet se agrega (media) a la malla de 10 m de S2 en una ventana de 1 km alrededor del lote; solo pixeles claros en ambos.
Regresion lineal por banda (S2 = a + b*Planet). Salida: resultados/tablas/T15_calibracion_planet_s2.csv y FigS5."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, glob, re, numpy as np, pandas as pd, rasterio, matplotlib; matplotlib.use("Agg")
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="30", VSI_CACHE="TRUE")
import matplotlib.pyplot as plt
from rasterio.windows import from_bounds
from rasterio.warp import reproject, Resampling
from scipy.ndimage import binary_dilation
from scipy.stats import linregress
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
from pyproj import Transformer
x0, y0 = Transformer.from_crs(4326, 32616, always_xy=True).transform(-86.9412, 41.4536); B = (x0-500, y0-500, x0+500, y0+500); sh = (100, 100)
dst_tr = rasterio.transform.from_bounds(*B, 100, 100)
PAR = {"azul": ("blue", "B02", 1), "verde": ("green", "B03", 3), "rojo": ("red", "B04", 5), "borde rojo (705 nm)": ("rededge", "B05", 6), "NIR": ("nir", "B8A", 7)}
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace); pares = []
for fecha, fs2 in [("20210828", "2021-08-28"), ("20210804", "2021-08-03"), ("20210816", "2021-08-15")]:
    sr = glob.glob(f"imagenes_planet/pedido*/*_{fecha}_*SR_8b_clip.tif")[0]; ud = sr.replace("AnalyticMS_SR_8b_clip", "udm2_clip"); f = pd.Timestamp(fs2)
    it = min(cat.search(collections=["sentinel-2-l2a"], bbox=[-86.95, 41.45, -86.93, 41.46], datetime=f"{f:%Y-%m-%d}/{f:%Y-%m-%d}").items(), key=lambda x: x.properties["eo:cloud_cover"])
    s2 = {}
    for k in ["B02", "B03", "B04", "B05", "B8A", "SCL"]:
        with rasterio.open(it.assets[k].href) as r: s2[k] = r.read(1, window=from_bounds(*B, r.transform), out_shape=sh, resampling=Resampling.nearest).astype(float)
    off = -0.1 if float(it.properties.get("s2:processing_baseline", "0")) >= 4 else 0.0
    ok = np.isin(s2["SCL"], [4, 5]) & ~binary_dilation(np.isin(s2["SCL"], [1, 3, 8, 9, 10]), iterations=1)
    with rasterio.open(sr) as r:
        pl = np.zeros((8,) + sh)
        for i in range(8): reproject(r.read(i+1).astype(float)/1e4, pl[i], src_transform=r.transform, src_crs=r.crs, dst_transform=dst_tr, dst_crs="EPSG:32616", resampling=Resampling.average)
    with rasterio.open(ud) as u: cq = np.zeros(sh); reproject(u.read(1).astype(float), cq, src_transform=u.transform, src_crs=u.crs, dst_transform=dst_tr, dst_crs="EPSG:32616", resampling=Resampling.min)
    ok &= (cq == 1) & (pl[7] > 0)
    for nom, (bp, bs, ip) in PAR.items(): pares.append(pd.DataFrame(dict(fecha=fecha, banda=nom, planet=pl[ip][ok], s2=s2[bs][ok]*1e-4 + off)))
    pares.append(pd.DataFrame(dict(fecha=fecha, banda="NDVI", planet=((pl[7]-pl[5])/(pl[7]+pl[5]))[ok], s2=(((s2["B8A"]-s2["B04"])/(s2["B8A"]+s2["B04"]+2e4*off)))[ok])))
D = pd.concat(pares); res = []
for b, q in D.groupby("banda", sort=False):
    l = linregress(q.planet, q.s2); res.append(dict(banda=b, n=len(q), pendiente=l.slope, intercepto=l.intercept, R2=l.rvalue**2, sesgo_medio=(q.planet - q.s2).mean(), RMSD=np.sqrt(((q.planet - q.s2)**2).mean())))
T = pd.DataFrame(res).round(4); T.to_csv("resultados/tablas/T15_calibracion_planet_s2.csv", index=False); print(T.to_string(index=False))
fig, ax = plt.subplots(2, 3, figsize=(ANCHO, ANCHO*.62), constrained_layout=True); ax = ax.ravel()
for a, (b, q), l in zip(ax, D.groupby("banda", sort=False), "abcdef"):
    r = T[T.banda == b].iloc[0]; a.hexbin(q.planet, q.s2, gridsize=40, cmap="viridis", mincnt=1, bins="log"); lim = [min(q.planet.min(), q.s2.min()), max(q.planet.max(), q.s2.max())]
    a.plot(lim, lim, "w--", lw=.8); a.plot(lim, [r.intercepto + r.pendiente*x for x in lim], "r-", lw=1); a.set_xlabel("Planet SuperDove", fontsize=6); a.set_ylabel("Sentinel-2 L2A", fontsize=6); a.tick_params(labelsize=5)
    a.set_title(f"$\\bf{{({l})}}$  {b}: R²={r.R2:.2f}, sesgo={r.sesgo_medio:+.3f}", loc="left", fontsize=6.5)
fig.savefig("resultados/FigS5_calibracion_planet_s2.png", dpi=300); print("ok")
