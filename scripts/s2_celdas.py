"""Sentinel-2 a nivel de CELDA de muestreo (PPAC 2024: 135 celdas GPS; RICE 2021: 153 celdas de 42.7 m). Mediana de pixeles claros por celda y fecha.
Salida (privada, no se sube): tablas_privadas/s2_celdas_{sitio}_{anio}.csv"""
import warnings; warnings.filterwarnings("ignore")
import os, sys, json, math
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="25", GDAL_HTTP_MAX_RETRY="2", VSI_CACHE="TRUE", GDAL_HTTP_MULTIPLEX="YES")
import numpy as np, pandas as pd, rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds, Window, bounds as wbounds
from rasterio.warp import transform
from rasterio.enums import Resampling
from shapely.geometry import Polygon, shape
from scipy.ndimage import binary_dilation
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import RICE_ZONA_ANOMALA
M = 111080.0
BANDAS = ["B02", "B03", "B04", "B05", "B06", "B07", "B08", "B8A", "B11"]
def indices(b):
    e = 1e-9
    return {"NDVI": (b["B08"]-b["B04"])/(b["B08"]+b["B04"]+e), "GNDVI": (b["B08"]-b["B03"])/(b["B08"]+b["B03"]+e), "NDRE": (b["B08"]-b["B05"])/(b["B08"]+b["B05"]+e),
        "NDRE2": (b["B8A"]-b["B06"])/(b["B8A"]+b["B06"]+e), "CIre": b["B07"]/(b["B05"]+e)-1, "PSRI": (b["B04"]-b["B02"])/(b["B06"]+e),
        "NDMI": (b["B08"]-b["B11"])/(b["B08"]+b["B11"]+e), "EVI": 2.5*(b["B08"]-b["B04"])/(b["B08"]+6*b["B04"]-7.5*b["B02"]+1+e)}
def celdas_ppac():
    return {f["properties"]["grid"]: [tuple(p) for p in f["geometry"]["coordinates"][0]] for f in json.load(open("grillas/PPAC_2024_gps.geojson"))["features"]}
def celdas_rice():
    lat0, lon0 = 41.3192 - 10/M, -86.8011 + 93/(M*math.cos(math.radians(41.3192))); k = M*math.cos(math.radians(lat0)); out = {}
    for i in range(9):            # A..I norte -> sur
        for j in range(17):       # 1..17 oeste -> este
            x0, x1 = -17*42.7/2 + j*42.7, -17*42.7/2 + (j+1)*42.7; y1, y0 = 9*42.7/2 - i*42.7, 9*42.7/2 - (i+1)*42.7
            out[f"{chr(65+i)}{j+1}"] = [(lon0 + x/k, lat0 + y/M) for x, y in [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]]
    return out
SITIOS = {(2024, "PPAC"): (celdas_ppac, True, 3), (2021, "RSP"): (celdas_rice, False, 3), (2021, "PPAC"): (celdas_ppac, True, 3)}
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date)
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha"])
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
for (anio, cod), (fn, touched, tol) in SITIOS.items():
    if os.environ.get('SOLO') and cod != os.environ['SOLO']: continue
    C = fn(); fechas_s2 = v3[(v3.anio == anio) & (v3.sitio == cod)].fecha.unique(); filas = []
    zona = None
    for fc in sorted(d[(d.Year == anio) & (d.Location == cod) & d.tar_valid].Date.unique()):
        fc = pd.Timestamp(fc); dif = abs(pd.DatetimeIndex(fechas_s2) - fc); j = dif.argmin()
        if dif[j].days > tol: print(anio, cod, fc.date(), "sin escena limpia en +-3 d"); continue
        f2 = pd.Timestamp(fechas_s2[j]); its = list(cat.search(collections=["sentinel-2-l2a"], bbox=[C[next(iter(C))][0][0], C[next(iter(C))][0][1], C[next(iter(C))][0][0]+1e-5, C[next(iter(C))][0][1]+1e-5], datetime=f"{f2:%Y-%m-%d}/{f2:%Y-%m-%d}").items())
        if not its: continue
        it = min(its, key=lambda x: x.properties["eo:cloud_cover"]); xs = [p[0] for c in C.values() for p in c]; ys = [p[1] for c in C.values() for p in c]
        with rasterio.open(it.assets["B04"].href) as r:
            crs = r.crs; X, Y = transform("EPSG:4326", crs, [min(xs), max(xs)], [min(ys), max(ys)])
            w = from_bounds(X[0], Y[0], X[1], Y[1], r.transform).round_offsets().round_lengths(); w = Window(w.col_off-1, w.row_off-1, w.width+2, w.height+2)
            tr = r.window_transform(w); sh = (int(w.height), int(w.width)); wb = wbounds(w, r.transform)
        refl = {}
        for k in BANDAS + ["SCL"]:
            with rasterio.open(it.assets[k].href) as r2: a = r2.read(1, window=from_bounds(*wb, r2.transform), out_shape=sh, resampling=Resampling.nearest)
            if k == "SCL": scl = a; continue
            rb = it.assets[k].extra_fields.get("raster:bands", [{}])[0]; refl[k] = a.astype(float)*rb.get("scale", 1e-4) + rb.get("offset", -0.1 if float(it.properties.get("s2:processing_baseline", "0")) >= 4 else 0.0)
        ind = indices(refl); malo = binary_dilation(np.isin(scl, [1, 3, 8, 9, 10]), iterations=1); ok = np.isin(scl, [4, 5]) & ~malo & (refl["B08"] > 0)
        if zona is None and cod == "RSP":
            zx, zy = transform("EPSG:4326", crs, [p[0] for p in RICE_ZONA_ANOMALA], [p[1] for p in RICE_ZONA_ANOMALA]); zona = Polygon(zip(zx, zy)).buffer(20)
        for g, poly in C.items():
            px, py = transform("EPSG:4326", crs, [p[0] for p in poly], [p[1] for p in poly]); P = Polygon(zip(px, py))
            if zona is not None and P.intersects(zona): continue
            m = geometry_mask([P], out_shape=sh, transform=tr, invert=True, all_touched=touched); n = int(m.sum()); mm = m & ok
            if mm.sum() == 0: continue
            filas.append(dict(fecha_campo=fc, fecha_s2=f2, grid=g, n_pix=n, n_claros=int(mm.sum()), **{k: np.median(v[mm]) for k, v in ind.items()}))
        print(anio, cod, fc.date(), "<-", f2.date(), "celdas ok:", sum(1 for x in filas if x["fecha_campo"] == fc), flush=True)
    pd.DataFrame(filas).to_csv(f"tablas_privadas/s2_celdas_{cod}_{anio}.csv", index=False)
print("TERMINADO")
