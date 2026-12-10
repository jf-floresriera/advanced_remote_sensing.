"""PlanetScope SuperDove 8 bandas por CELDA (PPAC 2021, grilla GPS): mediana de pixeles claros (UDM2) por celda y fecha + indices.
Salida privada: tablas_privadas/planet_celdas_PPAC_2021.csv"""
import warnings; warnings.filterwarnings("ignore")
import os, glob, re, json, numpy as np, pandas as pd, rasterio
ANIO = int(os.environ.get("ANIO", "2021")); SITIO = os.environ.get("SITIO", "PPAC")
GRILLA = {"PPAC": "grillas/PPAC_2024_gps.geojson", "RSP": "grillas/RICE_2021_grilla.geojson"}[SITIO]
CARPETAS = {"PPAC": ["pedido", "pedido_PPAC2021", "pedido_PPAC2024"], "RSP": ["pedido_RICE2021"]}[SITIO]
from rasterio.features import geometry_mask
from rasterio.warp import transform
from shapely.geometry import Polygon
B = ["coastal", "blue", "green_i", "green", "yellow", "red", "rededge", "nir"]
def idx(b):
    e = 1e-9; n, r, g, re_, bl, y = b["nir"], b["red"], b["green"], b["rededge"], b["blue"], b["yellow"]
    return {"NDVI": (n-r)/(n+r+e), "NDRE": (n-re_)/(n+re_+e), "CIre": n/(re_+e)-1, "GNDVI": (n-g)/(n+g+e), "PSRI": (r-bl)/(re_+e), "EVI": 2.5*(n-r)/(n+6*r-7.5*bl+1),
            "MTCI_PS": (n-re_)/(re_-r+e), "YI": (y-bl)/(y+bl+e), "NGRDI": (g-r)/(g+r+e), "REr": re_/(r+e)}
celdas = {f["properties"]["grid"]: f["geometry"]["coordinates"][0] for f in json.load(open(GRILLA))["features"]}
if SITIO == "RSP":
    import sys, math; sys.path.insert(0, "scripts"); from lotes import RICE_ZONA_ANOMALA
    from shapely.geometry import Polygon as _P
    _k = 111080*math.cos(math.radians(41.32)); _z = _P([(x*_k, y*111080) for x, y in RICE_ZONA_ANOMALA]).buffer(20)
    celdas = {g: c for g, c in celdas.items() if not _P([(x*_k, y*111080) for x, y in c]).intersects(_z)}
    print("celdas RICE fuera de la zona excluida:", len(celdas))
filas = []
todas = [f for c in CARPETAS for f in glob.glob(f"imagenes_planet/{c}/**/*AnalyticMS_SR_8b_clip.tif", recursive=True)]
for sr in sorted(f for f in todas if re.search(rf"_({ANIO}\d{{4}})_", os.path.basename(f))):
    fecha = pd.to_datetime(re.search(r"_(20\d{6})_", sr).group(1)); ud = sr.replace("AnalyticMS_SR_8b_clip", "udm2_clip")
    from rasterio.windows import from_bounds
    with rasterio.open(sr) as r:
        crs = r.crs; allx, ally = transform("EPSG:4326", crs, [p[0] for c in celdas.values() for p in c], [p[1] for c in celdas.values() for p in c])
        w = from_bounds(min(allx)-30, min(ally)-30, max(allx)+30, max(ally)+30, r.transform).round_offsets().round_lengths(); a = r.read(window=w).astype(float)/10000; tr = r.window_transform(w)
    with rasterio.open(ud) as u: clear = u.read(1, window=w) == 1
    I = idx(dict(zip(B, a)))
    for g, poly in celdas.items():
        xs, ys = transform("EPSG:4326", crs, [p[0] for p in poly], [p[1] for p in poly]); m = geometry_mask([Polygon(zip(xs, ys))], out_shape=clear.shape, transform=tr, invert=True); mm = m & clear
        if mm.sum() < 4: continue
        row = dict(fecha_planet=fecha, grid=g, n_pix=int(m.sum()), n_claros=int(mm.sum()))
        row.update({f"{k}": float(np.median(a[i][mm])) for i, k in enumerate(B)}); row.update({k: float(np.median(v[mm])) for k, v in I.items()}); row.update({k + "_media": float(np.mean(v[mm])) for k, v in I.items()}); row.update({k + "_sd": float(np.std(v[mm])) for k, v in I.items() if k in ("NDVI", "NDRE", "REr", "PSRI")}); row["nir_sd"] = float(np.std(a[7][mm])); row["red_sd"] = float(np.std(a[5][mm]))
        filas.append(row)
    print(fecha.date(), "celdas:", sum(1 for f in filas if f["fecha_planet"] == fecha), flush=True)
pd.DataFrame(filas).to_csv(f"tablas_privadas/planet_celdas_{SITIO}_{ANIO}.csv", index=False); print("ok")
