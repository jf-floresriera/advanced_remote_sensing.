"""Serie COMPLETA de la temporada (siembra -> despues de la ultima evaluacion) con Sentinel-2 L2A gratis, 12 indices,
mediana/media/cuartiles por lote. Corrige el desplazamiento de reflectancia (offset -0.1) de las escenas posteriores a 2022."""
import warnings; warnings.filterwarnings("ignore")
import os, sys
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="25", GDAL_HTTP_MAX_RETRY="2",
    GDAL_HTTP_RETRY_DELAY="1", VSI_CACHE="TRUE", GDAL_HTTP_MULTIPLEX="YES", GDAL_HTTP_VERSION="2", GDAL_NUM_THREADS="1")
import numpy as np, pandas as pd, rasterio
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds, Window, bounds as wbounds
from rasterio.warp import transform
from rasterio.enums import Resampling
from shapely.geometry import Polygon
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES
LOG = "resultados/progreso_s2.log"
def log(m):
    l = f"{datetime.now():%H:%M:%S}  {m}"; print(l, flush=True); open(LOG, "a").write(l + "\n")
BANDAS = ["B02", "B03", "B04", "B05", "B06", "B07", "B08", "B8A", "B11", "B12"]
def indices(b):
    e = 1e-9
    return {"NDVI": (b["B08"]-b["B04"])/(b["B08"]+b["B04"]+e), "GNDVI": (b["B08"]-b["B03"])/(b["B08"]+b["B03"]+e),
        "NDRE": (b["B08"]-b["B05"])/(b["B08"]+b["B05"]+e), "NDRE2": (b["B8A"]-b["B06"])/(b["B8A"]+b["B06"]+e), "CIre": b["B07"]/(b["B05"]+e)-1,
        "MTCI": np.clip((b["B06"]-b["B05"])/(b["B05"]-b["B04"]+e), -20, 20), "EVI": 2.5*(b["B08"]-b["B04"])/(b["B08"]+6*b["B04"]-7.5*b["B02"]+1),
        "OSAVI": 1.16*(b["B08"]-b["B04"])/(b["B08"]+b["B04"]+0.16), "NDMI": (b["B08"]-b["B11"])/(b["B08"]+b["B11"]+e),
        "NBR": (b["B08"]-b["B12"])/(b["B08"]+b["B12"]+e), "PSRI": (b["B04"]-b["B02"])/(b["B06"]+e), "NDWI": (b["B03"]-b["B08"])/(b["B03"]+b["B08"]+e)}
def procesar(it, poly):
    try:
        lons, lats = zip(*poly)
        with rasterio.open(it.assets["B04"].href) as r:
            xs, ys = transform("EPSG:4326", r.crs, list(lons), list(lats)); P = Polygon(list(zip(xs, ys)))
            w = from_bounds(*P.bounds, r.transform).round_offsets().round_lengths(); w = Window(w.col_off-1, w.row_off-1, w.width+2, w.height+2)
            tr = r.window_transform(w); sh = (int(w.height), int(w.width)); wb = wbounds(w, r.transform)
        refl = {}
        for k in BANDAS + ["SCL"]:
            with rasterio.open(it.assets[k].href) as r2:
                a = r2.read(1, window=from_bounds(*wb, r2.transform), out_shape=sh, resampling=Resampling.nearest)
            if k == "SCL": scl = a; continue
            rb = it.assets[k].extra_fields.get("raster:bands", [{}])[0]; refl[k] = a.astype(float) * rb.get("scale", 1e-4) + rb.get("offset", 0.0)
        m = geometry_mask([P], out_shape=sh, transform=tr, invert=True)
        ok = m & np.isin(scl, [4, 5]) & (refl["B08"] > 0)
        if m.sum() == 0 or ok.sum()/m.sum() < 0.7: return None
        out = dict(fecha=it.datetime.date(), n_pix=int(m.sum()), n_claros=int(ok.sum()), nube_escena=it.properties["eo:cloud_cover"])
        for k, v in indices({k: refl[k][ok] for k in BANDAS}).items():
            out.update({f"{k}_med": np.median(v), f"{k}_media": v.mean(), f"{k}_q25": np.percentile(v, 25), f"{k}_q75": np.percentile(v, 75)})
        return out
    except Exception as e:
        return None
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["planting_date"] = pd.to_datetime(d.planting_date)
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
filas = []
for (anio, cod), (poly, nota) in LOTES.items():
    s = d[(d.Year == anio) & (d.Location == cod)]
    if s.empty: continue
    ini = s.planting_date.min() - pd.Timedelta(days=7); fin = s.Date.max() + pd.Timedelta(days=21); lons, lats = zip(*poly)
    items = list(cat.search(collections=["sentinel-2-l2a"], bbox=[min(lons)-.001, min(lats)-.001, max(lons)+.001, max(lats)+.001],
        datetime=f"{ini:%Y-%m-%d}/{fin:%Y-%m-%d}", query={"eo:cloud_cover": {"lt": 50}}).items())
    log(f"{anio} {cod}: {len(items)} escenas candidatas ({ini:%d-%b} a {fin:%d-%b})")
    hechos = [0]
    def tarea(it):
        r = procesar(it, poly); hechos[0] += 1
        if hechos[0] % 10 == 0 or hechos[0] == len(items): log(f"   {anio} {cod}: {hechos[0]}/{len(items)} escenas leidas")
        return r
    with ThreadPoolExecutor(12) as ex: res = list(ex.map(tarea, items))
    n = 0
    for r in res:
        if r: filas.append(dict(anio=anio, sitio=cod, siembra=s.planting_date.min().date(), nota=nota, **r)); n += 1
    log(f"{anio} {cod}: {n} fechas utilizables")
    pd.DataFrame(filas).to_csv("resultados/s2_serie_completa.csv", index=False)
log("TERMINADO")
