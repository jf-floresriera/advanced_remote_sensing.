"""PPAC 2024: compara que 'severidad' se relaciona mejor con Sentinel-2: dosel superior, mazorca, hoja baja o promedio de las 3.
Reporta MEDIA y MEDIANA de los indices por pixel."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, rasterio
from rasterio.warp import transform
from scipy.stats import spearmanr
from pystac_client import Client
import planetary_computer as pc
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False)
d = d[(d.Year == 2024) & (d.Location == "PPAC") & d.tar_valid].copy(); d["tar"] = pd.to_numeric(d.tar, errors="coerce"); d["Date"] = pd.to_datetime(d.Date)
w = d.pivot_table(index=["Timepoint", "Date", "grid"], columns="leaf", values="tar", aggfunc="mean").reset_index()
w["promedio3"] = w[["E2+3", "E2", "L5"]].mean(axis=1)
pos = d.groupby("grid")[["Latitude", "Longitude"]].first(); w = w.join(pos, on="grid")
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
items = sorted(cat.search(collections=["sentinel-2-l2a"], bbox=[-86.9425, 41.4525, -86.9395, 41.4545], datetime="2024-06-01/2024-09-30", query={"eo:cloud_cover": {"lt": 30}}).items(), key=lambda i: i.datetime)
def muestrear(it, lon, lat):
    o = {}
    for k in ["B04", "B05", "B08", "SCL"]:
        with rasterio.open(it.assets[k].href) as s:
            x, y = transform("EPSG:4326", s.crs, lon, lat); r, c = (np.array(v) for v in zip(*[s.index(a, b) for a, b in zip(x, y)]))
            a = s.read(1, window=((r.min(), r.max()+1), (c.min(), c.max()+1))); o[k] = a[r-r.min(), c-c.min()].astype(float); o[k+"rc"] = (r, c)
    return o
filas = []
for (tp, f), g in w.groupby(["Timepoint", "Date"]):
    if tp < 7: continue
    it = sorted(items, key=lambda i: abs((i.datetime.replace(tzinfo=None) - f).days))[0]
    if abs((it.datetime.replace(tzinfo=None) - f).days) > 5: continue
    m = muestrear(it, g.Longitude.values, g.Latitude.values); ok = np.isin(m["SCL"], [4, 5])
    ndre = (m["B08"]-m["B05"])/(m["B08"]+m["B05"]); g = g.assign(ndre=ndre, ndvi=(m["B08"]-m["B04"])/(m["B08"]+m["B04"]), pix=[f"{a}_{b}" for a, b in zip(*m["B04rc"])])[ok]
    for obj in ["E2+3", "E2", "L5", "promedio3"]:
        t = g.groupby("pix").agg(s=(obj, "mean"), ndre=("ndre", "first"), ndvi=("ndvi", "first")).dropna()
        if t.s.nunique() > 3: filas.append(dict(muestreo=tp, objetivo=obj, rho_NDRE=spearmanr(t.s, t.ndre)[0], rho_NDVI=spearmanr(t.s, t.ndvi)[0]))
r = pd.DataFrame(filas); r.to_csv("resultados/ppac2024_s2_objetivos.csv", index=False)
print(r.pivot(index="muestreo", columns="objetivo", values="rho_NDRE").round(2).to_string())
