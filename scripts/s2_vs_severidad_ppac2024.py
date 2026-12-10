"""PPAC 2024: indices Sentinel-2 por pixel vs severidad de tar spot (promedio por pixel)."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, rasterio, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rasterio.warp import transform
from scipy.stats import spearmanr
from pystac_client import Client
import planetary_computer as pc
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False)
d = d[(d.Year == 2024) & (d.Location == "PPAC") & d.tar_valid & d.tar.notna()].copy()
d["tar"] = pd.to_numeric(d.tar, errors="coerce")
sev = d.groupby(["Timepoint", "Date", "grid"]).agg(sev=("tar", "mean"), lat=("Latitude", "first"), lon=("Longitude", "first")).reset_index()
sev["Date"] = pd.to_datetime(sev.Date)
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
items = sorted(cat.search(collections=["sentinel-2-l2a"], bbox=[-86.9425, 41.4525, -86.9395, 41.4545],
               datetime="2024-06-01/2024-09-30", query={"eo:cloud_cover": {"lt": 30}}).items(), key=lambda i: i.datetime)
def muestrear(it, lon, lat):
    out = {}
    for k in ["B04", "B05", "B08", "SCL"]:
        with rasterio.open(it.assets[k].href) as s:
            x, y = transform("EPSG:4326", s.crs, lon, lat); r, c = zip(*[s.index(a, b) for a, b in zip(x, y)])
            if min(r) < 0 or min(c) < 0 or max(r) >= s.height or max(c) >= s.width: return None
            r, c = np.array(r), np.array(c)
            r0, c0 = r.min(), c.min()  # leer solo el recorte del lote, no la escena completa
            a = s.read(1, window=((r0, r.max() + 1), (c0, c.max() + 1)))
            out[k] = a[r - r0, c - c0].astype(float); out[k+"_rc"] = (r, c)
    return out
filas = []
for (tp, fecha), g in sev.groupby(["Timepoint", "Date"]):
    cand = sorted(items, key=lambda i: abs((i.datetime.replace(tzinfo=None) - fecha).days))
    for it in cand[:4]:
        dias = abs((it.datetime.replace(tzinfo=None) - fecha).days)
        if dias > 5: break
        m = muestrear(it, g.lon.values, g.lat.values)
        if m is None: continue
        ok = np.isin(m["SCL"], [4, 5])  # vegetacion / suelo desnudo; excluye nubes y sombras
        if ok.mean() < 0.9: continue
        red, re_, nir = m["B04"]/1e4, m["B05"]/1e4, m["B08"]/1e4
        t = g.assign(ndvi=(nir-red)/(nir+red), ndre=(nir-re_)/(nir+re_), pix=[f"{a}_{b}" for a, b in zip(*m["B04_rc"])])
        t = t[ok].groupby("pix").agg(sev=("sev", "mean"), ndvi=("ndvi", "first"), ndre=("ndre", "first")).reset_index()
        rho_d, p_d = spearmanr(t.sev, t.ndre) if t.sev.nunique() > 3 else (np.nan, np.nan)
        rho_v, p_v = spearmanr(t.sev, t.ndvi) if t.sev.nunique() > 3 else (np.nan, np.nan)
        filas.append(dict(muestreo=tp, fecha_campo=fecha.date(), escena=it.datetime.date(), dias=dias, nube=it.properties["eo:cloud_cover"],
            pixeles=len(t), sev_media=t.sev.mean(), sev_max=t.sev.max(), ndre_medio=t.ndre.mean(), ndvi_medio=t.ndvi.mean(),
            rho_NDRE=rho_d, p_NDRE=p_d, rho_NDVI=rho_v, p_NDVI=p_v))
        break
r = pd.DataFrame(filas); r.to_csv("resultados/ppac2024_s2_vs_severidad.csv", index=False)
pd.set_option("display.width", 200); print(r.round(3).to_string(index=False))
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(r.fecha_campo, r.ndre_medio, "o-", label="NDRE medio"); ax[0].plot(r.fecha_campo, r.ndvi_medio, "s-", label="NDVI medio")
a2 = ax[0].twinx(); a2.plot(r.fecha_campo, r.sev_media, "r^--", label="severidad media (%)"); a2.set_ylabel("severidad %")
ax[0].legend(loc="lower left"); ax[0].set_title("PPAC 2024: curso del lote"); ax[0].tick_params(axis="x", rotation=45)
ax[1].bar(range(len(r)), r.rho_NDRE, label="NDRE"); ax[1].set_xticks(range(len(r))); ax[1].set_xticklabels([str(x)[5:] for x in r.fecha_campo], rotation=45)
ax[1].axhline(0, color="k", lw=.5); ax[1].set_title("Correlación (Spearman) entre celdas\nseveridad vs NDRE, por fecha"); fig.tight_layout()
fig.savefig("resultados/ppac2024_s2_resumen.png", dpi=130)
