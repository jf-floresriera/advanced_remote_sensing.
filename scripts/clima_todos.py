"""Clima diario NASA POWER (gratis) para los 10 sitios-año, de abril a octubre. Salida: resultados/clima_todos_power.csv"""
import sys, requests, numpy as np, pandas as pd
sys.path.insert(0, "scripts"); from lotes import LOTES
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False)
filas = []
for (anio, cod), (poly, _) in LOTES.items():
    if d[(d.Year == anio) & (d.Location == cod)].empty: continue
    lon, lat = np.mean([p[0] for p in poly]), np.mean([p[1] for p in poly])
    r = requests.get("https://power.larc.nasa.gov/api/temporal/daily/point", timeout=180, params=dict(parameters="T2M,T2M_MAX,T2M_MIN,RH2M,T2MDEW,PRECTOTCORR,ALLSKY_SFC_SW_DWN",
        community="AG", longitude=round(lon, 3), latitude=round(lat, 3), start=f"{anio}0401", end=f"{anio}1031", format="JSON"))
    r.raise_for_status(); p = pd.DataFrame(r.json()["properties"]["parameter"]); p.index = pd.to_datetime(p.index, format="%Y%m%d")
    p = p.replace(-999, np.nan); p["anio"], p["sitio"] = anio, cod; filas.append(p.rename_axis("fecha").reset_index()); print(anio, cod, len(p), flush=True)
pd.concat(filas).to_csv("resultados/clima_todos_power.csv", index=False); print("ok")
