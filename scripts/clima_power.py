"""Clima diario NASA POWER (versión inicial para PPAC 2024 y RICE 2021; reemplazada por clima_todos.py)."""
import requests, pandas as pd
def power(lat, lon, ini, fin, out):
    r = requests.get("https://power.larc.nasa.gov/api/temporal/daily/point", timeout=120, params=dict(
        parameters="T2M,T2M_MAX,T2M_MIN,RH2M,PRECTOTCORR,ALLSKY_SFC_SW_DWN", community="AG", longitude=lon, latitude=lat,
        start=ini, end=fin, format="JSON"))
    r.raise_for_status(); p = r.json()["properties"]["parameter"]
    df = pd.DataFrame(p); df.index = pd.to_datetime(df.index, format="%Y%m%d"); df.index.name = "fecha"
    df.to_csv(out); print(out, len(df), "dias")
power(41.4536, -86.9412, "20240501", "20240930", "resultados/clima_PPAC_2024_power.csv")
power(41.3192, -86.8011, "20210501", "20210930", "resultados/clima_RICE_2021_power.csv")
