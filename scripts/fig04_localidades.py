"""Fig04 + Tabla T1: comparacion de las 4 localidades (10 sitios-ano): epidemia, cultivo (Sentinel-2) y clima (NASA POWER). Justifica el enfasis en PPAC."""
import warnings; warnings.filterwarnings("ignore")
import sys, math, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Polygon
sys.path.insert(0, "scripts"); from lotes import LOTES; from estilo_mdpi import ANCHO
M = 111080.0
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["planting_date"] = pd.to_datetime(d.planting_date)
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
for v in ["tar", "stage_pos"]: d[v] = pd.to_numeric(d[v], errors="coerce")
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha", "siembra"]); cl = pd.read_csv("resultados/clima_todos_power.csv", parse_dates=["fecha"])
inv = pd.read_csv("datos_planet/inventario_escenas.csv", low_memory=False); inv["fecha"] = pd.to_datetime(inv.fecha)
NOM = {"RSP": "RICE", "RNP": "RICE"}; COL = {"PPAC": "#1f77b4", "RICE": "#d62728", "SEPAC": "#2ca02c", "SWPAC": "#ff7f0e"}; LS = {2021: "-", 2022: "--", 2023: ":", 2024: "-."}; MK = {2021: "o", 2022: "s", 2023: "^", 2024: "D"}
def area(p): la = np.mean([q[1] for q in p]); return Polygon([(x*M*math.cos(math.radians(la)), y*M) for x, y in p]).area/1e4
GRID = {"PPAC": "GPS (2024); supuesta igual otros años", "RSP": "reconstruida (preprint) y verificada", "RNP": "reconstruida y verificada", "SWPAC": "polígono dibujado", "SEPAC": "polígono dibujado"}
fig, ax = plt.subplots(3, 2, figsize=(ANCHO, ANCHO*1.02), constrained_layout=True); ax = ax.ravel(); T = []
for (anio, cod), (poly, _) in LOTES.items():
    s = d[(d.Year == anio) & (d.Location == cod)]
    if s.empty: continue
    sitio = NOM.get(cod, cod); siem = s.planting_date.min(); t = s[s.tar_valid & s.tar.notna()]
    sev = t[t.leaf == "E2+3"].groupby("Date").tar.mean(); inc = t.assign(p=t.tar > 0).groupby(["Date", "plant_id"]).p.max().groupby("Date").mean()*100
    dap_s = (sev.index - siem).days; dap_i = (inc.index - siem).days; kw = dict(color=COL[sitio], ls=LS[anio], marker=MK[anio], ms=2.5, lw=1)
    lab = f"{sitio} {anio}"; ax[0].plot(dap_s, sev.clip(lower=.01).values, label=lab, **kw); ax[1].plot(dap_i, inc.values, **kw)
    g = v3[(v3.anio == anio) & (v3.sitio == cod)].sort_values("fecha"); ax[2].plot((g.fecha - siem).dt.days, g.NDVI_med, **{**kw, "marker": None})
    c = cl[(cl.anio == anio) & (cl.sitio == cod)].set_index("fecha").sort_index(); c = c[c.index >= siem]; dap_c = (c.index - siem).days
    ax[3].plot(dap_c, c.T2M.rolling(14, min_periods=7).mean(), **{**kw, "marker": None}); ax[4].plot(dap_c, c.RH2M.rolling(14, min_periods=7).mean(), **{**kw, "marker": None})
    fin = s.Date.max(); cc = c[c.index <= fin]; fav = int(((cc.T2M.between(16, 23)) & (cc.RH2M >= 75)).sum())
    audpc = float(np.trapz(sev.values, dap_s)) if len(sev) > 1 else np.nan
    pl = inv[(inv.site_id == ("RICE" if sitio == "RICE" else cod)) & (inv.anio == anio) & (inv.tiene_8b_sr) & (inv.p_clear_percent >= 90) & (inv.cobertura_aoi_pct >= 99) & (inv.fecha >= siem) & (inv.fecha <= fin + pd.Timedelta(days=7))]
    T.append(dict(sitio=sitio, codigo=cod, anio=anio, siembra=siem.date(), area_ha=round(area(poly), 1), celdas=s.grid.nunique(), muestreos=s.Date.nunique(), grilla=GRID[cod],
        sev_sup_max=round(sev.max(), 2), sev_max3_max=round(t.groupby(["Date", "grid", "plant_id"]).tar.max().groupby("Date").mean().max(), 2), incid_final=round(inc.iloc[-1], 0),
        primera_deteccion_dap=int(dap_i[np.argmax(inc.values > 0)]) if (inc > 0).any() else None, AUDPC=round(audpc, 1), fechas_S2_utiles=len(g), escenas_Planet_8b_claras=pl.fecha.dt.date.nunique(),
        dias_favorables=fav, T_media=round(cc.T2M.mean(), 1), HR_media=round(cc.RH2M.mean(), 0), lluvia_mm=round(cc.PRECTOTCORR.sum(), 0)))
    ax[5].bar(len(T)-1, audpc, color=COL[sitio], hatch={2021: "", 2022: "//", 2023: "..", 2024: "xx"}[anio], ec="k", lw=.4)
T = pd.DataFrame(T); T.to_csv("resultados/tablas/T1_sitios_anio.csv", index=False)
ax[0].set_yscale("log"); ax[0].set_ylabel("severidad % (dosel superior, log)"); ax[0].set_title("severidad de tar spot", fontsize=7)
ax[1].set_ylabel("incidencia % (plantas)"); ax[1].set_title("incidencia", fontsize=7); ax[2].set_ylabel("NDVI (mediana del lote)"); ax[2].set_title("cultivo: Sentinel-2", fontsize=7)
ax[3].axhspan(16, 23, color="0.85", zorder=0); ax[3].set_ylabel("T media 14 d (°C)"); ax[3].set_title("temperatura (NASA POWER); gris = 16–23 °C", fontsize=7)
ax[4].axhline(75, color="0.5", lw=.6, ls="--"); ax[4].set_ylabel("HR media 14 d (%)"); ax[4].set_title("humedad relativa (NASA POWER)", fontsize=7)
for a in ax[:5]: a.set_xlabel("días después de siembra"); a.set_xlim(0, 150)
ax[5].set_xticks(range(len(T))); ax[5].set_xticklabels([f"{r.sitio}\n{r.anio}" for r in T.itertuples()], fontsize=5.5); ax[5].set_ylabel("AUDPC (%·días)"); ax[5].set_title("área bajo la curva de severidad", fontsize=7)
for i, r in enumerate(T.itertuples()): ax[5].text(i, r.AUDPC + 15, f"{r.sev_sup_max:.1f}%", ha="center", fontsize=5)
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="outside lower center", ncol=5, fontsize=6, frameon=False)
for a, k in zip(ax, "abcdef"): t = a.get_title(); a.set_title(""); a.set_title(f"$\\bf{{({k})}}$  {t}", loc="left", fontsize=7.5)
fig.savefig("resultados/Fig04_localidades.png", dpi=300); print(T[["sitio", "anio", "area_ha", "celdas", "muestreos", "sev_sup_max", "AUDPC", "fechas_S2_utiles", "escenas_Planet_8b_claras", "dias_favorables"]].to_string(index=False))
