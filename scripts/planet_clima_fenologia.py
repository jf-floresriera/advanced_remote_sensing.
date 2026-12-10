"""Planet + clima (NASA POWER) + fenologia, igual que con Sentinel-2. Para ANIO (2021 por defecto; 2024 cuando exista):
(a) serie del lote: Planet sobre la curva S2 (consistencia entre sensores) con etapa de campo; (b) clima diario con fechas Planet y severidad;
(c) etapa por celda vs indices Planet dentro de la fecha; (d) modelos de severidad por celda: Planet / clima+etapa / Planet+clima+etapa,
validacion por fecha fuera y por bloques. Salida: Fig11 y T13."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.dates as mdates
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import r2_score
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
ANIO = int(os.environ.get("ANIO", "2021")); SUF = "" if ANIO == 2021 else f"_{ANIO}"
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce"); d["stage_pos"] = pd.to_numeric(d.stage_pos, errors="coerce")
s = d[(d.Year == ANIO) & (d.Location == "PPAC")]; siem = pd.to_datetime(s.planting_date.iloc[0]); F = pd.DatetimeIndex(sorted(s.Date.unique()))
t = s[s.tar_valid & s.tar.notna() & (s.leaf == "E2+3")]; sevc = t.groupby(["Date", "grid"]).tar.mean(); etc = s.groupby(["Date", "grid"]).stage_pos.mean()
sev_lote = t.groupby("Date").tar.mean(); et_lote = s.groupby("Date").stage_pos.mean()
cl = pd.read_csv("resultados/clima_todos_power.csv", parse_dates=["fecha"]); c = cl[(cl.anio == ANIO) & (cl.sitio == "PPAC")].set_index("fecha").sort_index()
c["fav"] = (c.T2M.between(16, 23) & (c.RH2M >= 75)).astype(int); c["gdd"] = ((c.T2M_MAX.clip(10, 30) + c.T2M_MIN.clip(10, 30))/2 - 10).clip(lower=0); c["gdd_acum"] = c.loc[siem:].gdd.cumsum()
def clima(f):
    w = c.loc[f - pd.Timedelta(days=14):f]; return dict(T14=w.T2M.mean(), HR14=w.RH2M.mean(), lluvia14=w.PRECTOTCORR.sum(), fav14=w.fav.sum(), fav_acum=c.loc[siem:f].fav.sum(), gdd_acum=c.gdd_acum.get(f, np.nan), rocio14=(w.T2M - w.T2MDEW).mean())
P = pd.read_csv(f"tablas_privadas/planet_celdas_PPAC_{ANIO}.csv", parse_dates=["fecha_planet"]); P["fecha_campo"] = [F[np.argmin(abs(F - f))] for f in P.fecha_planet]
P["sev"] = [sevc.get((fc, g), np.nan) for fc, g in zip(P.fecha_campo, P.grid)]; P["etapa"] = [etc.get((fc, g), np.nan) for fc, g in zip(P.fecha_campo, P.grid)]
P = P.dropna(subset=["sev"]); P["y"] = np.log1p(P.sev); P["dap"] = (P.fecha_planet - siem).dt.days
CL = pd.DataFrame([dict(fecha_planet=f, **clima(f)) for f in P.fecha_planet.unique()]); P = P.merge(CL, on="fecha_planet")
P["bloque"] = ((P.grid.str[0].map(ord) - 65)//3).astype(str) + "_" + ((P.grid.str[1:].astype(int) - 1)//3).astype(str)
IPL = ["NDVI", "NDRE", "CIre", "GNDVI", "PSRI", "MTCI_PS", "YI", "NGRDI", "REr"]; CLIM = ["T14", "HR14", "lluvia14", "fav14", "fav_acum", "gdd_acum", "rocio14"]
# (c) etapa por celda vs indices (dentro de la fecha)
fen = []
for f, q in P.groupby("fecha_planet"):
    if q.etapa.nunique() > 2: fen.append(dict(fecha=f.date(), etapa_media=q.etapa.mean(), etapa_sd=q.etapa.std(), **{i: spearmanr(q[i], q.etapa)[0] for i in IPL}))
FE = pd.DataFrame(fen)
# (d) modelos
SETS = {"clima + etapa + DAP": CLIM + ["etapa", "dap"], "Planet": IPL, "Planet + clima + etapa + DAP": IPL + CLIM + ["etapa", "dap"]}
res = []
for sn, cols in SETS.items():
    X = P[cols].fillna(P[cols].median())
    for esq, g in [("fecha fuera", P.fecha_planet.astype(str)), ("bloques espaciales", P.bloque)]:
        for mn, mod in [("Random Forest", RandomForestRegressor(500, min_samples_leaf=5, random_state=0, n_jobs=-1)), ("Boosting (tipo XGBoost)", HistGradientBoostingRegressor(max_depth=3, learning_rate=.05, max_iter=300, random_state=0))]:
            p = cross_val_predict(mod, X, P.y, cv=GroupKFold(n_splits=min(5, g.nunique())), groups=g); res.append(dict(anio=ANIO, predictores=sn, validacion=esq, modelo=mn, n=len(P), R2=r2_score(P.y, p), rho=spearmanr(P.y, p)[0]))
R = pd.DataFrame(res).round(3); R.to_csv(f"resultados/tablas/T13_planet_clima_fenologia{SUF}.csv", index=False); FE.round(3).to_csv(f"resultados/tablas/T13b_etapa_celda_vs_planet{SUF}.csv", index=False)
print(R.pivot_table(index="predictores", columns=["validacion", "modelo"], values="R2").round(2).to_string()); print(FE.round(2).to_string(index=False))
# figura
s2 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha"]); s2 = s2[(s2.anio == ANIO) & (s2.sitio == "PPAC")].sort_values("fecha"); pl = P.groupby("fecha_planet")[["NDVI", "NDRE"]].median(); _c = pd.read_csv("resultados/tablas/T15_calibracion_planet_s2.csv").set_index("banda"); pl["NDVI"] = _c.loc["NDVI", "intercepto"] + _c.loc["NDVI", "pendiente"]*pl.NDVI
fig, ax = plt.subplots(2, 2, figsize=(ANCHO, ANCHO*.85), constrained_layout=True); ax = ax.ravel()
ax[0].plot(s2.fecha, s2.NDVI_med, "-", color="#1baf7a", lw=1, label="NDVI Sentinel-2"); ax[0].plot(s2.fecha, s2.NDRE_med, "-", color="#7b4fb0", lw=1, label="NDRE Sentinel-2")
ax[0].plot(pl.index, pl.NDVI, "o", color="#1baf7a", mec="k", ms=5, label="NDVI Planet (armonizado a S2)"); ax[0].plot(pl.index, pl.NDRE, "s", color="#7b4fb0", mec="k", ms=5, label="NDRE Planet")
b = ax[0].twinx(); b.plot(et_lote.index, et_lote.values, "k:", lw=.8); b.set_ylim(0, 32); b.set_yticks([5, 15, 25, 27, 30]); b.set_yticklabels(["V5", "V15", "VT", "R2", "R5"], fontsize=5); b.set_ylabel("etapa (punteado)", fontsize=6)
ax[0].set_ylabel("índice (mediana del lote)"); ax[0].xaxis.set_major_formatter(mdates.DateFormatter("%d-%b")); ax[0].xaxis.set_major_locator(mdates.MonthLocator()); ax[0].tick_params(axis="x", labelsize=5.5); ax[0].legend(fontsize=5, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.16), frameon=False); ax[0].set_title("$\\bf{(a)}$  Planet sobre la serie de Sentinel-2 y fenología", loc="left", fontsize=6.5)
cc = c.loc[siem:F.max() + pd.Timedelta(days=5)]; ax[1].plot(cc.index, cc.T2M.rolling(7, min_periods=3).mean(), color="#eb6834", lw=1, label="T media 7 d (°C)"); ax[1].axhspan(16, 23, color="0.9", zorder=0)
b2 = ax[1].twinx(); b2.plot(cc.index, cc.RH2M.rolling(7, min_periods=3).mean(), color="#2a78d6", lw=1, label="HR 7 d (%)"); b2.set_ylabel("HR (%)", fontsize=6); b2.tick_params(labelsize=5)
for f in pl.index: ax[1].axvline(f, color="k", lw=.5, ls="--")
pass
ax[1].set_ylabel("T (°C); gris = 16–23 °C"); ax[1].set_title("$\\bf{(b)}$  clima NASA POWER y fechas Planet (líneas)", loc="left", fontsize=6.5); ax[1].xaxis.set_major_formatter(mdates.DateFormatter("%d-%b")); ax[1].tick_params(axis="x", labelsize=5.5); h1, l1 = ax[1].get_legend_handles_labels(); h2, l2 = b2.get_legend_handles_labels(); ax[1].legend(h1 + h2, ["T media 7 d (°C)", "HR media 7 d (%)"], fontsize=5, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.16), frameon=False)
FR = []
for f, q in P.groupby("fecha_planet"):
    q = q.copy(); q["fila"] = q.grid.str[0]
    if q.y.std() == 0: continue
    for c_ in ["REr", "y"]: q[c_ + "_w"] = q[c_] - q.groupby("fila")[c_].transform("mean")
    FR.append(dict(fecha=f, sev=q.sev.mean(), entre=spearmanr(q.groupby("fila").REr.mean(), q.groupby("fila").y.mean())[0], dentro=spearmanr(q.REr_w, q.y_w)[0], var_fila=1 - ((q.y_w)**2).sum()/((q.y - q.y.mean())**2).sum()))
FR = pd.DataFrame(FR); FR.round(3).to_csv(f"resultados/tablas/T14_efecto_fila{SUF}.csv", index=False)
ax[2].plot(FR.sev, FR.entre, "o-", color="#2a78d6", label="REr–severidad entre filas"); ax[2].plot(FR.sev, FR.dentro, "s-", color="#eb6834", label="REr–severidad dentro de la fila")
ax[2].bar(FR.sev, FR.var_fila, width=FR.sev*.25, color="0.8", label="varianza de severidad explicada por la fila", zorder=0); ax[2].axhline(0, color="k", lw=.5); ax[2].set_xscale("log"); ax[2].set_ylim(-1, 1)
ax[2].set_xlabel("severidad media del lote (%)"); ax[2].set_ylabel("Spearman / fracción"); ax[2].legend(fontsize=5, ncol=1, loc="upper center", bbox_to_anchor=(.5, -.22), frameon=False)
ax[2].set_title("$\\bf{(c)}$  efecto de la fila del ensayo en la señal Planet", loc="left", fontsize=6.5)
q = R[R.modelo == "Random Forest"].pivot(index="predictores", columns="validacion", values="R2").reindex(list(SETS)); q.plot.barh(ax=ax[3], color=["#2a78d6", "#eb6834"]); ax[3].axvline(0, color="k", lw=.5); ax[3].set_xlabel("R² (Random Forest)")
ax[3].set_ylabel(""); ax[3].tick_params(axis="y", labelsize=5.5); ax[3].legend(fontsize=5.5, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.16), frameon=False); ax[3].set_xlim(min(-.5, q.values.min() - .05), 1); ax[3].set_title("$\\bf{(d)}$  severidad por celda: Planet, clima y etapa", loc="left", fontsize=6.5)
fig.savefig(f"resultados/Fig11_planet_clima_fenologia{SUF}.png", dpi=300); print("ok")
