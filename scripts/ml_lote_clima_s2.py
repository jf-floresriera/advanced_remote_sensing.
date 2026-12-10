"""Modelo a nivel de lote para los 10 sitios-ano: severidad (log) e incidencia ~ Sentinel-2 + clima NASA POWER + DAP.
Validacion: dejar un sitio-ano completo fuera (LOSO). Modelos: Ridge, Random Forest, Gradient Boosting. Importancia por permutacion."""
import warnings; warnings.filterwarnings("ignore")
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error
from sklearn.inspection import permutation_importance
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["planting_date"] = pd.to_datetime(d.planting_date); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha"]); cl = pd.read_csv("resultados/clima_todos_power.csv", parse_dates=["fecha"])
IND = ["NDVI", "NDRE", "NDRE2", "CIre", "MTCI", "PSRI", "NDMI", "EVI", "GNDVI"]; NOM = {"RSP": "RICE", "RNP": "RICE"}
filas = []
for (anio, cod), s in d[d.tar_valid & d.tar.notna()].groupby(["Year", "Location"]):
    siem = s.planting_date.min(); g = v3[(v3.anio == anio) & (v3.sitio == cod)].sort_values("fecha"); c = cl[(cl.anio == anio) & (cl.sitio == cod)].set_index("fecha").sort_index()
    if g.empty: continue
    c["fav"] = (c.T2M.between(16, 23) & (c.RH2M >= 75)).astype(int); c["gdd"] = ((c.T2M_MAX.clip(10, 30) + c.T2M_MIN.clip(10, 30))/2 - 10).clip(lower=0)
    sev = s[s.leaf == "E2+3"].groupby("Date").tar.mean(); inc = s.assign(p=s.tar > 0).groupby(["Date", "plant_id"]).p.max().groupby("Date").mean()*100
    for f in sev.index:
        r = dict(grupo=f"{NOM.get(cod, cod)} {anio}", fecha=f, dap=(f - siem).days, sev=sev[f], inc=inc.get(f, np.nan))
        t = (g.fecha - siem).dt.days.values
        for i in IND: r[i] = np.interp(r["dap"], t, g[f"{i}_med"].values)            # serie S2 interpolada al dia del muestreo
        w = c.loc[f - pd.Timedelta(days=14):f]; z = c.loc[siem:f]
        r.update(T14=w.T2M.mean(), HR14=w.RH2M.mean(), lluvia14=w.PRECTOTCORR.sum(), fav14=w.fav.sum(), fav_acum=z.fav.sum(), gdd_acum=z.gdd.sum(), rocio14=(w.T2M - w.T2MDEW).mean())
        filas.append(r)
X = pd.DataFrame(filas).dropna(subset=["sev"]); X.to_csv("tablas_privadas/ml_lote_tabla.csv", index=False)
CLIMA = ["T14", "HR14", "lluvia14", "fav14", "fav_acum", "gdd_acum", "rocio14"]
SETS = {"solo DAP": ["dap"], "clima": CLIMA, "Sentinel-2": IND, "S2 + clima": IND + CLIMA, "S2 + clima + DAP": IND + CLIMA + ["dap"]}
MODS = {"Ridge": make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13))), "Random Forest": RandomForestRegressor(500, min_samples_leaf=3, random_state=0, n_jobs=-1),
        "Gradient Boosting": GradientBoostingRegressor(n_estimators=300, max_depth=2, learning_rate=.05, subsample=.8, random_state=0)}
res, pred = [], {}
for obj, y in [("severidad log(1+%)", np.log1p(X.sev)), ("incidencia %", X.inc)]:
    ok = y.notna(); Xo, yo, go = X[ok], y[ok], X.grupo[ok]
    for sn, cols in SETS.items():
        for mn, mod in MODS.items():
            p = cross_val_predict(mod, Xo[cols], yo, cv=LeaveOneGroupOut(), groups=go)
            res.append(dict(objetivo=obj, predictores=sn, modelo=mn, n=len(yo), sitios_anio=go.nunique(), R2=r2_score(yo, p), RMSE=mean_squared_error(yo, p)**.5, rho=spearmanr(yo, p)[0]))
            pred[(obj, sn, mn)] = (yo.values, p, go.values)
R = pd.DataFrame(res).round(3); R.to_csv("resultados/tablas/T5_ml_lote_LOSO.csv", index=False)
print(R.pivot_table(index=["objetivo", "predictores"], columns="modelo", values="R2").round(2).to_string())
# importancia (RF, severidad, S2+clima+DAP, ajuste completo)
cols = SETS["S2 + clima + DAP"]; rf = MODS["Random Forest"].fit(X[cols], np.log1p(X.sev)); pi = permutation_importance(rf, X[cols], np.log1p(X.sev), n_repeats=30, random_state=0)
imp = pd.Series(pi.importances_mean, index=cols).sort_values()
# figura
fig, ax = plt.subplots(2, 2, figsize=(ANCHO, ANCHO*.78), constrained_layout=True); ax = ax.ravel()
for k, obj in enumerate(["severidad log(1+%)", "incidencia %"]):
    q = R[R.objetivo == obj].pivot(index="predictores", columns="modelo", values="R2").reindex(list(SETS)); q.plot.bar(ax=ax[k], width=.8, rot=20, color=["#9e9e9e", "#2a78d6", "#eb6834"])
    ax[k].axhline(0, color="k", lw=.6); ax[k].set_ylim(max(-1.5, q.values.min() - .1), 1); ax[k].set_ylabel("R² (un sitio-año fuera)"); ax[k].set_xlabel(""); ax[k].set_title(f"{obj}: R² por conjunto de predictores", fontsize=7); ax[k].legend(fontsize=6, loc="upper right")
    ax[k].tick_params(axis="x", labelsize=6)
mejor = R[R.objetivo == "severidad log(1+%)"].sort_values("R2").iloc[-1]; yo, p, go = pred[("severidad log(1+%)", mejor.predictores, mejor.modelo)]
COL = {"PPAC": "#2a78d6", "RICE": "#eb6834", "SEPAC": "#1baf7a", "SWPAC": "#eda100"}
for gname in np.unique(go):
    m = go == gname; ax[2].scatter(yo[m], p[m], s=10, color=COL[gname.split()[0]], marker={"2021": "o", "2022": "s", "2023": "^", "2024": "D"}[gname.split()[1]], label=gname, alpha=.8)
lim = [0, max(yo.max(), p.max())*1.05]; ax[2].plot(lim, lim, "k:", lw=.8); ax[2].set_xlabel("observada log(1+sev %)"); ax[2].set_ylabel("predicha (sitio-año fuera)")
ax[2].set_title(f"{mejor.modelo}, {mejor.predictores}: R²={mejor.R2:.2f}", fontsize=7); ax[2].legend(fontsize=5, ncol=2, loc="upper left")
imp.plot.barh(ax=ax[3], color="#2a78d6"); ax[3].set_xlabel("importancia por permutación (Δ R²)"); ax[3].set_title("Random Forest: importancia de variables (severidad)", fontsize=7); ax[3].tick_params(axis="y", labelsize=6)
for a, l in zip(ax, "abcd"): t = a.get_title(); a.set_title(""); a.set_title(f"$\\bf{{({l})}}$  {t}", loc="left", fontsize=7.5)
fig.savefig("resultados/Fig08_ml_lote.png", dpi=300); print("mejor:", mejor.to_dict())
