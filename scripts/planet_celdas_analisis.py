"""Fig08 (Planet vs Sentinel-2 por celda, PPAC 2021) y Fig09 (modelos por celda con Planet: Ridge, Random Forest, boosting tipo XGBoost).
Unidad: celda (mediana de ~13 pixeles Planet). Validacion: bloques espaciales 3x3 celdas y fecha fuera. Objetivos: severidad absoluta (log) y anomalia dentro de la fecha."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor, RandomForestClassifier, HistGradientBoostingClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error, roc_auc_score, f1_score, cohen_kappa_score
from sklearn.inspection import permutation_importance
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
ANIO = int(os.environ.get("ANIO", "2021")); SITIO = os.environ.get("SITIO", "PPAC"); SUF = "" if (ANIO == 2021 and SITIO == "PPAC") else (f"_{ANIO}" if SITIO == "PPAC" else f"_{SITIO}_{ANIO}")
IPL = ["NDVI", "NDRE", "CIre", "GNDVI", "PSRI", "MTCI_PS", "YI", "NGRDI", "REr"]; BANDAS = ["coastal", "blue", "green_i", "green", "yellow", "red", "rededge", "nir"]
IS2 = ["NDVI", "GNDVI", "NDRE", "NDRE2", "CIre", "PSRI", "NDMI", "EVI"]
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce"); d["stage_pos"] = pd.to_numeric(d.stage_pos, errors="coerce")
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
s = d[(d.Year == ANIO) & (d.Location == SITIO) & d.tar_valid & d.tar.notna()]; fechas_campo = pd.DatetimeIndex(sorted(s.Date.unique())); siem = pd.to_datetime(s.planting_date.iloc[0])
w = s.pivot_table(index=["Date", "grid"], columns="leaf", values="tar", aggfunc="mean"); campo = pd.DataFrame({"sev_sup": w["E2+3"], "sev_max3": w.max(axis=1)})
campo["incid"] = s.assign(p=s.tar > 0).groupby(["Date", "grid"]).p.mean()*100; campo["etapa"] = s.groupby(["Date", "grid"]).stage_pos.mean(); campo = campo.reset_index()
def unir(df, col):
    df = df.copy(); df["fecha_campo"] = [fechas_campo[np.argmin(abs(fechas_campo - f))] for f in df[col]]; df["dif"] = (df[col] - df.fecha_campo).dt.days.abs()
    return df[df.dif <= 3].merge(campo, left_on=["fecha_campo", "grid"], right_on=["Date", "grid"])
P = unir(pd.read_csv(f"tablas_privadas/planet_celdas_{SITIO}_{ANIO}.csv", parse_dates=["fecha_planet"]), "fecha_planet")
S = unir(pd.read_csv(f"tablas_privadas/s2_celdas_{SITIO}_{ANIO}.csv", parse_dates=["fecha_campo", "fecha_s2"]).drop(columns=["fecha_campo"]), "fecha_s2")
for df in (P, S):
    df["fila"] = df.grid.str[0].map(ord) - 65; df["col"] = df.grid.str[1:].astype(int) - 1; df["bloque"] = (df.fila // 3).astype(str) + "_" + (df.col // 3).astype(str); df["dap"] = (df.fecha_campo - siem).dt.days
def rho_por_fecha(df, ind, obj="sev_sup"):
    out = []
    for f, q in df.groupby("fecha_campo"):
        if q[obj].nunique() > 3: out.append(dict(fecha=f, sev=q[obj].mean(), **{i: spearmanr(q[i], q[obj])[0] for i in ind}))
    return pd.DataFrame(out).set_index("fecha")
RP, RS = rho_por_fecha(P, IPL), rho_por_fecha(S, IS2); RP.round(3).to_csv(f"resultados/tablas/T9_planet_rho_por_fecha{SUF}.csv"); RS.round(3).to_csv(f"resultados/tablas/T9b_s2_rho_por_fecha_{SITIO}{ANIO}.csv")
print("Planet rho por fecha:\n", RP.round(2).to_string()); print("S2 rho por fecha:\n", RS.round(2).to_string())
# ---------------- Fig08 ----------------
from matplotlib.patches import Patch
_nc = int(P.col.max()) + 1; _asp = (11.8/9.1 if SITIO == "PPAC" else 1); _w = ANCHO*.33; _hm = _w/(_nc/(9*_asp)); _hb = max(_hm + (1.25 if SITIO == "RSP" else .95), 2.9); _ht = 3.3
fig = plt.figure(figsize=(ANCHO, _ht + _hb), constrained_layout=True); sf = fig.subfigures(2, 1, height_ratios=[_ht, _hb], hspace=.03)
ax_t = sf[0].subplots(1, 2)
for k, (R, ind, tit) in enumerate([(RP, IPL, f"Planet, 3 m (mediana {int(P.n_claros.median())} px/celda)"), (RS, IS2, f"Sentinel-2, 10 m (mediana {int(S.n_claros.median())} px/celda)")]):
    a = ax_t[k]; H = R[ind].T.values; im = a.imshow(H, cmap="RdBu_r", vmin=-.8, vmax=.8, aspect="auto")
    a.set_yticks(range(len(ind))); a.set_yticklabels([i.replace("_PS", "") for i in ind], fontsize=6); a.set_xticks(range(len(R))); a.set_xticklabels([f"{x:%d-%b}\n{v:.2f}%" for x, v in zip(R.index, R.sev)], fontsize=5.5)
    for i in range(H.shape[0]):
        for j in range(H.shape[1]): a.text(j, i, f"{H[i, j]:.2f}", ha="center", va="center", fontsize=5)
    a.set_title(f"$\\bf{{({'ab'[k]})}}$  {tit}", loc="left", fontsize=7)
cb = sf[0].colorbar(im, ax=ax_t, shrink=.85, pad=.01); cb.ax.tick_params(labelsize=5.5); cb.set_label("Spearman con severidad", fontsize=6.5)
fmax = P.fecha_campo.max(); q = P[P.fecha_campo == fmax]; mejor = RP.loc[fmax, IPL].abs().idxmax(); nc = int(P.col.max()) + 1
todas = set(f"{chr(65+i)}{j+1}" for i in range(9) for j in range(nc)); excl = todas - set(P.grid)
ax_b = sf[1].subplots(1, 3, gridspec_kw={"width_ratios": [1, 1, 1.05]}); LEY = {}
def mapa(a, col, cmap, norm, lab, letra, tit):
    M = np.full((9, nc), np.nan); M[q.fila, q.col] = q[col].values; E = np.full((9, nc), np.nan)
    for g in excl: E[ord(g[0]) - 65, int(g[1:]) - 1] = 1
    sin = [g for g in set(P.grid) if g not in set(q.grid)]
    for g in sin: E[ord(g[0]) - 65, int(g[1:]) - 1] = .35
    asp = (11.8/9.1 if SITIO == "PPAC" else 1); from matplotlib.colors import ListedColormap; from matplotlib.patches import Rectangle as _R
    a.imshow(np.where(E == .35, 1, np.nan), cmap=ListedColormap(["0.85"]), aspect=asp); im = a.imshow(M, cmap=cmap, norm=norm, aspect=asp)
    for g in excl: a.add_patch(_R((int(g[1:]) - 1.5, ord(g[0]) - 65.5), 1, 1, fc="#4a90d9", ec="#08306b", lw=.6, hatch="////", zorder=5))
    a.set_xticks([0, nc - 1]); a.set_xticklabels(["1", str(nc)], fontsize=6); a.set_yticks([0, 8]); a.set_yticklabels(["A", "I"], fontsize=6)
    c = sf[1].colorbar(im, ax=a, orientation="horizontal", shrink=.9, pad=.02, aspect=18); c.ax.tick_params(labelsize=5.5); c.set_label(lab, fontsize=6.5)
    if norm is not None:
        lo_, hi_ = norm.vmin, norm.vmax; tk = [t for t in [.1, .2, .5, 1, 2, 5, 10, 20, 50] if lo_ <= t <= hi_]
        c.set_ticks(tk); c.set_ticklabels([f"{t:g}" for t in tk]); c.ax.minorticks_off()
    a.set_title(f"$\\bf{{({letra})}}$  {tit}", loc="left", fontsize=7)
    h_ = ([Patch(fc="#4a90d9", ec="#08306b", hatch="////", label="zona excluida: no es cultivo, fuera del análisis")] if excl else []) + ([Patch(color="0.85", label="sin dato de campo en la fecha")] if sin else [])
    LEY.update({x.get_label(): x for x in h_})
mapa(ax_b[0], "sev_sup", "YlOrRd", LogNorm(max(q.sev_sup[q.sev_sup > 0].min(), .01), q.sev_sup.max()), "severidad % (log)", "c", f"campo {fmax:%d-%b}")
mapa(ax_b[1], mejor, "RdYlGn", None, mejor.replace("_PS", ""), "d", f"Planet {mejor.replace('_PS', '')}")
a = ax_b[2]; a.plot(RP.sev, RP[["NDRE", "CIre", "MTCI_PS"]].mean(axis=1), "o-", color="#2a78d6", label="Planet: NDRE/CIre/MTCI")
a.plot(RS.sev, RS[["NDRE", "CIre", "NDRE2"]].mean(axis=1), "s--", color="#eb6834", label="S2: NDRE/CIre/NDRE2"); a.plot(RP.sev, RP.NDVI, "o:", color="#2a78d6", alpha=.5, label="Planet NDVI"); a.plot(RS.sev, RS.NDVI, "s:", color="#eb6834", alpha=.5, label="S2 NDVI")
a.axhline(0, color="k", lw=.5); a.set_xscale("log"); a.set_xlabel("severidad media del lote (%)", fontsize=6.5); a.set_ylabel("ρ índice–severidad", fontsize=6.5, labelpad=1); a.tick_params(labelsize=6)
a.legend(fontsize=5.5, loc="upper center", bbox_to_anchor=(.5, -.3), ncol=2, frameon=False); a.set_title("$\\bf{(e)}$  señal según el avance", loc="left", fontsize=7)
if LEY: sf[1].legend(handles=list(LEY.values()), loc="outside lower left", ncol=2, fontsize=6, frameon=False)
fig.savefig(f"resultados/Fig08_planet_vs_s2_celdas{SUF}.png", dpi=300)
# ---------------- modelos (Fig09) ----------------
for c in IPL + BANDAS: P[c + "_an"] = P[c] - P.groupby("fecha_campo")[c].transform("median")
P["y_abs"] = np.log1p(P.sev_sup); P["y_rel"] = P.y_abs - P.groupby("fecha_campo").y_abs.transform("median"); P["alta"] = (P.y_rel > 0).astype(int)
SETS = {"bandas + índices (anomalía)": [c + "_an" for c in IPL + BANDAS], "bandas + índices + DAP": IPL + BANDAS + ["dap"], "solo DAP": ["dap"]}
REG = {"Ridge": make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13))), "Random Forest": RandomForestRegressor(500, min_samples_leaf=5, random_state=0, n_jobs=-1),
       "Boosting (tipo XGBoost)": HistGradientBoostingRegressor(max_depth=3, learning_rate=.05, max_iter=300, l2_regularization=1.0, random_state=0)}
res = []
for obj, sets in [("y_rel", ["bandas + índices (anomalía)"]), ("y_abs", ["bandas + índices + DAP", "solo DAP"])]:
    for sn in sets:
        for esq, g in [("bloques espaciales", P.bloque), ("fecha fuera", P.fecha_campo.astype(str))]:
            if obj == "y_rel" and esq == "fecha fuera": pass
            for mn, mod in REG.items():
                p = cross_val_predict(mod, P[SETS[sn]], P[obj], cv=GroupKFold(n_splits=min(5, g.nunique())), groups=g)
                res.append(dict(objetivo={"y_rel": "anomalía dentro de la fecha", "y_abs": "severidad log(1+%)"}[obj], predictores=sn, validacion=esq, modelo=mn, n=len(P), R2=r2_score(P[obj], p), RMSE=mean_squared_error(P[obj], p)**.5, rho=spearmanr(P[obj], p)[0]))
CL = {"Random Forest": RandomForestClassifier(500, min_samples_leaf=5, random_state=0, n_jobs=-1), "Boosting (tipo XGBoost)": HistGradientBoostingClassifier(max_depth=3, learning_rate=.05, max_iter=300, random_state=0)}
for mn, mod in CL.items():
    pr = cross_val_predict(mod, P[SETS["bandas + índices (anomalía)"]], P.alta, cv=GroupKFold(5), groups=P.bloque, method="predict_proba")[:, 1]
    res.append(dict(objetivo="celda sobre la mediana de la fecha (clasificación)", predictores="bandas + índices (anomalía)", validacion="bloques espaciales", modelo=mn, n=len(P), AUC=roc_auc_score(P.alta, pr), F1=f1_score(P.alta, pr > .5), kappa=cohen_kappa_score(P.alta, pr > .5)))
R = pd.DataFrame(res).round(3); R.to_csv(f"resultados/tablas/T10_modelos_planet_celda{SUF}.csv", index=False); print(R.to_string(index=False))
rf = REG["Random Forest"].fit(P[SETS["bandas + índices (anomalía)"]], P.y_rel); pi = permutation_importance(rf, P[SETS["bandas + índices (anomalía)"]], P.y_rel, n_repeats=20, random_state=0)
imp = pd.Series(pi.importances_mean, index=[c.replace("_an", "").replace("_PS", "") for c in SETS["bandas + índices (anomalía)"]]).sort_values()
fig, ax = plt.subplots(1, 3, figsize=(ANCHO, ANCHO*.42), constrained_layout=True)
q = R[(R.objetivo == "anomalía dentro de la fecha") & (R.validacion == "bloques espaciales")].set_index("modelo"); ax[0].bar(range(len(q)), q.rho, color=["#9e9e9e", "#2a78d6", "#eb6834"]); ax[0].set_xticks(range(len(q))); ax[0].set_xticklabels([m.replace(" (tipo XGBoost)", "\n(tipo XGBoost)") for m in q.index], fontsize=5.5)
for i, (r2, rh) in enumerate(zip(q.R2, q.rho)): ax[0].text(i, rh + .01, f"ρ={rh:.2f}\nR²={r2:.2f}", ha="center", va="bottom", fontsize=5)
ax[0].set_ylim(0, max(.6, q.rho.max() + .15)); ax[0].set_ylabel("Spearman observado–predicho"); ax[0].set_title("$\\bf{(a)}$  anomalía de severidad (bloques)", loc="left", fontsize=6.5)
c = R[R.objetivo.str.contains("clasificación")].set_index("modelo"); ax[1].bar(range(len(c)), c.AUC, color=["#2a78d6", "#eb6834"]); ax[1].axhline(.5, color="k", ls=":", lw=.7); ax[1].set_ylim(.4, 1); ax[1].set_xticks(range(len(c))); ax[1].set_xticklabels([m.replace(" (tipo XGBoost)", "\n(tipo XGBoost)") for m in c.index], fontsize=5.5)
for i, (au, f1, ka) in enumerate(zip(c.AUC, c.F1, c.kappa)): ax[1].text(i, au + .01, f"AUC={au:.2f}\nF1={f1:.2f}\nκ={ka:.2f}", ha="center", va="bottom", fontsize=5)
ax[1].set_ylabel("AUC"); ax[1].set_title("$\\bf{(b)}$  celdas más enfermas que la mediana", loc="left", fontsize=6.5)
imp.tail(10).plot.barh(ax=ax[2], color="#2a78d6"); ax[2].set_xlabel("importancia por permutación"); ax[2].tick_params(axis="y", labelsize=5.5); ax[2].set_title("$\\bf{(c)}$  variables más importantes (RF)", loc="left", fontsize=6.5)
fig.savefig(f"resultados/Fig09_modelos_planet_celda{SUF}.png", dpi=300); print("ok")
