"""Analisis fenologico: (1) indices S2 vs etapa de campo, (2) modelos que predicen la etapa (LOSO), (3) fenometria S2 (inicio, pico, senescencia)
vs etapas de campo (VT, R5), (4) etapa en que aparece y crece la enfermedad. Escala: V3=3..V17=17, VT=25, R1=26, R2=27, R3=28, R4=29, R5=30, R6=31."""
import warnings; warnings.filterwarnings("ignore")
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from scipy.signal import savgol_filter
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneGroupOut, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["planting_date"] = pd.to_datetime(d.planting_date)
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
for v in ["tar", "stage_pos"]: d[v] = pd.to_numeric(d[v], errors="coerce")
v3 = pd.read_csv("resultados/s2_serie_v3.csv", parse_dates=["fecha"]); cl = pd.read_csv("resultados/clima_todos_power.csv", parse_dates=["fecha"])
IND = ["NDVI", "GNDVI", "NDRE", "NDRE2", "CIre", "MTCI", "EVI", "OSAVI", "NDMI", "NBR", "PSRI", "NDWI"]; NOM = {"RSP": "RICE", "RNP": "RICE"}
COL = {"PPAC": "#2a78d6", "RICE": "#eb6834", "SEPAC": "#1baf7a", "SWPAC": "#eda100"}; MK = {2021: "o", 2022: "s", 2023: "^", 2024: "D"}
filas, feno = [], []
for (anio, cod), s in d.groupby(["Year", "Location"]):
    g = v3[(v3.anio == anio) & (v3.sitio == cod)].sort_values("fecha")
    if g.empty: continue
    siem = s.planting_date.min(); c = cl[(cl.anio == anio) & (cl.sitio == cod)].set_index("fecha").sort_index()
    c["gdd"] = ((c.T2M_MAX.clip(10, 30) + c.T2M_MIN.clip(10, 30))/2 - 10).clip(lower=0); gdd = c.loc[siem:].gdd.cumsum()
    est = s.groupby("Date").stage_pos.mean().dropna(); t = s[s.tar_valid & s.tar.notna()]; sev = t[t.leaf == "E2+3"].groupby("Date").tar.mean()
    tg = (g.fecha - siem).dt.days.values; grupo = f"{NOM.get(cod, cod)} {anio}"
    for f, e in est.items():
        dap = (f - siem).days; r = dict(grupo=grupo, sitio=NOM.get(cod, cod), anio=anio, fecha=f, dap=dap, etapa=e, gdd=gdd.get(f, np.nan), sev=sev.get(f, np.nan))
        for i in IND: r[i] = np.interp(dap, tg, g[f"{i}_med"].values)
        filas.append(r)
    # fenometria: NDVI diario interpolado + suavizado
    dd = np.arange(0, int(tg.max()) + 1); nd = np.interp(dd, tg, g.NDVI_med.values); nd = savgol_filter(nd, 21, 2)
    base, pico = np.percentile(nd[:30], 20), nd.max(); ip = int(np.argmax(nd)); umb = base + .5*(pico - base)
    sos = int(np.argmax(nd[:ip] >= umb)) if ip > 0 else np.nan; eos = ip + int(np.argmax(nd[ip:] <= umb)) if (nd[ip:] <= umb).any() else np.nan
    def dap_etapa(x):
        e2 = est[est >= x]; return (e2.index[0] - siem).days if len(e2) else np.nan
    feno.append(dict(grupo=grupo, sitio=NOM.get(cod, cod), anio=anio, SOS=sos, POS=ip, EOS=eos, NDVI_pico=round(pico, 2), VT_campo=dap_etapa(25), R2_campo=dap_etapa(27), R5_campo=dap_etapa(30),
                     etapa_inicio_enf=float(est.reindex(sev[sev > 0].index).dropna().iloc[0]) if (sev > 0).any() and len(est.reindex(sev[sev > 0].index).dropna()) else np.nan))
X = pd.DataFrame(filas); F = pd.DataFrame(feno); F.to_csv("resultados/tablas/T6_fenometria.csv", index=False)
# (1) correlaciones por fase
cor = []
for fase, m in [("vegetativa (< VT)", X.etapa < 25), ("reproductiva (≥ VT)", X.etapa >= 25), ("toda la temporada", X.etapa > 0)]:
    for i in IND: cor.append(dict(fase=fase, indice=i, rho=spearmanr(X.loc[m, i], X.loc[m, "etapa"])[0], n=int(m.sum())))
C = pd.DataFrame(cor); C.to_csv("resultados/tablas/T7_indices_vs_etapa.csv", index=False)
# (2) modelos LOSO
SETS = {"GDD": ["gdd"], "Sentinel-2": IND, "S2 + GDD": IND + ["gdd"]}
MODS = {"Ridge": make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13))), "Random Forest": RandomForestRegressor(500, min_samples_leaf=3, random_state=0, n_jobs=-1),
        "Gradient Boosting": GradientBoostingRegressor(n_estimators=300, max_depth=2, learning_rate=.05, subsample=.8, random_state=0)}
Xm = X.dropna(subset=["gdd"] + IND); res, pred = [], {}
for sn, cols in SETS.items():
    for mn, mod in MODS.items():
        p = cross_val_predict(mod, Xm[cols], Xm.etapa, cv=LeaveOneGroupOut(), groups=Xm.grupo)
        res.append(dict(predictores=sn, modelo=mn, n=len(Xm), R2=r2_score(Xm.etapa, p), RMSE_etapas=mean_squared_error(Xm.etapa, p)**.5)); pred[(sn, mn)] = p
R = pd.DataFrame(res).round(3); R.to_csv("resultados/tablas/T8_modelos_etapa_LOSO.csv", index=False)
print(R.pivot(index="predictores", columns="modelo", values="R2").round(2)); print(R.pivot(index="predictores", columns="modelo", values="RMSE_etapas").round(2))
print(F.to_string(index=False)); print(C.pivot(index="indice", columns="fase", values="rho").round(2).to_string())
# figura
fig = plt.figure(figsize=(ANCHO, ANCHO*.95)); gs = fig.add_gridspec(2, 3, left=.08, right=.985, top=.95, bottom=.12, wspace=.42, hspace=.42); ax = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(3)]
for gname, q in X.groupby("grupo"):
    s_, a_ = gname.split(); ax[0].plot(q.dap, q.etapa, marker=MK[int(a_)], ms=2.5, lw=.8, color=COL[s_], label=gname)
ax[0].set_yticks([5, 10, 15, 25, 26, 28, 30, 31]); ax[0].set_yticklabels(["V5", "V10", "V15", "VT", "R1", "R3", "R5", "R6"], fontsize=5.5); ax[0].set_xlabel("días después de siembra"); ax[0].set_title("etapa fenológica en campo", fontsize=7)
P = C.pivot(index="indice", columns="fase", values="rho").reindex(IND)[["vegetativa (< VT)", "reproductiva (≥ VT)", "toda la temporada"]]
im = ax[1].imshow(P.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto"); ax[1].set_yticks(range(len(IND))); ax[1].set_yticklabels(IND, fontsize=5.5); ax[1].set_xticks(range(3)); ax[1].set_xticklabels(["vegetativa", "reproductiva", "temporada"], fontsize=5.5, rotation=20)
for a_ in range(P.shape[0]):
    for b_ in range(P.shape[1]): ax[1].text(b_, a_, f"{P.values[a_, b_]:.2f}", ha="center", va="center", fontsize=4.8)
ax[1].set_title("Spearman índice S2 – etapa", fontsize=7); fig.colorbar(im, ax=ax[1], shrink=.8, pad=.03).ax.tick_params(labelsize=5)
mej = R.sort_values("R2").iloc[-1]; p = pred[(mej.predictores, mej.modelo)]
for gname in Xm.grupo.unique():
    m = (Xm.grupo == gname).values; s_, a_ = gname.split(); ax[2].scatter(Xm.etapa[m], p[m], s=8, color=COL[s_], marker=MK[int(a_)], alpha=.8)
ax[2].plot([3, 31], [3, 31], "k:", lw=.8); ax[2].set_xlabel("etapa observada"); ax[2].set_ylabel("etapa predicha (sitio-año fuera)"); ax[2].set_title(f"{mej.modelo}, {mej.predictores}\nR²={mej.R2:.2f}, RMSE={mej.RMSE_etapas:.1f} etapas", fontsize=6.5)
q = R.pivot(index="predictores", columns="modelo", values="R2").reindex(list(SETS)); q.plot.bar(ax=ax[3], rot=0, width=.8, color=["#eb6834", "#2a78d6", "#9e9e9e"]); ax[3].set_ylim(0, 1.18); ax[3].set_yticks([0, .2, .4, .6, .8, 1]); ax[3].set_ylabel("R² (sitio-año fuera)"); ax[3].set_xlabel(""); ax[3].set_title("modelos de etapa", fontsize=7); ax[3].legend(fontsize=5, loc="upper center", ncol=3, handlelength=1, columnspacing=.6)
for _, r in F.iterrows():
    ax[4].scatter(r.VT_campo, r.POS, color=COL[r.sitio], marker=MK[r.anio], s=14); ax[4].scatter(r.R5_campo, r.EOS, color=COL[r.sitio], marker=MK[r.anio], s=14, facecolors="none")
ax[4].plot([40, 130], [40, 130], "k:", lw=.8); ax[4].set_xlabel("DAP en campo (VT lleno; R5 vacío)"); ax[4].set_ylabel("DAP Sentinel-2 (pico; senescencia 50 %)"); ax[4].set_title("fenometría S2 vs campo", fontsize=7)
Xs = X.dropna(subset=["sev"])
for gname, q2 in Xs.groupby("grupo"):
    s_, a_ = gname.split(); ax[5].plot(q2.etapa, q2.sev.clip(lower=.01), marker=MK[int(a_)], ms=2.5, lw=.8, color=COL[s_])
ax[5].set_yscale("log"); ax[5].axvline(25, color="0.5", lw=.6, ls="--"); ax[5].set_xticks([10, 25, 28, 31]); ax[5].set_xticklabels(["V10", "VT", "R3", "R6"], fontsize=5.5); ax[5].set_ylabel("severidad % (log)"); ax[5].set_title("severidad según etapa", fontsize=7)
for a, l in zip(ax, "abcdef"): t = a.get_title(); a.set_title(""); a.set_title(f"$\\bf{{({l})}}$  {t}", loc="left", fontsize=7)
h, lab = ax[0].get_legend_handles_labels(); fig.legend(h, lab, loc="lower center", ncol=5, fontsize=5.5, frameon=False, bbox_to_anchor=(.5, .005))
fig.savefig("resultados/Fig07_fenologia.png", dpi=300); print("ok")
