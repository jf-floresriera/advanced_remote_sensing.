"""Sentinel-2 por celda vs campo: correlacion por fecha (entre celdas), y modelos (Ridge, Random Forest, Gradient Boosting) con validacion espacial y por fecha."""
import warnings; warnings.filterwarnings("ignore")
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
IND = ["NDVI", "GNDVI", "NDRE", "NDRE2", "CIre", "PSRI", "NDMI", "EVI"]
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
import sys as _s; _s.path.insert(0, "scripts"); from lotes import filtrar_campo as _fc; d = _fc(d)  # sin celdas de la zona excluida de RICE
def campo(anio, cod):
    s = d[(d.Year == anio) & (d.Location == cod) & d.tar_valid & d.tar.notna()]
    w = s.pivot_table(index=["Date", "grid"], columns="leaf", values="tar", aggfunc="mean")
    out = pd.DataFrame({"sev_sup": w["E2+3"], "sev_mazorca": w["E2"], "sev_max3": w.max(axis=1)})
    out["incid"] = s.assign(p=s.tar > 0).groupby(["Date", "plant_id"]).p.max().groupby(["Date", s.groupby(["Date", "plant_id"]).grid.first()]).mean().reindex(out.index) * 100 if False else s.assign(p=s.tar > 0).groupby(["Date", "grid"]).p.mean() * 100
    out["siembra"] = pd.to_datetime(s.planting_date.iloc[0]); return out.reset_index()
res = []; fig, axs = plt.subplots(2, 2, figsize=(ANCHO, ANCHO*.8), constrained_layout=True); axs = axs.ravel(); preds = {}
for k, (anio, cod) in enumerate([(2024, "PPAC"), (2021, "RSP")]):
    S = pd.read_csv(f"tablas_privadas/s2_celdas_{cod}_{anio}.csv", parse_dates=["fecha_campo", "fecha_s2"]); C = campo(anio, cod)
    m = S.merge(C, left_on=["fecha_campo", "grid"], right_on=["Date", "grid"]); m["dap"] = (m.fecha_campo - m.siembra).dt.days
    m["fila"] = m.grid.str[0].map(ord) - 65; m["col"] = m.grid.str[1:].astype(int) - 1; m["bloque"] = (m.fila // 3).astype(str) + "_" + (m.col // 3).astype(str)
    for i in IND: m[i + "_anom"] = m[i] - m.groupby("fecha_campo")[i].transform("median")
    # (a,b) correlacion entre celdas, por fecha
    fechas = sorted(m.fecha_campo.unique()); H = np.full((len(IND), len(fechas)), np.nan)
    for j, f in enumerate(fechas):
        x = m[m.fecha_campo == f]
        if x.sev_sup.nunique() > 3:
            for i, ind in enumerate(IND): H[i, j] = spearmanr(x[ind], x.sev_sup)[0]
    a = axs[k]; im = a.imshow(H, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto"); a.set_yticks(range(len(IND))); a.set_yticklabels(IND)
    a.set_xticks(range(len(fechas))); a.set_xticklabels([f"{pd.Timestamp(f):%d-%b}" for f in fechas], rotation=60, fontsize=6); a.set_title(f"{'RICE' if cod == 'RSP' else cod} {anio}: Spearman entre celdas (n≈{int(m.groupby('fecha_campo').size().median())}/fecha)", fontsize=7)
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            if np.isfinite(H[i, j]): a.text(j, i, f"{H[i,j]:.1f}", ha="center", va="center", fontsize=5)
    # modelos sobre fechas con enfermedad detectable
    t = m[m.groupby("fecha_campo").sev_sup.transform("mean") > .03].dropna(subset=[i + "_anom" for i in IND] + ["sev_sup"]).copy(); y = np.log1p(t.sev_sup)
    X = {"solo DAP": ["dap"], "índices (anomalía)": [i + "_anom" for i in IND], "índices + DAP": [i + "_anom" for i in IND] + ["dap"]}
    mods = {"Ridge": make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 13))), "Random Forest": RandomForestRegressor(300, min_samples_leaf=5, n_jobs=-1, random_state=0),
            "Gradient Boosting": HistGradientBoostingRegressor(max_depth=3, learning_rate=.05, max_iter=200, random_state=0)}
    for esq, g in [("bloques espaciales", t.bloque), ("fecha fuera", t.fecha_campo.astype(str))]:
        for xn, cols in X.items():
            for mn, mod in mods.items():
                p = cross_val_predict(mod, t[cols], y, cv=GroupKFold(n_splits=min(5, g.nunique())), groups=g)
                res.append(dict(sitio=cod, anio=anio, validacion=esq, predictores=xn, modelo=mn, n=len(t), R2=r2_score(y, p), RMSE=mean_squared_error(y, p)**.5, MAE=mean_absolute_error(y, p)))
                if esq == "bloques espaciales" and xn == "índices + DAP" and mn == "Random Forest": preds[cod] = (y.values, p)
R = pd.DataFrame(res).round(3); R.to_csv("resultados/s2_celdas_modelos.csv", index=False)
fig.colorbar(im, ax=axs[:2], shrink=.8, label="Spearman con severidad (dosel superior)")
ob = R[(R.validacion == "bloques espaciales") & (R.modelo == "Random Forest")]
for cod, a in [("PPAC", axs[2]), ("RSP", axs[3])]:
    q = R[(R.sitio == cod) & (R.modelo == "Random Forest")].pivot(index="predictores", columns="validacion", values="R2").reindex(["solo DAP", "índices (anomalía)", "índices + DAP"])
    q.plot.bar(ax=a, width=.75, rot=15); a.axhline(0, color="k", lw=.6); a.set_ylabel("R² (Random Forest)"); a.set_xlabel(""); a.set_ylim(-2.1, 1); a.set_title(f"{'RICE' if cod == 'RSP' else cod}: R² según predictores", fontsize=7); a.legend(fontsize=6)
for a, l in zip(axs, "abcd"): t = a.get_title(); a.set_title(""); a.set_title(f"$\\bf{{({l})}}$  {t}", loc="left", fontsize=7.5)
fig.savefig("resultados/FigD_s2_celdas.png", dpi=300)
print(R[R.validacion == "bloques espaciales"].pivot_table(index=["sitio", "predictores"], columns="modelo", values="R2").round(2)); print(R[R.validacion == "fecha fuera"].pivot_table(index=["sitio", "predictores"], columns="modelo", values="R2").round(2))
# ---- prueba clave: señal ESPACIAL dentro de cada fecha (quita el efecto del tiempo en objetivo y predictores) ----
fil = []
for anio, cod in [(2024, "PPAC"), (2021, "RSP")]:
    S = pd.read_csv(f"tablas_privadas/s2_celdas_{cod}_{anio}.csv", parse_dates=["fecha_campo", "fecha_s2"]); C = campo(anio, cod); m = S.merge(C, left_on=["fecha_campo", "grid"], right_on=["Date", "grid"])
    m["fila"] = m.grid.str[0].map(ord) - 65; m["col"] = m.grid.str[1:].astype(int) - 1; m["bloque"] = (m.fila // 3).astype(str) + "_" + (m.col // 3).astype(str)
    for i in IND: m[i + "_anom"] = m[i] - m.groupby("fecha_campo")[i].transform("median")
    m = m[m.groupby("fecha_campo").sev_sup.transform("mean") > .03].copy(); m["ls"] = np.log1p(m.sev_sup); m["y"] = m.ls - m.groupby("fecha_campo").ls.transform("median"); cols = [i + "_anom" for i in IND]
    for mn, mod in mods.items():
        p = cross_val_predict(mod, m[cols], m.y, cv=GroupKFold(n_splits=5), groups=m.bloque)
        fil.append(dict(sitio=cod, modelo=mn, n=len(m), R2_intra_fecha=r2_score(m.y, p), r_Spearman=spearmanr(m.y, p)[0]))
F = pd.DataFrame(fil).round(3); F.to_csv("resultados/s2_celdas_intra_fecha.csv", index=False); print("\nSEÑAL ESPACIAL DENTRO DE LA FECHA (validación por bloques):"); print(F)
