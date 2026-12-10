"""Mejoras del analisis Planet por celda: (1) heterogeneidad intra-celda (sd de pixeles 3 m), (2) deteccion temprana: predecir la severidad final
con imagenes anteriores, (3) efecto de fila/columna del ensayo (cuanto explica el diseno sin imagenes). Salida: Fig10 y T11."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import r2_score
sys.path.insert(0, "scripts"); from estilo_mdpi import ANCHO
ANIO = int(os.environ.get("ANIO", "2021")); SUF = "" if ANIO == 2021 else f"_{ANIO}"
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
s = d[(d.Year == ANIO) & (d.Location == "PPAC") & d.tar_valid & d.tar.notna() & (d.leaf == "E2+3")]
sev = s.groupby(["Date", "grid"]).tar.mean().unstack(0); fechas = sev.columns; final = fechas.max(); y_fin = np.log1p(sev[final])
P = pd.read_csv(f"tablas_privadas/planet_celdas_PPAC_{ANIO}.csv", parse_dates=["fecha_planet"]); P["fila"] = P.grid.str[0]; P["col"] = P.grid.str[1:].astype(int)
IND = ["NDVI", "NDRE", "CIre", "GNDVI", "PSRI", "MTCI_PS", "YI", "NGRDI", "REr"]; HET = [c for c in P.columns if c.endswith("_sd")]
for c in IND + HET: P[c] = P[c] - P.groupby("fecha_planet")[c].transform("median")
cel = pd.DataFrame({"grid": sev.index}).set_index("grid"); cel["fila"] = cel.index.str[0]; cel["col"] = cel.index.str[1:].astype(int); cel["bloque"] = ((cel.fila.map(ord) - 65)//3).astype(str) + "_" + ((cel.col - 1)//3).astype(str)
res = []
# (3) diseno: fila y columna sin imagenes
for f in fechas:
    yy = np.log1p(sev[f]); 
    if yy.std() == 0: continue
    for fac in ["fila", "col"]:
        m = yy.groupby(cel[fac]).transform("mean"); res.append(dict(analisis="diseño (sin imágenes)", fecha=f.date(), detalle=f"varianza explicada por {fac}", valor=1 - ((yy - m)**2).sum()/((yy - yy.mean())**2).sum()))
# (1) heterogeneidad: Spearman de sd intra-celda con la severidad de cada fecha (fecha de campo mas cercana)
for fp, q in P.groupby("fecha_planet"):
    fc = fechas[np.argmin(abs(fechas - fp))]; q = q.set_index("grid").join(np.log1p(sev[fc]).rename("y"))
    for c in HET + ["REr", "MTCI_PS"]: res.append(dict(analisis="señal por variable", fecha=fp.date(), detalle=c, valor=spearmanr(q[c], q.y, nan_policy="omit")[0]))
# (2) deteccion temprana: severidad final ~ imagen de cada fecha (RF, bloques espaciales); y con fila como control
temp = []
for fp, q in P.groupby("fecha_planet"):
    X = q.set_index("grid").reindex(cel.index)[IND + HET]; ok = X.notna().all(axis=1)
    for nombre, cols in [("índices", IND), ("índices + heterogeneidad", IND + HET)]:
        rf = RandomForestRegressor(500, min_samples_leaf=5, random_state=0, n_jobs=-1)
        p = cross_val_predict(rf, X.loc[ok, cols], y_fin[ok], cv=GroupKFold(5), groups=cel.bloque[ok])
        temp.append(dict(fecha_imagen=fp.date(), dias_antes=(final - fp).days, predictores=nombre, R2=r2_score(y_fin[ok], p), rho=spearmanr(y_fin[ok], p)[0]))
T = pd.DataFrame(temp).round(3); R = pd.DataFrame(res).round(3)
R.to_csv(f"resultados/tablas/T11_mejoras_planet{SUF}.csv", index=False); T.to_csv(f"resultados/tablas/T12_deteccion_temprana{SUF}.csv", index=False)
print(T.to_string(index=False)); print(R[R.analisis.str.startswith("diseño")].pivot(index="fecha", columns="detalle", values="valor").round(2).to_string())
print(R[R.analisis == "señal por variable"].pivot(index="detalle", columns="fecha", values="valor").round(2).to_string())
fig, ax = plt.subplots(1, 3, figsize=(ANCHO, ANCHO*.38), constrained_layout=True)
for nombre, mk in [("índices", "o-"), ("índices + heterogeneidad", "s--")]:
    q = T[T.predictores == nombre]; ax[0].plot(q.dias_antes, q.rho, mk, label=nombre)
ax[0].invert_xaxis(); ax[0].axhline(0, color="k", lw=.5); ax[0].set_xlabel(f"días antes de la evaluación final ({final:%d-%b})"); ax[0].set_ylabel("ρ observado–predicho"); ax[0].legend(fontsize=5.5, loc="lower right")
ax[0].set_title("$\\bf{(a)}$  detección temprana (RF, bloques)", loc="left", fontsize=6.5)
H = R[R.analisis == "señal por variable"].pivot(index="detalle", columns="fecha", values="valor"); im = ax[1].imshow(H.values, cmap="RdBu_r", vmin=-.6, vmax=.6, aspect="auto")
ax[1].set_yticks(range(len(H))); ax[1].set_yticklabels([i.replace("_PS", "").replace("_sd", " (sd)") for i in H.index], fontsize=5.5); ax[1].set_xticks(range(H.shape[1])); ax[1].set_xticklabels([pd.Timestamp(c).strftime("%d-%b") for c in H.columns], fontsize=5, rotation=45)
for i in range(H.shape[0]):
    for j in range(H.shape[1]): ax[1].text(j, i, f"{H.values[i, j]:.2f}", ha="center", va="center", fontsize=4.5)
ax[1].set_title("$\\bf{(b)}$  heterogeneidad intra-celda vs severidad", loc="left", fontsize=6.5); fig.colorbar(im, ax=ax[1], shrink=.8).ax.tick_params(labelsize=5)
D = R[R.analisis.str.startswith("diseño")].pivot(index="fecha", columns="detalle", values="valor"); D.plot(ax=ax[2], marker="o", ms=3); ax[2].set_ylim(0, 1); ax[2].set_ylabel("fracción de varianza"); ax[2].set_xlabel("")
ax[2].legend(["fila (A–I)", "columna (1–15)"], fontsize=5.5); ax[2].tick_params(axis="x", labelsize=5, rotation=45); ax[2].set_title("$\\bf{(c)}$  efecto del diseño del ensayo", loc="left", fontsize=6.5)
fig.savefig(f"resultados/Fig10_mejoras_planet{SUF}.png", dpi=300); print("ok")
