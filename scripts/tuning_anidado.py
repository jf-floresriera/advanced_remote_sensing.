"""Ajuste de hiperparametros con validacion ANIDADA (externa: bloques espaciales / fecha fuera; interna: GroupKFold(3) dentro del entrenamiento).
Compara con los hiperparametros fijos. Importancia por permutacion calculada en los datos de PRUEBA de cada particion. PPAC 2021 y 2024 (Planet, por celda)."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import GroupKFold, GridSearchCV
from sklearn.metrics import r2_score
from sklearn.inspection import permutation_importance
IPL = ["NDVI", "NDRE", "CIre", "GNDVI", "PSRI", "MTCI_PS", "YI", "NGRDI", "REr"]; BAN = ["coastal", "blue", "green_i", "green", "yellow", "red", "rededge", "nir"]
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False); d["Date"] = pd.to_datetime(d.Date); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
MOD = {"Ridge": (make_pipeline(StandardScaler(), Ridge()), {"ridge__alpha": [0.01, 0.1, 1, 10, 100]}),
       "Random Forest": (RandomForestRegressor(300, random_state=0, n_jobs=-1), {"max_depth": [3, 6, None], "min_samples_leaf": [3, 10, 25], "max_features": [0.3, 0.6, 1.0]}),
       "Boosting (tipo XGBoost)": (HistGradientBoostingRegressor(random_state=0), {"max_depth": [2, 3, 5], "learning_rate": [0.03, 0.1], "max_iter": [100, 300], "l2_regularization": [0, 1.0]})}
FIJOS = {"Ridge": make_pipeline(StandardScaler(), Ridge(alpha=1)), "Random Forest": RandomForestRegressor(500, min_samples_leaf=5, random_state=0, n_jobs=-1),
         "Boosting (tipo XGBoost)": HistGradientBoostingRegressor(max_depth=3, learning_rate=.05, max_iter=300, l2_regularization=1.0, random_state=0)}
res, imps = [], []
for anio in [2021, 2024]:
    s = d[(d.Year == anio) & (d.Location == "PPAC") & d.tar_valid & d.tar.notna() & (d.leaf == "E2+3")]; F = pd.DatetimeIndex(sorted(s.Date.unique())); sev = s.groupby(["Date", "grid"]).tar.mean()
    P = pd.read_csv(f"tablas_privadas/planet_celdas_PPAC_{anio}.csv", parse_dates=["fecha_planet"]); P["fc"] = [F[np.argmin(abs(F - f))] for f in P.fecha_planet]
    P["y"] = np.log1p([sev.get((a, b), np.nan) for a, b in zip(P.fc, P.grid)]); P = P.dropna(subset=["y"]); P["y_rel"] = P.y - P.groupby("fecha_planet").y.transform("median")
    for c in IPL + BAN: P[c + "_an"] = P[c] - P.groupby("fecha_planet")[c].transform("median")
    X = P[[c + "_an" for c in IPL + BAN]].values; y = P.y_rel.values; cols = IPL + BAN
    P["bloque"] = ((P.grid.str[0].map(ord) - 65)//3).astype(str) + "_" + ((P.grid.str[1:].astype(int) - 1)//3).astype(str)
    for esq, g in [("bloques espaciales", P.bloque.values), ("fila fuera", P.grid.str[0].values)]:
        for mn, (base, grid) in MOD.items():
            pred_t, pred_f, mejores = np.zeros(len(y)), np.zeros(len(y)), []
            for tr, te in GroupKFold(n_splits=5).split(X, y, g):
                gs = GridSearchCV(base, grid, cv=GroupKFold(3), scoring="r2", n_jobs=-1).fit(X[tr], y[tr], groups=g[tr])
                pred_t[te] = gs.predict(X[te]); mejores.append(str(gs.best_params_))
                f = FIJOS[mn].fit(X[tr], y[tr]); pred_f[te] = f.predict(X[te])
                if mn == "Random Forest" and esq == "bloques espaciales":
                    pi = permutation_importance(gs.best_estimator_, X[te], y[te], n_repeats=10, random_state=0, scoring="r2"); imps.append(pd.Series(pi.importances_mean, index=cols).rename(anio))
            res.append(dict(anio=anio, validacion=esq, modelo=mn, R2_fijos=r2_score(y, pred_f), rho_fijos=spearmanr(y, pred_f)[0], R2_ajustados=r2_score(y, pred_t), rho_ajustados=spearmanr(y, pred_t)[0], hiperparametros_mas_elegidos=pd.Series(mejores).mode().iat[0]))
            print(anio, esq, mn, round(res[-1]["R2_fijos"], 3), "->", round(res[-1]["R2_ajustados"], 3), flush=True)
R = pd.DataFrame(res).round(3); R.to_csv("resultados/tablas/T16_tuning_anidado.csv", index=False)
I = pd.concat(imps, axis=1).T.groupby(level=0).mean().T.round(4); I.to_csv("resultados/tablas/T17_importancia_prueba.csv")
print(R.drop(columns="hiperparametros_mas_elegidos").to_string(index=False)); print(I.sort_values(2021, ascending=False).head(8).to_string())
