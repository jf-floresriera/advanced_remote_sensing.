"""PPAC 2024: distribucion espacial y evolucion temporal de la severidad (dosel superior E2+3 y hoja de mazorca E2)."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
d = pd.read_csv("DF_FIELD_final.csv", low_memory=False)
d = d[(d.Year == 2024) & (d.Location == "PPAC") & d.tar_valid].copy(); d["tar"] = pd.to_numeric(d.tar, errors="coerce")
d["Date"] = pd.to_datetime(d.Date)
clima = pd.read_csv("resultados/clima_PPAC_2024_power.csv", parse_dates=["fecha"]).set_index("fecha")
etapa = d.groupby("Timepoint").agg(fecha=("Date", "first"), dap=("DAP_from_planting", "first"), etapa=("stage_grid", lambda v: v.mode().iat[0]))
LAB = {"E2+3": "dosel superior (E2+3)", "E2": "hoja de la mazorca (E2)"}
for hoja in ["E2+3", "E2"]:
    h = d[(d.leaf == hoja) & d.tar.notna()]
    celda = h.groupby(["Timepoint", "grid"]).tar.mean().reset_index()
    # --- Figura 1: mapas espaciales (A norte -> I sur ; 1 oeste -> 15 este)
    tps = [t for t in range(7, 14)]
    fig, axs = plt.subplots(2, 4, figsize=(15, 6.5)); axs = axs.ravel()
    vmax = max(celda.tar.max(), 1)
    for a, t in zip(axs, tps):
        m = celda[celda.Timepoint == t].set_index("grid").tar
        mat = np.full((9, 15), np.nan)
        for g, v in m.items(): mat[ord(g[0]) - 65, int(g[1:]) - 1] = v
        im = a.imshow(np.where(mat > 0, mat, np.nan), cmap="YlOrRd", norm=LogNorm(0.01, vmax), aspect=11.8 / 9.1)
        a.imshow(np.where(mat == 0, 1, np.nan), cmap="Greys", vmin=0, vmax=3, aspect=11.8 / 9.1)  # gris = 0 %
        e = etapa.loc[t]; a.set_title(f"{e.fecha:%d-%b} · {e.etapa} · media {np.nanmean(mat):.2f} %", fontsize=9)
        a.set_xticks([0, 7, 14]); a.set_xticklabels(["1 (O)", "8", "15 (E)"], fontsize=7); a.set_yticks([0, 8]); a.set_yticklabels(["A (N)", "I (S)"], fontsize=7)
    axs[-1].axis("off"); fig.colorbar(im, ax=axs[-1], shrink=.8, label="severidad % (escala log; gris = 0)")
    fig.suptitle(f"PPAC 2024 · distribución espacial de la severidad · {LAB[hoja]}"); fig.tight_layout()
    fig.savefig(f"resultados/ppac2024_mapas_severidad_{hoja.replace('+','mas')}.png", dpi=120); plt.close(fig)
    # --- Figura 2: evolucion temporal
    q = celda.groupby("Timepoint").tar.describe(percentiles=[.1, .5, .9])[["mean", "10%", "50%", "90%", "max"]]
    inc = h.assign(p=h.tar > 0).groupby("Timepoint").p.mean() * 100
    fig, ax = plt.subplots(3, 1, figsize=(10, 10), sharex=True, gridspec_kw={"height_ratios": [2.2, 1, 1.4]})
    x = etapa.fecha.loc[q.index]; xi_inc = etapa.fecha.loc[inc.index]
    ax[0].fill_between(x, q["10%"].clip(lower=1e-3), q["90%"].clip(lower=1e-3), alpha=.25, color="tab:red", label="percentil 10–90 entre celdas")
    ax[0].plot(x, q["mean"].clip(lower=1e-3), "o-", color="tab:red", label="media"); ax[0].plot(x, q["max"].clip(lower=1e-3), "k:", label="máximo")
    ax[0].set_yscale("log"); ax[0].set_ylabel("severidad % (log)"); ax[0].legend(); ax[0].set_title(f"PPAC 2024 · evolución de la severidad · {LAB[hoja]}")
    for xi, e in zip(x, etapa.etapa.loc[q.index]): ax[0].annotate(e, (xi, 1.02), xycoords=("data", "axes fraction"), ha="center", fontsize=7, color="gray")
    ax[1].bar(xi_inc, inc.values, width=3, color="tab:blue"); ax[1].set_ylabel("incidencia %\n(plantas con >0)")
    c = clima.loc["2024-06-10":"2024-09-15"]
    ax[2].plot(c.index, c.T2M, color="tab:orange", label="T media °C"); ax[2].set_ylabel("°C"); a2 = ax[2].twinx()
    a2.plot(c.index, c.RH2M, color="tab:cyan", lw=.8, label="HR %"); a2.bar(c.index, c.PRECTOTCORR, color="tab:blue", alpha=.4, width=1); a2.set_ylabel("HR % / lluvia mm")
    ax[2].set_title("Clima NASA POWER (celda ~50 km; precipitación poco confiable a escala de lote)", fontsize=9); fig.tight_layout()
    fig.savefig(f"resultados/ppac2024_evolucion_severidad_{hoja.replace('+','mas')}.png", dpi=120); plt.close(fig)
    q.assign(incidencia=inc).round(3).to_csv(f"resultados/ppac2024_resumen_temporal_{hoja.replace('+','mas')}.csv")
    print(hoja, "ok")
