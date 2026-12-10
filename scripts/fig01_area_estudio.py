"""Figura 1 (estilo del script del usuario): (a) EE.UU. Albers, (b) Indiana con los 4 sitios; luego UNA COLUMNA POR LOCALIDAD:
fila 1 = lote sobre mapa base Planet (temporada), fila 2 = NDVI Sentinel-2 vegetativo, fila 3 = NDVI Sentinel-2 reproductivo (mediana de fechas claras, SCL).
Reflectancia S2 con desplazamiento -0.1 corregido para baseline >= 04.00."""
import warnings; warnings.filterwarnings("ignore")
import os, sys, glob, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif", GDAL_HTTP_TIMEOUT="30", VSI_CACHE="TRUE")
import matplotlib as mpl, matplotlib.pyplot as plt, matplotlib.patheffects as pe, geopandas as gpd, rasterio
from matplotlib.patches import Rectangle, ConnectionPatch, Polygon as MP
from matplotlib.lines import Line2D
from pyproj import Transformer
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
from rasterio.windows import from_bounds
from rasterio.enums import Resampling
from scipy.ndimage import binary_dilation
from shapely.geometry import Point
from pystac_client import Client
import planetary_computer as pc
sys.path.insert(0, "scripts"); from lotes import LOTES
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 8.5, "axes.linewidth": .6, "axes.edgecolor": "#52514e"})
TINTA, TINTA2, TENUE, AGUA, TIERRA, VECINO = "#0b0b0b", "#52514e", "#898781", "#dbe7f1", "#fcfcfb", "#ecebe7"
HO, HC = [pe.withStroke(linewidth=1.8, foreground="black")], [pe.withStroke(linewidth=2.0, foreground="white")]
SIT = [("PPAC", "PPAC", 2024, "Pinney Purdue Agricultural Center", "Porter", 225, "global_monthly_2024_08_mosaic", "ago-2024"),
       ("RICE", "RSP", 2021, "Purdue Mary S. Rice Farm", "LaPorte", 204, "global_quarterly_2021q3_mosaic", "jul–sep 2021"),
       ("SWPAC", "SWPAC", 2021, "Southwest Purdue Agricultural Center", "Knox", 154, "global_quarterly_2021q3_mosaic", "jul–sep 2021"),
       ("SEPAC", "SEPAC", 2022, "Southeast Purdue Agricultural Center", "Jennings", 244, "global_quarterly_2022q3_mosaic", "jul–sep 2022")]
COLOR = {"PPAC": "#2a78d6", "RICE": "#eb6834", "SEPAC": "#1baf7a", "SWPAC": "#eda100"}; FORMA = {"PPAC": "o", "RICE": "s", "SEPAC": "^", "SWPAC": "D"}
CRS_USA, CRS_IN, UTM = "EPSG:5070", "EPSG:26916", "EPSG:32616"
estados = gpd.read_file("datos_base/cb_2022_us_state_5m.zip"); estados = estados[~estados.STUSPS.isin(["AK", "HI", "PR", "VI", "GU", "MP", "AS"])]
condados = gpd.read_file("datos_base/cb_2022_us_county_5m.zip"); condados = condados[condados.STATEFP == "18"]
paises = gpd.read_file("datos_base/ne_50m_admin_0_countries_lakes.zip"); ca3 = "ADM0_A3" if "ADM0_A3" in paises.columns else "adm0_a3"; paises = paises[paises[ca3].isin(["CAN", "MEX"])]
cen = {s[0]: tuple(np.mean(np.array(LOTES[(s[2], s[1])][0]), axis=0)) for s in SIT}
pts = gpd.GeoDataFrame({"codigo": [s[0] for s in SIT]}, geometry=[Point(*cen[s[0]]) for s in SIT], crs=4326)
cond_sitio = gpd.sjoin(condados.to_crs(4326), pts, predicate="contains")
a_utm = Transformer.from_crs(4326, UTM, always_xy=True); a_ll = Transformer.from_crs(UTM, 4326, always_xy=True)
SEMI = {}
for _s in SIT:
    _xy = np.array([a_utm.transform(*q) for q in LOTES[(_s[2], _s[1])][0]]); SEMI[_s[0]] = int(max(np.ptp(_xy[:, 0]), np.ptp(_xy[:, 1]))/2*1.45 + 40)
print("medio lado de ventana (m):", SEMI)
def marco(ax):
    ax.set_xticks([]); ax.set_yticks([]); [s.set_linewidth(.6) for s in ax.spines.values()]
def titulo(ax, l, t, sub=None):
    ax.set_title(rf"$\bf{{({l})}}$  {t}", loc="left", pad=3 if sub is None else 11, color=TINTA, fontsize=8.5)
    if sub: ax.text(0, 1.012, sub, transform=ax.transAxes, fontsize=6.5, color=TINTA2, va="bottom")
def escala(ax, largo, txt, claro=True, pos=(.06, .07)):
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); bx, by = x0 + pos[0]*(x1-x0), y0 + pos[1]*(y1-y0); h = .02*(y1-y0); c = "white" if claro else TINTA
    for i in range(2): ax.add_patch(Rectangle((bx + i*largo/2, by), largo/2, h, fc=(["white", "black"] if claro else [TINTA, "white"])[i], ec="black" if claro else TINTA, lw=.5, zorder=30))
    ax.text(bx + largo, by + 2.2*h, txt, ha="right", va="bottom", fontsize=7, color=c, path_effects=HO if claro else HC, zorder=31)
def norte(ax, pos=(.9, .78), claro=True):
    c = "white" if claro else TINTA; h = HO if claro else HC
    ax.annotate("", xy=(pos[0], pos[1]+.12), xytext=(pos[0], pos[1]), xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>,head_width=.25,head_length=.5", lw=1.1, color=c), zorder=31)
    ax.text(pos[0], pos[1]-.01, "N", transform=ax.transAxes, ha="center", va="top", fontsize=6.5, fontweight="bold", color=c, path_effects=h, zorder=31)
# --- imagenes por sitio ---
cat = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
def ventana(cod):
    x, y = a_utm.transform(*cen[cod]); h = SEMI[cod]; return (x-h, y-h, x+h, y+h)
def ndvi_escena(it, b, intentos=3):
    import time
    for k_ in range(intentos):
        v = _ndvi_escena(it, b)
        if v is not False: return v
        time.sleep(2)
    return None
def _ndvi_escena(it, b):
    try:
        sh = (int(round((b[3]-b[1])/10)), int(round((b[2]-b[0])/10))); bd = {}
        for k in ["B04", "B08", "SCL"]:
            with rasterio.open(it.assets[k].href) as r:
                if str(r.crs) != UTM: return None
                bd[k] = r.read(1, window=from_bounds(*b, r.transform), out_shape=sh, resampling=Resampling.nearest).astype(float)
        off = -0.1 if float(it.properties.get("s2:processing_baseline", "0")) >= 4 else 0.0
        red, nir = bd["B04"]*1e-4 + off, bd["B08"]*1e-4 + off; scl = bd["SCL"]
        ok = np.isin(scl, [4, 5]) & ~binary_dilation(np.isin(scl, [1, 3, 8, 9, 10]), iterations=1) & (bd["B08"] > 0)
        if ok.mean() < .85: return None
        v = (nir-red)/(nir+red+1e-9); v[~ok] = np.nan; return v
    except Exception: return False
def compuesto(cod, anio, ini, fin):
    b = ventana(cod); lo, la = a_ll.transform([b[0], b[2]], [b[1], b[3]])
    import time
    for _k in range(5):
        try: its = list(cat.search(collections=["sentinel-2-l2a"], bbox=[lo[0], la[0], lo[1], la[1]], datetime=f"{anio}-{ini}/{anio}-{fin}", query={"eo:cloud_cover": {"lt": 80}}).items()); break
        except Exception: time.sleep(5)
    else: its = []
    with ThreadPoolExecutor(4) as ex: arr = [a for a in ex.map(lambda it: ndvi_escena(it, b), its) if a is not None]
    if not arr and ini != "06-01":
        return compuesto(cod, anio, "06-01" if ini < "07-01" else ini, fin)
    return (np.nanmedian(np.stack(arr), axis=0) if arr else None), len(arr)
VEG, MED, REP = ("06-15", "07-15"), ("07-16", "08-08"), ("08-09", "09-08")
datos = {}
for cod, c2, anio, *_ in SIT:
    datos[cod] = {k: compuesto(cod, anio, *w) for k, w in [("veg", VEG), ("med", MED), ("rep", REP)]}; print(cod, anio, {k: v[1] for k, v in datos[cod].items()}, flush=True)
# --- figura ---
fig = plt.figure(figsize=(7.2, 10.9)); gs = fig.add_gridspec(6, 1, height_ratios=[1.05, 1, 1, 1, 1, .62], left=.035, right=.985, top=.965, bottom=.005, hspace=.3)
f1 = gs[0].subgridspec(1, 2, width_ratios=[1.75, 1], wspace=.08); ax_a, ax_b = fig.add_subplot(f1[0]), fig.add_subplot(f1[1])
# (a)
ax_a.set_facecolor(AGUA); paises.to_crs(CRS_USA).plot(ax=ax_a, fc=VECINO, ec="#c9c8c3", lw=.3); eu = estados.to_crs(CRS_USA); eu.plot(ax=ax_a, fc=TIERRA, ec="#a9a8a3", lw=.3)
inu = eu[eu.STUSPS == "IN"]; inu.plot(ax=ax_a, fc="#cfb991", ec=TINTA, lw=.6); ax_a.set_xlim(-2.4e6, 2.3e6); ax_a.set_ylim(.26e6, 3.2e6); ax_a.set_aspect("equal")
bx0, by0, bx1, by1 = inu.total_bounds; m = 6e4; ax_a.add_patch(Rectangle((bx0-m, by0-m), bx1-bx0+2*m, by1-by0+2*m, fc="none", ec=TINTA, lw=.7, zorder=10))
ax_a.text((bx0+bx1)/2, by1+1.2e5, "Indiana", ha="center", fontsize=6.5, fontweight="bold", path_effects=HC); ax_a.text(.02, .03, "Albers equal-area (EPSG:5070)", transform=ax_a.transAxes, fontsize=5, color=TINTA2)
marco(ax_a); titulo(ax_a, "a", "Ubicación en Estados Unidos")
# (b)
ax_b.set_facecolor(AGUA); ei = estados.to_crs(CRS_IN); ei.plot(ax=ax_b, fc=VECINO, ec="#c9c8c3", lw=.4); condados.to_crs(CRS_IN).plot(ax=ax_b, fc=TIERRA, ec="#cfcec9", lw=.25)
for _, r in cond_sitio.to_crs(CRS_IN).iterrows(): gpd.GeoSeries([r.geometry], crs=CRS_IN).plot(ax=ax_b, fc=COLOR[r.codigo], alpha=.25, ec="none")
ei[ei.STUSPS == "IN"].plot(ax=ax_b, fc="none", ec=TINTA, lw=.7); ix0, iy0, ix1, iy1 = ei[ei.STUSPS == "IN"].total_bounds; p = 1.5e4; ax_b.set_xlim(ix0-p, ix1+p); ax_b.set_ylim(iy0-p, iy1+p); ax_b.set_aspect("equal")
for n, (xx, yy, va) in {"IL": (.05, .5, "center")}.items(): ax_b.text(xx, yy, n, transform=ax_b.transAxes, ha="center", va=va, fontsize=5, color=TENUE, style="italic")
ETQ = {"PPAC": ((-6, 3), "right"), "RICE": ((6, -5), "left"), "SEPAC": ((6, 0), "left"), "SWPAC": ((7, 3), "left")}; cond = {s[0]: s[4] for s in SIT}
for _, r in pts.to_crs(CRS_IN).iterrows():
    ax_b.scatter(r.geometry.x, r.geometry.y, s=24, marker=FORMA[r.codigo], c=COLOR[r.codigo], ec="white", lw=.7, zorder=20); (dx, dy), ha = ETQ[r.codigo]
    ax_b.annotate(f"{r.codigo}", (r.geometry.x, r.geometry.y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="bottom", fontsize=7.5, fontweight="bold", path_effects=HC, zorder=21)
    ax_b.annotate(f"{cond[r.codigo]}", (r.geometry.x, r.geometry.y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="top", fontsize=6.5, color=TINTA2, path_effects=HC, zorder=21)
escala(ax_b, 100000, "100 km", claro=False, pos=(.52, .05)); norte(ax_b, (.9, .76), claro=False); marco(ax_b); titulo(ax_b, "b", "Sitios de estudio en Indiana")
for ya, yb in [(by1+m, 1), (by0-m, 0)]: fig.add_artist(ConnectionPatch((bx1+m, ya), (0, yb), ax_a.transData, ax_b.transAxes, color=TINTA2, lw=.45))
# filas por localidad
LET = {(i, j): "cdefghijklmnopqr"[i*4+j] for i in range(4) for j in range(4)}; ims = None
for j, (cod, c2, anio, nombre, cn, alt, mos, per) in enumerate(SIT):
    b = ventana(cod); ext = [b[0], b[2], b[1], b[3]]; poly = np.array([a_utm.transform(*q) for q in LOTES[(anio, c2)][0]])
    fp = glob.glob(f"imagenes_planet/basemap/{c2}_{anio}_{mos}_z17.png")[0]; mt = json.load(open(fp.replace(".png", ".json"))); img = np.asarray(Image.open(fp))
    # reproyectar el mosaico Planet (lon/lat) a UTM con muestreo
    xs = np.linspace(b[0], b[2], 520); ys = np.linspace(b[3], b[1], 520); X, Y = np.meshgrid(xs, ys); LO, LA = a_ll.transform(X, Y)
    import math
    def merc(lat): return math.log(math.tan(math.pi/4 + math.radians(lat)/2))
    yN, yS = merc(mt["norte"]), merc(mt["sur"]); col = ((LO - mt["oeste"])/(mt["este"]-mt["oeste"])*img.shape[1]).astype(int).clip(0, img.shape[1]-1)
    fil = ((yN - np.log(np.tan(np.pi/4 + np.radians(LA)/2)))/(yN - yS)*img.shape[0]).astype(int).clip(0, img.shape[0]-1); rgb = img[fil, col]
    for i, (arr, tit, sub) in enumerate([(rgb, "Planet", f"{per} · lote {anio}"), (datos[cod]["veg"][0], "NDVI vegetativo", f"15 jun–15 jul {anio} · {datos[cod]['veg'][1]} fechas"),
                                          (datos[cod]["med"][0], "NDVI reproductivo medio", f"16 jul–8 ago {anio} · {datos[cod]['med'][1]} fechas"), (datos[cod]["rep"][0], "NDVI reproductivo tardío", f"9 ago–8 sep {anio} · {datos[cod]['rep'][1]} fechas")]):
        ax = fig.add_subplot(gs[1+i].subgridspec(1, 4, wspace=.06)[j])
        if arr is None: ax.text(.5, .5, "sin fechas claras", ha="center", transform=ax.transAxes)
        elif arr.ndim == 3: ax.imshow(arr, extent=ext, interpolation="lanczos")
        else: ims = ax.imshow(np.ma.masked_invalid(arr), extent=ext, cmap="YlGn", vmin=0, vmax=.9, interpolation="nearest")
        ax.add_patch(MP(poly, closed=True, fc="none", ec="#e0201b" if i else "#FFEB3B", lw=1.2, zorder=15)); ax.set_xlim(b[0], b[2]); ax.set_ylim(b[1], b[3]); ax.set_aspect("equal"); marco(ax)
        titulo(ax, LET[(i, j)], f"{cod} · {tit}" if i == 0 else tit, sub)
        if i == 0:
            L_ = 200 if SEMI[cod] > 300 else 100; escala(ax, L_, f"{L_} m")
            if j == 0: norte(ax)
        if j == 0: ax.set_ylabel(["mapa base", "Sentinel-2", "Sentinel-2", "Sentinel-2"][i], fontsize=8, color=TINTA2)
leg = fig.add_subplot(gs[5]); leg.axis("off")
cax = leg.inset_axes([.6, .72, .38, .11]); cb = fig.colorbar(ims, cax=cax, orientation="horizontal"); cb.ax.tick_params(labelsize=7, length=2); cb.set_label("NDVI (B8 − B4)/(B8 + B4)", fontsize=7.5, color=TINTA2, labelpad=1)
man = [Line2D([], [], ls="none", marker=FORMA[s[0]], ms=5, mfc=COLOR[s[0]], mec="white", label=f"{s[0]} — {s[3]} · {s[4]} Co. · {s[5]} m s.n.m.") for s in SIT]
man += [Line2D([], [], color="#FFEB3B", lw=1.2, label="lote de estudio (sobre Planet)"), Line2D([], [], color="#e0201b", lw=1.2, label="lote de estudio (sobre NDVI)")]
leg.legend(handles=man, ncol=1, loc="upper left", bbox_to_anchor=(0, 1.02), frameon=False, fontsize=6.8, handletextpad=.4, labelspacing=.25)
leg.text(.99, .08, "Fuentes: U.S. Census Bureau (2022); Natural Earth; Planet Labs PBC (mapa base);\nCopernicus Sentinel-2 L2A (mediana de fechas claras, máscara SCL). UTM 16N.", transform=leg.transAxes, ha="right", va="bottom", fontsize=6, color=TENUE)
fig.savefig("resultados/Fig01_area_estudio.png", dpi=400); fig.savefig("resultados/Fig01_area_estudio.pdf"); print("ok")
