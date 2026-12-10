"""Mapa base de Planet (Basemaps API) para los lotes. Por defecto NO descarga nada: lista mosaicos y cuenta cuantos tiles se gastarian.
La clave se toma de la variable PL_API_KEY o se escribe oculta en la terminal (nunca queda en archivos).
Uso:
  python scripts/planet_basemap_mapa.py --listar                          # mosaicos disponibles 2021-2024 (no gasta tiles)
  python scripts/planet_basemap_mapa.py --mosaico NOMBRE --zoom 17        # solo cuenta tiles por sitio (simulacion)
  python scripts/planet_basemap_mapa.py --mosaico NOMBRE --zoom 17 --descargar   # descarga y pide confirmacion"""
import os, sys, io, math, json, argparse, getpass, requests
from PIL import Image
sys.path.insert(0, "scripts"); from lotes import LOTES
ap = argparse.ArgumentParser(); ap.add_argument("--listar", action="store_true"); ap.add_argument("--mosaico"); ap.add_argument("--zoom", type=int, default=17)
ap.add_argument("--sitios", default="PPAC:2024,RSP:2021,SWPAC:2021,SEPAC:2022"); ap.add_argument("--descargar", action="store_true"); ap.add_argument("--pad", type=float, default=0.0012, help="margen en grados alrededor del lote"); ap.add_argument("--si", action="store_true", help="no preguntar confirmacion"); a = ap.parse_args()
clave = os.environ.get("PL_API_KEY") or getpass.getpass("Clave API de Planet (no se verá al escribir): "); auth = (clave, "")
if a.listar:
    url = "https://api.planet.com/basemaps/v1/mosaics?_page_size=250"; n = 0
    while url:
        r = requests.get(url, auth=auth, timeout=60); r.raise_for_status(); j = r.json()
        for m in j["mosaics"]:
            if any(str(y) in m["first_acquired"][:4] + m["last_acquired"][:4] for y in range(2021, 2025)): print(m["name"], m["first_acquired"][:10], m["last_acquired"][:10], "res", m.get("grid", {}).get("quad_size"))
        url = j.get("_links", {}).get("_next"); n += 1
    sys.exit()
if not a.mosaico: sys.exit("Indique --mosaico NOMBRE (use --listar primero)")
def tile(lon, lat, z): n = 2**z; return int((lon+180)/360*n), int((1-math.asinh(math.tan(math.radians(lat)))/math.pi)/2*n)
def lonlat(x, y, z): n = 2**z; return x/n*360-180, math.degrees(math.atan(math.sinh(math.pi*(1-2*y/n))))
plan = []
for s in a.sitios.split(","):
    cod, anio = s.split(":"); poly = LOTES[(int(anio), cod)][0]; xs, ys = zip(*poly); pad = a.pad
    x0, y1 = tile(min(xs)-pad, min(ys)-pad, a.zoom); x1, y0 = tile(max(xs)+pad, max(ys)+pad, a.zoom); plan.append((cod, anio, x0, x1, y0, y1))
total = sum((p[3]-p[2]+1)*(p[5]-p[4]+1) for p in plan); print(f"Mosaico {a.mosaico}, zoom {a.zoom}: {total} tiles en total (cuota restante segun su panel: 100,000)")
for p in plan: print(f"  {p[0]} {p[1]}: {(p[3]-p[2]+1)*(p[5]-p[4]+1)} tiles")
if not a.descargar: sys.exit("SIMULACION: no se descargó nada. Agregue --descargar para pedirlo.")
if not a.si and input(f"Descargar {total} tiles (se descuentan de su cuota de basemap tiles)? Escriba SI: ").strip().upper() != "SI": sys.exit("Cancelado.")
os.makedirs("imagenes_planet/basemap", exist_ok=True)
for cod, anio, x0, x1, y0, y1 in plan:
    z = a.zoom; im = Image.new("RGB", ((x1-x0+1)*256, (y1-y0+1)*256))
    for x in range(x0, x1+1):
        for y in range(y0, y1+1):
            r = requests.get(f"https://tiles.planet.com/basemaps/v1/planet-tiles/{a.mosaico}/gmap/{z}/{x}/{y}.png", params={"api_key": clave}, timeout=60); r.raise_for_status()
            im.paste(Image.open(io.BytesIO(r.content)).convert("RGB"), ((x-x0)*256, (y-y0)*256))
    w, n = lonlat(x0, y0, z); e, s = lonlat(x1+1, y1+1, z); f = f"imagenes_planet/basemap/{cod}_{anio}_{a.mosaico}_z{z}"
    im.save(f + ".png"); json.dump(dict(oeste=w, norte=n, este=e, sur=s, mosaico=a.mosaico, zoom=z), open(f + ".json", "w")); print("guardado", f)
