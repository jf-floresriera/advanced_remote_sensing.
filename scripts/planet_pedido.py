"""Pedido a Planet con control de cuota. POR DEFECTO NO PIDE NADA (modo simulación).

La clave API se escribe en SU terminal (oculta, no queda en el historial ni en ningún archivo) y no se imprime.

Ejemplos (desde la carpeta avanzada_final):
  # 1) Simulación: valida cobertura de cada escena y calcula el costo previsto. Es gratis.
  python scripts/planet_pedido.py --centro 41.4536,-86.9412 --area-km2 100 --minimo-km2 100 --items ID1,ID2

  # 2) Pedido real: solo si el resumen le parece bien. Pide confirmación escrita.
  python scripts/planet_pedido.py --centro 41.4536,-86.9412 --area-km2 100 --minimo-km2 100 --items ID1,ID2 --pedir

--minimo-km2 es lo que Planet cobra como mínimo por escena (confirmar con soporte; si no se sabe, use 100).
El área del recorte NO debe superar el mínimo: el script se detiene si lo supera.
"""
import argparse, getpass, glob, json, math, os, sys, time
from datetime import datetime
import requests
from shapely.geometry import Polygon, shape

DATA = "https://api.planet.com/data/v1"
ORD = "https://api.planet.com/compute/ops/orders/v2"
LOG = "resultados/planet_pedido.log"
M = 111080.0


def log(msg):
    linea = f"{datetime.now():%H:%M:%S}  {msg}"
    print(linea, flush=True)
    os.makedirs("resultados", exist_ok=True)
    open(LOG, "a").write(linea + "\n")


def cuadrado(lat, lon, area_km2):
    lado = math.sqrt(area_km2) * 1000
    dl, dn = lado / 2 / M, lado / 2 / (M * math.cos(math.radians(lat)))
    return [[lon - dn, lat - dl], [lon + dn, lat - dl], [lon + dn, lat + dl], [lon - dn, lat + dl], [lon - dn, lat - dl]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--centro", required=True, help="lat,lon del centro del recorte")
    ap.add_argument("--area-km2", type=float, required=True, help="área del recorte")
    ap.add_argument("--minimo-km2", type=float, required=True, help="mínimo que Planet cobra por escena")
    ap.add_argument("--items", required=True, help="item_id separados por coma")
    ap.add_argument("--lotes", nargs="*", default=[], help="GeoJSON de grillas que deben quedar dentro del recorte y de cada escena")
    ap.add_argument("--salida", default="imagenes_planet/pedido")
    ap.add_argument("--pedir", action="store_true", help="hacer el pedido real (si no, solo simula)")
    ap.add_argument("--aceptar-parcial", action="store_true", help="aceptar escenas que cubren todo el lote aunque no todo el recorte")
    a = ap.parse_args()
    lat, lon = (float(v) for v in a.centro.split(","))
    ids = [i.strip() for i in a.items.split(",") if i.strip()]
    if a.area_km2 > a.minimo_km2:
        sys.exit(f"DETENIDO: el recorte ({a.area_km2} km²) supera el mínimo cobrado ({a.minimo_km2} km²). Reduzca el área.")
    ya = {os.path.basename(f).split("_3B")[0] for f in glob.glob(a.salida + "/**/*.tif", recursive=True)}
    ids = [i for i in ids if i not in ya]
    aoi = {"type": "Polygon", "coordinates": [cuadrado(lat, lon, a.area_km2)]}
    P = Polygon(aoi["coordinates"][0])
    from shapely.ops import unary_union
    LOTE = unary_union([shape(ft["geometry"]) for f in a.lotes for ft in json.load(open(f))["features"]]) if a.lotes else P
    # los lotes deben quedar dentro del recorte
    for f in a.lotes:
        for ft in json.load(open(f))["features"]:
            if not P.contains(shape(ft["geometry"])):
                sys.exit(f"DETENIDO: la celda {ft['properties'].get('grid')} de {f} queda fuera del recorte.")
    clave = os.environ.get("PL_API_KEY") or getpass.getpass("Clave API de Planet (no se verá al escribir): ")
    s = requests.Session(); s.auth = (clave.strip(), ""); del clave
    # cobertura de cada escena (consulta gratuita)
    buenos = []
    for i in ids:
        r = s.get(f"{DATA}/item-types/PSScene/items/{i}", timeout=60)
        if r.status_code != 200:
            log(f"{i}: no se pudo consultar (HTTP {r.status_code}); se omite"); continue
        g = shape(r.json()["geometry"])
        if g.contains(P): buenos.append(i); log(f"{i}: la escena cubre todo el recorte")
        elif a.aceptar_parcial and g.contains(LOTE): buenos.append(i); log(f"{i}: cubre el lote completo y {100 * g.intersection(P).area / P.area:.0f}% del recorte")
        else: log(f"{i}: la escena NO cubre todo el recorte ({100 * g.intersection(P).area / P.area:.0f}%); se omite")
    costo = len(buenos) * max(a.area_km2, a.minimo_km2)
    log(f"RESUMEN: {len(buenos)} escena(s) x {max(a.area_km2, a.minimo_km2):.0f} km² = {costo:.0f} km² previstos de cuota")
    if not buenos: sys.exit("No hay escenas válidas.")
    if not a.pedir:
        log("Modo simulación: NO se pidió nada. Agregue --pedir para hacer el pedido real."); return
    if input(f"Escriba SI para pedir {len(buenos)} escena(s) ({costo:.0f} km²): ").strip() != "SI":
        sys.exit("Cancelado: no se pidió nada.")
    cuerpo = {"name": f"tarspot_{datetime.now():%Y%m%d_%H%M}",
              "products": [{"item_ids": buenos, "item_type": "PSScene", "product_bundle": "analytic_8b_sr_udm2"}],
              "tools": [{"clip": {"aoi": aoi}}]}
    r = s.post(ORD, json=cuerpo, timeout=120); r.raise_for_status(); oid = r.json()["id"]; log(f"pedido creado: {oid}")
    while True:
        o = s.get(f"{ORD}/{oid}", timeout=60).json(); log(f"estado: {o['state']}")
        if o["state"] in ("success", "partial"): break
        if o["state"] in ("failed", "cancelled"): sys.exit("El pedido falló: revise el panel de Planet.")
        time.sleep(30)
    os.makedirs(a.salida, exist_ok=True)
    for res in o["_links"]["results"]:
        nombre = os.path.join(a.salida, res["name"].replace("/", "_"))
        with s.get(res["location"], stream=True, timeout=300) as d, open(nombre, "wb") as fh:
            for bloque in d.iter_content(1 << 20): fh.write(bloque)
        log(f"descargado {nombre}")
    log("Listo. Revise el panel de Planet y anote cuánto descontó realmente.")


if __name__ == "__main__":
    main()
