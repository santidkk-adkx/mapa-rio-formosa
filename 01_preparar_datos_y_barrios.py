"""Fase 1: Preparación de insumos base (copia solo-lectura desde estudio previo),
descarga de cartografía OpenStreetMap del ejido ampliado de Formosa Capital
[-58.33, -26.31, -58.12, -26.06], extracción de grilla CAD de Plano N° 5 y
construcción de la capa maestra de barrios de Formosa Capital.
"""
from __future__ import annotations

import argparse
import heapq
import json
import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from pyproj import Transformer
import rasterio
import requests
import shapely
import shapely.geometry as sgeom
from shapely.ops import polygonize, unary_union

# Carpeta del estudio previo (solo lectura). Se puede cambiar con la variable ORIGEN_ESTUDIO_PREVIO.
ORIGEN_SOLO_LECTURA = Path(os.environ.get("ORIGEN_ESTUDIO_PREVIO", "estudio_previo"))
DESTINO = Path(__file__).resolve().parent / "datos"
BBOX_CIUDAD = (-58.33, -26.31, -58.12, -26.06)  # minlon, minlat, maxlon, maxlat

to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32721", always_xy=True)
to_wgs = Transformer.from_crs("EPSG:32721", "EPSG:4326", always_xy=True)


def copiar_insumos_base():
    DESTINO.mkdir(parents=True, exist_ok=True)
    archivos = [
        "dem_formosa_calibrado_srvn16.tif",  # FABDEM v1-2 en alturas SRVN16
        "dsm_copernicus_calibrado_srvn16.tif",  # Copernicus GLO-30 en alturas SRVN16
        "muni_A.P._C.U._PL_5_BARRERAS_BOMBAS.pdf",  # Plano N° 5 de la Ordenanza 6959
    ]
    copiados = 0
    for fn in archivos:
        src = ORIGEN_SOLO_LECTURA / fn
        dst = DESTINO / fn
        if src.exists() and not dst.exists():
            shutil.copy2(src, dst)
            copiados += 1
    print(f"[1A] Insumos base verificados en {DESTINO} ({copiados} archivos nuevos copiados en solo-lectura).", flush=True)


def descargar_osm_ejido_ampliado():
    out_osm = DESTINO / "osm_formosa_ciudad_completa.json"
    if out_osm.exists() and out_osm.stat().st_size > 100_000:
        data = json.loads(out_osm.read_text(encoding="utf-8"))
        print(f"[1B] Reutilizando {out_osm.name} ({len(data.get('elements', []))} elementos).", flush=True)
        return data

    s, w, n, e = BBOX_CIUDAD[1], BBOX_CIUDAD[0], BBOX_CIUDAD[3], BBOX_CIUDAD[2]
    query = f"""
    [out:json][timeout:120];
    (
      node["place"]({s},{w},{n},{e});
      way["place"]({s},{w},{n},{e});
      relation["place"]({s},{w},{n},{e});
      way["landuse"~"residential|industrial|commercial|military"]["name"]({s},{w},{n},{e});
      relation["landuse"~"residential|industrial|commercial|military"]["name"]({s},{w},{n},{e});
      way["boundary"="administrative"]({s},{w},{n},{e});
      relation["boundary"="administrative"]({s},{w},{n},{e});
      way["highway"~"motorway|trunk|primary|secondary|tertiary|trunk_link|primary_link|secondary_link"]({s},{w},{n},{e});
      way["highway"]["bridge"]({s},{w},{n},{e});
      way["highway"]["embankment"]({s},{w},{n},{e});
      way["embankment"]({s},{w},{n},{e});
      way["man_made"~"dyke|embankment|levee|breakwater"]({s},{w},{n},{e});
      way["barrier"~"retaining_wall|city_wall"]({s},{w},{n},{e});
      way["name"~"[Bb]arrera|[Dd]efensa|[Tt]errapl|[Cc]ostanera"]({s},{w},{n},{e});
      way["railway"]({s},{w},{n},{e});
      way["waterway"]({s},{w},{n},{e});
      way["natural"~"water|wetland"]({s},{w},{n},{e});
      relation["natural"~"water|wetland"]({s},{w},{n},{e});
      way["landuse"="reservoir"]({s},{w},{n},{e});
    );
    out body geom;
    """
    endpoints = [
        "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
        "https://overpass-api.de/api/interpreter",
        "https://lz4.overpass-api.de/api/interpreter",
    ]
    headers = {"User-Agent": "EstudioHidricoFormosaCiudad/1.0"}
    for url in endpoints:
        try:
            print(f"[1B] Consultando Overpass API ({url}) sobre BBOX {BBOX_CIUDAD}...", flush=True)
            r = requests.post(url, data={"data": query.strip()}, headers=headers, timeout=90)
            if r.status_code == 200 and len(r.content) > 5_000 and r.text.lstrip().startswith("{"):
                js = r.json()
                out_osm.write_text(json.dumps(js), encoding="utf-8")
                print(f"  -> Descargados {len(js.get('elements', []))} elementos en {out_osm.name}", flush=True)
                return js
        except Exception as ex:
            print(f"  Error en {url}: {ex}", flush=True)
    raise RuntimeError("No se pudo descargar OSM del ejido ampliado.")


def descargar_huella_calles_residenciales_osm():
    out_res = DESTINO / "osm_calles_amanzanadas.json"
    if out_res.exists() and out_res.stat().st_size > 100_000:
        data = json.loads(out_res.read_text(encoding="utf-8"))
        print(f"[1C] Reutilizando {out_res.name} ({len(data.get('elements', []))} calles).", flush=True)
        return data

    s, w, n, e = BBOX_CIUDAD[1], BBOX_CIUDAD[0], BBOX_CIUDAD[3], BBOX_CIUDAD[2]
    query = f"""
    [out:json][timeout:120];
    (
      way["highway"~"residential|unclassified|living_street|service"]({s},{w},{n},{e});
    );
    out tags geom;
    """
    endpoints = [
        "https://overpass-api.de/api/interpreter",
        "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
        "https://lz4.overpass-api.de/api/interpreter",
    ]
    headers = {"User-Agent": "EstudioHidricoFormosaCiudad/1.0"}
    for url in endpoints:
        try:
            print(f"[1C] Descargando red de calles residenciales ({url})...", flush=True)
            r = requests.post(url, data={"data": query.strip()}, headers=headers, timeout=90)
            if r.status_code == 200 and len(r.content) > 5_000 and r.text.lstrip().startswith("{"):
                js = r.json()
                out_res.write_text(json.dumps(js), encoding="utf-8")
                print(f"  -> Descargadas {len(js.get('elements', []))} calles en {out_res.name}", flush=True)
                return js
        except Exception as ex:
            print(f"  Error en {url}: {ex}", flush=True)
    raise RuntimeError("No se pudo descargar la red residencial OSM.")


def exportar_recortes_alta_res_plano5():
    doc = pymupdf.open(DESTINO / "muni_A.P._C.U._PL_5_BARRERAS_BOMBAS.pdf")
    page = doc[0]
    crops = {
        "plano5_crop_norte_c5.png": pymupdf.Rect(180, 120, 615, 385),
        "plano5_crop_c5_este.png": pymupdf.Rect(420, 150, 750, 375),
        "plano5_crop_centro_oeste.png": pymupdf.Rect(45, 360, 420, 665),
        "plano5_crop_este_sur.png": pymupdf.Rect(340, 360, 618, 665),
    }
    for fn, rect in crops.items():
        out = DESTINO / fn
        if not out.exists():
            pix = page.get_pixmap(matrix=pymupdf.Matrix(3.5, 3.5), clip=rect, alpha=False)
            pix.save(str(out))
    print("[1D] Recortes de alta resolución del Plano N° 5 verificados.", flush=True)


COSTO_CRUZAR_AVENIDA_M = 600.0
MANZANA_MAX_M2 = 60_000.0

# Dónde está escrito el nombre de cada barrio en los planos N° 1 y N° 5 del Código Urbanístico, y la cuadrícula
# de lotes rurales sobre la que se loteó la ciudad (los barrios suelen terminar en la calle que separa dos lotes).
MUNICIPAL = json.loads((DESTINO / "rotulos_barrios_municipal.json").read_text(encoding="utf-8"))
PUNTOS_EXTRA = {nombre: [(lon, lat) for lon, lat, _plano in pts] for nombre, pts in MUNICIPAL["rotulos"].items()}
PUNTOS_EXTRA["Bernardino Rivadavia (Lote 4)"] += [(-58.1512, -26.1932), (-58.1490, -26.2015), (-58.1500, -26.2070)]
# Los planos escriben "El Pucú" al norte de la Ruta 11, pero ahí es Liborsi: así figuran su centro de salud (Corrientes y 5ª) y sus
# escuelas en el listado de la Provincia y lo nombra la Municipalidad (higiene-urbana/4644), que a veces pone "El Pucú (ex Liborsi)".
PUNTOS_EXTRA["Liborsi"] = PUNTOS_EXTRA.pop("El Pucú") + [(-58.2195, -26.1905)]


def calles_entre_lotes() -> list[sgeom.LineString]:
    """Líneas de la cuadrícula municipal de lotes rurales, en UTM."""
    g = MUNICIPAL["lotes_rurales"]
    a, (e0, n0) = np.radians(g["giro_grados"]), g["origen_utm"]
    us, vs = g["columnas_m"], g["filas_m"]

    def utm(u, v):
        return e0 + u * np.cos(a) - v * np.sin(a), n0 + u * np.sin(a) + v * np.cos(a)

    return ([sgeom.LineString([utm(u, vs[0]), utm(u, vs[-1])]) for u in us]
            + [sgeom.LineString([utm(us[0], v), utm(us[-1], v)]) for v in vs])

# Sin calles que lo delimiten: contorno aproximado entre la defensa y el río, alrededor del rótulo del Plano N° 5
CONTORNO_FIJO = {
    "Isla de Oro": [(-58.1445, -26.2025), (-58.1405, -26.2045), (-58.1375, -26.2085),
                    (-58.1385, -26.2125), (-58.1425, -26.2125), (-58.1437, -26.2085)],
}


# Al norte de la Circunvalación los planos municipales escriben "Dr. R. Balbín" y "Facundo Quiroga" sobre la misma franja. Ahí
# "Balbín" es un nombre viejo: el listado del Juzgado de Faltas municipal dice "Benedetto Fachini (Ricardo Balbín)" y las notas
# de la Municipalidad nombran en esa franja a Facundo Quiroga y a Fachini.
CIRCUNVALACION_NORTE = [(-58.1990, -26.1645), (-58.1969, -26.1622), (-58.1959, -26.1615), (-58.1944, -26.1607), (-58.1931, -26.1602),
                        (-58.1902, -26.1590), (-58.1875, -26.15775), (-58.1860, -26.1572), (-58.1835, -26.1562)]

# Barrios que los rótulos de los planos no alcanzan a separar. Sin "contorno" se usa el polígono del Registro Nacional de Barrios
# Populares (ReNaBaP), que sigue las manzanas con casas. "alrededor": terreno sin casas que también deja de ser del barrio que lo
# ocupaba, para que la altura de un bañado o de la orilla de un arroyo no pase por la del barrio.
RECORTES = {
    # La Municipalidad lo ubica entre Av. Néstor Kirchner, Juan L. Díaz, Av. Gendarmería Nacional y Junín (higiene-urbana/3395)
    # y en Carlos Pasarelli y Sandoval Eriberic (higiene-urbana/6207). Hacia el oeste llega a Misiones: son cuatro manzanas.
    "Ricardo Balbín": {
        "contorno": [(-58.21898, -26.19018), (-58.21798, -26.18985), (-58.21699, -26.18950), (-58.21681, -26.18948),
                     (-58.21616, -26.18928), (-58.21597, -26.18924), (-58.21584, -26.18924), (-58.21573, -26.18927),
                     (-58.21567, -26.18943), (-58.21567, -26.18950), (-58.21585, -26.18974), (-58.21591, -26.18995),
                     (-58.21592, -26.19011), (-58.21591, -26.19037), (-58.21655, -26.19057), (-58.21756, -26.19089),
                     (-58.21857, -26.19123), (-58.21877, -26.19069)],
        "fuente": "Notas de la Municipalidad + calles de OSM"},
    # Entre Av. Néstor Kirchner, Av. 12 de Octubre y el arroyo El Pucú. La Municipalidad lo nombra aparte del 12 de Octubre
    # (higiene-urbana/6168, 6192 y 6216). Alrededor: la orilla del arroyo hasta la Circunvalación.
    "El Quebrachito": {
        "alrededor": [(-58.23521, -26.19545), (-58.23188, -26.19436), (-58.22763, -26.19299), (-58.22555, -26.19230),
                      (-58.22456, -26.19481), (-58.22383, -26.19652), (-58.22344, -26.19759), (-58.22304, -26.19832),
                      (-58.22287, -26.19848), (-58.22200, -26.19840), (-58.22000, -26.20050), (-58.23000, -26.20300)]},
    # Al sur de Av. Cánepa y al este del canal: la escuela EPEP 481 está "en el barrio 6 de Enero" (Diario Formosa, 27/9/2023) y las
    # direcciones de esas manzanas llevan ese nombre. Alrededor: el bañado del otro lado del canal, que figuraba como El Quebranto.
    "6 de Enero": {
        "contorno": [(-58.14771, -26.13744), (-58.14703, -26.13731), (-58.14642, -26.13713), (-58.14575, -26.13693),
                     (-58.14504, -26.13672), (-58.14429, -26.13650), (-58.14364, -26.13630), (-58.14297, -26.13610),
                     (-58.14234, -26.13589), (-58.14212, -26.13650), (-58.14173, -26.13757), (-58.14239, -26.13771),
                     (-58.14305, -26.13790), (-58.14374, -26.13811), (-58.14447, -26.13833), (-58.14513, -26.13855),
                     (-58.14584, -26.13876), (-58.14643, -26.13893), (-58.14712, -26.13908), (-58.14736, -26.13842),
                     (-58.14747, -26.13811), (-58.14767, -26.13756)],
        "alrededor": [(-58.14771, -26.13744), (-58.14747, -26.13811), (-58.14712, -26.13908), (-58.14640, -26.14142),
                      (-58.14443, -26.14632), (-58.14400, -26.14800), (-58.13800, -26.14800), (-58.13800, -26.13400)],
        "fuente": "Notas de la Municipalidad y de prensa + calles de OSM"},
    # Virgen de Itatí son dos barrios, uno a cada lado de la Circunvalación, y las notas de la Municipalidad los numeran: el I está
    # en 28 de Junio y Masferrer (ferias-y-mercados/8017, higiene-urbana/8655) y el II en Martín Fierro y en Masferrer, entre Godoy y
    # Alicia Moreau de Justo (higiene-urbana/5417 y 2274). El ReNaBaP trae casi el mismo contorno para el II (N° 4504).
    # Alrededor: el penal, los predios deportivos y los campos del lado oeste, casi sin casas.
    "Virgen de Itatí II": {
        "contorno": [(-58.21160, -26.17283), (-58.20922, -26.17210), (-58.20810, -26.17174), (-58.20708, -26.17141),
                     (-58.20622, -26.17113), (-58.20572, -26.17121), (-58.20602, -26.17156), (-58.20630, -26.17192),
                     (-58.20647, -26.17219), (-58.20705, -26.17305), (-58.20730, -26.17348), (-58.20855, -26.17394),
                     (-58.20868, -26.17347), (-58.20995, -26.17389), (-58.21103, -26.17426)],
        "alrededor": [(-58.20000, -26.16550), (-58.20336, -26.16970), (-58.20565, -26.17210), (-58.20796, -26.17610),
                      (-58.20910, -26.17800), (-58.22000, -26.18000), (-58.22000, -26.16400)],
        "fuente": "Registro Nacional de Barrios Populares (ReNaBaP) + notas de la Municipalidad + calles de OSM"},
    # La Municipalidad lo nombra aparte de Facundo Quiroga (por ejemplo, higiene-urbana/7289 y 8164)
    "Fachini": {},
    # Cruzando la Ruta 11 desde Liborsi: José M. Uriburu, entre Atilio Cabrera y Emilio Mancebo, y Emilio Mancebo hasta la barrera
    # (higiene-urbana/4640, 4644, 4651 y 4670). La Provincia ubica su centro de salud en Av. Arturo Illia y Atilio Cabrera.
    "El Pucú": {
        "contorno": [(-58.21758, -26.19946), (-58.21950, -26.20010), (-58.22038, -26.20037), (-58.22035, -26.20054),
                     (-58.22031, -26.20090), (-58.22019, -26.20124), (-58.22005, -26.20158), (-58.21980, -26.20185),
                     (-58.21946, -26.20203), (-58.21907, -26.20209), (-58.21851, -26.20190), (-58.21815, -26.20147),
                     (-58.21780, -26.20133), (-58.21764, -26.20136), (-58.21723, -26.20042)],
        "fuente": "Notas de la Municipalidad + calles de OSM"},
}


# Barrios del oeste, de Av. 12 de Octubre hacia afuera. La ciudad creció ahí de a un lote rural (L.R.) entero, cuadros de 1 km separados
# por avenidas, así que cada barrio termina en una de esas avenidas, en la Ruta 11 o en el arroyo El Pucú. La numeración de los lotes es
# la del Plano N° 1; las esquinas son cruces de calles de OSM, controlados con la foto aérea y con Sentinel-2 (9/2026). Los barrios
# vecinos usan las mismas esquinas: no quedan huecos ni superposiciones.
ESQUINAS_OESTE = {
    # Av. Néstor Kirchner, de oeste a este
    "kir_fin": (-58.26389, -26.20485), "kir_nueva": (-58.25409, -26.20165), "kir_l148": (-58.24918, -26.20005),
    "kir_interlotes": (-58.24460, -26.19859), "kir_curva": (-58.24070, -26.19733), "kir_sagrado": (-58.23975, -26.19692),
    "kir_paraisos": (-58.23521, -26.19545), "kir_arroyo": (-58.23200, -26.19441), "kir_quebrachito": (-58.23061, -26.19390),
    "kir_octubre": (-58.22557, -26.19227),
    # Av. Los Pumas, de oeste a este
    "pum_fin": (-58.26053, -26.21326), "pum_atlantico": (-58.25855, -26.21260), "pum_nueva": (-58.25074, -26.21005),
    "pum_sagrado": (-58.23636, -26.20541), "pum_paraisos": (-58.23178, -26.20392), "pum_ruta": (-58.22432, -26.20146),
    # Av. 12 de Octubre, de Av. Kirchner a Av. Los Pioneros: los mismos puntos que el anillo de los barrios defendidos
    "oct_1": (-58.22584, -26.19164), "oct_2": (-58.22656, -26.18985), "oct_3": (-58.22719, -26.18827), "oct_4": (-58.22797, -26.18628),
    "oct_italia": (-58.22900, -26.18350), "oct_procrear": (-58.22970, -26.18164), "oct_pioneros": (-58.23245, -26.17486),
    # Avenida al oeste de La Nueva Formosa y calles del borde sur
    "nue_atlantico": (-58.24860, -26.21541), "nue_so": (-58.24734, -26.21857), "nue_s": (-58.23778, -26.21545),
    "nue_se": (-58.23184, -26.21356), "atl_so": (-58.25642, -26.21795),
    # Colectora de la Ruta 11, de la rotonda del aeropuerto a Av. Los Pumas
    "rot_1": (-58.23227, -26.21248), "rot_2": (-58.23218, -26.21221), "rot_3": (-58.23193, -26.21201), "rot_4": (-58.23090, -26.21192),
    "rot_5": (-58.23048, -26.21157), "ruta_paraisos": (-58.22936, -26.20990), "ruta_1": (-58.22565, -26.20415),
    "ruta_2": (-58.22432, -26.20219), "ruta_3": (-58.22396, -26.20170),
    # Oeste del arroyo El Pucú, de Av. Kirchner a Av. Los Pumas: donde terminan las casas, sin el monte de la orilla
    "arr_1": (-58.23172, -26.19464), "arr_2": (-58.23128, -26.19499), "arr_3": (-58.23096, -26.19498), "arr_4": (-58.22965, -26.19516),
    "arr_5": (-58.22867, -26.19521), "arr_6": (-58.22758, -26.19493), "arr_7": (-58.22738, -26.19518), "arr_8": (-58.22724, -26.19561),
    "arr_9": (-58.22727, -26.19609), "arr_10": (-58.22687, -26.19724), "arr_11": (-58.22536, -26.19738), "arr_12": (-58.22427, -26.19972),
    "arr_13": (-58.22279, -26.19957), "arr_14": (-58.22232, -26.20074),
    # Calle Obispo Scozzina, al norte del Lote 148, y última calle con casas de La Paulina
    "scozzina_o": (-58.25090, -26.19575), "scozzina_e": (-58.24631, -26.19426), "paulina_no": (-58.24714, -26.19217),
    "paulina_ne": (-58.23777, -26.18912),
    # Línea entre los lotes 111 y 112, y las casas del 12 de Octubre que siguen por la orilla del arroyo
    "ita_paraisos": (-58.23872, -26.18675), "ita_orilla_1": (-58.23932, -26.18561), "ita_orilla_2": (-58.23888, -26.18549),
    "ita_orilla_3": (-58.23849, -26.18572), "ita_orilla_4": (-58.23793, -26.18595), "ita_arroyo": (-58.23751, -26.18625),
    "ita_l111": (-58.23682, -26.18602),
    # Lotes 110 y 111 y Procrear
    "l111_1": (-58.23764, -26.18398), "l111_2": (-58.23942, -26.18456), "l111_pioneros": (-58.24203, -26.17801),
    "l110_e": (-58.23424, -26.17076), "l110_ne": (-58.23605, -26.16624), "l110_no": (-58.24538, -26.16930),
    "italia_avellaneda": (-58.21960, -26.18050), "pro_ne": (-58.22021, -26.17857),
}
CONTORNOS_OESTE = {
    # L.R. 131, 132, 149 y 150 (Ruiz, Albero y Romero, Geograficando 17(2), 2021): sigue al sur de Av. Los Pumas, donde está su escuela
    # EJI N° 27. En el L.R. 132 termina en la calle que separa el plan de viviendas de las manzanas más viejas.
    "La Nueva Formosa": "kir_nueva kir_l148 kir_interlotes kir_curva kir_sagrado pum_sagrado pum_paraisos ruta_paraisos rot_5 rot_4 rot_3 "
                        "rot_2 rot_1 nue_se nue_s nue_so nue_atlantico pum_nueva",
    # L.R. 113 (Defensoría del Pueblo) y el este del L.R. 132 (ReNaBaP N° 3058)
    "Sagrado Corazón de María": "kir_sagrado kir_paraisos kir_arroyo arr_1 arr_2 arr_3 arr_4 arr_5 arr_6 arr_7 arr_8 arr_9 arr_10 arr_11 "
                                "arr_12 arr_13 arr_14 pum_ruta pum_paraisos pum_sagrado",
    # L.R. 114, al norte de la Ruta 11 (Ord. 4352/00)
    "16 de Julio": "pum_paraisos pum_ruta ruta_3 ruta_2 ruta_1 ruta_paraisos",
    # L.R. 112 y las casas de la orilla (ReNaBaP N° 3069)
    "12 de Octubre": "kir_paraisos kir_arroyo kir_quebrachito kir_octubre oct_1 oct_2 oct_3 oct_4 oct_italia ita_l111 ita_arroyo "
                     "ita_orilla_4 ita_orilla_3 ita_orilla_2 ita_orilla_1 ita_paraisos paulina_ne",
    # Queda afuera el campo sin casas junto al arroyo (ReNaBaP N° 6268)
    "Lote 111 (Salvador Gurrieri)": "oct_italia oct_procrear oct_pioneros l111_pioneros l111_2 l111_1 ita_l111",
    "Lote 110 (28 de Junio)": "l111_pioneros oct_pioneros l110_e l110_ne l110_no",
    "Procrear": "oct_italia italia_avellaneda pro_ne oct_procrear",
    # L.R. 133: "Aires del Sur" desde 11/2025; la Municipalidad lo nombra La Paulina (higiene-urbana/5799 y 4735, entre otras). Al norte
    # de la última calle con casas sigue un campo bajo.
    "La Paulina (Aires del Sur)": "kir_interlotes kir_curva kir_sagrado kir_paraisos paulina_ne paulina_no scozzina_e",
    # ReNaBaP N° 3070; la Municipalidad lo nombra junto al Lote 133, unidos por la "calle interlotes" (higiene-urbana/8579)
    "Lote 148": "kir_l148 kir_interlotes scozzina_e scozzina_o",
    # L.R. 168: Av. Los Pumas y calle 27 (higiene-urbana/7477)
    "Nueva Italia": "kir_fin kir_nueva pum_nueva pum_atlantico pum_fin",
    # L.R. 167 (Defensoría del Pueblo): las calles abiertas al sur de Av. Los Pumas
    "Don Atlántico": "pum_atlantico pum_nueva nue_atlantico atl_so",
    "Laura Vicuña": None,  # el del ReNaBaP, que sigue las casas entre el aeropuerto y el arroyo
}


def en_utm(f: dict) -> sgeom.Geometry:
    geom = shapely.transform(sgeom.shape(f["geometry"]), lambda p: np.column_stack(to_utm.transform(p[:, 0], p[:, 1])))
    return geom if geom.is_valid else geom.buffer(0)  # el redondeo de las coordenadas puede cruzar un borde


def poner_geometria(f: dict, geom: sgeom.Geometry) -> None:
    """Guarda en el barrio una geometría en UTM, con su superficie y el punto donde va el nombre."""
    centro = geom.representative_point()
    lon, lat = to_wgs.transform(centro.x, centro.y)
    f["properties"].update(area_ha=round(geom.area / 10_000.0, 2), label_lon=round(float(lon), 6), label_lat=round(float(lat), 6))
    en_grados = shapely.transform(geom, lambda p: np.round(np.column_stack(to_wgs.transform(p[:, 0], p[:, 1])), 6))
    f["geometry"] = json.loads(json.dumps(sgeom.mapping(en_grados)))


def sin_restos(geom: sgeom.Geometry, minimo_ha: float = 0.5) -> sgeom.Geometry:
    """Cierra rendijas de hasta 4 m, las que deja redondear las coordenadas, y saca los pedazos sueltos de menos de `minimo_ha`."""
    geom = geom.buffer(2.0, join_style="mitre").buffer(-2.0, join_style="mitre")
    return unary_union([p for p in shapely.get_parts(geom) if p.area >= minimo_ha * 10_000.0])


def corregir_facundo_quiroga(fc: dict) -> None:
    """Pasa a Facundo Quiroga la parte de "Ricardo Balbín" al norte de la Circunvalación y saca el resto."""
    por_nombre = {f["properties"]["nombre"]: f for f in fc["features"]}
    viejo, nuevo = por_nombre.get("Ricardo Balbín"), por_nombre["Facundo Quiroga"]
    if viejo is None:
        return
    eje = [to_utm.transform(x, y) for x, y in CIRCUNVALACION_NORTE]
    norte = sgeom.Polygon(eje + [(eje[-1][0], eje[-1][1] + 3000.0), (eje[0][0], eje[0][1] + 3000.0)])
    poner_geometria(nuevo, sin_restos(unary_union([en_utm(viejo).intersection(norte), en_utm(nuevo)])))
    fc["features"].remove(viejo)


def recortar_barrios(fc: dict) -> None:
    """Agrega los barrios de RECORTES y les descuenta ese lugar a los que lo ocupaban."""
    def poligono(puntos):
        return sgeom.Polygon([to_utm.transform(x, y) for x, y in puntos])

    renabap = {f["properties"]["nombre"]: f for f in json.loads((DESTINO / "renabap_formosa.geojson").read_text(encoding="utf-8"))["features"]}
    for nombre, r in RECORTES.items():
        nuevo = poligono(r["contorno"]) if "contorno" in r else en_utm(renabap[nombre])
        comun = [(en_utm(f).intersection(nuevo).area, i) for i, f in enumerate(fc["features"])]
        ocupantes = [fc["features"][i] for area, i in sorted(comun, reverse=True) if area > 100.0]
        propiedades = {**ocupantes[0]["properties"], "nombre": nombre, "fuente": r.get("fuente", "Registro Nacional de Barrios Populares (ReNaBaP)")}
        for f in ocupantes:
            fuera = nuevo.union(poligono(r["alrededor"])) if f is ocupantes[0] and "alrededor" in r else nuevo
            poner_geometria(f, sin_restos(en_utm(f).difference(fuera), minimo_ha=2.0))
        fc["features"].append({"type": "Feature", "properties": propiedades, "geometry": None})
        poner_geometria(fc["features"][-1], nuevo)
    itati = next(f for f in fc["features"] if f["properties"]["nombre"] == "Virgen de Itatí")
    itati["properties"].update(nombre="Virgen de Itatí I", fuente="Plano Oficial N° 5 (Ord. 6959) + notas de la Municipalidad")


def trazar_oeste(fc: dict) -> None:
    """Pone los contornos de CONTORNOS_OESTE en los barrios del oeste y agrega los que faltaban."""
    renabap = {f["properties"]["nombre"]: f for f in json.loads((DESTINO / "renabap_formosa.geojson").read_text(encoding="utf-8"))["features"]}
    por_nombre = {f["properties"]["nombre"]: f for f in fc["features"]}
    for nombre, esquinas in CONTORNOS_OESTE.items():
        if nombre not in por_nombre:
            propiedades = {**por_nombre["La Nueva Formosa"]["properties"], "nombre": nombre}
            por_nombre[nombre] = {"type": "Feature", "properties": propiedades, "geometry": None}
            fc["features"].append(por_nombre[nombre])
        f = por_nombre[nombre]
        if esquinas:
            f["properties"]["fuente"] = "Plano Oficial N° 1 (lotes rurales) + notas oficiales y de prensa + calles de OSM"
            poner_geometria(f, sgeom.Polygon([to_utm.transform(*ESQUINAS_OESTE[e]) for e in esquinas.split()]))
        else:
            f["properties"]["fuente"] = "Registro Nacional de Barrios Populares (ReNaBaP)"
            poner_geometria(f, en_utm(renabap[nombre]))
    # San Jorge está al sur de Av. Arturo Frondizi: sale la orilla del arroyo que le quedaba al lado de Laura Vicuña
    norte = sgeom.Polygon([to_utm.transform(x, y) for x, y in [
        (-58.2218, -26.2105), (-58.2147, -26.2082), (-58.2087, -26.2059), (-58.2122, -26.1972), (-58.2254, -26.2015)]])
    poner_geometria(por_nombre["San Jorge"], sin_restos(en_utm(por_nombre["San Jorge"]).difference(norte)))


def repartir_manzanas(pts_xy, zona, huella, calles, avenidas, radio_max, extras) -> list:
    """Reparte manzanas enteras entre los barrios de una zona (no hay límites oficiales publicados).

    Cada barrio crece desde sus puntos conocidos, manzana por manzana; cruzar una avenida, la vía, un terraplén o
    la calle entre dos lotes rurales cuesta como 600 m, así que los límites caen sobre avenidas y calles."""
    avs = unary_union([ln for ln in avenidas if ln.intersects(zona)])
    red = unary_union([ln for ln in calles if ln.intersects(zona)] + [avs, zona.boundary])
    manzanas, solo_paso = [], set()  # solo_paso: canteros y franjas entre calzadas, conectan pero no son de nadie
    for m in polygonize(red):
        if not zona.contains(m.representative_point()):
            continue
        alargada = m.length ** 2 / (4 * np.pi * m.area) > 8.0
        if m.buffer(-11.0).is_empty or (alargada and m.buffer(-45.0).is_empty):
            solo_paso.add(len(manzanas))
            manzanas.append(m)
            continue
        if m.area > MANZANA_MAX_M2:  # terreno grande sin calles: solo la parte urbanizada
            m = m.intersection(huella)
            if m.is_empty:
                continue
            # y en cuadros de 150 m, para que un solo barrio no se quede con todo el terreno abierto
            x0, y0, x1, y1 = (v // 150.0 * 150.0 for v in m.bounds)
            m = sgeom.GeometryCollection([
                p for x in np.arange(x0, x1 + 150.0, 150.0) for y in np.arange(y0, y1 + 150.0, 150.0)
                for p in shapely.get_parts(m.intersection(sgeom.box(x, y, x + 150.0, y + 150.0)))
            ])
        partes = [p for p in shapely.get_parts(m) if p.geom_type == "Polygon" and p.area > 50.0]
        manzanas.extend(partes)
    if len(manzanas) == len(solo_paso):
        return [sgeom.Polygon() for _ in pts_xy]

    arbol = shapely.STRtree(manzanas)
    centros = np.array([(m.centroid.x, m.centroid.y) for m in manzanas])
    franja_av = unary_union([avs.buffer(6.0)] + [ln.buffer(35.0) for ln in calles_entre_lotes() if ln.intersects(zona)])
    shapely.prepare(franja_av)
    vecinos = [[] for _ in manzanas]
    ia, ib = arbol.query(manzanas, predicate="intersects")
    for i, j in zip(ia, ib):
        if i >= j:
            continue
        borde = manzanas[i].boundary.intersection(manzanas[j].boundary)
        if borde.length < 5.0:
            continue
        sobre_av = borde.intersection(franja_av).length > 0.5 * borde.length
        costo = float(np.hypot(*(centros[i] - centros[j]))) + (COSTO_CRUZAR_AVENIDA_M if sobre_av else 0.0)
        vecinos[i].append((int(j), costo))
        vecinos[j].append((int(i), costo))

    puntos = [np.array([xy, *extras[k]]) for k, xy in enumerate(pts_xy)]
    duenio, cola = {}, []
    for k, xy in enumerate(pts_xy):
        for p in [xy, *extras[k]]:
            heapq.heappush(cola, (0.0, k, int(arbol.nearest(sgeom.Point(p)))))
    while cola:
        d, k, i = heapq.heappop(cola)
        if i in duenio:
            continue
        duenio[i] = k
        for j, c in vecinos[i]:
            if j not in duenio and np.hypot(*(centros[j] - puntos[k]).T).min() <= radio_max:
                heapq.heappush(cola, (d + c, k, j))
    return [unary_union([manzanas[i] for i, k in duenio.items() if k == n and i not in solo_paso]) for n in range(len(pts_xy))]


def construir_poligono_rio_paraguay_y_margen_paraguaya(osm: dict) -> sgeom.Geometry:
    """Construye la máscara de exclusión del cauce principal del Río Paraguay + territorio paraguayo (Alberdi/Villa Franca)."""
    water_polys = []
    for el in osm.get("elements", []):
        tags = el.get("tags", {})
        if tags.get("natural") == "water" or tags.get("waterway") == "riverbank":
            if el["type"] == "way" and "geometry" in el and len(el["geometry"]) >= 4:
                pts = [to_utm.transform(p["lon"], p["lat"]) for p in el["geometry"]]
                if pts[0] == pts[-1]:
                    pl = sgeom.Polygon(pts)
                    if pl.is_valid and pl.area > 15_000:
                        water_polys.append(pl)
    # Polígono de la margen izquierda (Paraguay: Alberdi, Isla Taruma, Villa Franca) al este del talweg del Río Paraguay
    eje_paraguay_wgs = [
        (-58.115, -26.050),
        (-58.122, -26.095),
        (-58.128, -26.130),
        (-58.136, -26.155),
        (-58.151, -26.176),  # Curva Vuelta Fermosa / Puerto
        (-58.156, -26.185),
        (-58.148, -26.198),
        (-58.140, -26.212),
        (-58.146, -26.235),
        (-58.163, -26.260),
        (-58.175, -26.315),
    ]
    pts_eje = [to_utm.transform(lon, lat) for lon, lat in eje_paraguay_wgs]
    east_far = 400_000.0
    poly_paraguay_este = sgeom.Polygon(pts_eje + [(east_far, pts_eje[-1][1]), (east_far, pts_eje[0][1])]).buffer(0)
    cauce_rio = sgeom.LineString(pts_eje).buffer(260.0)
    return unary_union(water_polys + [poly_paraguay_este, cauce_rio])


def construir_capa_barrios_formosa():
    """Construye datos/barrios_formosa_capital.geojson combinando semillas OSM verificadas,
    etiquetas oficiales CAD del Plano N° 5 (Ordenanza 6959), partición hidro-urbana por macro-cuencas
    (separadas estrictamente por Riacho Formosa, Riacho El Pucú y anillo de barreras B1–B12) y
    recorte a la huella amanzanada real libre de espejos de agua."""
    print("[1F] Construyendo capa maestra de barrios de Formosa Capital...", flush=True)
    osm = json.loads((DESTINO / "osm_formosa_ciudad_completa.json").read_text(encoding="utf-8"))
    calles = json.loads((DESTINO / "osm_calles_amanzanadas.json").read_text(encoding="utf-8"))

    excl_agua_paraguay = construir_poligono_rio_paraguay_y_margen_paraguaya(osm)

    # 1. Huella urbana amanzanada real: usamos calles residenciales (excluyendo caminos rurales 'unclassified' aislados)
    lineas_res_utm = []
    lineas_unclass_utm = []
    for el in calles.get("elements", []):
        if "geometry" in el and len(el["geometry"]) >= 2:
            hw = el.get("tags", {}).get("highway", "")
            pts = [to_utm.transform(p["lon"], p["lat"]) for p in el["geometry"]]
            ln = sgeom.LineString(pts)
            if ln.intersects(excl_agua_paraguay):
                continue
            if hw in ("residential", "living_street"):
                lineas_res_utm.append(ln)
            elif hw == "service" and ln.length < 400.0:
                lineas_res_utm.append(ln)
            elif hw == "unclassified" and ln.length < 900.0:
                lineas_unclass_utm.append(ln)

    print(f"  Calles residenciales amanzanadas: {len(lineas_res_utm)} (+ {len(lineas_unclass_utm)} tramos cortos locales)", flush=True)
    huella_res = unary_union([ln.buffer(110.0, resolution=6) for ln in lineas_res_utm])
    # Solo conservar tramos cortos 'unclassified' que toquen la trama residencial real (evita tentáculos rurales por esteros)
    unclass_urbanas = [ln.buffer(95.0, resolution=6) for ln in lineas_unclass_utm if ln.distance(huella_res) < 120.0]
    huella_bruta = unary_union([huella_res] + unclass_urbanas)
    huella_cerrada = huella_bruta.buffer(45.0, resolution=6).buffer(-35.0, resolution=6)
    huella_urbana = huella_cerrada.difference(excl_agua_paraguay)

    # 2. Definir las líneas divisorias físicas duras para que NINGÚN barrio cruce un riacho ni una barrera de defensa:
    # Divisoria Norte: eje del Riacho Formosa (separa Circuito Cinco/Norte del Casco Principal B6-B10)
    riacho_formosa_wgs = [
        (-58.330, -26.135), (-58.265, -26.145), (-58.228, -26.148),
        (-58.212, -26.156), (-58.201, -26.157), (-58.191, -26.153),
        (-58.181, -26.151), (-58.172, -26.156), (-58.165, -26.155),
        (-58.155, -26.159), (-58.143, -26.161), (-58.120, -26.162),
    ]
    # Divisoria Sudoeste: eje del Riacho El Pucú (separa Casco/La Nueva Formosa de Villa del Carmen / Nueva Pompeya / Sur)
    riacho_el_pucu_wgs = [
        (-58.330, -26.212), (-58.285, -26.216), (-58.260, -26.222),
        (-58.237, -26.215), (-58.231, -26.2136), (-58.230, -26.222),
        (-58.225, -26.230), (-58.205, -26.242), (-58.178, -26.248),
        (-58.150, -26.250),
    ]
    ln_rf = sgeom.LineString([to_utm.transform(x, y) for x, y in riacho_formosa_wgs])
    ln_rp = sgeom.LineString([to_utm.transform(x, y) for x, y in riacho_el_pucu_wgs])

    # Polígono interior del Anillo Principal Defendido (B1-B12): separa estrictamente barrios intramuros vs extramuros/periurbanos
    anillo_intramuros_wgs = [
        (-58.2290, -26.1835),  # borde oeste de los lotes 97 y 96 (Plano N° 1): Av. 12 de Octubre, hasta la defensa
        (-58.22797, -26.18628), (-58.22719, -26.18827), (-58.22656, -26.18985), (-58.22584, -26.19164), (-58.22555, -26.19230),
        (-58.22473, -26.19439), (-58.22384, -26.19650), (-58.22344, -26.19759), (-58.22304, -26.19832), (-58.22287, -26.19848),
        (-58.2222, -26.1985),  # B5 Liborsi
        (-58.2203, -26.2001), (-58.2197, -26.2015),
        (-58.2177, -26.2010),  # B4 San Juan Bautista
        (-58.2163, -26.2027), (-58.2162, -26.2047), (-58.2173, -26.2053), (-58.2159, -26.2086),
        (-58.2111, -26.2070), (-58.2090, -26.2060),
        (-58.2061, -26.2144),  # Parque Tecnológico (Plano N° 5)
        (-58.2039, -26.2200), (-58.2019, -26.2201), (-58.1999, -26.2177), (-58.2001, -26.2130),
        (-58.2004, -26.2062),
        (-58.1999, -26.2028),  # B12 Compuertas Pueyrredón
        (-58.1945, -26.2013),  # B3 Laguna Siam Oeste (traza física real OSM)
        (-58.1830, -26.2033),  # B3 Santa Rosa
        (-58.1750, -26.2000),  # B3 Villa Hermosa / B2
        (-58.1662, -26.2020),  # B2 San José Obrero
        (-58.1658, -26.2122),  # B2 Sur Bernardino Rivadavia
        (-58.1538, -26.2126),  # Vuelta Sur B1 Bernardino Rivadavia
        (-58.1466, -26.2010),  # B1 Este Rivadavia (sin Isla de Oro extramuros!)
        (-58.1525, -26.1925),  # B1 Norte Rivadavia
        (-58.1605, -26.1855),  # Costanera / Puerto Formosa
        (-58.1636, -26.1750),  # B11 Zambrini / Costanera
        (-58.1585, -26.1665),  # Militar / San Agustín Sur (dentro de B10-B)
        (-58.1592, -26.1605),  # B10-A/B San Agustín (incluye el barrio defendido dentro del anillo!)
        (-58.1655, -26.1580),  # B9 Belgrano
        (-58.1739, -26.1561), (-58.1749, -26.1548), (-58.1764, -26.1529), (-58.1809, -26.1534),  # B8 La Floresta
        (-58.1826, -26.1531), (-58.1832, -26.1511), (-58.1868, -26.1521), (-58.1862, -26.1551),  # B8 Oeste
        (-58.1964, -26.1570),  # B7 Facundo Quiroga / San Juan
        (-58.1992, -26.1587), (-58.2010, -26.1580), (-58.2026, -26.1589), (-58.2044, -26.1620),  # B7 San Juan
        (-58.2135, -26.1600),  # San Antonio
        (-58.2265, -26.1631),  # España
        (-58.2196, -26.1805),  # borde oeste de los lotes 74 a 76 (Plano N° 1)
        (-58.2290, -26.1835),
    ]
    poly_intramuros = sgeom.Polygon([to_utm.transform(x, y) for x, y in anillo_intramuros_wgs]).buffer(0)

    # Cajas de macro-regiones en UTM
    W_U, S_U, E_U, N_U = 365_000.0, 7_088_000.0, 390_000.0, 7_118_000.0
    pts_rf = list(ln_rf.coords)
    poly_norte_rf = sgeom.Polygon([(W_U, N_U), (E_U, N_U), (E_U, pts_rf[-1][1])] + pts_rf[::-1] + [(W_U, pts_rf[0][1])]).buffer(0)
    pts_rp = list(ln_rp.coords)
    poly_sur_rp = sgeom.Polygon(pts_rp + [(E_U, pts_rp[-1][1]), (E_U, S_U), (W_U, S_U), (W_U, pts_rp[0][1])]).buffer(0)
    poly_medio = sgeom.box(W_U, S_U, E_U, N_U).difference(poly_norte_rf).difference(poly_sur_rp)

    # Subdivisión de poly_medio en Intramuros (Anillo B1-B12), Ribereño Extramuros Este y Periurbano Oeste
    poly_intramuros_medio = poly_medio.intersection(poly_intramuros)
    resto_medio = poly_medio.difference(poly_intramuros)
    poly_extramuros_este = resto_medio.intersection(sgeom.box(381_500.0, S_U, E_U, N_U))
    poly_periurbano_oeste = resto_medio.difference(sgeom.box(381_500.0, S_U, E_U, N_U))

    # Subdivisión de poly_norte_rf en Circuito Cinco Principal vs Periurbano Norte (Namqom / Polo Científico, al norte de lat -26.122 o oeste de -58.208)
    linea_corte_namqom = sgeom.Polygon([
        to_utm.transform(-58.33, -26.06),
        to_utm.transform(-58.12, -26.06),
        to_utm.transform(-58.12, -26.121),
        to_utm.transform(-58.195, -26.121),
        to_utm.transform(-58.210, -26.155),
        to_utm.transform(-58.33, -26.155),
    ]).buffer(0)
    poly_periurbano_norte = poly_norte_rf.intersection(linea_corte_namqom)
    poly_circuito_cinco = poly_norte_rf.difference(linea_corte_namqom)

    zonas_geom = {
        "Anillo Principal (B1–B12)": poly_intramuros_medio,
        "Circuito Cinco": poly_circuito_cinco,
        "Ribereño Extramuros": poly_extramuros_este,
        "Periurbano Oeste": poly_periurbano_oeste,
        "Periurbano Sur": poly_sur_rp,
        "Periurbano Norte": poly_periurbano_norte,
    }

    # 3. Semillas curadas de barrios: OSM filtrados + complementos oficiales del Plano N° 5 Municipal
    ignorar_nombres = {
        "Formosa", "Alberdi", "Villa Franca", "Isla Taruma", "Coca Cola",
        "Planta Concentradora de Uranio Dioxitek", "Central Térmica Formosa",
        "Plaza de la Costanera", "Regimiento de Infantería de Monte 29",
        "Laguna Siam",  # Es el espejo de agua; el barrio contiguo es Santa Rosa / Mariano Moreno
        "Parque Indusrial",  # duplicado con typo de Parque Industrial
        "Luján",  # duplicado de Nuestra Señora de Luján
    }
    renombrar = {
        "NamQom": "Namqom",
        "Simón Bolivar": "Simón Bolívar",
        "El porvenir": "El Porvenir",
        "San Agustin": "San Agustín",
        "San Isidrio Labrador": "San Isidro Labrador",
        "San Andres": "San Andrés",
        "San Andres II": "San Andrés II",
        "San Lucia": "Santa Lucía",
        "Virgen del Pilar": "La Pilar",
        "Bernardino Rivadavia": "Bernardino Rivadavia (Lote 4)",  # es el mismo barrio (Ord. 1738/87)
        "Sagrado Corazón": "Sagrado Corazón de María",
        "Nueva Formosa": "La Nueva Formosa",
        "28 de Junio": "Lote 110 (28 de Junio)",
        "Salvador Gurrieri": "Lote 111 (Salvador Gurrieri)",
        "COVIFOL": "CO.VI.FOL.",
        "PROCREAR": "Procrear",
        "Monte Agudo": "Monteagudo",  # como lo escribe la Municipalidad
        "Illia I": "Illia I y II",  # contiguos, al norte de Av. Kirchner; ninguna fuente dice en qué calle termina cada uno
    }

    semillas = []
    vistos_coord = []
    for el in osm.get("elements", []):
        tags = el.get("tags", {})
        place = tags.get("place", "")
        landuse = tags.get("landuse", "")
        raw_name = tags.get("name", "").strip()
        if not raw_name or raw_name in ignorar_nombres or raw_name.startswith("Manzana "):
            continue
        if place not in ("neighbourhood", "suburb", "quarter", "village") and raw_name not in (
            "Parque Industrial", "Polo Científico, Tecnológico y de Innovación"
        ):
            continue

        if el["type"] == "node":
            lon, lat = float(el["lon"]), float(el["lat"])
        elif "geometry" in el and el["geometry"]:
            lon = float(np.mean([p["lon"] for p in el["geometry"]]))
            lat = float(np.mean([p["lat"] for p in el["geometry"]]))
        elif "members" in el:
            pts = [p for m in el["members"] for p in m.get("geometry", [])]
            if not pts:
                continue
            lon = float(np.mean([p["lon"] for p in pts]))
            lat = float(np.mean([p["lat"] for p in pts]))
        else:
            continue

        # Caso especial OSM: dos nodos "8 de Marzo" (uno en Circuito 5 Este -26.1317 y otro en Casco Oeste -26.1696)
        if raw_name == "8 de Marzo" and lat > -26.145:
            nombre = "8 de Marzo (C5)"
        # Villa del Carmen tiene nodo y way; nos quedamos con uno
        elif raw_name == "Villa del Carmen" and el["type"] == "way":
            continue
        else:
            nombre = renombrar.get(raw_name, raw_name)

        # Ajustar semilla de Liborsi y San Agustín dentro de sus respectivos anillos defendidos
        if nombre == "Liborsi":
            lon, lat = -58.2188, -26.1952
        elif nombre == "San Agustín":
            lon, lat = -58.1635, -26.1622

        pt_u = sgeom.Point(*to_utm.transform(lon, lat))
        if pt_u.intersects(excl_agua_paraguay):
            continue
        if any( nombre == n0 and pt_u.distance(p0) < 1200 for n0, p0 in vistos_coord ):
            continue
        vistos_coord.append((nombre, pt_u))
        semillas.append({"nombre": nombre, "lon": lon, "lat": lat, "fuente": "OSM + Catastro Municipal"})

    # Complementos oficiales extraídos directamente del Plano Oficial N° 5 (Ordenanza N° 6959) y sectores ribereños conocidos
    complementos_cad = [
        ("Belgrano", -58.1722, -26.1602),
        ("Stella Maris", -58.1558, -26.1502),
        ("El Palomar", -58.1605, -26.1503),
        ("El Quebranto", -58.1466, -26.1390),
        ("La Maroma", -58.1511, -26.1494),
        ("La Estrella", -58.1945, -26.1640),
        ("La Esperanza", -58.1725, -26.1305),
        ("Parque Tecnológico", -58.2028, -26.2133),
        ("Fleming", -58.1721, -26.1680),
        ("Isla de Oro", -58.1410, -26.2080),  # rótulo del Plano N° 5: afuera de la defensa
        ("Ribera San Agustín (Extramuros)", -58.1572, -26.1632),
        ("Doña Lola / El Mangal (Extramuros)", -58.1605, -26.1745),  # antes caía dentro del río; ubicación aproximada
        ("Santa Isabel", -58.2485, -26.2365),
    ]
    nombres_existentes = {s["nombre"] for s in semillas}
    for nom, lon, lat in complementos_cad:
        if nom not in nombres_existentes:
            semillas.append({"nombre": nom, "lon": lon, "lat": lat, "fuente": "Plano Oficial N° 5 (Ord. 6959)"})

    # Clasificar cada semilla en su macro-sector según qué polígono físico la contiene
    for s in semillas:
        pt = sgeom.Point(*to_utm.transform(s["lon"], s["lat"]))
        s["pt_utm"] = pt
        asignada = None
        for z_nom, z_poly in zonas_geom.items():
            if z_poly.contains(pt):
                asignada = z_nom
                break
        if asignada is None:
            asignada = min(zonas_geom.keys(), key=lambda k: zonas_geom[k].distance(pt))
        s["sector"] = asignada

    # 4. Repartir manzanas enteras DENTRO de cada macro-zona física y recortados a la huella urbana real
    calles_todas = [ln for ln in lineas_res_utm + lineas_unclass_utm]
    avenidas = []
    for el in osm.get("elements", []):
        t = el.get("tags", {})
        if el["type"] == "way" and len(el.get("geometry", [])) >= 2 and (
            t.get("highway") in ("trunk", "primary", "secondary", "tertiary") or t.get("railway") == "rail"
            or t.get("name") == "Barrera" or t.get("man_made") == "embankment"
        ):
            avenidas.append(sgeom.LineString([to_utm.transform(p["lon"], p["lat"]) for p in el["geometry"]]))

    features = []
    bid = 1
    for z_nom, z_poly in zonas_geom.items():
        grupo = [s for s in semillas if s["sector"] == z_nom]
        if not grupo:
            continue
        pts_xy = np.array([[s["pt_utm"].x, s["pt_utm"].y] for s in grupo])
        huella_zona = huella_urbana.intersection(z_poly)
        if z_nom in ("Anillo Principal (B1–B12)", "Circuito Cinco"):
            # solo los lotes con frente a una calle (~45 m); más allá suele ser bañado, no barrio
            huella_zona = huella_zona.buffer(-75.0)
        radio_max = 1450.0 if z_nom in ("Anillo Principal (B1–B12)", "Circuito Cinco") else (900.0 if z_nom == "Ribereño Extramuros" else 1950.0)
        celdas = repartir_manzanas(pts_xy, z_poly, huella_zona, calles_todas, avenidas, radio_max,
                                  [[to_utm.transform(x, y) for x, y in PUNTOS_EXTRA.get(s["nombre"], [])] for s in grupo])

        for s, celda in zip(grupo, celdas):
            rec = celda.difference(excl_agua_paraguay)
            rec = rec.buffer(-8.0, join_style="mitre").buffer(8.0, join_style="mitre").intersection(rec)  # saca hilachas
            # Si es un asentamiento ribereño/periurbano con pocas calles OSM, garantizar envolvente local mínima de 220 m libre de agua
            if rec.is_empty or rec.area < 20_000:
                rec = z_poly.intersection(s["pt_utm"].buffer(260.0)).difference(excl_agua_paraguay).difference(unary_union([c for c in celdas if c is not celda]))
            if s["nombre"] in CONTORNO_FIJO:
                rec = sgeom.Polygon([to_utm.transform(x, y) for x, y in CONTORNO_FIJO[s["nombre"]]])
            rec = rec.simplify(1.0, preserve_topology=True).buffer(0)
            if rec.is_empty:
                continue

            # Quedarse únicamente con las componentes conexas cercanas a la semilla (evita islas desconectadas)
            if rec.geom_type == "MultiPolygon":
                principal = min(rec.geoms, key=lambda p: p.distance(s["pt_utm"]))
                partes = [p for p in rec.geoms if p.area >= 5_000 and p.distance(principal) < 180.0]
                if not partes:
                    partes = [principal]
                rec = unary_union(partes)

            area_ha = float(rec.area) / 10_000.0
            rep_pt = rec.representative_point()
            clon, clat = to_wgs.transform(rep_pt.x, rep_pt.y)

            # Convertir geometría a WGS84
            def poly_to_wgs_coords(pl: sgeom.Polygon):
                ext = np.array(pl.exterior.coords)
                lx, ly = to_wgs.transform(ext[:, 0], ext[:, 1])
                rings = [[[round(float(x), 6), round(float(y), 6)] for x, y in zip(lx, ly)]]
                for interior in pl.interiors:
                    ic = np.array(interior.coords)
                    ix, iy = to_wgs.transform(ic[:, 0], ic[:, 1])
                    rings.append([[round(float(x), 6), round(float(y), 6)] for x, y in zip(ix, iy)])
                return rings

            if rec.geom_type == "Polygon":
                geom_wgs = {"type": "Polygon", "coordinates": poly_to_wgs_coords(rec)}
            else:
                geom_wgs = {"type": "MultiPolygon", "coordinates": [poly_to_wgs_coords(p) for p in rec.geoms]}

            features.append({
                "type": "Feature",
                "properties": {
                    "id": bid,
                    "nombre": s["nombre"],
                    "sector": z_nom,
                    "fuente": s["fuente"],
                    "area_ha": round(area_ha, 2),
                    "label_lon": round(float(clon), 6),
                    "label_lat": round(float(clat), 6),
                },
                "geometry": geom_wgs,
            })
            bid += 1

    fc = {"type": "FeatureCollection", "features": features}
    corregir_facundo_quiroga(fc)
    recortar_barrios(fc)
    trazar_oeste(fc)
    features.sort(key=lambda f: (f["properties"]["sector"], f["properties"]["nombre"]))
    for idx, f in enumerate(features, start=1):
        f["properties"]["id"] = idx
    print(f"  Total de barrios construidos: {len(features)}", flush=True)

    out_gj = DESTINO / "barrios_formosa_capital.geojson"
    out_gj.write_text(json.dumps(fc, ensure_ascii=False, indent=2), encoding="utf-8")

    # Generar plano de verificación visual
    fig, axes = plt.subplots(1, 2, figsize=(18, 11), dpi=160)
    colores_sector = {
        "Anillo Principal (B1–B12)": "#3b82f6",
        "Circuito Cinco": "#10b981",
        "Ribereño Extramuros": "#ef4444",
        "Periurbano Oeste": "#f59e0b",
        "Periurbano Sur": "#8b5cf6",
        "Periurbano Norte": "#ec4899",
    }

    for ax_i, ax in enumerate(axes):
        for f in features:
            sec = f["properties"]["sector"]
            col = colores_sector.get(sec, "#64748b")
            g = sgeom.shape(f["geometry"])
            polys = [g] if g.geom_type == "Polygon" else list(g.geoms)
            for pl in polys:
                xs, ys = pl.exterior.xy
                ax.fill(xs, ys, facecolor=col, alpha=0.33, edgecolor=col, linewidth=0.8)
            if ax_i == 1 or f["properties"]["area_ha"] > 35:
                ax.text(
                    f["properties"]["label_lon"], f["properties"]["label_lat"],
                    f["properties"]["nombre"], fontsize=5.6 if ax_i == 1 else 6.2,
                    ha="center", va="center", color="#0f172a", weight="bold",
                    bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.72},
                )
        ax.grid(True, linestyle=":", alpha=0.4)
        ax.set_aspect(1.0 / np.cos(np.radians(26.18)))

    axes[0].set_xlim(-58.31, -58.13)
    axes[0].set_ylim(-26.29, -26.08)
    axes[0].set_title(f"A. Ejido Urbano Ampliado Completo ({len(features)} Barrios)", fontsize=12, weight="bold")
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, alpha=0.5, edgecolor=c, label=k) for k, c in colores_sector.items()]
    axes[0].legend(handles=handles, loc="lower right", fontsize=8.5, framealpha=0.92)

    axes[1].set_xlim(-58.255, -58.140)
    axes[1].set_ylim(-26.222, -26.122)
    axes[1].set_title("B. Zoom Planta Urbana Principal (Anillo B1–B12 + Circuito Cinco)", fontsize=12, weight="bold")

    plt.tight_layout()
    out_png = DESTINO / "verificacion_barrios_formosa.png"
    fig.savefig(out_png, dpi=160)
    plt.close(fig)
    print(f"  Guardados {out_gj.name} y {out_png.name}.", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--build-barrios", action="store_true")
    args = ap.parse_args()
    copiar_insumos_base()
    exportar_recortes_alta_res_plano5()
    if args.download:
        descargar_osm_ejido_ampliado()
        descargar_huella_calles_residenciales_osm()
    if args.build_barrios:
        construir_capa_barrios_formosa()
