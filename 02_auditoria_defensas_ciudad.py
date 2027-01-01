"""Fase 2: trazado y altura de todas las defensas y estaciones de bombeo de la ciudad de Formosa (B1 a B12).

La altura del coronamiento se mide donde lo cruza el láser ICESat-2 (todas las pasadas desde 2018). El trazado sale del Plano N° 5 ya bien ubicado (plano5.py) y, donde el terraplén está
dibujado en OpenStreetMap, de ahí (coincide con la ortoimagen). En Circuito Cinco no hay ningún terraplén:
el plano no lo dibuja y la ortoimagen no lo muestra.
"""
from __future__ import annotations

import argparse
import io
import json
import math
import re
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
import pymupdf
from pyproj import Transformer
import rasterio
from rasterio.transform import from_bounds as transform_from_bounds
import requests
import shapely
import shapely.geometry as sgeom
from shapely.ops import substring

from plano5 import a_utm, ejes_terraplenes

DATOS = Path(__file__).resolve().parent / "datos"
BBOX_LASER = (-58.25, -26.235, -58.13, -26.11)
# El resto del mapa (sur, oeste, este y norte): sirve solo para el terreno (paso 01b)
ALREDEDORES_LASER = ((-58.318, -26.302, -58.124, -26.235), (-58.318, -26.235, -58.25, -26.11),
                     (-58.13, -26.235, -58.124, -26.11), (-58.318, -26.11, -58.124, -26.077))
RANGO_ELIPSOIDAL_M = (61.4, 95.0)
ONDULACION_GEOIDAL_SRVN16 = 17.611  # m: altura elipsoidal menos cota oficial en el punto NODAL 202 del IGN, en el centro de Formosa
# Hasta el 27/12/2026 se usó 17,423, que deja todo lo medido con láser 19 cm alto. FABDEM y Copernicus se calibraron con ese valor
AJUSTE_MODELOS_M = 17.423 - ONDULACION_GEOIDAL_SRVN16
CERO_PUERTO_IGN = 47.30
Y_PUERTO = 7103508.7  # norte UTM del hidrómetro
PENDIENTE_RIO_M_POR_KM = 0.0311
# Donde no hay un cruce del láser cerca se supone esta altura del puerto: cuatro de cada cinco cruces dan eso o más
ALTURA_SUPUESTA_M = 11.85
ALCANCE_CRUCE_M = 800.0             # largo de defensa que representa cada cruce del láser
ALCANCE_PROPIO_M = {"Ex_Vias_San_Antonio": 60.0}  # el láser lo cruza solo en una punta y no se hizo como defensa de altura pareja
# El plano dibuja un terraplén en Zambrini, pero el láser de 2019 mide ahí el borde del terreno natural, sin coronamiento
SIN_CORONAMIENTO = {"B11_Zambrini": 57.71}
# Cruces que no miden el coronamiento, revisados de a uno sobre la imagen aérea (metros desde el inicio de la traza)
CRUCES_DESCARTADOS = {
    "B2_B1_Rivadavia": (6143, 6374),  # explanada y calle del puerto de cargas (ver PASO_SIN_CONFIRMAR)
    "B12_Parque_Industrial": (831,),  # la pasada mide el terreno de al lado
    "B9_B10_San_Agustin": (1475,),    # ídem
}
# La traza cruza la explanada del puerto de cargas. El láser la midió en 2021, 2023 y febrero de 2026 entre 11,0 y 11,3 m del
# puerto, casi un metro menos que el terraplén de los dos lados. No hay medición ni imagen que muestre si hoy está cerrada: el
# perfil lleva la altura del terraplén y el paso 03 repite la mitad de las corridas del ensamble con la explanada abierta.
PASO_SIN_CONFIRMAR = {"defensa": "B2_B1_Rivadavia", "nombre": "Explanada del puerto de cargas", "desde_m": 6093.0, "hasta_m": 6473.0, "h_puerto": 11.1}
# El terraplén de las ex vías está cortado por un canal: se ve en ocho imágenes de 2 m (CBERS-4A, de julio de 2025 al 7/12/2026). En 2014,
# 2016 y 2019, con el río entre 9,1 y 9,7 m, hubo agua de los dos lados. El 31/12/2026, con 10,79 m, el radar satelital ve seco el campo
# de San Antonio: algo lo cierra, y no se sabe qué ni hasta qué altura. Ni el cruce, ni el borde del canal, ni las ex vías en San Juan están
# medidos: los tres llevan una misma altura. El paso 03 toma el medio entre lo último que se vio aguantar y la altura supuesta de una
# defensa, y reparte el ensamble en todo ese rango. Si una imagen nueva muestra el campo seco con más altura, subir h_min.
CIERRE_SIN_CONFIRMAR = {"nombre": "Canal que corta las ex vías", "h_min": 10.79, "h_max": 11.85,
                        "cruce": ["Ex_Vias_San_Antonio", "Ex_Vias_San_Juan"],  # del final de una traza al principio de la otra
                        "tramos": {"Ex_Vias_San_Juan": [0.0, 290.0], "B7_San_Juan": [0.0, 430.0]}}
# Av. Ribereña al norte del puente del riacho: ningún cruce del láser. En el video del 23/12/2026 a las 13 el agua está a
# 20 a 50 cm de la calzada con 9,48 m en el puerto, así que el agua la pasaría con unos 9,9 m. Vale para la defensa y para la avenida (02b)
ALTURA_POR_VIDEO = {"B10_Camino_Norte": (9.9, (-58.1568, -26.1608, -58.1535, -26.1544))}  # m en el puerto, recuadro (lon/lat)
CORONAMIENTO_M = (56.3, 60.4)       # más bajo no es un terraplén; más alto son techos y copas
HEADERS = {"User-Agent": "Mozilla/5.0 EstudioHidricoFormosaCiudad/1.0"}

to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32721", always_xy=True)
to_wgs = Transformer.from_crs("EPSG:32721", "EPSG:4326", always_xy=True)


def lonlat_to_tile(lon: float, lat: float, z: int) -> tuple[int, int]:
    n = 2 ** z
    xtile = int((lon + 180.0) / 360.0 * n)
    lat_rad = math.radians(lat)
    ytile = int((1.0 - math.asinh(math.tan(lat_rad)) / math.pi) / 2.0 * n)
    return xtile, ytile


def tile_to_lonlat(xtile: int, ytile: int, z: int) -> tuple[float, float]:
    n = 2 ** z
    lon = xtile / n * 360.0 - 180.0
    lat_rad = math.atan(math.sinh(math.pi * (1.0 - 2.0 * ytile / n)))
    return lon, math.degrees(lat_rad)


def descargar_ortoimagen_corredor(nombre_tif: str, bbox_wgs: tuple[float, float, float, float], z: int = 17):
    out_tif = DATOS / nombre_tif
    if out_tif.exists() and out_tif.stat().st_size > 500_000:
        print(f"  [Orto] Reutilizando {nombre_tif} ({out_tif.stat().st_size/1e6:.1f} MB)", flush=True)
        return
    minlon, minlat, maxlon, maxlat = bbox_wgs
    x0, y0 = lonlat_to_tile(minlon, maxlat, z)
    x1, y1 = lonlat_to_tile(maxlon, minlat, z)
    nx, ny = x1 - x0 + 1, y1 - y0 + 1
    print(f"  [Orto] Descargando {nombre_tif} Zoom {z} ({nx}x{ny} = {nx*ny} teselas)...", flush=True)

    canvas = Image.new("RGB", (nx * 256, ny * 256))
    sess = requests.Session()
    sess.headers.update(HEADERS)
    ok = 0
    for ix, tx in enumerate(range(x0, x1 + 1)):
        for iy, ty in enumerate(range(y0, y1 + 1)):
            url = f"https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{ty}/{tx}"
            try:
                r = sess.get(url, timeout=15)
                if r.status_code == 200 and len(r.content) > 400:
                    im = Image.open(io.BytesIO(r.content)).convert("RGB")
                    canvas.paste(im, (ix * 256, iy * 256))
                    ok += 1
            except Exception:
                pass

    west, north = tile_to_lonlat(x0, y0, z)
    east, south = tile_to_lonlat(x1 + 1, y1 + 1, z)
    arr = np.asarray(canvas, dtype=np.uint8)
    transform = transform_from_bounds(west, south, east, north, arr.shape[1], arr.shape[0])
    with rasterio.open(
        out_tif,
        "w",
        driver="GTiff",
        height=arr.shape[0],
        width=arr.shape[1],
        count=3,
        dtype="uint8",
        crs="EPSG:4326",
        transform=transform,
        compress="jpeg",
        jpeg_quality=88,
    ) as dst:
        dst.write(np.moveaxis(arr, -1, 0))
    print(f"  [Orto] Guardado {nombre_tif}: {ok}/{nx*ny} teselas ({out_tif.stat().st_size/1e6:.1f} MB)", flush=True)


def descargar_fotones(cajas, archivo: str) -> None:
    """Baja de OpenAltimetry (NASA) todas las pasadas de ICESat-2 sobre esas cajas (lon/lat) a datos/<archivo>."""
    partes = []
    for caja in cajas:
        r = requests.get("https://cmr.earthdata.nasa.gov/search/granules.json", timeout=60, params={
            "short_name": "ATL03", "version": "007", "bounding_box": ",".join(map(str, caja)), "page_size": 500})
        pasadas = sorted({(e["time_start"][:10], int(e["producer_granule_id"].split("_")[2][:4])) for e in r.json()["feed"]["entry"]})
        for fecha, pista in pasadas:
            for espera in (5, 15, 45, None):  # el servicio a veces corta los pedidos grandes
                r = requests.get("https://openaltimetry.earthdatacloud.nasa.gov/data/api/icesat2/atl03", timeout=240, params={
                    "minx": caja[0], "miny": caja[1], "maxx": caja[2], "maxy": caja[3], "date": fecha, "trackId": pista,
                    "outputFormat": "json", "beamNames": ["gt1l", "gt1r", "gt2l", "gt2r", "gt3l", "gt3r"]})
                if r.ok or espera is None:
                    break
                time.sleep(espera)
            for haz in r.json() if r.ok else []:
                for serie in haz.get("series", []):
                    if serie["data"] and any(k in serie["name"].lower() for k in ("high", "medium")):
                        q = np.array([p[:3] for p in serie["data"]], dtype=float)
                        partes.append(pd.DataFrame({"pasada": f"{fecha}_{haz['beam_name']}", "lat": q[:, 0].round(6),
                                                    "lon": q[:, 1].round(6), "h_elipsoidal": q[:, 2].round(2)}))
            print(f"  {fecha}, pista {pista}: {sum(map(len, partes)):,} fotones acumulados" + ("" if r.ok else f" (error {r.status_code})"), flush=True)
    df = pd.concat(partes, ignore_index=True).sort_values(["pasada", "lat"])
    df[df.h_elipsoidal.between(*RANGO_ELIPSOIDAL_M)].to_csv(DATOS / archivo, index=False)


def leer_fotones(archivo: str = "icesat2_atl03_ciudad.csv.gz") -> pd.DataFrame:
    """Fotones láser ICESat-2 (2018 en adelante) con la altura en metros IGN."""
    df = pd.read_csv(DATOS / archivo)
    df["z_srvn16"] = df["h_elipsoidal"] - ONDULACION_GEOIDAL_SRVN16
    df["e_utm"], df["n_utm"] = to_utm.transform(df["lon"].to_numpy(), df["lat"].to_numpy())
    return df


def cota_ign(h_puerto, y_utm):
    """Metros IGN a los que llega el río en cada punto con esa altura en el puerto."""
    return CERO_PUERTO_IGN + h_puerto + PENDIENTE_RIO_M_POR_KM * (np.asarray(y_utm) - Y_PUERTO) / 1000.0


def cota_por_video(tid: str, lon, lat) -> np.ndarray:
    """Metros IGN de los puntos cuya altura sale de un video; vacío en los demás."""
    z = np.full(len(lon), np.nan)
    if tid in ALTURA_POR_VIDEO:
        h, (lon0, lat0, lon1, lat1) = ALTURA_POR_VIDEO[tid]
        lon, lat = np.asarray(lon), np.asarray(lat)
        dentro = (lon > lon0) & (lon < lon1) & (lat > lat0) & (lat < lat1)
        z_rio = cota_ign(h, to_utm.transform(lon, lat)[1])
        z[dentro] = z_rio[dentro]
    return z


def cruces_laser(ln: sgeom.LineString, fotones: pd.DataFrame) -> list[tuple[float, float, int]]:
    """Altura del coronamiento donde lo cruza el láser: (distancia desde el inicio, metros IGN, pasadas).

    En cada cruce se mide el suelo cada 5 m y se toma lo más alto a menos de 14 m del eje. Se descarta si no sobresale
    de los costados ni llega a 57,8 m: el láser muchas veces pierde los fotones justo en un terraplén angosto."""
    x0, y0, x1, y1 = ln.buffer(45).bounds
    q = fotones[fotones.e_utm.between(x0, x1) & fotones.n_utm.between(y0, y1)]
    puntos = shapely.points(q.e_utm, q.n_utm)
    q = q.assign(d=shapely.distance(puntos, ln), s=shapely.line_locate_point(ln, puntos))
    crudos = []
    for _, pasada in q[q.d < 40].sort_values("n_utm").groupby("pasada"):
        for _, u in pasada.groupby(((pasada.n_utm.diff() > 40) | (pasada.s.diff().abs() > 80)).cumsum()):
            if len(u) < 15 or u.d.min() > 6:
                continue
            suelo = []
            for _, w in u.groupby((u.n_utm // 5).astype(int)):
                z = np.sort(w.z_srvn16.to_numpy())
                juntos = np.searchsorted(z, z + 0.4, "right") - np.arange(len(z))
                candidatos = np.flatnonzero(juntos >= max(3, 0.3 * len(z)))
                if len(z) >= 4 and len(candidatos):
                    suelo.append((np.median(z[candidatos[0]:candidatos[0] + juntos[candidatos[0]]]), w.d.min()))
            eje = [z for z, d in suelo if d < 14 and z <= CORONAMIENTO_M[1]]
            lados = [z for z, d in suelo if d > 22]
            if eje and max(eje) >= CORONAMIENTO_M[0] and (max(eje) >= 57.8 or lados and max(eje) >= min(lados) + 1.0):
                crudos.append((float(u.s[u.d.idxmin()]), float(max(eje))))
    # Pasadas a menos de 60 m entre sí miden lo mismo
    juntas: list[list[tuple[float, float]]] = []
    for c in sorted(crudos):
        if juntas and c[0] - juntas[-1][0][0] < 60:
            juntas[-1].append(c)
        else:
            juntas.append([c])
    return [(float(np.median([c[0] for c in g])), round(float(np.median([c[1] for c in g])), 2), len(g)) for g in juntas]


def perfil_defensa(tid: str, linea_wgs: list[tuple[float, float]], fotones: pd.DataFrame, paso_m: float = 20.0) -> dict:
    """Altura del coronamiento cada 20 m: láser entre cruces cercanos y, lejos de ellos, la altura supuesta."""
    ln = sgeom.LineString([to_utm.transform(x, y) for x, y in linea_wgs])
    d = np.linspace(0.0, ln.length, max(2, int(ln.length // paso_m) + 1))
    puntos = shapely.line_interpolate_point(ln, d)
    lon, lat = to_wgs.transform(shapely.get_x(puntos), shapely.get_y(puntos))
    cruces = [c for c in cruces_laser(ln, fotones) if all(abs(c[0] - s) > 40 for s in CRUCES_DESCARTADOS.get(tid, ()))]
    z, medido = cota_ign(ALTURA_SUPUESTA_M, shapely.get_y(puntos)), np.zeros(len(d), dtype=bool)
    if cruces:
        s, alturas = np.array([c[0] for c in cruces]), np.array([c[1] for c in cruces])
        medido = np.abs(d[:, None] - s[None]).min(axis=1) <= ALCANCE_PROPIO_M.get(tid, ALCANCE_CRUCE_M)
        z = np.where(medido, np.interp(d, s, alturas), z)
    if tid in SIN_CORONAMIENTO:
        z[:], medido[:] = SIN_CORONAMIENTO[tid], True
    sin_confirmar = np.zeros(len(d), dtype=bool)
    if tid == PASO_SIN_CONFIRMAR["defensa"]:
        sin_confirmar = (d >= PASO_SIN_CONFIRMAR["desde_m"]) & (d <= PASO_SIN_CONFIRMAR["hasta_m"])
        medido &= ~sin_confirmar
    desde, hasta = CIERRE_SIN_CONFIRMAR["tramos"].get(tid, (1.0, 0.0))
    en_cierre = (d >= desde) & (d <= hasta)
    return {
        "longitud_m": round(float(ln.length), 1),
        "lon": np.round(lon, 6).tolist(),
        "lat": np.round(lat, 6).tolist(),
        "z_real_reconstruida": np.round(z, 2).tolist(),
        "medido": medido.astype(int).tolist(),
        **({"sin_confirmar": sin_confirmar.astype(int).tolist()} if sin_confirmar.any() else {}),
        **({"cierre": en_cierre.astype(int).tolist()} if en_cierre.any() else {}),
        "cruces_laser": [{"a_m": round(c[0]), "z": c[1], "pasadas": c[2]} for c in cruces],
        "cresta_real_p25_m": round(float(np.percentile(z, 25)), 2),
        "cresta_real_mediana_m": round(float(np.median(z)), 2),
        "cresta_minima_m": round(float(z.min()), 2),
    }


# Lo construido difiere del plano: estos tramos se calcaron de la ortoimagen y se controlaron con el láser.
# El de San Juan incluye el terraplén nuevo hacia San Antonio, que no figura en el plano ni en OSM.
TRAZAS_IMAGEN = {
    "B4_San_Juan_Bautista": [
        (-58.2108, -26.2066), (-58.2137, -26.2076), (-58.2156, -26.2083), (-58.2160, -26.2077), (-58.2164, -26.2067), (-58.2169, -26.2055),
        (-58.2170, -26.2052), (-58.2160, -26.2048), (-58.2157, -26.2045), (-58.2161, -26.2036), (-58.2166, -26.2027), (-58.2171, -26.2019),
        (-58.2177, -26.2013), (-58.2181, -26.2014), (-58.2185, -26.2019), (-58.2191, -26.2021), (-58.2196, -26.2020), (-58.2200, -26.2017),
        (-58.2203, -26.2010), (-58.2204, -26.2000),
    ],
    "B1_norte": [(-58.15608, -26.19100), (-58.15625, -26.19000), (-58.15670, -26.18950)],
    "B10_sur": [(-58.1583, -26.1609), (-58.1592, -26.1613), (-58.1600, -26.1617), (-58.1606, -26.1621)],
    "B6_San_Antonio": [(-58.1963, -26.1573), (-58.1995, -26.1594), (-58.2003, -26.1603), (-58.2012, -26.1616), (-58.2015, -26.1622)],
    "B7_San_Juan": [
        (-58.20388, -26.16555), (-58.20455, -26.16388), (-58.20492, -26.16288), (-58.20459, -26.16221), (-58.20434, -26.16199),
        (-58.20413, -26.16173), (-58.20372, -26.16073), (-58.20343, -26.16017), (-58.20290, -26.15954), (-58.20240, -26.15895),
        (-58.20174, -26.15835), (-58.20116, -26.15810), (-58.20087, -26.15810), (-58.19951, -26.15936), (-58.19843, -26.15843),
        (-58.19728, -26.15784), (-58.19627, -26.15729), (-58.19598, -26.15800), (-58.19553, -26.15918), (-58.19503, -26.16037),
    ],
    # Terraplén de las ex vías, entre lo alto de San Antonio y el canal. No está marcado como defensa en el plano, que igual corta ahí la
    # zona inundable. El láser lo cruza solo en los primeros 150 m
    "Ex_Vias_San_Antonio": [
        (-58.20848, -26.16119), (-58.20778, -26.16131), (-58.20720, -26.16146), (-58.20671, -26.16160), (-58.20574, -26.16179),
        (-58.20480, -26.16198), (-58.20459, -26.16221),
    ],
    # El mismo terraplén del otro lado del canal, hasta la barrera de adentro de San Juan: sin medir (ver CIERRE_SIN_CONFIRMAR)
    "Ex_Vias_San_Juan": [(-58.20434, -26.16199), (-58.20320, -26.16222), (-58.20208, -26.16243), (-58.20150, -26.16250)],
    "B8_La_Floresta_Oeste": [
        (-58.18542, -26.15551), (-58.18558, -26.15492), (-58.18595, -26.15400), (-58.18620, -26.15318), (-58.18624, -26.15285),
        (-58.18608, -26.15266), (-58.18513, -26.15229), (-58.18488, -26.15189), (-58.18451, -26.15159), (-58.18430, -26.15174),
        (-58.18418, -26.15194), (-58.18316, -26.15168), (-58.18293, -26.15227), (-58.18270, -26.15282), (-58.18247, -26.15330),
        (-58.18205, -26.15419),
    ],
    "B8_La_Floresta_Este": [
        (-58.18106, -26.15416), (-58.17998, -26.15375), (-58.17891, -26.15337), (-58.17788, -26.15302), (-58.17765, -26.15309),
        (-58.17699, -26.15375), (-58.17615, -26.15443), (-58.17584, -26.15498),
    ],
}


def armar_trazas(osm: dict) -> dict:
    """Trazado de cada defensa en UTM: eje del Plano N° 5, reemplazado por OSM o la ortoimagen donde se ve mejor."""
    vias = {
        el["id"]: [to_utm.transform(p["lon"], p["lat"]) for p in el["geometry"]]
        for el in osm["elements"] if el["type"] == "way" and "geometry" in el
    }
    ejes = ejes_terraplenes()
    imagen = {k: [to_utm.transform(*p) for p in pts] for k, pts in TRAZAS_IMAGEN.items()}

    def eje(lon, lat):
        """Eje del plano más cercano a un punto."""
        p = sgeom.Point(*to_utm.transform(lon, lat))
        return min(ejes, key=lambda g: g.distance(p))

    def parte(ln, desde, hasta):
        """Tramo de un eje entre los puntos más cercanos a dos coordenadas UTM."""
        return list(substring(ln, ln.project(sgeom.Point(desde)), ln.project(sgeom.Point(hasta))).coords)

    def extremo(lon, lat):
        ln = eje(lon, lat)
        p = sgeom.Point(*to_utm.transform(lon, lat))
        return min((ln.coords[0], ln.coords[-1]), key=lambda c: p.distance(sgeom.Point(c)))

    b1_b2, b12, villa_hermosa = eje(-58.1705, -26.1955), eje(-58.2033, -26.2100), eje(-58.1757, -26.1953)
    rivadavia_sur, rivadavia_este, rivadavia_norte = vias[244427083], vias[1322819741], vias[1046912527]
    siam, b5, b9, camino = vias[1043100548], vias[1069689861], vias[452549503], vias[452549014]
    eje_b5, eje_b9 = eje(-58.2255, -26.1939), eje(-58.1746, -26.1546)
    return {
        "B5_Liborsi": ("Defensa B5 Liborsi", "Sudoeste",
                       parte(eje_b5, extremo(-58.2255, -26.1939), b5[-1]) + b5[::-1]),
        "B4_San_Juan_Bautista": ("Defensa B4 San Juan Bautista", "Sudoeste", imagen["B4_San_Juan_Bautista"]),
        "B12_Parque_Industrial": ("Defensa B12 Parque Industrial", "Sur", parte(b12, extremo(-58.2059, -26.2148), siam[0])),
        "B3_Laguna_Siam": ("Defensa B3 Laguna Siam", "Sur", siam + parte(villa_hermosa, siam[-1], extremo(-58.1757, -26.1953))),
        "B2_B1_Rivadavia": ("Defensa B2 San José Obrero – B1 Bernardino Rivadavia", "Sudeste",
                            parte(b1_b2, extremo(-58.1705, -26.195), rivadavia_sur[0]) + rivadavia_sur + rivadavia_este
                            + rivadavia_norte + imagen["B1_norte"]),
        "B11_Zambrini": ("Defensa B11 Zambrini", "Este", list(eje(-58.1664, -26.1750).coords)),
        "B10_Camino_Norte": ("Terraplén del camino a Circuito Cinco", "Noreste", camino),
        "B9_B10_San_Agustin": ("Defensa B9 Belgrano – B10 San Agustín", "Noreste",
                               parte(eje_b9, extremo(-58.1746, -26.1546), b9[0]) + b9 + imagen["B10_sur"]),
        "B8_La_Floresta_Oeste": ("Defensa B8 La Floresta (oeste)", "Norte", imagen["B8_La_Floresta_Oeste"]),
        "B8_La_Floresta_Este": ("Defensa B8 La Floresta (este)", "Norte", imagen["B8_La_Floresta_Este"]),
        "B7_San_Juan": ("Defensa B6 San Antonio – B7 San Juan", "Noroeste", imagen["B7_San_Juan"]),
        "B6_San_Antonio": ("Defensa interior San Antonio", "Noroeste", imagen["B6_San_Antonio"]),
        "Ex_Vias_San_Antonio": ("Terraplén de las ex vías, en San Antonio", "Noroeste", imagen["Ex_Vias_San_Antonio"]),
        "Ex_Vias_San_Juan": ("Terraplén de las ex vías, en San Juan", "Noroeste", imagen["Ex_Vias_San_Juan"]),
    }


def analizar_todas_las_defensas():
    print("[2B] Ejecutando auditoría altimétrica multi-fuente de todas las defensas de Formosa Capital...", flush=True)
    osm = json.loads((DATOS / "osm_formosa_ciudad_completa.json").read_text(encoding="utf-8"))
    tramos = {
        tid: {"nombre": nombre, "sector": f"Anillo Principal {zona}", "cota_oficial_m": 59.00,
              "coords": [to_wgs.transform(x, y) for x, y in pts]}
        for tid, (nombre, zona, pts) in armar_trazas(osm).items()
    }

    df_laser = leer_fotones()
    print(f"  Puntos láser ICESat-2 calibrados totales disponibles en ciudad: {len(df_laser):,}", flush=True)

    resumen_tramos, perfiles_ciudad = [], {}
    for tid, info in tramos.items():
        res = perfil_defensa(tid, info["coords"], df_laser)
        z_video = cota_por_video(tid, res["lon"], res["lat"])
        con_video = ~np.isnan(z_video)
        if con_video.any():
            z = np.where(con_video, z_video, res["z_real_reconstruida"]).round(2)
            res.update(z_real_reconstruida=z.tolist(), medido=np.where(con_video, 0, res["medido"]).tolist(), por_video=con_video.astype(int).tolist(),
                       cresta_minima_m=round(float(z.min()), 2), cresta_real_p25_m=round(float(np.percentile(z, 25)), 2),
                       cresta_real_mediana_m=round(float(np.median(z)), 2))
        # Altura del puerto a la que el agua la pasa, con la pendiente del río (3,11 cm por km hacia el norte)
        dz_remanso = PENDIENTE_RIO_M_POR_KM * (float(np.mean(to_utm.transform(res["lon"], res["lat"])[1])) - Y_PUERTO) / 1000.0
        al_puerto = [round(res[k] - CERO_PUERTO_IGN - dz_remanso, 2) for k in ("cresta_minima_m", "cresta_real_p25_m", "cresta_real_mediana_m")]
        perfiles_ciudad[tid] = {k: res[k] for k in ("lon", "lat", "z_real_reconstruida", "medido", "por_video", "sin_confirmar", "cierre", "cruces_laser") if k in res}
        resumen_tramos.append({
            "id": tid,
            "nombre": info["nombre"],
            "sector": info["sector"],
            "longitud_m": res["longitud_m"],
            "cota_oficial_m": info["cota_oficial_m"],
            "cresta_minima_m": res["cresta_minima_m"],
            "cresta_real_p25_m": res["cresta_real_p25_m"],
            "cresta_real_mediana_m": res["cresta_real_mediana_m"],
            "diferencia_vs_oficial_m": round(res["cresta_real_mediana_m"] - info["cota_oficial_m"], 2),
            "cruces_laser": len(res["cruces_laser"]),
            "largo_medido_pct": round(100 * float(np.mean(res["medido"]))),
            "altura_supuesta": bool(np.mean(res["medido"]) < 0.5),
            "h_puerto_rebalse_minima_m": al_puerto[0],
            "h_puerto_rebalse_p25_m": al_puerto[1],
            "h_puerto_rebalse_mediana_m": al_puerto[2],
        })
        print(f"  -> {tid}: {res['longitud_m']:.0f} m, {resumen_tramos[-1]['largo_medido_pct']} % medido, coronamiento "
              f"{res['cresta_minima_m']:.2f} a {max(res['z_real_reconstruida']):.2f} m IGN; cruces "
              + ", ".join(f"{c['z']:.2f} ({c['pasadas']})" for c in res["cruces_laser"]), flush=True)

    # Estaciones de bombeo: posición de su símbolo en el Plano N° 5 (en puntos del PDF)
    simbolos = {
        "B1": ("Bombeo B1 Bernardino Rivadavia", 609.0, 710.2), "B2": ("Bombeo B2 9 de Julio", 493.5, 612.0),
        "B3": ("Bombeo B3 Laguna Siam", 362.5, 604.8), "B4": ("Bombeo B4 San Juan Bautista", 210.7, 548.9),
        "B5": ("Bombeo B5 Liborsi", 196.4, 521.5), "B6": ("Descargador B6 Colluccio Norte", 371.5, 352.4),
        "B7": ("Bombeo B7 San Juan", 415.5, 312.5), "B8": ("Bombeo B8 La Floresta", 501.8, 299.4),
        "B9": ("Bombeo B9 Belgrano", 560.8, 351.8), "B10-A": ("Bombeo B10-A San Agustín 1", 593.5, 385.2),
        "B10-B": ("Bombeo B10-B San Agustín 2", 622.7, 387.0), "B11": ("Bombeo B11 Zambrini", 565.5, 479.8),
        "B12": ("Compuertas B12 Pueyrredón", 311.3, 590.0),
    }
    estaciones_bombeo = [
        {"codigo": cod, "nombre": nom, "coords": tuple(round(v, 6) for v in to_wgs.transform(*a_utm(x, y))), "sector": "Anillo Principal"}
        for cod, (nom, x, y) in simbolos.items()
    ]

    # Guardar JSON, CSV y GeoJSON para el motor hidráulico y la aplicación web
    out_json = DATOS / "auditoria_defensas_ciudad.json"
    out_json.write_text(
        json.dumps({"barreras": resumen_tramos, "estaciones_bombeo": estaciones_bombeo, "perfiles": perfiles_ciudad,
                    "paso_sin_confirmar": PASO_SIN_CONFIRMAR, "cierre_sin_confirmar": CIERRE_SIN_CONFIRMAR}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    pd.DataFrame(resumen_tramos).to_csv(DATOS / "auditoria_defensas_ciudad.csv", index=False, encoding="utf-8")

    gj_feats = []
    for row in resumen_tramos:
        tid = row["id"]
        perf = perfiles_ciudad[tid]
        coords = [[lon, lat] for lon, lat in zip(perf["lon"], perf["lat"])]
        gj_feats.append({
            "type": "Feature",
            "properties": {"tipo": "barrera", **row},
            "geometry": {"type": "LineString", "coordinates": coords},
        })
    for eb in estaciones_bombeo:
        gj_feats.append({
            "type": "Feature",
            "properties": {"tipo": "estacion_bombeo", "codigo": eb["codigo"], "nombre": eb["nombre"], "sector": eb["sector"]},
            "geometry": {"type": "Point", "coordinates": list(eb["coords"])},
        })
    (DATOS / "defensas_ciudad_wgs84.geojson").write_text(
        json.dumps({"type": "FeatureCollection", "features": gj_feats}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    # Lámina de verificación: trazas sobre el terreno
    fig, ax = plt.subplots(figsize=(11, 10), dpi=130)
    o, s, e, n = -58.245, -26.225, -58.135, -26.145
    with rasterio.open(DATOS / "dem_formosa_calibrado_srvn16.tif") as ds_dem:
        ax.imshow(ds_dem.read(1, window=rasterio.windows.from_bounds(o, s, e, n, ds_dem.transform)),
                  extent=(o, e, s, n), cmap="terrain", vmin=50.0, vmax=63.0)
    for row in resumen_tramos:
        ax.plot(perfiles_ciudad[row["id"]]["lon"], perfiles_ciudad[row["id"]]["lat"], color="#dc2626", linewidth=2.4)
    for eb in estaciones_bombeo:
        ax.plot(*eb["coords"], "s", color="#facc15", markeredgecolor="#0f172a", markersize=6)
        ax.annotate(eb["codigo"], eb["coords"], xytext=(5, 4), textcoords="offset points", fontsize=8, weight="bold")
    ax.set_aspect(1.0 / np.cos(np.radians(26.18)))
    ax.set_title("Defensas y bombas del Plano N° 5 sobre el terreno (m IGN)")
    plt.tight_layout()
    fig.savefig(DATOS / "verificacion_defensas.png")
    plt.close(fig)

    print("[2C] Auditoría completa guardada en auditoria_defensas_ciudad.json y verificacion_defensas.png.", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--analyze", action="store_true")
    args = ap.parse_args()
    if args.download:
        descargar_fotones([BBOX_LASER], "icesat2_atl03_ciudad.csv.gz")
        descargar_fotones(ALREDEDORES_LASER, "icesat2_atl03_alrededores.csv.gz")
        descargar_ortoimagen_corredor("orto_norte_b6_b11_z17.tif", (-58.215, -26.178, -58.155, -26.150), z=17)
        descargar_ortoimagen_corredor("orto_circuito_cinco_z17.tif", (-58.175, -26.157, -58.138, -26.121), z=17)
    if args.analyze:
        analizar_todas_las_defensas()
