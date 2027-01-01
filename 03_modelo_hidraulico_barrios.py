"""Fase 3: Motor hidráulico global de la Ciudad de Formosa Capital.

Ejecuta ruteo exacto 8-conexo (Dial Bucketed Dijkstra Minimax a resolución vertical de 1 cm)
sobre malla UTM Zona 21S (EPSG:32721) de todo el ejido urbano ampliado (19 km x 24,5 km),
integrando:
- Pendiente longitudinal real de aguas altas del Río Paraguay (3,11 cm/km, positiva aguas
  arriba hacia Circuito Cinco/Namqom y negativa aguas abajo hacia Laguna Oca/Villa del Carmen).
- 4 escenarios hidráulicos comparativos:
    * E2  (Por defecto): Terraplenes reales (B1–B12, trazado del Plano N° 5, OSM e imagen) y avenidas elevadas, con sus huecos y puentes.
    * E0  : Sin barreras / falla de compuertas o bombeo (topografía desnuda SRVN16 con descargadores abiertos).
    * E2B : Emergencia con flancos cerrados (evalúa exclusivamente rebalse sobre la cota física real de las barreras).
    * E3B : Anillo teórico oficial cerrado a cota nominal de diseño (59,00 m IGN = 11,70 m Puerto).
- Estadísticas completas, curvas H_puerto vs % inundado y tirante, umbral de bloqueo de drenaje
  pluvial por gravedad, punto exacto de ingreso gobernante y ruta vectorial de ingreso para cada barrio.
"""
from __future__ import annotations

from collections import deque
import json
import multiprocessing as mp
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_bounds as transform_from_bounds
from scipy.ndimage import distance_transform_edt, gaussian_filter, percentile_filter
import shapely
import shapely.geometry as sgeom

DATOS = Path(__file__).resolve().parent / "datos"

PUERTO_LAT = -26.1831944444444
PUERTO_LON = -58.1620277777778
CERO_PUERTO_IGN = 47.30
PENDIENTE_RIO_M_POR_KM = 0.0311  # 3,11 cm/km calibrada sobre 339 días de aguas altas INA (Pilcomayo-Formosa-Corrientes)
COTA_OFICIAL_DEFENSA = 59.00

# Ensamble para dar rangos en vez de una sola altura.
N_ENSAMBLE = 40
# Error de cota (1 sigma) según de dónde sale cada altura. El del terreno, 0,25 m cerca del láser y 0,40 lejos, viene del paso 01b
SIGMA_M = {"defensa_medida": 0.17, "defensa_supuesta": 0.25, "calzada_con_laser": 0.25, "cauce": 0.10, "paso_sin_confirmar": 0.12,
           "barrera_de_barrio": 0.05}  # su altura es la del río cuando entró el agua, y no una medición del terreno
ALCANCE_LASER_CALZADA_M = 300.0
CORRELACION_CELDAS = 6         # suavizado del error, ~90 m (a esa distancia los errores medidos ya se parecen poco)
CERO_PUERTO_RANGO = (47.25, 47.35)  # 47,35: agua del río según ICESat-2 (15 fechas) menos la lectura del puerto
SEMILLA_AZAR = 20261222

# Huecos del anillo que completa una calle alta, y no el terreno
TIPO_HUECO = {"Ruta 11, entre Liborsi y San Juan Bautista": "ruta", "San Juan Bautista – Parque Industrial": "avenida"}

to_utm = Transformer.from_crs("EPSG:4326", "EPSG:32721", always_xy=True)
to_wgs = Transformer.from_crs("EPSG:32721", "EPSG:4326", always_xy=True)


def construir_malla_ciudad_utm(res: float = 15.0):
    """Construye la malla UTM 21S cubriendo la totalidad del ejido ampliado de Formosa Capital
    (desde Nueva Pompeya/Villa del Carmen al sur hasta Namqom/Polo Científico al norte)."""
    west, south, east, north = 368500.0, 7090500.0, 387500.0, 7115000.0
    width = int(round((east - west) / res))
    height = int(round((north - south) / res))
    dst_transform = transform_from_bounds(west, south, east, north, width, height)

    # Terreno ya corregido con el láser, en esta misma malla (paso 01b)
    with rasterio.open(DATOS / "utm_terreno_laser.tif") as src:
        dem_utm = src.read(1)
        assert dem_utm.shape == (height, width) and src.transform.almost_equals(dst_transform), "rehacer el paso 01b"

    return dem_utm, dst_transform, (west, south, east, north), res


def calcular_campo_remanso_2d(bounds: tuple[float, float, float, float], shape: tuple[int, int]) -> np.ndarray:
    """Calcula ΔZ_remanso(r, c) proyectando cada celda sobre el eje Norte-Sur / talweg del Río Paraguay
    respecto de la latitud UTM del hidrómetro del Puerto de Formosa (+ aguas arriba al Norte, - aguas abajo al Sur)."""
    west, south, east, north = bounds
    H, W = shape
    _, n_puerto = to_utm.transform(PUERTO_LON, PUERTO_LAT)
    ys = np.linspace(north - 0.5 * (north - south) / H, south + 0.5 * (north - south) / H, H, dtype=np.float32)
    # Distancia longitudinal en km respecto del Puerto de Formosa (positiva hacia el Norte aguas arriba)
    dy_km = (ys - float(n_puerto)) / 1000.0
    dz_1d = (dy_km * PENDIENTE_RIO_M_POR_KM).astype(np.float32)
    return np.broadcast_to(dz_1d[:, None], (H, W)).copy()


MECANISMO_CIERRE = "por el canal que corta las ex vías, si lo que lo cierra no alcanza"
ANTES_DEL_CIERRE = {"San Juan": "primero por San Juan 1 y después "}  # la parte que se moja antes, por otro lado


def con_cierre(z: np.ndarray, cierre: dict, h_puerto: float) -> np.ndarray:
    """La misma superficie con el cierre sin confirmar a la altura h_puerto (m del puerto)."""
    return np.where(cierre["mascara"], np.maximum(cierre["terreno"], CERO_PUERTO_IGN + h_puerto + cierre["dz"]), z).astype(np.float32)


def construir_escenarios_ciudad(dem_utm: np.ndarray, dst_transform, bounds, res: float):
    """Construye las superficies de obstáculo hidráulico Z_obstaculo(r, c) para los 4 escenarios
    y la máscara de semilla activa del Río Paraguay."""
    west, south, east, north = bounds
    H, W = dem_utm.shape
    aud = json.loads((DATOS / "auditoria_defensas_ciudad.json").read_text(encoding="utf-8"))
    dz = calcular_campo_remanso_2d(bounds, (H, W))
    with rasterio.open(DATOS / "utm_error_terreno.tif") as src:
        sigma = src.read(1).astype(np.float32) / 100.0

    def linea(*puntos, ancho):
        return sgeom.LineString([to_utm.transform(lon, lat) for lon, lat in puntos]).buffer(ancho)

    def to_mask(geoms):
        valid = [g for g in geoms if g is not None and not g.is_empty]
        if not valid:
            return np.zeros((H, W), dtype=bool)
        return rasterize([(g, 1) for g in valid], out_shape=(H, W), transform=dst_transform, fill=0, dtype=np.uint8).astype(bool)

    # 1. Terraplenes reales: Plano N° 5 y OpenStreetMap (armados en el paso 02)
    trazas = {tid: list(zip(p["lon"], p["lat"])) for tid, p in aud["perfiles"].items()}
    mask_barreras_reales = to_mask([linea(*t, ancho=26.0) for t in trazas.values()])

    av = json.loads((DATOS / "avenidas_elevadas.json").read_text(encoding="utf-8"))

    # 2. Cauces que pasan por debajo de rutas o avenidas (el modelo de terreno los muestra tapados)
    mask_cauces_puentes = to_mask([
        linea(*c, ancho=20.0) for p in av["pasos"] for c in p["cauces"]
    ])
    # La Av. Ribereña es terraplén salvo en el puente del riacho
    mask_barreras_reales &= ~to_mask([linea(*c, ancho=20.0) for p in av["pasos"] if p["avenida"] == "ribereña" for c in p["cauces"]])
    dem_base = dem_utm.copy()
    dem_base = np.where(mask_cauces_puentes, np.minimum(dem_base, np.float32(53.20)), dem_base)

    # 2B. Calzada de todas las avenidas (paso 02b): frena el agua salvo en viaductos, puentes, alcantarillas y pasos bajo nivel
    mask_pasos = to_mask([linea(*ln, ancho=30.0 if p["tipo"] == "viaducto" else 14.0) for p in av["pasos"] if p["tipo"] != "puente" or not p["cauces"] for ln in p["lineas"]])
    dem_base = np.where(mask_pasos, np.minimum(dem_base, percentile_filter(dem_base, 25, size=9)), dem_base)
    # Cada celda lleva la altura de la calzada que le pasa por encima, y no la del punto más cercano: al lado de la
    # Circunvalación y de Gutnisky corren colectoras más bajas, que dejaban huecos falsos en la calzada alta
    cota_av, av_medida = np.zeros((H, W), dtype=np.float32), np.zeros((H, W), dtype=bool)
    for t in [t for a in av["avenidas"] for t in a["tramos"]] + av["calzadas"]:
        xy = np.column_stack(to_utm.transform(t["lon"], t["lat"]))
        eje = sgeom.LineString(xy)
        r, c = np.nonzero(to_mask([eje.buffer(13.0)]))
        s = shapely.line_locate_point(eje, shapely.points(west + (c + 0.5) * res, north - (r + 0.5) * res))
        d = np.append(0.0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T)))
        z = np.interp(s, d, t["z"])
        con_laser = d[np.array(t["laser"], dtype=bool)]
        gana = z > cota_av[r, c]
        r, c = r[gana], c[gana]
        cota_av[r, c] = z[gana]
        av_medida[r, c] = np.abs(s[gana, None] - con_laser[None]).min(axis=1, initial=np.inf) < ALCANCE_LASER_CALZADA_M
    mask_avenidas = (cota_av > 0) & ~(mask_pasos | mask_cauces_puentes)
    sigma[mask_avenidas & av_medida] = SIGMA_M["calzada_con_laser"]
    dem_calles = np.where(mask_avenidas, np.maximum(dem_base, cota_av), dem_base).astype(np.float32)
    # Barreras de barrio que no están en el plano (paso 02b)
    mask_barrio = np.zeros((H, W), dtype=bool)
    for b in av["barreras_de_barrio"]:
        m = to_mask([linea(*b["linea"], ancho=13.0)]) & ~mask_barreras_reales
        cota = CERO_PUERTO_IGN + b["h_puerto"] + dz
        sigma[m & (dem_calles < cota)] = SIGMA_M["barrera_de_barrio"]
        dem_calles[m] = np.maximum(dem_calles, cota)[m]
        mask_barrio |= m

    # 3. Cierre de los huecos del anillo, para los escenarios E2B y E3B
    def punta(tid, i):
        return trazas[tid][i]

    huecos = [
        ("Lado oeste, entre Liborsi y San Antonio", punta("B5_Liborsi", 0), (-58.2285, -26.1835), (-58.2285, -26.1680), (-58.2150, -26.1660),
         punta("Ex_Vias_San_Antonio", 0)),
        ("Ruta 11, entre Liborsi y San Juan Bautista", punta("B5_Liborsi", -1), punta("B4_San_Juan_Bautista", -1)),
        ("San Juan Bautista – Parque Industrial", punta("B4_San_Juan_Bautista", 0), (-58.20913, -26.20614), (-58.20830, -26.20819),
         (-58.20673, -26.21219), (-58.20572, -26.21483), punta("B12_Parque_Industrial", 0)),  # por la Av. Avellaneda
        ("Bañado entre Villa Hermosa y San José Obrero", punta("B3_Laguna_Siam", -1), punta("B2_B1_Rivadavia", 0)),
        ("Costanera, entre 9 de Julio y Zambrini", punta("B2_B1_Rivadavia", -1), (-58.1600, -26.1885), (-58.1645, -26.1845),
         (-58.1660, -26.1800), punta("B11_Zambrini", -1)),
        ("Zambrini – Av. Ribereña", punta("B11_Zambrini", 0), punta("B10_Camino_Norte", 0)),
        ("San Agustín – La Floresta", punta("B9_B10_San_Agustin", 0), punta("B8_La_Floresta_Este", -1)),
        ("La Floresta, al norte", punta("B8_La_Floresta_Este", 0), punta("B8_La_Floresta_Oeste", -1)),
        ("La Floresta – San Juan", punta("B8_La_Floresta_Oeste", 0), punta("B7_San_Juan", -1)),
    ]
    mask_cierres_flancos = to_mask([linea(*puntos, ancho=32.0) for _, *puntos in huecos])

    # 4. Interpolar cota física real estación por estación sobre las barreras desde auditoria_defensas_ciudad.json
    idx_real, idx_medida, idx_paso = (np.zeros((H, W), dtype=np.float32) for _ in range(3))
    for perf in aud["perfiles"].values():
        for lon, lat, zr, medida, paso in zip(perf["lon"], perf["lat"], perf["z_real_reconstruida"], perf["medido"], perf.get("sin_confirmar", [0] * len(perf["lon"]))):
            e, n = to_utm.transform(lon, lat)
            c = int((e - west) / res)
            r = int((north - n) / res)
            if 0 <= r < H and 0 <= c < W:
                idx_real[r, c] = max(idx_real[r, c], zr)
                idx_medida[r, c], idx_paso[r, c] = medida, paso
    _, nearest_idx = distance_transform_edt(idx_real == 0, return_indices=True)
    cota_real_interp = np.maximum(dem_base, idx_real[nearest_idx[0], nearest_idx[1]]).astype(np.float32)
    sigma[mask_barreras_reales] = np.where(idx_medida[nearest_idx[0], nearest_idx[1]], SIGMA_M["defensa_medida"], SIGMA_M["defensa_supuesta"])[mask_barreras_reales]
    mask_paso = mask_barreras_reales & (idx_paso[nearest_idx[0], nearest_idx[1]] > 0)
    # El canal que corta las ex vías, su borde y el tramo que sigue: algo los cierra, a una altura que solo se conoce dentro de un rango
    cierre = aud["cierre_sin_confirmar"]
    antes, despues = cierre["cruce"]
    mask_cierre = to_mask([linea(trazas[antes][-1], trazas[despues][0], ancho=26.0)] + [
        linea(*[q for q, c in zip(trazas[tid], aud["perfiles"][tid]["cierre"]) if c], ancho=26.0) for tid in cierre["tramos"]])
    cierre = {**cierre, "mascara": mask_cierre, "terreno": dem_base, "dz": dz}

    # Escenario E0: Sin barreras / Falla de compuertas y bombeo (topografía natural desnuda SRVN16)
    dem_E0 = dem_base.copy()

    # Escenario E2: Real Multi-Fuente (Barreras físicas reales construidas + barranca natural Centro + flancos reales sin barrera)
    dem_E2 = np.where(mask_barreras_reales, cota_real_interp, dem_calles).astype(np.float32)

    # Escenario E2B: Solo rebalse de barreras reales (flancos abiertos cerrados con ataguías a 59,60 m en emergencia)
    dem_E2B = np.where(mask_cierres_flancos & (~mask_barreras_reales), np.maximum(dem_E2, np.float32(59.60)), dem_E2).astype(np.float32)

    # Escenario E3B: Anillo oficial cerrado a cota nominal 59,00 m IGN (11,70 m Puerto)
    dem_E3B = np.where(
        mask_barreras_reales | mask_cierres_flancos,
        np.maximum(dem_calles, np.float32(COTA_OFICIAL_DEFENSA)),
        dem_calles,
    ).astype(np.float32)

    # Variante del E2 con la explanada del puerto de cargas abierta, a la altura que midió el láser (paso 02)
    cota_paso = np.maximum(dem_base, CERO_PUERTO_IGN + aud["paso_sin_confirmar"]["h_puerto"] + dz)
    dem_E2 = con_cierre(dem_E2, cierre, (cierre["h_min"] + cierre["h_max"]) / 2)
    dem_E2_paso = np.where(mask_paso, cota_paso, dem_E2).astype(np.float32)

    # Cauces que el terreno muestra tapados: quedan abiertos en todos los escenarios, también donde los cruza una calle
    mask_cauces = np.zeros((H, W), dtype=bool)
    for cauce in av["cauces_abiertos"]:
        m = rasterize([(linea(*cauce["linea"], ancho=6.0), 1)], out_shape=(H, W), transform=dst_transform, fill=0, dtype=np.uint8, all_touched=True).astype(bool)
        mask_cauces |= m
        for z in (dem_base, dem_E0, dem_E2, dem_E2B, dem_E3B, dem_E2_paso):
            z[m] = np.minimum(z, CERO_PUERTO_IGN + cauce["h_fondo"] + dz)[m]
    sigma[mask_cauces] = SIGMA_M["cauce"]

    # 5. Semilla hidráulica del cauce principal activo del Río Paraguay a lo largo de todo el borde oriental
    eje_rio_wgs = [
        (-58.118, -26.060), (-58.123, -26.095), (-58.129, -26.130),
        (-58.136, -26.155), (-58.151, -26.176), (-58.156, -26.185),
        (-58.148, -26.198), (-58.140, -26.212), (-58.146, -26.235),
        (-58.163, -26.260), (-58.174, -26.305),
    ]
    cauce_activo_geom = sgeom.LineString([to_utm.transform(x, y) for x, y in eje_rio_wgs]).buffer(320.0)
    # Altura del puerto (cm) desde la que el agua entra por cada celda: el cauce, siempre; 0, por ahí no entra
    seed_rio = np.where(to_mask([cauce_activo_geom]) & (dem_base <= 53.30), 400, 0).astype(np.int32)
    # Bañados que se juntan con el río afuera de la malla: el agua llega por el borde
    for entrada in av["entradas_por_borde"]:
        borde = rasterize([(linea(*entrada["linea"], ancho=6.0), 1)], out_shape=(H, W), transform=dst_transform, fill=0, dtype=np.uint8).astype(bool)
        seed_rio[borde & (seed_rio == 0)] = round(entrada["h_entrada"] * 100)

    escenarios = {
        "E2": dem_E2,
        "E0": dem_E0,
        "E2B": dem_E2B,
        "E3B": dem_E3B,
    }
    paso = {**aud["paso_sin_confirmar"], "z": dem_E2_paso, "mascara": mask_paso}
    return dem_base, escenarios, seed_rio, mask_barreras_reales, mask_avenidas, mask_barrio, mask_cauces, sigma, huecos, av["pasos"], paso, cierre


def resolver_minimax_dial_1cm(h_req: np.ndarray, semilla: np.ndarray):
    """Algoritmo exacto de Dial (Dijkstra Minimax por cubetas enteras de 1 cm entre 4,00 m y 15,00 m)
    sobre malla 8-conexa. Complejidad O(N) lineal sin sobrecosto logarítmico de heap. `semilla` dice desde qué altura del
    puerto (cm) entra el río por cada celda: 400 en el cauce, más en una entrada por el borde y 0 en el resto.
    Devuelve:
      - h_crit_m (float32, H x W): altura crítica exacta en el Puerto de Formosa (m).
      - ctrl_idx (int32, H x W): índice plano (r*W + c) del punto gobernante / cuello de botella donde
        se alcanzó el máximo hidráulico a lo largo de la ruta óptima desde el Río Paraguay.
      - parent_idx (int32, H x W): padre en el árbol óptimo para reconstruir la ruta vectorial de ingreso.
    """
    H, W = h_req.shape
    N = H * W
    MIN_CM = 400   # 4,00 m Puerto
    MAX_CM = 1500  # 15,00 m Puerto
    NB = MAX_CM - MIN_CM + 1
    INF_CM = 30000

    req_cm = np.clip(np.rint(h_req * 100.0).astype(np.int32), MIN_CM, MAX_CM).ravel()
    dist_cm = np.full(N, INF_CM, dtype=np.int32)
    ctrl_idx = np.full(N, -1, dtype=np.int32)
    parent_idx = np.full(N, -1, dtype=np.int32)

    buckets = [deque() for _ in range(NB)]

    # Sembrar exclusivamente la frontera activa del cauce (celdas semilla que tocan celdas no-semilla)
    seed_mask = semilla == MIN_CM
    seed_flat = np.flatnonzero(seed_mask.ravel())
    dist_cm[seed_flat] = MIN_CM
    ctrl_idx[seed_flat] = seed_flat

    # Identificar borde de la semilla para no encolar interior del río innecesariamente
    eroded = (
        seed_mask
        & np.roll(seed_mask, 1, axis=0) & np.roll(seed_mask, -1, axis=0)
        & np.roll(seed_mask, 1, axis=1) & np.roll(seed_mask, -1, axis=1)
    )
    frontera_seed = np.flatnonzero((seed_mask & (~eroded)).ravel())
    buckets[0].extend(frontera_seed.tolist())
    for i in np.flatnonzero(semilla > MIN_CM).tolist():
        dist_cm[i] = max(semilla.flat[i], req_cm[i])
        ctrl_idx[i] = i
        buckets[dist_cm[i] - MIN_CM].append(i)

    # Pre-calcular desplazamientos 8-conexos cuidando bordes izquierdo/derecho
    req_list = req_cm.tolist()
    dist_list = dist_cm.tolist()
    ctrl_list = ctrl_idx.tolist()
    par_list = parent_idx.tolist()

    W_loc = W
    N_loc = N

    for b in range(NB):
        cur_val = MIN_CM + b
        q = buckets[b]
        while q:
            u = q.popleft()
            if dist_list[u] < cur_val:
                continue
            cu = u % W_loc
            ctrl_u = ctrl_list[u]

            # 8 vecinos desenrollados para máxima velocidad en CPython
            # Fila superior
            if u >= W_loc:
                v = u - W_loc
                nd = cur_val if cur_val >= req_list[v] else req_list[v]
                if nd < dist_list[v]:
                    dist_list[v] = nd
                    par_list[v] = u
                    ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                    buckets[nd - MIN_CM].append(v)
                if cu > 0:
                    v = u - W_loc - 1
                    nd = cur_val if cur_val >= req_list[v] else req_list[v]
                    if nd < dist_list[v]:
                        dist_list[v] = nd
                        par_list[v] = u
                        ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                        buckets[nd - MIN_CM].append(v)
                if cu < W_loc - 1:
                    v = u - W_loc + 1
                    nd = cur_val if cur_val >= req_list[v] else req_list[v]
                    if nd < dist_list[v]:
                        dist_list[v] = nd
                        par_list[v] = u
                        ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                        buckets[nd - MIN_CM].append(v)

            # Misma fila
            if cu > 0:
                v = u - 1
                nd = cur_val if cur_val >= req_list[v] else req_list[v]
                if nd < dist_list[v]:
                    dist_list[v] = nd
                    par_list[v] = u
                    ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                    buckets[nd - MIN_CM].append(v)
            if cu < W_loc - 1:
                v = u + 1
                nd = cur_val if cur_val >= req_list[v] else req_list[v]
                if nd < dist_list[v]:
                    dist_list[v] = nd
                    par_list[v] = u
                    ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                    buckets[nd - MIN_CM].append(v)

            # Fila inferior
            if u < N_loc - W_loc:
                v = u + W_loc
                nd = cur_val if cur_val >= req_list[v] else req_list[v]
                if nd < dist_list[v]:
                    dist_list[v] = nd
                    par_list[v] = u
                    ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                    buckets[nd - MIN_CM].append(v)
                if cu > 0:
                    v = u + W_loc - 1
                    nd = cur_val if cur_val >= req_list[v] else req_list[v]
                    if nd < dist_list[v]:
                        dist_list[v] = nd
                        par_list[v] = u
                        ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                        buckets[nd - MIN_CM].append(v)
                if cu < W_loc - 1:
                    v = u + W_loc + 1
                    nd = cur_val if cur_val >= req_list[v] else req_list[v]
                    if nd < dist_list[v]:
                        dist_list[v] = nd
                        par_list[v] = u
                        ctrl_list[v] = ctrl_u if cur_val >= req_list[v] else v
                        buckets[nd - MIN_CM].append(v)

    h_crit_m = (np.asarray(dist_list, dtype=np.float32).reshape(H, W)) / 100.0
    ctrl_arr = np.asarray(ctrl_list, dtype=np.int32).reshape(H, W)
    par_arr = np.asarray(par_list, dtype=np.int32).reshape(H, W)
    return h_crit_m, ctrl_arr, par_arr


_ENS: dict = {}


def _miembro_ensamble(k: int) -> dict:
    """Un miembro: error de cota correlacionado en el espacio + cero de escala dentro de su rango.

    En los miembros impares, el paso sin confirmar del escenario actual está abierto. La altura del cierre sin confirmar se reparte
    pareja en su rango, una por miembro: al azar, con 40 miembros, el borde del rango cambiaría unos 10 cm de un sorteo a otro."""
    rng = np.random.default_rng(SEMILLA_AZAR + k)
    forma = _ENS["seed"].shape
    ruido = gaussian_filter(rng.standard_normal(forma), CORRELACION_CELDAS)
    ruido = (ruido / ruido.std()).astype(np.float32)
    cero = rng.uniform(*CERO_PUERTO_RANGO)
    paso = _ENS["paso"]
    salida = {}
    for esc, z_obs in _ENS["escenarios"].items():
        sigma = _ENS["sigma"]
        if esc == "E2" and k % 2:
            z_obs, sigma = paso["z"], np.where(paso["mascara"], np.float32(SIGMA_M["paso_sin_confirmar"]), sigma)
        if esc == "E2":
            cierre = _ENS["cierre"]
            z_obs = con_cierre(z_obs, cierre, cierre["h_min"] + (cierre["h_max"] - cierre["h_min"]) * (_ENS["turno"][k] + 0.5) / N_ENSAMBLE)
            sigma = np.where(cierre["mascara"], np.float32(0.0), sigma)
        hc, _, _ = resolver_minimax_dial_1cm(z_obs + ruido * sigma - np.float32(cero) - _ENS["dz"], _ENS["seed"])
        hc = hc.ravel()
        salida[esc] = {bid: np.percentile(hc[idx], [5, 50]) for bid, idx in _ENS["pix"].items() if len(idx)}
    return salida


def calcular_rangos(escenarios, seed_rio, dz_remanso, pix_por_barrio, sigma, paso, cierre) -> dict:
    """Rango 10-90 % de la altura del puerto a la que empieza (5 % del área) y llega a la mitad de cada barrio."""
    _ENS.update(escenarios=escenarios, seed=seed_rio, dz=dz_remanso, pix=pix_por_barrio, sigma=sigma, paso=paso, cierre=cierre,
                turno=np.random.default_rng(SEMILLA_AZAR).permutation(N_ENSAMBLE))
    if "fork" in mp.get_all_start_methods():
        with mp.get_context("fork").Pool(min(4, os.cpu_count() or 1)) as pool:
            miembros = pool.map(_miembro_ensamble, range(N_ENSAMBLE), chunksize=1)
    else:  # Windows: en serie, unos 12 minutos
        miembros = [_miembro_ensamble(k) for k in range(N_ENSAMBLE)]
    rangos = {}
    for esc in escenarios:
        rangos[esc] = {}
        for bid in miembros[0][esc]:
            v = np.array([m[esc][bid] for m in miembros])
            q = np.percentile(v, [10, 90], axis=0)
            rangos[esc][bid] = {
                "h_inicio_bajo": round(float(q[0, 0]), 2), "h_inicio_alto": round(float(q[1, 0]), 2),
                "h_50_bajo": round(float(q[0, 1]), 2), "h_50_alto": round(float(q[1, 1]), 2),
            }
    return rangos


def clasificar_mecanismo_ingreso(es_barrera: bool, es_avenida: bool, es_de_barrio: bool, sector_barrio: str) -> str:
    if sector_barrio == "Ribereño Extramuros":
        return "directo desde el río: está fuera de las defensas"
    if es_barrera:
        return "por encima de la defensa"
    if es_de_barrio:
        return "por la barrera del barrio"
    return "por encima de una avenida" if es_avenida else "por terreno sin defensa"


def reconstruir_ruta_wgs84(target_flat: int, par_flat: np.ndarray, W: int, west: float, north: float, res: float, paso_simpl: int = 8) -> list[list[float]]:
    pts = []
    cur = int(target_flat)
    guard = 0
    while cur != -1 and guard < 25000:
        r, c = divmod(cur, W)
        e = west + (c + 0.5) * res
        n = north - (r + 0.5) * res
        pts.append((e, n))
        cur = int(par_flat[cur])
        guard += 1
    pts.reverse()
    if len(pts) <= 2:
        return []
    # Submuestrear y simplificar para peso mínimo en móvil
    sel = pts[::paso_simpl]
    if sel[-1] != pts[-1]:
        sel.append(pts[-1])
    ln = sgeom.LineString(sel).simplify(22.0, preserve_topology=False)
    coords = np.array(ln.coords)
    lons, lats = to_wgs.transform(coords[:, 0], coords[:, 1])
    return [[round(float(x), 5), round(float(y), 5)] for x, y in zip(lons, lats)]


def _caso_punto_debil(k: int):
    """Alturas críticas con y sin un hueco (o paso), dejando todo lo demás igual."""
    abierto, cerrado = _ENS["casos"][k]
    ha, _, _ = resolver_minimax_dial_1cm(abierto - CERO_PUERTO_IGN - _ENS["dz"], _ENS["seed"])
    hc, _, _ = resolver_minimax_dial_1cm(cerrado - CERO_PUERTO_IGN - _ENS["dz"], _ENS["seed"])
    return ha, hc


def calcular_puntos_debiles(escenarios, seed_rio, dz_remanso, mask_barreras, huecos, pasos, paso, pix_por_barrio, nombres, bounds, transform, res) -> list[dict]:
    """Por qué cortes entraría el río y desde qué altura del puerto.

    Huecos de la defensa: se abre uno solo, con los demás cerrados. Pasos bajo avenidas: se cierra uno solo, con el
    resto como está. Paso sin confirmar: se abre, con el resto como está. Se informa el corte solo si cambia al menos 3 hectáreas."""
    west, _, _, north = bounds
    H, W = seed_rio.shape

    def mascara(lineas, ancho):
        geoms = [(sgeom.LineString([to_utm.transform(*q) for q in ln]).buffer(ancho), 1) for ln in lineas]
        return rasterize(geoms, out_shape=(H, W), transform=transform, fill=0, dtype=np.uint8).astype(bool)

    fichas, casos = [], []
    for nombre, *puntos in huecos:
        m = mascara([puntos], 45.0) & ~mask_barreras
        fichas.append({"tipo": TIPO_HUECO.get(nombre, "hueco"), "nombre": nombre, "linea": [[round(float(x), 6), round(float(y), 6)] for x, y in puntos]})
        casos.append((np.where(m, escenarios["E2"], escenarios["E2B"]), escenarios["E2B"]))
    for p in pasos:
        cerrado = np.where(mascara(p["lineas"], 45.0), np.maximum(escenarios["E2"], np.float32(60.5)), escenarios["E2"])
        fichas.append({"tipo": p["tipo"], "nombre": p["nombre"], "cauce": p.get("cauce"), "lon": p["centro"][0], "lat": p["centro"][1]})
        casos.append((escenarios["E2"], cerrado))
    f, c = (np.median(v) for v in np.nonzero(paso["mascara"]))
    lon, lat = to_wgs.transform(west + (c + 0.5) * res, north - (f + 0.5) * res)
    fichas.append({"tipo": "sin confirmar", "nombre": paso["nombre"], "lon": round(float(lon), 6), "lat": round(float(lat), 6)})
    casos.append((paso["z"], escenarios["E2"]))
    _ENS.update(casos=casos, seed=seed_rio, dz=dz_remanso)
    if "fork" in mp.get_all_start_methods():
        with mp.get_context("fork").Pool(min(4, os.cpu_count() or 1)) as pool:
            res_casos = pool.map(_caso_punto_debil, range(len(casos)), chunksize=1)
    else:
        res_casos = [_caso_punto_debil(k) for k in range(len(casos))]

    celdas_min = int(round(30000.0 / res**2))
    h_req = escenarios["E2"] - CERO_PUERTO_IGN - dz_remanso
    salida = []
    for ficha, (ha, hc) in zip(fichas, res_casos):
        cambia = (hc - ha > 0.05) & ~mask_barreras
        if cambia.sum() < celdas_min:
            print(f"  {ficha['tipo']}: {ficha['nombre']} no cambia el resultado", flush=True)
            continue
        ficha["h_entrada"] = round(float(np.sort(ha[cambia])[celdas_min - 1]), 2)
        ficha["ha"] = int(round(cambia.sum() * res**2 / 10000.0))
        if "linea" in ficha:  # el marcador va donde el agua pasa primero: en el punto más bajo del hueco al que llega
            ln = sgeom.LineString([to_utm.transform(*q) for q in ficha["linea"]])
            pts = [ln.interpolate(s) for s in np.arange(0.0, ln.length + 1, res)]
            rc = [(int((north - q.y) / res), int((q.x - west) / res)) for q in pts]
            libres = [(ha[r, c], h_req[r, c], q) for (r, c), q in zip(rc, pts) if not mask_barreras[r, c]] or [(0.0, 0.0, pts[len(pts) // 2])]
            q = min(libres, key=lambda v: v[:2])[2]
            lon, lat = to_wgs.transform(q.x, q.y)
            ficha.update(lon=round(float(lon), 6), lat=round(float(lat), 6))
        afectados = []
        for bid, idx in pix_por_barrio.items():
            if len(idx):
                a, c = np.percentile(ha.ravel()[idx], 5), np.percentile(hc.ravel()[idx], 5)
                if c - a > 0.10:
                    afectados.append((float(a), nombres[bid]))
        ficha["barrios"] = [n for _, n in sorted(afectados)]
        salida.append(ficha)
        print(f"  {ficha['tipo']}: {ficha['nombre']} desde {ficha['h_entrada']:.2f} m, {ficha['ha']} ha, {len(afectados)} barrios: {', '.join(ficha['barrios'][:5])}", flush=True)
    return sorted(salida, key=lambda f: f["h_entrada"])


def calcular_entradas(h_crit, ctrl, z_rel, barrios_grid, mask_barreras, mask_avenidas, mask_barrio, mask_cierre, nombres, west, north, res) -> list[dict]:
    """Pasos por donde el agua entra a terreno más bajo ocupado por barrios.

    Cada celda tiene un punto gobernante: el más alto del camino que recorre el agua. Cuando gobierna un terreno más
    bajo que él, es un umbral: al superarlo se llena todo lo que hay detrás. Se juntan los vecinos (350 m y 15 cm) y
    quedan los que llenan al menos 3 hectáreas de barrio y están a menos de 600 m de esa parte del barrio. El cierre sin confirmar
    no se informa como entrada: no se sabe en qué lugar está ni a qué altura."""
    H, W = h_crit.shape
    h, c, b = h_crit.ravel(), ctrl.ravel(), barrios_grid.ravel()
    detras = np.flatnonzero((b > 0) & ~mask_barreras.ravel() & (c != np.arange(h.size)) & (h - z_rel.ravel() > 0.15) & (h < 13.0))
    entradas = []
    umbrales, inverso, cuenta = np.unique(c[detras], return_inverse=True, return_counts=True)
    for i in np.argsort(-cuenta):
        r, k = divmod(int(umbrales[i]), W)
        fr, fk = np.divmod(detras[inverso == i], W)
        if np.hypot(fr - r, fk - k).min() * res > 600:
            continue
        por_barrio = np.bincount(b[detras[inverso == i]]) if cuenta[i] * res**2 > 2000 else np.zeros(1, int)
        cerca = next((e for e in entradas if np.hypot(e["r"] - r, e["k"] - k) * res < 350 and abs(e["h"] - h[umbrales[i]]) < 0.15), None)
        if cerca is None:
            entradas.append(cerca := {"r": r, "k": k, "h": float(h[umbrales[i]]), "celdas": np.zeros(b.max() + 1, int)})
        cerca["celdas"][:len(por_barrio)] += por_barrio
    salida = []
    for e in sorted(entradas, key=lambda e: e["h"]):
        ha = e["celdas"] * res**2 / 10000.0
        if ha.sum() < 3.0 or mask_cierre[e["r"], e["k"]]:
            continue
        lon, lat = to_wgs.transform(west + (e["k"] + 0.5) * res, north - (e["r"] + 0.5) * res)
        salida.append({
            "tipo": "defensa" if mask_barreras[e["r"], e["k"]] else "barrera de barrio" if mask_barrio[e["r"], e["k"]] else "calle" if mask_avenidas[e["r"], e["k"]] else "terreno",
            "lon": round(float(lon), 5), "lat": round(float(lat), 5), "h_entrada": round(e["h"], 2), "ha": round(float(ha.sum()), 1),
            "barrios": [nombres[int(j)] for j in np.argsort(-ha) if ha[j] >= max(1.0, 0.05 * ha.sum())],
        })
    return salida


def ejecutar_modelo_completo():
    t0 = time.time()
    print("[3A] Construyendo malla UTM 21S de ciudad completa (res = 15 m)...", flush=True)
    dem_base, escenarios, seed_rio, mask_barreras_reales, mask_avenidas, mask_barrio, mask_cauces, sigma, huecos, pasos, paso, cierre = construir_escenarios_ciudad(
        *construir_malla_ciudad_utm(res=15.0)
    )
    # Re-obtener transform y bounds limpios
    _, dst_transform, bounds, res = construir_malla_ciudad_utm(res=15.0)
    west, south, east, north = bounds
    H, W = dem_base.shape
    dz_remanso = calcular_campo_remanso_2d(bounds, (H, W))
    print(f"  Malla UTM: {W} x {H} = {H*W:,} celdas | Celdas semilla Río Paraguay: {int((seed_rio == 400).sum()):,}", flush=True)

    # Guardar terreno relativo Z_rel = Z_terreno - 47.30 - ΔZ_remanso (para cálculo exacto del tirante d = H - Z_rel)
    z_rel_terreno = (dem_base - CERO_PUERTO_IGN - dz_remanso).astype(np.float32)

    # Rasterizar los barrios sobre la malla UTM para estadísticas vectorizadas ultrarrápidas
    barrios_gj = json.loads((DATOS / "barrios_formosa_capital.geojson").read_text(encoding="utf-8"))
    shapes_utm = []
    for f in barrios_gj["features"]:
        bid = int(f["properties"]["id"])
        g_wgs = sgeom.shape(f["geometry"])
        if g_wgs.geom_type == "Polygon":
            ext = np.array(g_wgs.exterior.coords)
            eu, nu = to_utm.transform(ext[:, 0], ext[:, 1])
            g_u = sgeom.Polygon(np.column_stack([eu, nu]))
        else:
            partes = []
            for pl in g_wgs.geoms:
                ext = np.array(pl.exterior.coords)
                eu, nu = to_utm.transform(ext[:, 0], ext[:, 1])
                partes.append(sgeom.Polygon(np.column_stack([eu, nu])))
            g_u = sgeom.MultiPolygon(partes)
        shapes_utm.append((g_u, bid))

    barrio_id_grid = rasterize(shapes_utm, out_shape=(H, W), transform=dst_transform, fill=0, dtype=np.int32)

    # Pre-indexar píxeles interiores de cada barrio (sin los cauces, que siempre tienen agua, ni el talud húmedo sobre la propia línea de
    # barrera en barrios defendidos)
    barrera_flat = mask_barreras_reales.ravel()
    avenida_flat = mask_avenidas.ravel()
    pix_por_barrio = {}
    for f in barrios_gj["features"]:
        bid = int(f["properties"]["id"])
        sec = f["properties"]["sector"]
        if sec in ("Anillo Principal (B1–B12)", "Circuito Cinco"):
            idx = np.flatnonzero((barrio_id_grid.ravel() == bid) & (~barrera_flat))
            if len(idx) < 5:
                idx = np.flatnonzero(barrio_id_grid.ravel() == bid)
        else:
            idx = np.flatnonzero(barrio_id_grid.ravel() == bid)
        pix_por_barrio[bid] = idx[~mask_cauces.ravel()[idx]]

    nombres = {int(f["properties"]["id"]): f["properties"]["nombre"] for f in barrios_gj["features"]}
    resultados_hcrit = {}
    metricas_escenarios = {}
    entradas = {}
    rutas_ingreso_e2 = {}

    hs_curva = np.round(np.arange(5.00, 13.01, 0.10), 2)  # 81 puntos exactos cada 10 cm para los gráficos móviles

    for esc_key, z_obs in escenarios.items():
        ts = time.time()
        h_req = (z_obs - CERO_PUERTO_IGN - dz_remanso).astype(np.float32)
        h_crit, ctrl_arr, par_arr = resolver_minimax_dial_1cm(h_req, seed_rio)
        resultados_hcrit[esc_key] = h_crit
        entradas[esc_key] = calcular_entradas(h_crit, ctrl_arr, z_rel_terreno, barrio_id_grid, mask_barreras_reales, mask_avenidas, mask_barrio, cierre["mascara"], nombres, west, north, res)
        print(f"  [{esc_key}] Resuelto en {time.time()-ts:.2f} s", flush=True)

        h_crit_flat = h_crit.ravel()
        z_rel_flat = z_rel_terreno.ravel()
        dem_flat = dem_base.ravel()
        ctrl_flat = ctrl_arr.ravel()
        par_flat = par_arr.ravel()
        mask_b_flat = mask_barreras_reales.ravel()

        stats_barrios = {}
        for f in barrios_gj["features"]:
            props = f["properties"]
            bid = int(props["id"])
            idx = pix_por_barrio[bid]
            if len(idx) == 0:
                continue

            hc_b = h_crit_flat[idx]
            zr_b = z_rel_flat[idx]
            zm_b = dem_flat[idx]

            h_p05 = round(float(np.percentile(hc_b, 5)), 2)
            h_p25 = round(float(np.percentile(hc_b, 25)), 2)
            h_p50 = round(float(np.percentile(hc_b, 50)), 2)
            h_p90 = round(float(np.percentile(hc_b, 90)), 2)

            # Umbral de bloqueo de drenaje pluvial por gravedad: cuando el río alcanza el P10 de la cota natural del barrio - 0,30 m
            h_bloq_pluvial = round(float(np.percentile(zr_b, 10)) - 0.30, 2)

            # Identificar el punto gobernante de ingreso para el núcleo del barrio (celda en percentil 25 de H_crit)
            orden = np.argsort(hc_b)
            pix_rep = int(idx[orden[min(len(orden) - 1, max(0, int(0.25 * len(orden))))]])
            ctrl_cell = int(ctrl_flat[pix_rep])
            cr, cc = divmod(ctrl_cell, W)
            ce = west + (cc + 0.5) * res
            cn = north - (cr + 0.5) * res
            clon, clat = to_wgs.transform(ce, cn)
            es_rebalse = bool(mask_b_flat[ctrl_cell])
            mecanismo = clasificar_mecanismo_ingreso(es_rebalse, bool(avenida_flat[ctrl_cell]), bool(mask_barrio.flat[ctrl_cell]), props["sector"])
            # Si el cierre sin confirmar gobierna al menos el 5 % del barrio, la ficha lo cuenta sin marcar el lugar
            por_cierre = esc_key != "E0" and float(cierre["mascara"].ravel()[ctrl_flat[idx]].mean()) >= 0.05
            if por_cierre:
                mecanismo = ANTES_DEL_CIERRE.get(nombres[bid], "") + MECANISMO_CIERRE

            if esc_key == "E2":
                rutas_ingreso_e2[str(bid)] = [] if por_cierre else reconstruir_ruta_wgs84(pix_rep, par_flat, W, west, north, res)

            # Curva compacta de % área inundada y tirante medio (m) sobre área mojada para hs_curva
            # Vectorizado: (81, N_pix)
            inund_mat = hs_curva[:, None] >= hc_b[None, :]
            pct_curve = np.round(100.0 * inund_mat.mean(axis=1), 1).tolist()
            tir_mat = np.where(inund_mat, np.maximum(0.0, hs_curva[:, None] - zr_b[None, :]), 0.0)
            tir_med_curve = []
            for row_i in range(len(hs_curva)):
                n_wet = int(inund_mat[row_i].sum())
                tir_med_curve.append(round(float(tir_mat[row_i].sum() / n_wet), 2) if n_wet > 0 else 0.0)

            stats_barrios[str(bid)] = {
                "z_min_ign": round(float(np.min(zm_b)), 2),
                "z_mediana_ign": round(float(np.median(zm_b)), 2),
                "z_p90_ign": round(float(np.percentile(zm_b, 90)), 2),
                "h_bloqueo_pluvial": h_bloq_pluvial,
                "h_inicio_p05": h_p05,
                "h_25pct": h_p25,
                "h_50pct": h_p50,
                "h_90pct": h_p90,
                "ingreso_lon": None if por_cierre else round(float(clon), 5),
                "ingreso_lat": None if por_cierre else round(float(clat), 5),
                "es_rebalse_barrera": es_rebalse,
                "mecanismo_ingreso": mecanismo,
                **({"cierre": True} if por_cierre else {}),
                "curva_pct": pct_curve,
                "curva_tirante_m": tir_med_curve,
            }

        metricas_escenarios[esc_key] = stats_barrios

    print("  Puntos débiles...", flush=True)
    puntos_debiles = calcular_puntos_debiles(escenarios, seed_rio, dz_remanso, mask_barreras_reales, huecos, pasos, paso, pix_por_barrio, nombres, bounds, dst_transform, res)
    (DATOS / "entradas_de_agua.json").write_text(json.dumps(entradas, ensure_ascii=False, indent=1), encoding="utf-8")
    (DATOS / "puntos_debiles.json").write_text(json.dumps(puntos_debiles, ensure_ascii=False, indent=1), encoding="utf-8")

    print(f"  Ensamble de {N_ENSAMBLE} corridas para los rangos...", flush=True)
    rangos = calcular_rangos(escenarios, seed_rio, dz_remanso, pix_por_barrio, sigma, paso, cierre)
    for esc_key, por_barrio in rangos.items():
        for bid, r in por_barrio.items():
            metricas_escenarios[esc_key][str(bid)].update(r)

    # Guardar GeoTIFFs flotantes exactos en UTM 21S para que la Fase 4 los remuestree a Web Mercator (EPSG:3857)
    def save_utm_tif(path_out: Path, arr: np.ndarray):
        with rasterio.open(
            path_out, "w", driver="GTiff", height=H, width=W, count=1,
            dtype="float32", crs="EPSG:32721", transform=dst_transform, compress="deflate",
        ) as dst:
            dst.write(arr, 1)

    save_utm_tif(DATOS / "utm_z_rel_terreno.tif", z_rel_terreno)
    save_utm_tif(DATOS / "utm_dem_srvn16.tif", dem_base)
    for esc_key, hc in resultados_hcrit.items():
        save_utm_tif(DATOS / f"utm_hcrit_{esc_key}.tif", hc)

    # Exportar JSON maestro de métricas por barrio y tabla CSV resumen en E2 vs E0
    payload_metricas = {
        "cero_puerto_ign_m": CERO_PUERTO_IGN,
        "pendiente_rio_cm_km": round(PENDIENTE_RIO_M_POR_KM * 100.0, 2),
        "ensamble": {
            "miembros": N_ENSAMBLE, "sigma_m": SIGMA_M,
            "correlacion_m": CORRELACION_CELDAS * 15, "cero_puerto_rango_m": list(CERO_PUERTO_RANGO),
        },
        "hs_curva_m": hs_curva.tolist(),
        "escenarios": metricas_escenarios,
        "rutas_ingreso_E2": rutas_ingreso_e2,
    }
    (DATOS / "metricas_barrios_escenarios.json").write_text(
        json.dumps(payload_metricas, ensure_ascii=False), encoding="utf-8"
    )

    filas_csv = []
    for f in barrios_gj["features"]:
        p = f["properties"]
        bid = str(p["id"])
        m2 = metricas_escenarios["E2"].get(bid, {})
        m0 = metricas_escenarios["E0"].get(bid, {})
        mb = metricas_escenarios["E2B"].get(bid, {})
        m3 = metricas_escenarios["E3B"].get(bid, {})
        if not m2:
            continue
        filas_csv.append({
            "id": p["id"],
            "barrio": p["nombre"],
            "sector": p["sector"],
            "area_ha": p["area_ha"],
            "z_mediana_ign_m": m2["z_mediana_ign"],
            "h_bloqueo_pluvial_m": m2["h_bloqueo_pluvial"],
            "h_crit_E0_sin_defensa_p05_m": m0.get("h_inicio_p05"),
            "h_crit_E0_sin_defensa_p50_m": m0.get("h_50pct"),
            "h_crit_E2_real_inicio_p05_m": m2["h_inicio_p05"],
            "h_crit_E2_inicio_rango_bajo_m": m2["h_inicio_bajo"],
            "h_crit_E2_inicio_rango_alto_m": m2["h_inicio_alto"],
            "h_crit_E2_real_50pct_m": m2["h_50pct"],
            "h_crit_E2B_solo_rebalse_p50_m": mb.get("h_50pct"),
            "h_crit_E3B_oficial_59m_p50_m": m3.get("h_50pct"),
            "ganancia_proteccion_barreras_m": round(m2["h_50pct"] - m0.get("h_50pct", m2["h_50pct"]), 2),
            "mecanismo_ingreso_E2": m2["mecanismo_ingreso"],
        })

    df_rank = pd.DataFrame(filas_csv).sort_values(["h_crit_E2_real_inicio_p05_m", "h_crit_E2_real_50pct_m"])
    df_rank.to_csv(DATOS / "ranking_barrios_inundacion.csv", index=False, encoding="utf-8")
    print(f"[3B] Modelo hidráulico completado en {time.time()-t0:.1f} s para {len(df_rank)} barrios.", flush=True)
    print("\nTop 15 barrios más expuestos en Escenario Real E2:")
    print(df_rank[["barrio", "sector", "h_crit_E0_sin_defensa_p50_m", "h_crit_E2_real_inicio_p05_m", "h_crit_E2_real_50pct_m"]].head(15).to_string(index=False))


if __name__ == "__main__":
    ejecutar_modelo_completo()
