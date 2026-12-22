"""Terraplenes de defensa del Plano N° 5 (Ordenanza 6959), ubicados sobre el terreno.

La ubicación se ajustó haciendo coincidir la trama de calles del plano con la de OpenStreetMap
(unos 8.500 puntos, mediana del desajuste ~11 m; en los bordes puede ser algo mayor). Reemplaza a la ubicación
anterior (plano5_georef.npz), que tenía la escala mal y corría las defensas hasta ~1,3 km.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pymupdf
import shapely.geometry as sgeom
from shapely.ops import linemerge

PLANO = Path(__file__).resolve().parent / "datos" / "muni_A.P._C.U._PL_5_BARRERAS_BOMBAS.pdf"

# [x, y, 1] en puntos del PDF · M = [este, norte] en UTM 21S (EPSG:32721)
M_PLANO_A_UTM = np.array([[15.7181, 5.8465], [5.8636, -15.8131], [371787.0, 7108739.8]])


def a_utm(x: float, y: float) -> tuple[float, float]:
    e, n = np.array([x, y, 1.0]) @ M_PLANO_A_UTM
    return float(e), float(n)


def ejes_terraplenes(tolerancia_m: float = 35.0) -> list[sgeom.LineString]:
    """Eje de cada terraplén dibujado en amarillo. El plano los trae como tiras de triángulos."""
    segmentos = []
    for dib in pymupdf.open(PLANO)[0].get_drawings():
        f = dib.get("fill")
        # x > 700 es la leyenda
        if dib["type"] != "f" or dib["rect"].x0 > 700 or not f or not (f[0] > 0.9 and 0.7 < f[1] < 0.8 and f[2] < 0.1):
            continue
        lados = [i for i in dib["items"] if i[0] == "l"]
        for k in range(0, len(lados) - 5, 6):  # dos triángulos (a, b, c) y (b, c, d) por tramo
            a, b, c, d = lados[k][1], lados[k][2], lados[k + 1][2], lados[k + 4][2]
            p, q = a_utm((a.x + b.x) / 2, (a.y + b.y) / 2), a_utm((c.x + d.x) / 2, (c.y + d.y) / 2)
            if np.hypot(p[0] - q[0], p[1] - q[1]) > 3:
                segmentos.append((p, q))

    # Unir extremos que casi se tocan
    puntos = np.array([p for s in segmentos for p in s])
    grupo = -np.ones(len(puntos), dtype=int)
    centros = []
    for i, p in enumerate(puntos):
        if grupo[i] < 0:
            cerca = (np.hypot(*(puntos - p).T) < tolerancia_m) & (grupo < 0)
            grupo[cerca] = len(centros)
            centros.append(tuple(puntos[cerca].mean(axis=0)))
    pares = {tuple(sorted((grupo[2 * i], grupo[2 * i + 1]))) for i in range(len(segmentos))}
    unidas = linemerge([sgeom.LineString([centros[a], centros[b]]) for a, b in pares if a != b])
    return sorted(getattr(unidas, "geoms", [unidas]), key=lambda g: -g.length)
