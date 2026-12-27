"""Fase 1B: corrige la altura del terreno de la ciudad con el láser satelital ICESat-2 (2018 en adelante).

FABDEM sale de un relevamiento por radar de 2011-2015, en celdas de 30 m y sin edificios ni árboles. Suaviza las
barrancas, aplana avenidas y terraplenes y no ve lo construido después. El láser mide el suelo actual, pero solo en
las líneas por donde pasó. Acá se aprende cuánto se equivoca FABDEM donde hay láser (según su forma, la del modelo de
superficie Copernicus y la cercanía a calles y avenidas) y se aplica esa corrección al resto de la ciudad. Al lado de
cada pasada se ajusta además a lo que midió el láser ahí mismo.

Salida: datos/utm_terreno_laser.tif (malla de 15 m del paso 03), datos/utm_error_terreno.tif (error típico de cada celda,
en cm) y datos/calidad_terreno.json (error medido).
"""
from __future__ import annotations

import importlib
import json

import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.warp import Resampling, reproject
from scipy.ndimage import gaussian_filter, percentile_filter, uniform_filter
from scipy.spatial import cKDTree
from sklearn.ensemble import ExtraTreesRegressor

avenidas = importlib.import_module("02b_avenidas_elevadas")
defensas = importlib.import_module("02_auditoria_defensas_ciudad")
DATOS, to_utm, to_wgs = avenidas.DATOS, avenidas.to_utm, avenidas.to_wgs

# Misma malla que el paso 03
OESTE, SUR, ESTE, NORTE, RES = 368500.0, 7090500.0, 387500.0, 7115000.0, 15.0
CIUDAD = (-58.250, -26.235, -58.130, -26.110)
LARGO_SUELO_M = 15.0        # tramo de cada pasada que se resume en un punto de suelo
VENTANA_SUELO_M = 0.4
COTA_BANADO = 53.3          # por debajo casi todo es agua: el láser mide la superficie y no se corrige
RANGO_SUELO = (54.3, 61.8)
ALCANCE_AJUSTE_M = 45.0     # ajuste al láser vecino: peso gaussiano con la distancia; de 20 a 70 m, el que menos error deja
RESTO_MAX_M = 1.6           # una diferencia mayor es un techo, una copa o una zanja
CERCA_DEL_LASER_M = 60.0
ERROR_CM = {"cerca": 25, "lejos": 40}  # error típico del terreno, para el ensamble del paso 03
JERARQUIA = {"trunk": 3, "primary": 3, "secondary": 3, "tertiary": 2, "residential": 1, "unclassified": 1}
LADO_BLOQUE_M = 1200.0      # la validación deja afuera manzanas de este lado enteras


def puntos_de_suelo() -> pd.DataFrame:
    """Altura del suelo cada 15 m de pasada: el grupo de fotones más bajo que junta al menos el 20 %."""
    f = defensas.leer_fotones()
    lon0, lat0, lon1, lat1 = CIUDAD
    f = f[f.lon.between(lon0, lon1) & f.lat.between(lat0, lat1)]
    grupo = f.groupby(["pasada", (f.n_utm // LARGO_SUELO_M).astype(int)], sort=False).ngroup().to_numpy()
    orden = np.lexsort((f.z_srvn16, grupo))
    x, y, z_todas, grupo = f.e_utm.to_numpy()[orden], f.n_utm.to_numpy()[orden], f.z_srvn16.to_numpy()[orden], grupo[orden]
    pasada = f.pasada.to_numpy()[orden]
    cortes = np.append(np.flatnonzero(np.diff(grupo, prepend=-1)), len(grupo))
    filas = []
    for a, b in zip(cortes[:-1], cortes[1:]):
        if b - a < 8:
            continue
        z = z_todas[a:b]
        juntos = np.searchsorted(z, z + VENTANA_SUELO_M, "right") - np.arange(b - a)
        candidatos = np.flatnonzero(juntos >= max(5, 0.2 * (b - a)))
        if len(candidatos):
            i = candidatos[0]
            k = i + int(np.argmax(juntos[i:np.searchsorted(z, z[i] + VENTANA_SUELO_M, "right")]))
            filas.append((pasada[a], x[a:b].mean(), y[a:b].mean(), np.median(z[k:k + juntos[k]])))
    return pd.DataFrame(filas, columns=["pasada", "x", "y", "z"])


def malla_terreno() -> np.ndarray:
    forma = (round((NORTE - SUR) / RES), round((ESTE - OESTE) / RES))
    salida = np.empty(forma, dtype=np.float32)
    with rasterio.open(DATOS / "dem_formosa_calibrado_srvn16.tif") as src:
        reproject(rasterio.band(src, 1), salida, dst_crs="EPSG:32721",
                  dst_transform=rasterio.transform.from_bounds(OESTE, SUR, ESTE, NORTE, forma[1], forma[0]), resampling=Resampling.bilinear)
    return salida + np.float32(defensas.AJUSTE_MODELOS_M)


class Variables:
    """Lo que se conoce en cualquier punto de la ciudad: forma del terreno, de la superficie y distancia a calles."""

    def __init__(self):
        with rasterio.open(DATOS / "dem_formosa_calibrado_srvn16.tif") as ds:
            lon0, lat0, lon1, lat1 = CIUDAD
            f0, c0 = ds.index(lon0 - 0.01, lat1 + 0.01)
            f1, c1 = ds.index(lon1 + 0.01, lat0 - 0.01)
            self.origen, self.transform = (f0, c0), ds.transform
            terreno = ds.read(1)[f0:f1, c0:c1].astype(np.float32) + np.float32(defensas.AJUSTE_MODELOS_M)
        with rasterio.open(DATOS / "dsm_copernicus_calibrado_srvn16.tif") as ds:
            superficie = ds.read(1)[f0:f1, c0:c1].astype(np.float32) + np.float32(defensas.AJUSTE_MODELOS_M)
        capas = [terreno, superficie, superficie - terreno, gaussian_filter(terreno, 8), gaussian_filter(superficie, 8),
                 np.sqrt(np.maximum(uniform_filter(superficie**2, 5) - uniform_filter(superficie, 5) ** 2, 0))]
        for n in (3, 5, 9):
            capas += [percentile_filter(a, p, size=n) for a in (terreno, superficie) for p in (5, 25, 50, 75)]
            capas.append(uniform_filter(superficie - terreno, n))
        self.capas = capas
        vias = [(JERARQUIA[t["highway"]], g) for t, g in avenidas.cargar_vias() if t.get("highway") in JERARQUIA]
        self.arboles = [shapely.STRtree([g for j, g in vias if j >= k]) for k in (1, 2, 3)]

    def en(self, x, y) -> np.ndarray:
        filas, cols = rasterio.transform.rowcol(self.transform, *to_wgs.transform(x, y))
        filas, cols = np.array(filas) - self.origen[0], np.array(cols) - self.origen[1]
        puntos = shapely.points(x, y)
        distancias = [np.minimum(a.query_nearest(puntos, return_distance=True, all_matches=False)[1], 200) for a in self.arboles]
        return np.column_stack([c[filas, cols] for c in self.capas] + distancias).astype(np.float32)


def entrenar(X, error, peso):
    return ExtraTreesRegressor(100, min_samples_leaf=8, max_features=0.4, n_jobs=-1, random_state=0).fit(X, error, sample_weight=peso)


def ajuste_local(xy, resto, destino, vecinos=60) -> np.ndarray:
    """Cuánto le falta al terreno en cada punto de destino, según lo que le falta donde pasó el láser cerca (0 si no pasó)."""
    distancia, i = cKDTree(xy).query(destino, k=vecinos, distance_upper_bound=2.5 * ALCANCE_AJUSTE_M)
    peso = np.where(np.isfinite(distancia), np.exp(-0.5 * (distancia / ALCANCE_AJUSTE_M) ** 2), 0.0)
    return (peso * np.append(resto, 0.0)[i]).sum(axis=1) / (peso.sum(axis=1) + 1.0)


def lejos_de_defensas(x, y) -> np.ndarray:
    """Falso sobre los terraplenes: van aparte (paso 02) y no tienen que levantar el terreno de al lado."""
    osm = json.loads((DATOS / "osm_formosa_ciudad_completa.json").read_text(encoding="utf-8"))
    trazas = shapely.MultiLineString([pts for _, _, pts in defensas.armar_trazas(osm).values()])
    return shapely.distance(shapely.points(x, y), trazas) > 30.0


def resumen(e) -> dict:
    return {"sesgo_m": round(float(np.median(e)), 2), "rmse_m": round(float(np.sqrt(np.mean(e**2))), 2),
            "sigma_robusto_m": round(float(1.48 * np.median(np.abs(e - np.median(e)))), 2), "n": int(len(e))}


def medir_error(s, X, error, peso, sirve) -> dict:
    """Validación cruzada: por zonas (lugares sin láser cerca) y por fechas (lugares con otras pasadas cerca)."""
    xy = s[["x", "y"]].to_numpy()
    zona = (s.x // LADO_BLOQUE_M).astype(int) * 1000 + (s.y // LADO_BLOQUE_M).astype(int)
    suelo = s.z.between(*RANGO_SUELO).to_numpy()
    grupos = {"suelo": suelo, "barrios": suelo & (X[:, -3] < 100), "avenidas": suelo & (X[:, -1] < 10)}
    calidad = {"antes": {k: resumen(error[g]) for k, g in grupos.items()}}
    for nombre, clave in (("lejos_del_laser", zona), ("cerca_del_laser", s.pasada.str[:10])):
        valores = clave.unique()
        vuelta = clave.map(dict(zip(valores, np.random.default_rng(0).permutation(len(valores)) % 5))).to_numpy()
        resto = error.copy()
        distancia = np.full(len(s), np.inf)
        for k in range(5):
            prueba = vuelta == k
            modelo = entrenar(X[~prueba], error[~prueba], peso[~prueba])
            resto[prueba] -= modelo.predict(X[prueba])
            r = error[~prueba] - modelo.predict(X[~prueba])
            usar = sirve[~prueba] & (np.abs(r) < RESTO_MAX_M)
            resto[prueba] -= ajuste_local(xy[~prueba][usar], r[usar], xy[prueba])
            distancia[prueba] = cKDTree(xy[~prueba][usar]).query(xy[prueba])[0]
        calidad[nombre] = {k: resumen(resto[g]) for k, g in grupos.items()}
        if nombre == "cerca_del_laser":
            pegado = distancia < CERCA_DEL_LASER_M
            calidad[f"a_menos_de_{CERCA_DEL_LASER_M:.0f}_m"] = {k: resumen(resto[g & pegado]) for k, g in grupos.items()}
    return calidad


def main():
    s = puntos_de_suelo()
    variables = Variables()
    X = variables.en(s.x.to_numpy(), s.y.to_numpy())
    error = s.z.to_numpy() - X[:, 0]
    peso = np.where(s.z.between(*RANGO_SUELO), 1.0, 0.3)
    print(f"  {len(s)} puntos de suelo en {s.pasada.nunique()} pasadas del láser", flush=True)
    sirve = lejos_de_defensas(s.x, s.y) & (X[:, 0] > COTA_BANADO)
    calidad = medir_error(s, X, error, peso, sirve)
    for k, v in calidad.items():
        print(f"  {k}: {v}", flush=True)

    base = malla_terreno()
    modelo = entrenar(X, error, peso)
    (x0, y0), (x1, y1) = to_utm.transform(*CIUDAD[:2]), to_utm.transform(*CIUDAD[2:])
    f0, f1 = int((NORTE - y1) / RES), int((NORTE - y0) / RES)
    c0, c1 = int((x0 - OESTE) / RES), int((x1 - OESTE) / RES)
    xs, ys = np.meshgrid(OESTE + (np.arange(c0, c1) + 0.5) * RES, NORTE - (np.arange(f0, f1) + 0.5) * RES)
    xy = np.column_stack([xs.ravel(), ys.ravel()])
    correccion = modelo.predict(variables.en(*xy.T))

    zona = base[f0:f1, c0:c1]
    al_borde = [np.minimum(np.arange(n), np.arange(n)[::-1]) + 1 for n in zona.shape]
    borde = np.minimum(al_borde[0][:, None], al_borde[1][None])
    atenuar = np.clip((zona - COTA_BANADO) / 1.0, 0, 1) * np.clip(borde / 40, 0, 1)
    resto = error - modelo.predict(X)
    usar = sirve & (np.abs(resto) < RESTO_MAX_M)
    laser = s[["x", "y"]].to_numpy()[usar]
    correccion += ajuste_local(laser, resto[usar], xy)
    base[f0:f1, c0:c1] = zona + correccion.reshape(zona.shape) * atenuar
    error_cm = np.full(base.shape, ERROR_CM["lejos"], dtype=np.uint8)
    cerca = cKDTree(laser).query(xy, distance_upper_bound=CERCA_DEL_LASER_M)[0].reshape(zona.shape) < CERCA_DEL_LASER_M
    error_cm[f0:f1, c0:c1][cerca] = ERROR_CM["cerca"]

    for nombre, datos in (("utm_terreno_laser.tif", base), ("utm_error_terreno.tif", error_cm)):
        with rasterio.open(DATOS / nombre, "w", driver="GTiff", height=base.shape[0], width=base.shape[1], count=1,
                           dtype=datos.dtype, crs="EPSG:32721", compress="deflate",
                           transform=rasterio.transform.from_bounds(OESTE, SUR, ESTE, NORTE, base.shape[1], base.shape[0])) as dst:
            dst.write(datos, 1)
    calidad.update(pasadas=int(s.pasada.nunique()), desde=min(s.pasada)[:10], hasta=max(s.pasada)[:10])
    (DATOS / "calidad_terreno.json").write_text(json.dumps(calidad, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
