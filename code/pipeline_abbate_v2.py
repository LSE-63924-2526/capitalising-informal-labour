"""
pipeline_abbate_v2.py  (rasterio-only, LOOP POR TILES + reproyección por franjas)
--------------------------------------------------------------------------------
VERSIÓN 2 de pipeline_abbate.py. Corrige DOS bugs del original:

  BUG 1 (tiling): _abrir_rasters leía SOLO el tile R1C1, truncando cualquier
    escena multi-tile a su esquina superior-izquierda. Ahora ITERA sobre TODOS
    los tiles (R*C*).

  BUG 2 (CRS): procesar_escena hardcodeaba crs=4326. Las escenas en UTM
    (ej. EPSG:32721) daban 0 barrios y se descartaban. Ahora cada tile se
    reproyecta a 4326 y el footprint usa el CRS real.

ESTRATEGIA (memoria acotada, resolución nativa, sin mosaico gigante):
  Los barrios de una escena suelen estar DISPERSOS por todo el swath, así que
  mosaicar el bounding box entero es inviable (miles de millones de px). En vez
  de eso se procesa TILE POR TILE:
   1. Footprint + barrios (solo metadata, sin leer píxeles).
   2. Para cada tile: se ve qué barrios toca; si son 0, se saltea entero.
   3. Los tiles con barrios se reproyectan a 4326 en disco, ESCRIBIENDO POR
      FRANJAS horizontales -> pico de RAM = una franja (cientos de MB), no el
      tile (~2 GB). Resolución NATIVA (PAN 0.3m, MS 1.2m): pansharpening real
      preservado, NO hay que re-validar el modelo.
   4. LIMS se calculan una vez por escena, muestreando sobre los tiles con
      barrios (consistencia de normalización entre tiles).
   5. Inferencia por bloques sobre cada tile reproyectado (lee ventanas de disco,
      bajo consumo). Los resultados por celda se acumulan y se agregan a barrio
      AL FINAL (así un barrio partido entre dos tiles combina bien sus celdas).
   6. Tiles reproyectados cacheados en CACHE_DIR. Borrá los .tif para rehacer.

Validado (modelo, no lectura de escena entera):
  Pléiades PN029 2013 r=0.886 | PNEO 000113290 2022 r=0.905
"""

import os
import re
import glob
import time
import random
import hashlib
import numpy as np
import geopandas as gpd
import rasterio
from rasterio.warp import calculate_default_transform, reproject, transform_bounds
from rasterio.windows import from_bounds, Window
from rasterio.enums import Resampling
from shapely.geometry import box, Point
import tensorflow as tf

# --- Parámetros del modelo / parche ---
IMG_SIZE = 128
F_CONTEXT = 4
N_BANDS = 4
RES_PAN_PNEO = 2.6997e-06   # grados/px de la PAN PNEO (0.3m)

# --- [V2] Carpeta de tiles reproyectados cacheados. Cambiá a D: si C: se llena ---
CACHE_DIR = r"C:\Users\auder\Capstone\capstone_work\Outputs-amba\_tiles_4326"

# Franja de reproyección (filas por vez). Bajalo si tenés menos RAM.
STRIP_ROWS = 2048

Z_TO_LOG = lambda z: z * 0.473 + 6.03
LOG_TO_PESOS = lambda log: np.exp(log)


def cargar_modelo(model_dir):
    loaded = tf.saved_model.load(model_dir)
    return loaded.signatures["serving_default"]


def _predecir_batch(infer, parches):
    batch = np.stack([np.moveaxis(a, 0, 2) for a in parches]).astype("float32")
    return infer(efficientnetv2_s_input=tf.constant(batch))["predictions"].numpy().ravel()


# ---------------------------------------------------------------------------
# Tiles: listar y emparejar PAN/RGB/NED por token RxCy
# ---------------------------------------------------------------------------
def _token_rc(path):
    m = re.search(r"_R(\d+)C(\d+)\.TIF$", path, re.IGNORECASE)
    return (int(m.group(1)), int(m.group(2))) if m else None


def _listar_triples(base_dir):
    """Devuelve lista de triples (pan, rgb, ned) emparejados por RxCy, o None."""
    ms_dir  = glob.glob(os.path.join(base_dir, "**", "*MS-FS"), recursive=True)
    pan_dir = glob.glob(os.path.join(base_dir, "**", "*PAN"),   recursive=True)
    if not ms_dir or not pan_dir:
        print(f"  ⚠ no encontré MS-FS o PAN en {base_dir}")
        return None
    rgb = glob.glob(os.path.join(ms_dir[0],  "*_RGB_R*C*.TIF"))
    ned = glob.glob(os.path.join(ms_dir[0],  "*_NED_R*C*.TIF"))
    pan = glob.glob(os.path.join(pan_dir[0], "*_P_R*C*.TIF"))
    if not (rgb and ned and pan):
        print("  ⚠ falta RGB/NED/PAN (¿nombres distintos?)")
        return None
    rgb_by = {_token_rc(p): p for p in rgb}
    ned_by = {_token_rc(p): p for p in ned}
    triples = []
    for p in sorted(pan, key=_token_rc):
        rc = _token_rc(p)
        if rc in rgb_by and rc in ned_by:
            triples.append((p, rgb_by[rc], ned_by[rc]))
    print(f"  tiles: {len(triples)} triples PAN/RGB/NED")
    return triples


def _footprint_tile_4326(tile_path):
    with rasterio.open(tile_path) as s:
        L, B, R, T = transform_bounds(s.crs, "EPSG:4326", *s.bounds, densify_pts=21)
    return box(L, B, R, T)


# ---------------------------------------------------------------------------
# Reproyección de UN tile a 4326, escrito a disco POR FRANJAS (memoria acotada)
# ---------------------------------------------------------------------------
def _reproyectar_a_disco(tile_path, out_path, strip_rows=STRIP_ROWS, dst_crs="EPSG:4326"):
    if os.path.exists(out_path):
        return out_path
    with rasterio.open(tile_path) as s:
        src_crs, count, dtype = s.crs, s.count, s.dtypes[0]
        dst_transform, dst_w, dst_h = calculate_default_transform(
            s.crs, dst_crs, s.width, s.height, *s.bounds)
        profile = dict(driver="GTiff", height=dst_h, width=dst_w, count=count,
                       dtype=dtype, crs=dst_crs, transform=dst_transform,
                       tiled=True, blockxsize=512, blockysize=512,
                       compress="DEFLATE", BIGTIFF="IF_SAFER")
        tmp = out_path + ".tmp.tif"
        with rasterio.open(tmp, "w", **profile) as dst:
            for row0 in range(0, dst_h, strip_rows):
                nrows = min(strip_rows, dst_h - row0)
                win = Window(0, row0, dst_w, nrows)
                strip_transform = rasterio.windows.transform(win, dst_transform)
                for bnd in range(1, count + 1):
                    dest = np.zeros((nrows, dst_w), dtype=dtype)
                    reproject(
                        source=rasterio.band(s, bnd), destination=dest,
                        src_transform=s.transform, src_crs=s.crs,
                        dst_transform=strip_transform, dst_crs=dst_crs,
                        resampling=Resampling.cubic)
                    dst.write(dest, bnd, window=win)
    os.replace(tmp, out_path)
    return out_path


def _reproyectar_triple(base_dir, triple):
    """Reproyecta (pan,rgb,ned) de un tile a 4326 en disco (cacheado) y los abre."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    pan_t, rgb_t, ned_t = triple
    rc = _token_rc(pan_t)
    key = hashlib.md5(base_dir.encode("utf-8")).hexdigest()[:8]
    tag = f"{key}_R{rc[0]}C{rc[1]}"
    p_pan = _reproyectar_a_disco(pan_t, os.path.join(CACHE_DIR, f"{tag}_pan.tif"))
    p_rgb = _reproyectar_a_disco(rgb_t, os.path.join(CACHE_DIR, f"{tag}_rgb.tif"))
    p_ned = _reproyectar_a_disco(ned_t, os.path.join(CACHE_DIR, f"{tag}_ned.tif"))
    return rasterio.open(p_pan), rasterio.open(p_rgb), rasterio.open(p_ned)


def _leer_ventana(sp, srgb, sned, bbox):
    pan = sp.read(1, window=from_bounds(*bbox, sp.transform),
                  boundless=True, fill_value=0).astype(np.float32)
    Hb, Wb = pan.shape
    rgb = srgb.read(window=from_bounds(*bbox, srgb.transform), boundless=True, fill_value=0,
                    out_shape=(3, Hb, Wb), resampling=Resampling.cubic).astype(np.float32)
    nir = sned.read(1, window=from_bounds(*bbox, sned.transform), boundless=True, fill_value=0,
                    out_shape=(Hb, Wb), resampling=Resampling.cubic).astype(np.float32)[None]
    return pan, np.concatenate([rgb, nir], axis=0)


def _muestrear_lims(datasets_abiertos, res_pan, n=15, seed=7, s=IMG_SIZE, f=F_CONTEXT):
    """LIMS 2/98 por banda, muestreando repartido sobre los tiles con barrios.
    datasets_abiertos: lista de (sp, srgb, sned) de los tiles a procesar."""
    random.seed(seed)
    muestra = {0: [], 1: [], 2: [], 3: []}
    por_tile = max(1, n // len(datasets_abiertos))
    for (sp, srgb, sned) in datasets_abiertos:
        bnds = sp.bounds
        span_x = bnds.right - bnds.left
        span_y = bnds.top - bnds.bottom
        ix = min(0.005, span_x * 0.1); iy = min(0.005, span_y * 0.1)
        for _ in range(por_tile):
            lon = random.uniform(bnds.left + ix, bnds.right - ix)
            lat = random.uniform(bnds.bottom + iy, bnds.top - iy)
            half = (s * f // 2) * res_pan
            bbox = (lon - half, lat - half, lon + half, lat + half)
            try:
                pan, ms = _leer_ventana(sp, srgb, sned, bbox)
                ps = ms * (pan / (ms.sum(axis=0) + 1e-6))
                for b in range(4):
                    muestra[b].append(ps[b].flatten())
            except Exception:
                continue
    lims = {}
    for b in range(4):
        vals = np.concatenate(muestra[b]); vals = vals[vals > 0]
        lims[b] = (np.percentile(vals, 2), np.percentile(vals, 98))
    return lims


def _inferir_tile(infer, sp, srgb, sned, barrios_t, LIMS, zona_t,
                  res_pan, paso, block_px, s, f, gamma, batch_size):
    """Corre la inferencia del modelo sobre UN tile reproyectado, para los barrios
    que toca. Devuelve lista de dicts {lon, lat, z}. (Lógica del original.)"""
    tr = sp.transform
    x0f, y0f, resx, resy = tr.c, tr.f, tr.a, -tr.e
    W_full, H_full = sp.width, sp.height

    minx, miny, maxx, maxy = zona_t.bounds
    xs = np.arange(minx, maxx, paso)
    ys = np.arange(miny, maxy, paso)
    pts = [(x, y) for x in xs for y in ys if zona_t.contains(Point(x, y))]
    if not pts:
        return []

    hf = s * f // 2
    def to_px(lon, lat):
        return int(round((y0f - lat) / resy)), int(round((lon - x0f) / resx))
    pts_px = [(to_px(x, y), x, y) for (x, y) in pts]

    resultados = []
    for by in range(0, H_full, block_px):
        for bx in range(0, W_full, block_px):
            pb = [(rc, lo, la) for (rc, lo, la) in pts_px
                  if by <= rc[0] < by + block_px and bx <= rc[1] < bx + block_px]
            if not pb:
                continue
            r0 = max(0, by - hf); r1 = min(H_full, by + block_px + hf)
            c0 = max(0, bx - hf); c1 = min(W_full, bx + block_px + hf)
            bbox_geo = (x0f + c0 * resx, y0f - r1 * resy, x0f + c1 * resx, y0f - r0 * resy)
            pan, ms = _leer_ventana(sp, srgb, sned, bbox_geo)
            Hb, Wb = pan.shape
            ps = ms * (pan / (ms.sum(axis=0) + 1e-6))
            blk = np.zeros_like(ps, dtype=np.uint8)
            for bd in range(4):
                lo, hi = LIMS[bd]
                blk[bd] = np.clip((ps[bd] - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
            blk = (((blk / 255.0) ** (1.0 / gamma)) * 255).astype(np.uint8)
            del pan, ms, ps

            buf_x, buf_meta = [], []
            for (rc, lo, la) in pb:
                rr = rc[0] - r0; cc = rc[1] - c0; half = s // 2
                if rr - hf < 0 or cc - hf < 0 or rr + hf > Hb or cc + hf > Wb:
                    continue
                fina = blk[:, rr - half:rr + half, cc - half:cc + half]
                cf = blk[:, rr - hf:rr + hf, cc - hf:cc + hf]
                if fina.shape[1:] != (s, s) or cf.shape[1:] != (s * f, s * f):
                    continue
                ctx = cf[:, ::f, ::f][:, :s, :s]
                buf_x.append(np.concatenate([fina, ctx], axis=0))
                buf_meta.append((lo, la))
            for k in range(0, len(buf_x), batch_size):
                z = _predecir_batch(infer, buf_x[k:k + batch_size])
                for (lo, la), zz in zip(buf_meta[k:k + batch_size], z):
                    resultados.append({"lon": lo, "lat": la, "z": float(zz)})
            del blk
    return resultados


def procesar_escena(infer, base_dir, renabap, año, nombre=None,
                    res_pan=RES_PAN_PNEO, buffer_deg=0.0018, paso=0.00045,
                    block_px=3000, s=IMG_SIZE, f=F_CONTEXT, gamma=1.2,
                    batch_size=64, n_lims=15, seed=7):
    t0 = time.time()
    if nombre is None:
        nombre = os.path.basename(base_dir.rstrip("\\/"))
    print(f"=== {nombre} ({año}) ===")

    triples = _listar_triples(base_dir)
    if triples is None:
        return None, None

    # footprint total (unión de tiles) -> barrios totales (para reporte)
    fp_total = None
    for (pan_t, _, _) in triples:
        fpt = _footprint_tile_4326(pan_t)
        fp_total = fpt if fp_total is None else fp_total.union(fpt)
    foot_gdf = gpd.GeoDataFrame([{"geometry": fp_total}], crs="EPSG:4326")
    barrios = gpd.sjoin(renabap, foot_gdf, how="inner", predicate="intersects").drop(columns="index_right")
    if len(barrios) == 0:
        print("  ⚠ ningún barrio RENABAP en esta escena")
        return None, None
    print(f"  barrios cubiertos (escena): {len(barrios)}")

    # tiles con barrios: reproyectar y quedarse abiertos
    abiertos = []          # (sp, srgb, sned, barrios_t, zona_t)
    for triple in triples:
        rc = _token_rc(triple[0])
        fp_t = _footprint_tile_4326(triple[0])
        barrios_t = barrios[barrios.intersects(fp_t)]
        if len(barrios_t) == 0:
            print(f"  R{rc[0]}C{rc[1]}: 0 barrios, salteado")
            continue
        print(f"  R{rc[0]}C{rc[1]}: {len(barrios_t)} barrios, reproyectando...")
        sp, srgb, sned = _reproyectar_triple(base_dir, triple)
        zona_t = barrios_t.geometry.buffer(buffer_deg).union_all()
        abiertos.append((sp, srgb, sned, barrios_t, zona_t))

    if not abiertos:
        print("  ⚠ ningún tile con barrios")
        return None, None

    try:
        # LIMS una vez por escena, muestreando sobre los tiles con barrios
        LIMS = _muestrear_lims([(a[0], a[1], a[2]) for a in abiertos],
                               res_pan, n=n_lims, seed=seed, s=s, f=f)
        print("  LIMS: " + " | ".join(f"b{k} {LIMS[k][0]:.0f}-{LIMS[k][1]:.0f}" for k in range(4)))

        # inferencia por tile
        todos = []
        for (sp, srgb, sned, barrios_t, zona_t) in abiertos:
            res = _inferir_tile(infer, sp, srgb, sned, barrios_t, LIMS, zona_t,
                                res_pan, paso, block_px, s, f, gamma, batch_size)
            todos.extend(res)
            print(f"    -> {len(res)} celdas")
    finally:
        for (sp, srgb, sned, _, _) in abiertos:
            sp.close(); srgb.close(); sned.close()

    if not todos:
        print("  ⚠ sin celdas inferidas")
        return None, None

    celdas = gpd.GeoDataFrame(todos,
                              geometry=[Point(r["lon"], r["lat"]) for r in todos], crs=4326)

    # agregación a barrio SOBRE TODA LA ESCENA (un barrio partido combina sus celdas)
    en_barrio = gpd.sjoin(celdas, barrios[["id_renabap", "geometry"]], how="inner", predicate="within")
    idcol = "id_renabap" if "id_renabap" in en_barrio.columns else "id_renabap_right"
    outcome = en_barrio.groupby(idcol)["z"].agg(["mean", "count", "std"]).reset_index()
    outcome.columns = ["id_renabap", "z_mean", "n_celdas", "z_std"]
    outcome["z_log"] = Z_TO_LOG(outcome["z_mean"])
    outcome["z_pesos"] = LOG_TO_PESOS(outcome["z_log"])
    outcome["escena"] = nombre
    outcome["año"] = año

    print(f"  outcome: {len(outcome)} barrios | z_mean medio {outcome['z_mean'].mean():.2f} "
          f"| {(time.time() - t0) / 60:.1f} min\n")
    return outcome, celdas