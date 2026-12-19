"""Wang et al. (2026) aplicado a Fortaleza: as 7 etapas chamadas pelo notebook 00_aplicacao_Fortaleza.ipynb.

Cópia do pipeline da replicação fiel de Pequim. Os cálculos são os mesmos; só saíram as partes presas a
Pequim (nomes, avisos, verificação dos arquivos do GBA). Mudanças marcadas com "FORTALEZA".

    1. área de estudo (KML/KMZ)                      → etapa_area
    2. blocos urbanos (Tang et al., 2025) e grade    → etapa_blocos
    3. dados do Earth Engine e edificações (GBA)     → etapa_dados
    4. fatores por bloco (Tabela S2 reconstruída)    → etapa_fatores
    5. suporte dos tratamentos (Tabela S3)           → etapa_suporte
    6. florestas causais (29 tratamentos × 5 variantes) → etapa_modelos
    7. figuras 3 a 6, mapa de CATE e quadro-resumo   → etapa_figuras

Os cálculos são os do notebook v3_fiel do Colab (mesmas fórmulas, sementes e assinaturas de cache).
Cada etapa grava o resultado em saidas/ e é pulada na próxima vez se nada mudou. Para refazer do zero,
basta a pasta saidas/ não existir.
"""
from __future__ import annotations

import datetime
import glob
import hashlib
import json
import math
import os
import re
import shutil
import threading
import time
import warnings
import zipfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd

import config as C
import wang_core as core

warnings.filterwarnings("ignore", category=RuntimeWarning)
NODATA = -9999.0
RASTER_VERSION = 1
FACT_VERSION = 2
FIT_VERSION = 2


# =============================================================================== utilidades
def save_json_atomic(obj, path):
    path = str(path)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, default=str, ensure_ascii=False)
    os.replace(tmp, path)


def load_json(path, default=None):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return default


def save_npz_atomic(path, **arrs):
    path = str(path)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, **arrs)
    os.replace(tmp, path)


def md5(obj):
    """Assinatura curta de uma configuração (igual à do notebook do Colab, para comparar caches)."""
    return hashlib.md5(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:12]


class Etapa:
    """Imprime o início e o tempo de cada etapa."""

    def __init__(self, nome):
        self.nome = nome

    def __enter__(self):
        self.t0 = time.time()
        print(f"\n{'=' * 78}\n{self.nome}\n{'=' * 78}", flush=True)
        return self

    def __exit__(self, *exc):
        if exc[0] is None:
            print(f"→ {self.nome}: concluída em {(time.time() - self.t0) / 60:.1f} min", flush=True)
        return False


class Estado:
    """Guarda o que cada etapa produz (equivale às variáveis globais do notebook)."""

    def __init__(self, n_jobs=None):
        self.P = C.pastas()
        self.n_jobs = C.N_JOBS if n_jobs is None else n_jobs
        self.tratamentos = list(C.TREATMENTS)
        self.variantes = list(C.VARIANTES)
        self._ee_ok = False

    def __repr__(self):
        feitos = [k for k in ("AREA_LL", "blocks", "R30", "DF", "RESULTS") if hasattr(self, k)]
        return f"Estado(pronto={feitos})"


# =============================================================================== Earth Engine
def ee_iniciar(E):
    """Conecta ao Earth Engine só quando algo precisa ser baixado. Na primeira vez abre o navegador."""
    import ee
    if E._ee_ok:
        return ee
    if not C.GEE_PROJECT:
        raise ValueError(
            "Projeto do Earth Engine não definido. Informe GEE_PROJECT na célula do Earth Engine no notebook "
            "(ou defina a variável de ambiente GEE_PROJECT)."
        )
    try:
        ee.Initialize(project=C.GEE_PROJECT)
    except Exception:
        print("Earth Engine: autenticação necessária — o navegador vai abrir (faça login e autorize).")
        ee.Authenticate()
        ee.Initialize(project=C.GEE_PROJECT)
    print("Earth Engine OK:", ee.String("conectado").getInfo(), "| projeto", C.GEE_PROJECT)
    E._ee_ok = True
    return ee


# =============================================================================== 1. área de estudo
def _limpa(g):
    from shapely import make_valid
    from shapely.ops import unary_union
    g = make_valid(g)
    if g.geom_type == "GeometryCollection":
        g = unary_union([p for p in g.geoms if p.geom_type in ("Polygon", "MultiPolygon")])
    if g.is_empty or g.geom_type not in ("Polygon", "MultiPolygon"):
        raise ValueError("a delimitação não contém polígonos válidos")
    return g


def ler_kml(path):
    """Lê Polygon (com buracos) ou caminho fechado (LineString) de um KML ou KMZ, inclusive do Google Earth."""
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    path = str(path)
    if path.lower().endswith(".kmz"):
        with zipfile.ZipFile(path) as z:
            root = ET.fromstring(z.read(next(n for n in z.namelist() if n.lower().endswith(".kml"))))
    else:
        root = ET.parse(path).getroot()
    nome = lambda e: e.tag.rsplit("}", 1)[-1]
    coords = lambda e: [tuple(map(float, c.split(",")[:2]))
                        for c in next(x for x in e.iter() if nome(x) == "coordinates").text.split()]
    partes = []
    for el in root.iter():
        if nome(el) == "Polygon":
            fora = next(x for x in el.iter() if nome(x) == "outerBoundaryIs")
            dentro = [x for x in el.iter() if nome(x) == "innerBoundaryIs"]
            partes.append(Polygon(coords(fora), [coords(x) for x in dentro]))
        elif nome(el) == "LineString":
            cs = coords(el)
            if len(cs) >= 4 and cs[0] == cs[-1]:
                partes.append(Polygon(cs))
    if not partes:
        raise ValueError(f"nenhum polígono em {os.path.basename(path)}")
    return _limpa(unary_union(partes))


def etapa_area(E):
    import geopandas as gpd
    from shapely.geometry import Point
    with Etapa(f"1. Área de estudo ({C.NOME_AREA})"):
        arqs = sorted(f for f in os.listdir(C.AREA_DIR) if f.lower().endswith((".kml", ".kmz")))
        print("Delimitações em area_estudo/:", arqs or "(nenhuma)")
        nome = C.ARQUIVO_AREA
        arq = next((C.AREA_DIR / f"{nome}{e}" for e in (".kmz", ".kml") if (C.AREA_DIR / f"{nome}{e}").exists()), None)
        if arq is None:
            raise FileNotFoundError(f"'{nome}.kml' (ou .kmz) não está em {C.AREA_DIR}.")
        E.AREA_LL, E.AREA_ORIGEM = ler_kml(arq), f"arquivo {arq.name}"
        E.CENTER = Point(*C.CFG["center_lonlat"])
        E.sa = gpd.GeoDataFrame(dict(origem=[E.AREA_ORIGEM]), geometry=[E.AREA_LL], crs=4326)
        E.SA_UTM = E.sa.to_crs(C.CFG["crs"]).geometry.iloc[0]
        km2 = E.SA_UTM.area / 1e6
        print(f"Área de estudo: {E.AREA_ORIGEM} | {km2:,.0f} km²  [referência: {C.NOME_AREA} ≈ {C.AREA_REF_KM2:,} km²]")
        print(f"Projeção: {C.CFG['crs']} | centro para a distância (DTC): {C.NOME_CENTRO} {C.CFG['center_lonlat']}")
        if not E.AREA_LL.contains(Point(C.AREA_CENTER)):
            print(f"⚠ o polígono não contém {C.NOME_CENTRO} — confira a delimitação ou o centro em config.py.")
        if abs(km2 / C.AREA_REF_KM2 - 1) > 0.2:
            print(f"⚠ área {km2 / C.AREA_REF_KM2 - 1:+.0%} diferente da referência ({C.NOME_AREA}).")
    return E


# =============================================================================== 2. blocos e grade
def _arquivos(pasta, exts):
    return sorted(f for e in exts for f in glob.glob(str(pasta / f"*.{e}")))


def etapa_blocos(E):
    import geopandas as gpd
    from rasterio import features as rfeat
    from rasterio.transform import from_origin
    with Etapa("2. Blocos urbanos (Tang et al., 2025) e grade de 10 m"):
        cache = E.P["cache"]
        blk_files = _arquivos(C.ENTRADA / "blocos", ("gpkg", "shp", "geojson", "parquet"))
        lvl = [f for f in blk_files if re.search(rf"_L{C.BLOCK_LEVEL}\.[a-z]+$", f)]
        if not lvl:
            raise FileNotFoundError(f"falta o arquivo de blocos …_L{C.BLOCK_LEVEL}.shp em {C.ENTRADA / 'blocos'}")
        src = lvl[0]
        # a assinatura mantém os campos do notebook do Colab (query e roads) para o cache continuar valendo
        sig = dict(src=os.path.basename(src), size=os.path.getsize(src),
                   query=None, roads=C.CFG["block_roads"], min_ha=C.CFG["min_block_ha"], area=md5(E.SA_UTM.wkt))
        E.BLOCKS_PATH, E.BLOCKS_SIG_PATH = cache / "blocos.gpkg", cache / "blocos_origem.json"
        if E.BLOCKS_PATH.exists() and (load_json(E.BLOCKS_SIG_PATH, {}) or {}).get("sig") == sig:
            E.blocks = gpd.read_file(E.BLOCKS_PATH)
            E.BLOCK_SOURCE = load_json(E.BLOCKS_SIG_PATH)["fonte"]
            print("Blocos lidos do cache:", E.BLOCKS_PATH)
        else:
            g = gpd.read_parquet(src) if src.endswith(".parquet") else gpd.read_file(src)
            print("Colunas do arquivo de blocos:", list(g.columns)[:15])
            g = g.to_crs(C.CFG["crs"])
            E.BLOCK_SOURCE = f"Tang et al. (2025): {os.path.basename(src)}"
            g = g[g.geometry.geom_type.isin(["Polygon", "MultiPolygon"])].explode(index_parts=False)
            g = g[g.representative_point().within(E.SA_UTM)]                 # dentro da área de estudo
            g = g[g.area >= C.CFG["min_block_ha"] * 1e4]                      # H03
            E.blocks = gpd.GeoDataFrame(dict(block_id=np.arange(1, len(g) + 1)), geometry=g.geometry.values,
                                        crs=C.CFG["crs"])
            E.blocks.to_file(E.BLOCKS_PATH, driver="GPKG")
            save_json_atomic(dict(sig=sig, fonte=E.BLOCK_SOURCE), E.BLOCKS_SIG_PATH)
        E.NB = len(E.blocks)
        print(f"{E.NB:,} blocos | fonte: {E.BLOCK_SOURCE} | área mediana {E.blocks.area.median() / 1e4:.1f} ha")

        # Grade mestre: UTM da cidade (config.CRS_UTM), origem múltipla de 300 m (= MMC de 10, 30 e 100 m)
        minx, miny, maxx, maxy = E.blocks.total_bounds
        E.X0, E.Y0 = math.floor((minx - 300) / 300) * 300, math.floor((miny - 300) / 300) * 300
        E.X1, E.Y1 = math.ceil((maxx + 300) / 300) * 300, math.ceil((maxy + 300) / 300) * 300
        E.W10, E.H10 = int((E.X1 - E.X0) / 10), int((E.Y1 - E.Y0) / 10)
        E.W30, E.H30, E.W100, E.H100 = E.W10 // 3, E.H10 // 3, E.W10 // 10, E.H10 // 10
        E.GRID = dict(X0=E.X0, Y1=E.Y1, W10=E.W10, H10=E.H10, crs=C.CFG["crs"])
        print(f"Grade 10 m: {E.H10} × {E.W10} px ({(E.X1 - E.X0) / 1000:.1f} × {(E.Y1 - E.Y0) / 1000:.1f} km) "
              f"| 30 m: {E.H30} × {E.W30} | 100 m: {E.H100} × {E.W100}")

        # Raster de IDs de bloco a 10 m
        bid_path = cache / "ids_blocos_10m.npz"
        E.BID_SIG = md5(dict(grid=E.GRID, blocks=(load_json(E.BLOCKS_SIG_PATH, {}) or {}).get("sig"), n=E.NB))
        E.BID = None
        if bid_path.exists():
            d = np.load(bid_path)
            E.BID = d["ids"] if str(d["sig"]) == E.BID_SIG else None
        if E.BID is None:
            E.BID = rfeat.rasterize(zip(E.blocks.geometry, E.blocks.block_id), out_shape=(E.H10, E.W10),
                                    transform=from_origin(E.X0, E.Y1, 10, 10), fill=0, dtype="int32")
            save_npz_atomic(bid_path, sig=E.BID_SIG, ids=E.BID)
        print(f"pixels dentro de blocos: {(E.BID > 0).mean():.1%}")
    return E


# =============================================================================== 3. dados do Earth Engine
def _ee_base(E):
    """Objetos do Earth Engine comuns (coleção Landsat, geometria da área)."""
    ee = ee_iniciar(E)
    import shapely.geometry as sg
    if not hasattr(E, "_L8_RAW"):
        E.AOI = ee.Geometry.Rectangle([E.X0, E.Y0, E.X1, E.Y1], C.CFG["crs"], False)
        start, end = C.CFG["period"]
        E._L8_RAW = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filterBounds(E.AOI).filterDate(start, end)
        E._SA_EE = ee.Geometry(json.loads(json.dumps(sg.mapping(E.SA_UTM.simplify(50)))), C.CFG["crs"], False)
    return ee


def _l8_prep(ee):
    qa_bits = {"estrito": 0b11111, "padrao": 0b11001}[C.CFG["landsat_mask"]]

    def prep(img):   # LST e albedo — Landsat 8 C2 L2, máscara de nuvem/sombra por pixel (H04, H05)
        clear = img.select("QA_PIXEL").bitwiseAnd(qa_bits).eq(0)
        sr = img.select(["SR_B2", "SR_B4", "SR_B5", "SR_B6", "SR_B7"]).multiply(2.75e-05).add(-0.2)
        alb = sr.expression("0.356*b('SR_B2') + 0.130*b('SR_B4') + 0.373*b('SR_B5') + 0.085*b('SR_B6') "
                            "+ 0.072*b('SR_B7') - 0.0018").rename("ALB")             # Liang (2001), bandas OLI
        st = img.select("ST_B10")
        lst = st.multiply(0.00341802).add(149.0).subtract(273.15).rename("LST")   # °C
        ok = clear.And(st.gt(0)).And(alb.gt(0)).And(alb.lt(1))
        return lst.addBands(alb).updateMask(ok)
    return prep


def _metadados_landsat(E):
    """Tabela das datas Landsat (quais cobrem a área, fração limpa). Guardada em cache/meta_ee_<variante>.json."""
    meta_path = E.P["cache"] / f"meta_ee_{C.VARIANTE}.json"
    key = md5(dict(aoi=[E.X0, E.Y0, E.X1, E.Y1], area=md5(E.SA_UTM.wkt), period=C.CFG["period"],
                   mask=C.CFG["landsat_mask"], comp=C.CFG["landsat_composite"], dates=C.CFG["landsat_dates"],
                   min_clear=C.CFG["landsat_min_clear"], norm=C.CFG["lst_norm"], v=3))
    META = load_json(meta_path, {}) or {}
    if META.get("key") != key:
        ee = _ee_base(E)
        L8, prep = E._L8_RAW, _l8_prep(ee)
        RR = dict(geometry=E._SA_EE, scale=90, crs=C.CFG["crs"], maxPixels=1e9)
        mosaico = lambda d: L8.filter(ee.Filter.eq("DATE_ACQUIRED", d)).map(prep).mosaic()
        lst = L8.reduceColumns(ee.Reducer.toList(4), ["system:index", "DATE_ACQUIRED", "WRS_PATH", "WRS_ROW"]).get("list").getInfo()
        dates = sorted({r[1] for r in lst})
        q = []
        for d in dates:
            col = L8.filter(ee.Filter.eq("DATE_ACQUIRED", d))
            q.append(ee.List([col.geometry().dissolve(30).contains(E._SA_EE, 30),
                              mosaico(d).select("LST").mask().reduceRegion(reducer=ee.Reducer.mean(), **RR).get("LST")]))
        a_ = ee.List(q).getInfo()
        TAB = [dict(data=d, cenas=[f"{int(r[2])}/{int(r[3]):03d}" for r in lst if r[1] == d], cobre_area=bool(a[0]),
                    frac_limpa=float(a[1] or 0)) for d, a in zip(dates, a_)]
        sel = [t["data"] for t in TAB]                 # fiel: todas as datas do verão (Supl. S2)
        if not sel:
            raise RuntimeError(f"Nenhuma data Landsat selecionada. Datas disponíveis: {TAB}")
        off, fc = {d: 0.0 for d in sel}, None          # sem nivelamento entre datas
        META = dict(key=key, aoi=[E.X0, E.Y0, E.X1, E.Y1], tabela=TAB, datas=sel, offsets=off, frac_comum=fc,
                    landsat_cenas=sum(len(t["cenas"]) for t in TAB if t["data"] in sel),
                    landsat_ids=[r[0] for r in lst if r[1] in sel])
        save_json_atomic(META, meta_path)
    else:
        print("Metadados Landsat lidos do cache:", meta_path)
    E.META = META
    start, end = C.CFG["period"]
    print(f"Landsat 8, {start} a {end} — máscara '{C.CFG['landsat_mask']}', composição '{C.CFG['landsat_composite']}', "
          f"datas {C.CFG['landsat_dates']}:")
    for t in META["tabela"]:
        u = t["data"] in META["datas"]
        print(f"  {'✔' if u else '·'} {t['data']} | órbita/linha {', '.join(t['cenas']):18s} | cobre a área: "
              f"{'sim' if t['cobre_area'] else 'não'} | pixels limpos {t['frac_limpa']:5.1%}")
    E.LST_SIG = md5(dict(mask=C.CFG["landsat_mask"], comp=C.CFG["landsat_composite"], datas=META["datas"],
                         off={k: round(v, 4) for k, v in META["offsets"].items()}))


def _img30(E):
    ee = _ee_base(E)
    L8, prep = E._L8_RAW, _l8_prep(ee)
    col = L8.filter(ee.Filter.inList("DATE_ACQUIRED", E.META["datas"])).map(prep)   # Supl. S2: média por pixel
    lstc, albc = col.select("LST"), col.select("ALB")                                   # de todas as cenas
    return ee.Image.cat(lstc.mean(), albc.mean(), lstc.count().rename("NOBS"),
                        ee.ImageCollection("COPERNICUS/DEM/GLO30").filterBounds(E.AOI).select("DEM")
                        .map(lambda i: i.resample("bilinear")).mosaic().rename("DEM"))


def _img10(E):
    ee = _ee_base(E)
    wc = ee.ImageCollection("ESA/WorldCover/v100").first().select("Map").rename("WC")
    th = ee.Image("users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1").select(0).rename("TH")
    return ee.Image.cat(wc.unmask(0), th.updateMask(th.lt(250)))


def _img100(E):
    ee = _ee_base(E)
    start, end = C.CFG["period"]
    ntl = (ee.ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG").filterDate("2020-01-01", "2021-01-01")
           .select("avg_rad").map(lambda i: i.resample("bilinear")).mean().rename("NTL"))
    aod = (ee.ImageCollection("MODIS/061/MCD19A2_GRANULES").filterBounds(E.AOI).filterDate(start, end)
           .select("Optical_Depth_055").map(lambda i: i.resample("bilinear")).mean().multiply(0.001).rename("AOD"))
    return ee.Image.cat(ntl, aod)


def fetch_cached(E, name, img_fn, bands, res, W, H, tile=512, retries=5):
    """Baixa um raster do Earth Engine em blocos de `tile` px (computePixels), com retomada.

    Cada bloco vai para cache/tiles_<nome>_<assinatura>/ assim que chega; se a rodada cair, só faltam os que
    não foram salvos. `img_fn` só é chamado (e o Earth Engine só é contatado) se faltar algum bloco.
    """
    cache = E.P["cache"]
    final = cache / f"raster_{name}.npz"
    sig = md5(dict(bands=bands, res=res, W=W, H=H, grid=E.GRID, period=C.CFG["period"], v=RASTER_VERSION,
                   extra=E.BLD_SRC if name == "bld" else (E.LST_SIG if name.startswith("r30") else None)))
    if final.exists():
        try:
            d = np.load(final)
            if str(d["sig"]) == sig:
                print(f"{name}: carregado do cache → {final}")
                return {b: d[b] for b in bands}
            print(f"{name}: cache com outra configuração — baixando de novo")
        except Exception as ex:
            print(f"{name}: cache ilegível ({ex}) — baixando de novo")
    tdir = cache / f"tiles_{name}_{sig}"
    tdir.mkdir(parents=True, exist_ok=True)
    tiles = [(r0, c0) for r0 in range(0, H, tile) for c0 in range(0, W, tile)]
    todo = [t for t in tiles if not (tdir / f"{t[0]}_{t[1]}.npy").exists()]
    print(f"{name}: {len(tiles) - len(todo)}/{len(tiles)} blocos já salvos; baixando {len(todo)} "
          f"({C.DOWNLOAD_THREADS} em paralelo)")
    if todo:
        ee = ee_iniciar(E)
        img = img_fn(E)
        expr = ee.Image.cat([img.select(b).unmask(NODATA) for b in bands]).toFloat()
        lock, cont, t0 = threading.Lock(), [0], time.time()

        def baixar(rc):
            r0, c0 = rc
            h, w = min(tile, H - r0), min(tile, W - c0)
            req = {"expression": expr, "fileFormat": "NUMPY_NDARRAY",
                   "grid": {"dimensions": {"width": w, "height": h},
                            "affineTransform": {"scaleX": res, "shearX": 0, "translateX": E.X0 + c0 * res,
                                                "shearY": 0, "scaleY": -res, "translateY": E.Y1 - r0 * res},
                            "crsCode": C.CFG["crs"]}}
            for k in range(retries):
                try:
                    arr = ee.data.computePixels(req)
                    break
                except Exception as ex:
                    if k == retries - 1:
                        raise
                    print(f"   bloco {r0},{c0}: {str(ex)[:90]} — nova tentativa em {10 * (k + 1)}s", flush=True)
                    time.sleep(10 * (k + 1))
            p = tdir / f"{r0}_{c0}.npy"
            np.save(str(p) + ".tmp.npy", np.stack([arr[b].astype("float32") for b in bands]))
            os.replace(str(p) + ".tmp.npy", p)
            with lock:
                cont[0] += 1
                i = cont[0]
                if i % 10 == 0 or i == len(todo):
                    el = time.time() - t0
                    print(f"   {i}/{len(todo)} | {el / 60:.1f} min | faltam ~{el / i * (len(todo) - i) / 60:.1f} min",
                          flush=True)

        with ThreadPoolExecutor(max_workers=C.DOWNLOAD_THREADS) as ex:
            for f in as_completed([ex.submit(baixar, t) for t in todo]):
                f.result()
    out = np.full((len(bands), H, W), np.nan, "float32")
    for r0, c0 in tiles:
        a = np.load(tdir / f"{r0}_{c0}.npy")
        a[a <= NODATA + 1] = np.nan
        out[:, r0:r0 + a.shape[1], c0:c0 + a.shape[2]] = a
    data = {b: out[i] for i, b in enumerate(bands)}
    save_npz_atomic(final, sig=sig, **data)
    shutil.rmtree(tdir, ignore_errors=True)
    return data


def _gba_ler(f, bll):
    """Lê só os prédios que tocam a área. GeoParquet do GBA: filtra pela coluna 'bbox' sem carregar o arquivo todo."""
    import geopandas as gpd
    if not f.endswith(".parquet"):
        return gpd.read_file(f, bbox=bll)
    import pyarrow.compute as pc
    import pyarrow.dataset as pads
    dset = pads.dataset(f, format="parquet")
    names = dset.schema.names
    if "bbox" in names:
        w, s, e, n = bll
        flt = ((pc.field("bbox", "xmin") <= e) & (pc.field("bbox", "xmax") >= w)
               & (pc.field("bbox", "ymin") <= n) & (pc.field("bbox", "ymax") >= s))
        t = dset.to_table(columns=[c for c in names if c != "bbox"], filter=flt)
    else:
        t = dset.to_table()
    df = t.to_pandas()
    return gpd.GeoDataFrame(df, geometry=gpd.GeoSeries.from_wkb(df.pop("geometry"), crs=4326), crs=4326)


def _gba_local(E, bounds_utm):
    import geopandas as gpd
    from shapely.geometry import box
    bll = tuple(gpd.GeoSeries([box(*bounds_utm)], crs=C.CFG["crs"]).to_crs(4326).total_bounds)
    gb = pd.concat([_gba_ler(f, bll) for f in E.gba_files], ignore_index=True)
    # prédio na divisa de 40°N pode estar nos dois tiles; 'id' do GBA não é único, então compara a geometria
    gb = gb[~gb.geometry.to_wkb().duplicated()]
    return gb.to_crs(C.CFG["crs"])


def _extensao_tile_gba(nome):
    """Extensão (oeste, sul, leste, norte) de um tile do GBA pelo nome, ex.: w040_n00_w035_s05 → (-40, -5, -35, 0)."""
    m = re.findall(r"([ewns])(\d{2,3})", os.path.basename(nome).lower())
    if len(m) != 4:
        return None
    v = [(-1 if h in "ws" else 1) * int(n) for h, n in m]
    lons, lats = (v[0], v[2]), (v[1], v[3])
    return min(lons), min(lats), max(lons), max(lats)


def _fonte_predios(E):
    """Edificações: arquivos do GBA em dados_entrada/gba/ (o tile ou os tiles de 5° × 5° que cobrem a cidade)."""
    from shapely.geometry import box
    from shapely.ops import unary_union
    E.gba_files = _arquivos(C.ENTRADA / "gba", ("parquet",))
    if not E.gba_files:
        raise FileNotFoundError(f"faltam os arquivos do GBA (.parquet) em {C.ENTRADA / 'gba'}")
    # FORTALEZA: confere pelo nome do tile se os arquivos cobrem a área inteira (em Pequim era um aviso fixo de 40°N)
    ext = [_extensao_tile_gba(f) for f in E.gba_files]
    if all(ext):
        falta = E.AREA_LL.difference(unary_union([box(*e) for e in ext]))
        if falta.area > 0:
            w, s, e, n = falta.bounds
            print(f"⚠ os arquivos do GBA não cobrem toda a área: falta a parte entre lon {w:.2f} a {e:.2f} e "
                  f"lat {s:.2f} a {n:.2f}. Baixe o tile de 5° × 5° correspondente (ver LEIA-ME.md).")
    src = dict(modo="local", arquivos=[os.path.basename(f) for f in E.gba_files])
    save_json_atomic(src, E.P["cache"] / "gba_origem.json")
    E.BLD_SRC = src
    print("Edificações: GBA local", src["arquivos"])


def etapa_dados(E):
    from shapely.geometry import box
    with Etapa("3. Dados do Earth Engine (Tabela 1) e edificações (GBA)"):
        _metadados_landsat(E)
        _fonte_predios(E)
        E.R30 = fetch_cached(E, f"r30_{C.VARIANTE}", _img30, ["LST", "ALB", "NOBS", "DEM"], 30, E.W30, E.H30)
        E.R100 = fetch_cached(E, "r100", _img100, ["NTL", "AOD"], 100, E.W100, E.H100)
        E.R10 = fetch_cached(E, "r10", _img10, ["WC", "TH"], 10, E.W10, E.H10)
        p = E.P["cache"] / "raster_bld.npz"
        s = md5(dict(grid=E.GRID, src=E.BLD_SRC))
        if p.exists() and str(np.load(p)["sig"]) == s:
            d = np.load(p)
            E.BLD = {k: d[k] for k in ("frac", "h", "h2")}
            print("bld: carregado do cache →", p)
        else:
            t0 = time.time()
            gb = _gba_local(E, (E.X0, E.Y0, E.X1, E.Y1))
            gb = gb[gb.intersects(box(E.X0, E.Y0, E.X1, E.Y1))]
            hprop = next((c for c in C.GBA_HEIGHT_CANDS if c in gb.columns), None)
            print(f"GBA local: {len(gb):,} edificações | altura: {hprop} — rasterizando a 2,5 m…")
            f_, h_, h2_ = core.rasterize_buildings(gb, hprop, E.X0, E.Y1, E.W10, E.H10)
            E.BLD = dict(frac=f_, h=h_, h2=h2_)
            save_npz_atomic(p, sig=s, **E.BLD)
            print(f"bld: rasterizado em {(time.time() - t0) / 60:.1f} min")
            del gb
        for nm, R in (("30 m", E.R30), ("100 m", E.R100), ("10 m", E.R10), ("edificações", E.BLD)):
            print(f"  {nm}:", {k: (round(float(np.nanmean(v)), 3), f"{np.isnan(v).mean():.1%} NaN") for k, v in R.items()})
    return E


# =============================================================================== 4. fatores por bloco
def etapa_fatores(E):
    import geopandas as gpd
    with Etapa("4. Fatores por bloco (Tabela S2 reconstruída)"):
        cache = E.P["cache"]
        # Altura dos prédios por bloco a partir das pegadas do GBA (H08): média simples e DP amostral (n − 1)
        pred_path = cache / "predios_blocos.csv"
        E.PRED_SIG = md5(dict(blocks=(load_json(E.BLOCKS_SIG_PATH, {}) or {}).get("sig"), bld=E.BLD_SRC, n=E.NB, v=1))
        if pred_path.exists() and (load_json(str(pred_path) + ".json", {}) or {}).get("sig") == E.PRED_SIG:
            E.PRED = pd.read_csv(pred_path, index_col="block_id")
            print("Prédios por bloco lidos do cache:", pred_path)
        else:
            t0 = time.time()
            gb = _gba_local(E, tuple(E.blocks.total_bounds))
            hc = next(c for c in C.GBA_HEIGHT_CANDS if c in gb.columns)
            pt = gpd.GeoDataFrame(dict(h=pd.to_numeric(gb[hc], errors="coerce").to_numpy()),
                                  geometry=gb.representative_point().to_numpy(), crs=C.CFG["crs"])
            pt = pt[pt.h > 0]
            j = gpd.sjoin(pt, E.blocks[["block_id", "geometry"]], predicate="within", how="inner")
            E.PRED = j.groupby("block_id").h.agg(n_predios="size", BH="mean", BHsd="std").fillna({"BHsd": 0.0})
            E.PRED.to_csv(pred_path)
            save_json_atomic(dict(sig=E.PRED_SIG), str(pred_path) + ".json")
            print(f"Prédios por bloco: {len(j):,} de {len(pt):,} prédios em {len(E.PRED):,} blocos ({time.time() - t0:.0f}s)")
            del gb, pt, j

        fact_path = cache / f"fatores_blocos_{C.VARIANTE}.csv"
        E.FACT_SIG = md5(dict(bid=E.BID_SIG, wc=C.CFG["worldcover_map"], thr=C.CFG["bld_thr"],
                              only=C.CFG["bld_only_builtup"], bld=E.BLD_SRC, v=FACT_VERSION, n=E.NB, lst=E.LST_SIG,
                              pred=E.PRED_SIG))
        if fact_path.exists() and (load_json(str(fact_path) + ".json", {}) or {}).get("sig") == E.FACT_SIG:
            DF = pd.read_csv(fact_path)
            print("Fatores lidos do cache:", fact_path)
        else:
            t0 = time.time()
            BID, NB, R10, R30, R100, BLD = E.BID, E.NB, E.R10, E.R30, E.R100, E.BLD
            LC10 = core.reclass_landcover(R10["WC"], BLD["frac"], C.CFG["worldcover_map"], C.CFG["bld_thr"],
                                          C.CFG["bld_only_builtup"])
            sh = core.landcover_shares(BID, NB, LC10)
            up3 = lambda a: core.up(a, 3, BID.shape)
            up10 = lambda a: core.up(a, 10, BID.shape)
            f = BLD["frac"].astype("float64")
            sw = core.block_sums(BID, NB, BLD["h"], weights=f)[1]
            swh = core.block_sums(BID, NB, BLD["h"], weights=f)[0]
            swh2 = core.block_sums(BID, NB, BLD["h2"], weights=f)[0]
            with np.errstate(invalid="ignore", divide="ignore"):
                BH_pond = np.where(sw > 0, swh / sw, 0.0)
                BHsd_pond = np.where(sw > 0, np.sqrt(np.maximum(swh2 / sw - BH_pond ** 2, 0)), 0.0)
            BH = np.r_[np.nan, E.PRED.BH.reindex(range(1, NB + 1)).fillna(0).to_numpy()]      # H08: por prédio
            BHsd = np.r_[np.nan, E.PRED.BHsd.reindex(range(1, NB + 1)).fillna(0).to_numpy()]
            ALB10 = up3(R30["ALB"]) * 100                                         # albedo em % (H17)
            cols = dict(
                LST=core.block_mean(BID, NB, up3(R30["LST"])),
                NOBS=core.block_mean(BID, NB, up3(R30["NOBS"])),
                ALB_Imp=core.block_mean(BID, NB, ALB10, mask=LC10 == core.CODE["Imp"]),   # H10
                ALB_Bld=core.block_mean(BID, NB, ALB10, mask=LC10 == core.CODE["Bld"]),
                BH=BH, BHsd=BHsd, BH_pond=BH_pond, BHsd_pond=BHsd_pond,
                TH=np.nan_to_num(core.block_mean(BID, NB, R10["TH"], mask=R10["TH"] > 0), nan=0.0),   # H09
                DEM=core.block_mean(BID, NB, up3(R30["DEM"])),
                NTL=core.block_mean(BID, NB, up10(R100["NTL"])),
                AOD=core.block_mean(BID, NB, up10(R100["AOD"])),
            )
            del ALB10, f
            print(f"  composição e variáveis contínuas: {time.time() - t0:.0f}s; métricas de paisagem (alguns minutos)…",
                  flush=True)
            cfgm = core.landscape_metrics(BID, LC10, NB)
            print(f"  métricas de paisagem: {time.time() - t0:.0f}s")
            DF = pd.concat([pd.DataFrame(dict(block_id=np.arange(NB + 1))), sh, pd.DataFrame(cols), cfgm], axis=1).iloc[1:]
            cx, cy = gpd.GeoSeries([E.CENTER], crs=4326).to_crs(C.CFG["crs"]).iloc[0].coords[0]
            rp = E.blocks.set_index("block_id").representative_point()
            DF["X"], DF["Y"] = rp.x.reindex(DF.block_id).values, rp.y.reindex(DF.block_id).values
            DF["DTC"] = np.hypot(DF.X - cx, DF.Y - cy) / 1000                      # km até o centro (config.NOME_CENTRO)
            b_ = E.blocks.set_index("block_id").reindex(DF.block_id)
            DF["Area"] = b_.area.values                                           # m²
            DF["Peri"] = b_.length.values                                         # m
            DF["SI"] = DF.Peri / (2 * np.sqrt(np.pi * DF.Area))                   # índice de forma
            ll = gpd.GeoSeries(gpd.points_from_xy(DF.X, DF.Y), crs=C.CFG["crs"]).to_crs(4326)
            DF["Lon"], DF["Lat"] = ll.x.values, ll.y.values
            DF.to_csv(fact_path, index=False)
            save_json_atomic(dict(sig=E.FACT_SIG), str(fact_path) + ".json")
            print(f"Fatores calculados em {time.time() - t0:.0f}s e salvos → {fact_path}")
            E.LC10 = LC10

        DF["VALID"] = (np.isfinite(DF.LST) & (DF.n_px_valid >= C.CFG["min_block_ha"] * 100)
                       & DF[["DEM", "NTL", "AOD"]].notna().all(axis=1))
        E.DF = DF
        print("Datas Landsat por bloco (NOBS):", DF.NOBS.round().value_counts().sort_index().astype(int).to_dict())
        print(f"blocos válidos: {int(DF.VALID.sum()):,} de {len(DF):,} | LST média {DF.LST[DF.VALID].mean():.2f} °C "
              f"| P_Bld>0 em {int((DF.VALID & (DF.P_Bld > 0)).sum()):,} blocos  [{C.REF}: 9.984 blocos; P_Bld>0 em 9.044]")
        desc = DF.loc[DF.VALID, ["LST"] + C.LC_T + ["P_Imp"] + C.MORPH_T + C.ALB_T
                      + ["DEM", "NTL", "AOD", "DTC", "Area", "Peri", "SI"]].describe().T.round(3)
        desc.to_csv(E.P["res"] / "T_descricao_fatores.csv")
        print(desc.to_string())
        _figura_f1(E)
    return E


def _figura_f1(E):
    """Conferência visual (Fig. 1c): LST e albedo por bloco, e cobertura do solo de um recorte."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    gdf = E.blocks.merge(E.DF, on="block_id")
    fig, ax = plt.subplots(1, 3, figsize=(20, 6.5))
    gdf[gdf.VALID].plot("LST", ax=ax[0], cmap="RdYlBu_r", legend=True, legend_kwds=dict(shrink=.7, label="LST (°C)"))
    gdf[gdf.VALID].plot("ALB_Imp", ax=ax[1], cmap="viridis", legend=True, legend_kwds=dict(shrink=.7, label="ALB_Imp (%)"))
    ax[0].set_title(f"LST média {C.CFG['period'][0]} a {C.CFG['period'][1]} por bloco")
    ax[1].set_title("Albedo das superfícies impermeáveis")
    r, c = E.H10 // 2, E.W10 // 2
    crop = core.reclass_landcover(E.R10["WC"][r - 150:r + 150, c - 150:c + 150], E.BLD["frac"][r - 150:r + 150, c - 150:c + 150],
                                  C.CFG["worldcover_map"], C.CFG["bld_thr"], C.CFG["bld_only_builtup"])
    cm = ListedColormap(["white", "#1a9641", "#a6d96a", "#ffd92f", "#d8b365", "#2b83ba", "#404040", "#a0a0a0"])
    ax[2].imshow(crop, cmap=cm, vmin=0, vmax=7, interpolation="nearest")
    ax[2].set_title("Cobertura 10 m (recorte central 3 × 3 km)")
    ax[2].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cm(i)) for i in range(1, 8)], labels=core.CLASSES,
                 loc="lower right", fontsize=8)
    for a in ax:
        a.axis("off")
    plt.tight_layout()
    plt.savefig(E.P["fig"] / "F1_area_lst_albedo.png", dpi=150)
    plt.close(fig)


# =============================================================================== 5. suporte (Tabela S3)
def etapa_suporte(E):
    with Etapa("5. Desenho causal e suporte dos tratamentos (Tabela S3)"):
        print(f"Colunas 'artigo_*' = valores de {C.REF}, só para comparar. Diferenças em {C.CIDADE} são esperadas.")
        DF, rows = E.DF, []
        for t in C.TREATMENTS:
            v = DF.loc[DF.VALID, t]
            pos = v[v > 0]
            rows.append(dict(tratamento=t, prop_zero=float((v.fillna(0) <= 0).mean()), n_pos=int(len(pos)),
                             P5=pos.quantile(.05), mediana=pos.median(), P95=pos.quantile(.95),
                             n_cov=len(C.COV[t]), covariaveis=", ".join(C.COV[t])))
        S = pd.DataFrame(rows).set_index("tratamento")
        for c, k in (("n_pos", 0), ("P5", 2), ("mediana", 3), ("P95", 4)):
            S[f"artigo_{c}"] = [C.PAPER_S3[t][k] for t in S.index]
        S["razao_mediana"] = S.mediana / S.artigo_mediana
        print(S[["n_pos", "artigo_n_pos", "P5", "artigo_P5", "mediana", "artigo_mediana", "P95", "artigo_P95",
                 "razao_mediana", "n_cov"]].round(3).to_string())
        far = S.index[(S.razao_mediana - 1).abs() > 0.15].tolist()
        print(f"Tratamentos com mediana > 15% diferente de {C.REF}:", far or "nenhum")
        S.to_csv(E.P["res"] / "TS3_suporte_tratamentos.csv")
        E.SUPPORT = S
    return E


# =============================================================================== 6. florestas causais
def _tseed(t, v):   # semente estável por tratamento e variante
    return C.CFG["seed"] + int(hashlib.md5(f"{t}|{v}".encode()).hexdigest()[:6], 16) % 10_000


def _design(E, t, v):
    DF = E.DF
    cov = [c for c in C.COV[t] if not (v == "sem_ntl_aod" and c in ("NTL", "AOD"))]
    d = DF[DF.VALID & (DF[t] > 0)].dropna(subset=[t, "LST"] + cov)
    rng = np.random.default_rng(_tseed(t, v))
    if v == "subamostra":
        d = d.iloc[np.sort(rng.choice(len(d), int(C.CFG["subset_frac"] * len(d)), replace=False))]
    Y, T, X = (np.array(d.LST, dtype=float), np.array(d[t], dtype=float), np.array(d[cov], dtype=float))
    if v == "placebo":
        T = rng.permutation(T)
    if v == "causa_comum":
        X = np.column_stack([X, rng.normal(size=len(X))])
    return d, Y, T, X, cov


def _fit_key(E, t, v):
    """Assinatura do ajuste: tratamento, variante, covariáveis, parâmetros da floresta e dados (tabela de fatores)."""
    return md5(dict(t=t, v=v, cov=C.COV[t], n_trees=C.CFG["n_trees"], leaf=C.CFG["min_leaf"], cv=C.CFG["cv"],
                    seed=C.CFG["seed"], data=E.DATA_HASH, ver=FIT_VERSION))


def _fit_salvo(E, t, v):
    """Ajuste já salvo com a mesma assinatura (ou None)."""
    old = load_json(E.P["ajustes"] / f"{t}__{v}.json")
    return old if old and old.get("key") == _fit_key(E, t, v) else None


def _run_fit(E, t, v):
    key = _fit_key(E, t, v)
    jp, npz = E.P["ajustes"] / f"{t}__{v}.json", E.P["ajustes"] / f"{t}__{v}.npz"
    old = load_json(jp)
    if old and old.get("key") == key:
        return old, False
    d, Y, T, X, cov = _design(E, t, v)
    if len(Y) < C.CFG["min_n"]:                                  # H21
        res = dict(n=int(len(Y)), ate=np.nan, half_width=np.nan, ci_low=np.nan, ci_high=np.nan, significativo=False,
                   pulado=f"menos de {C.CFG['min_n']} blocos com {t} > 0", segundos=0.0, key=key, tratamento=t,
                   variante=v, covariaveis=cov)
        print(f"   {t} ({v}): pulado — {res['pulado']}")
        save_json_atomic(res, jp)
        return res, True
    res, cate = core.fit_causal_forest(Y, T, X, n_trees=C.CFG["n_trees"], min_leaf=C.CFG["min_leaf"], cv=C.CFG["cv"],
                                       seed=_tseed(t, v), n_jobs=E.n_jobs, alpha=C.CFG["alpha"],
                                       xy=d[["X", "Y"]].to_numpy(), extras=(v == "principal"))
    res.update(key=key, tratamento=t, variante=v, covariaveis=cov)
    if v == "principal":
        save_npz_atomic(npz, block_id=d.block_id.to_numpy(), cate=cate.astype("float32"))
    save_json_atomic(res, jp)
    return res, True


def etapa_modelos(E):
    with Etapa(f"6. Florestas causais ({C.CFG['n_trees']} árvores, folha mínima {C.CFG['min_leaf']})"):
        import econml
        import lightgbm
        print("econml", econml.__version__, "| lightgbm", lightgbm.__version__, "| núcleos:", os.cpu_count(),
              "| n_jobs:", E.n_jobs)
        E.DATA_HASH = md5(pd.util.hash_pandas_object(E.DF.round(6), index=False).sum())
        jobs = [(t, v) for v in E.variantes for t in E.tratamentos]          # todos os principais primeiro
        n_pend = sum(_fit_salvo(E, t, v) is None for t, v in jobs)
        if n_pend == 0:
            print(f"Os {len(jobs)} ajustes já existem em {E.P['ajustes']} com a mesma assinatura de dados e "
                  "configuração: carregando os resultados salvos (nada é reajustado).")
        else:
            print(f"{len(jobs)} ajustes planejados: {len(jobs) - n_pend} carregados do que já foi salvo, "
                  f"{n_pend} a ajustar (dados ou configuração novos, ou ajuste ainda não feito)")
        rows, t0, n_new = [], time.time(), 0
        for i, (t, v) in enumerate(jobs):
            r, new = _run_fit(E, t, v)
            rows.append(r)
            if new:
                n_new += 1
                el = time.time() - t0
                print(f"[{i + 1}/{len(jobs)}] {v:11s} {t:9s} n={r['n']:5d}  ATE {r['ate']:+.4f} ± {r['half_width']:.4f}  "
                      f"({r['segundos']:.0f}s; faltam ~{el / n_new * max(n_pend - n_new, 0) / 60:.0f} min)", flush=True)
        R = pd.DataFrame(rows)
        z = 1.959963984540054
        se = R["se_econml"] if C.CFG["se_method"] == "econml" else R["se"]
        R["se_usado"] = se.fillna(R.get("se", np.nan) if C.CFG["se_method"] == "econml" else R["se_econml"])
        R["half_width"] = z * R["se_usado"]
        R["ci_low"], R["ci_high"] = R.ate - R.half_width, R.ate + R.half_width
        R["significativo"] = (R.ci_low > 0) | (R.ci_high < 0)
        R.drop(columns=["covariaveis"]).to_csv(E.P["res"] / "ajustes_todos.csv", index=False)
        print(f"{len(R)} ajustes ({len(R) - n_new} carregados, {n_new} novos nesta rodada) | "
              f"IC 95% com SE '{C.CFG['se_method']}'")
        E.RESULTS = R
        _imprimir_ajustes(R)
    return E


def _imprimir_ajustes(R):
    """Mostra os resultados das florestas: tabela da variante principal e ATE de todas as variantes."""
    PR = R[R.variante == "principal"].set_index("tratamento").reindex(C.TREATMENTS)
    T = pd.DataFrame(dict(n=PR.n, ATE=PR.ate, IC_inf=PR.ci_low, IC_sup=PR.ci_high,
                          signif=np.where(PR.significativo.astype(bool), "sim", "não"),
                          artigo=[C.PAPER_ATE.get(t, (np.nan, None))[0] for t in PR.index],
                          artigo_signif=["sim" if t in C.PAPER_SIG else "não" for t in PR.index]))
    print(f"\nVariante principal (ATE em °C por unidade do tratamento; IC 95%). 'artigo' = {C.REF}, só referência:")
    print(T.round(4).to_string())
    if R.variante.nunique() > 1:
        V = R.pivot(index="tratamento", columns="variante", values="ate").reindex(C.TREATMENTS)
        V = V[[v for v in C.VARIANTES if v in V.columns]]
        print("\nATE por variante (refutações e sensibilidade sem NTL/AOD):")
        print(V.round(4).to_string())


# =============================================================================== 7. figuras e resumo
def etapa_figuras(E):
    import matplotlib.pyplot as plt
    with Etapa("7. Figuras 3 a 6, mapa de CATE e quadro-resumo"):
        P, R, DF = E.P, E.RESULTS, E.DF
        TR = [t for t in C.TREATMENTS if t in set(R.tratamento)]
        MAIN = R[R.variante == "principal"].set_index("tratamento").reindex(TR)

        # Fig. 3abc
        CF3 = ["PD_Tree", "PD_Bld", "LSI_Tree", "LSI_Bld", "LPI_Tree", "LPI_Bld"]
        grupos = [(g, tt) for g, tt in zip((C.LC_T, C.MORPH_T + C.ALB_T, CF3),
                                          ("(a) Cobertura (substitui P_Imp)", "(b) Morfologia 3D e albedo",
                                           "(c) Configuração (amostra)")) if all(t in MAIN.index for t in g)]
        if grupos:
            fig, ax = plt.subplots(1, len(grupos), figsize=(6 * len(grupos), 5), squeeze=False)
            for a, (group, title) in zip(ax[0], grupos):
                g = MAIN.loc[group[::-1]]
                col = np.where(~g.significativo.astype(bool), "gray", np.where(g.ate > 0, "#d7301f", "#2171b5"))
                for k, (x_, e_, c_) in enumerate(zip(g.ate, g.half_width, col)):
                    a.errorbar(x_, k, xerr=e_, fmt="none", ecolor=c_, capsize=4)
                a.scatter(g.ate, range(len(g)), c=col, marker="s", s=40, zorder=3, label=C.CIDADE)
                a.scatter([C.PAPER_ATE.get(t, (np.nan, None))[0] for t in g.index], range(len(g)), marker="x", c="k",
                          s=40, zorder=4, label=C.REF)
                a.axvline(0, ls="--", c="gray")
                a.set_yticks(range(len(g)))
                a.set_yticklabels(g.index)
                a.set_title(title)
                a.set_xlabel("ATE com IC 95% (°C por unidade)")
            ax[0][0].legend(loc="lower right")
            plt.tight_layout()
            plt.savefig(P["fig"] / "F3abc_ate.png", dpi=150)
            plt.close(fig)

        # Fig. 3d — refutação
        if {"placebo", "causa_comum", "subamostra"} <= set(R.variante):
            REF = R.pivot(index="tratamento", columns="variante", values="ate").reindex(TR)
            fig, a = plt.subplots(figsize=(18, 4.5))
            x = np.arange(len(REF))
            for v, mk, c in (("placebo", "x", "gray"), ("causa_comum", "s", "#2171b5"), ("subamostra", "^", "#1a9641"),
                             ("principal", "o", "#e6550d")):
                a.scatter(x, REF[v], marker=mk, c=c, label=v, zorder=3 if v == "principal" else 2)
            a.axhline(0, ls="--", c="gray")
            a.set_xticks(x)
            a.set_xticklabels(REF.index, rotation=45, ha="right")
            a.set_ylabel("ATE (°C)")
            a.set_title("(d) Testes de refutação")
            a.legend()
            plt.tight_layout()
            plt.savefig(P["fig"] / "F3d_refutacao.png", dpi=150)
            plt.close(fig)
            pl = R[R.variante == "placebo"]
            print(f"Placebo: {int(pl.significativo.sum())}/{len(pl)} significativos (esperado ≈ 5%); "
                  f"|ATE placebo| mediano {pl.ate.abs().median():.4f}")
            k8 = [t for t in C.PAPER_SIG if t in REF.index]
            for v in ("causa_comum", "subamostra"):
                rel = ((REF[v] - REF.principal) / REF.principal.abs()).loc[k8]
                print(f"{v}: variação relativa nos efeitos significativos em {C.REF} — mediana {rel.abs().median():.1%}, "
                      f"máx {rel.abs().max():.1%}")

        # CATEs por bloco
        CATE = {}
        for t in TR:
            p = P["ajustes"] / f"{t}__principal.npz"
            if p.exists():
                d = np.load(p)
                CATE[t] = pd.Series(d["cate"], index=d["block_id"])
        DFI = DF.set_index("block_id")
        DFI["BUILT"] = np.where(DFI.P_Bld > C.CFG["builtup_pbld"], "Built-up", "Natural")
        K8 = [t for t in C.KEY8 if t in CATE]

        # Fig. 4 — dose-resposta
        fig, ax = plt.subplots(2, 4, figsize=(20, 9))
        SLOPES = {}
        for a, t in zip(ax.ravel(), C.KEY8):
            if t not in CATE:
                a.set_title(f"{t}: sem ajuste")
                continue
            c = CATE[t]
            x = DFI.loc[c.index, t]
            a.hexbin(x, c, gridsize=35, cmap="viridis", mincnt=1)
            b1, b0 = np.polyfit(x, c, 1)
            xx = np.linspace(x.min(), x.max(), 50)
            a.plot(xx, b0 + b1 * xx, "r--")
            a.axhline(0, c="k", ls="--", lw=.8)
            SLOPES[t] = dict(inclinacao=b1, intercepto=b0, cate_P5=float(b0 + b1 * x.quantile(.05)),
                             cate_P95=float(b0 + b1 * x.quantile(.95)), artigo=C.PAPER_SLOPE[t])
            a.set_title(f"{t}: inclinação {b1:+.2e}  [{C.REF}: {C.PAPER_SLOPE[t]}]", fontsize=10)
            a.set_xlabel(t)
            a.set_ylabel("CATE (°C)")
        plt.tight_layout()
        plt.savefig(P["fig"] / "F4_dose_resposta.png", dpi=150)
        plt.close(fig)
        pd.DataFrame(SLOPES).T.to_csv(P["res"] / "T_dose_resposta.csv")

        # Fig. 5 — interações
        PAIRS = [("P_Tree", "P_Bld"), ("P_Tree", "BH"), ("P_Tree", "DEM"), ("P_Bld", "BH"), ("BH", "BHsd"),
                 ("BHsd", "P_Bld"), ("BHsd", "BH"), ("ALB_Imp", "P_Imp"), ("ALB_Bld", "P_Bld")]
        fig, ax = plt.subplots(3, 3, figsize=(18, 13))
        INTER, CURVAS = [], []
        for a, (t, z) in zip(ax.ravel(), PAIRS):
            if t not in CATE:
                continue
            c = CATE[t]
            d = DFI.loc[c.index, [z, "BUILT"]].assign(cate=c.values)
            edges = np.unique(np.nanquantile(d[z], np.linspace(0, 1, 11)))
            for grp, col in (("Built-up", "#08519c"), ("Natural", "#9ecae1")):
                g = d[d.BUILT == grp]
                if len(g) < 20:
                    continue
                b = pd.cut(g[z], edges, include_lowest=True)
                m = g.groupby(b, observed=True).cate.agg(["mean", "size"])
                a.plot([iv.mid for iv in m.index], m["mean"], "o-", c=col, label=f"{grp} (n={len(g)})")
                INTER.append(dict(tratamento=t, ao_longo_de=z, grupo=grp, n=len(g), cate_media=g.cate.mean()))
                CURVAS += [dict(tratamento=t, ao_longo_de=z, grupo=grp, centro=iv.mid, cate_media=mm, n=nn)
                           for iv, mm, nn in zip(m.index, m["mean"], m["size"])]
            a.axhline(0, c="gray", ls="--")
            a.set_xlabel(z)
            a.set_ylabel(f"CATE de {t} (°C)")
            a.set_title(f"{t} ao longo de {z}")
            a.legend(fontsize=8)
        plt.tight_layout()
        plt.savefig(P["fig"] / "F5_interacoes.png", dpi=150)
        plt.close(fig)
        pd.DataFrame(CURVAS).to_csv(P["res"] / "T_interacoes_curvas.csv", index=False)
        if INTER:
            INTER = pd.DataFrame(INTER).drop_duplicates(["tratamento", "grupo"]).pivot(
                index="tratamento", columns="grupo", values="cate_media")
            print(INTER.round(4).to_string())
            INTER.to_csv(P["res"] / "T_interacoes.csv")

        # Fig. 6 — CATE por faixa de distância ao centro
        dv = DFI.loc[DFI.VALID, "DTC"]
        nb = C.CFG["dtc_bins"]
        edges = np.linspace(dv.min(), dv.max(), nb + 1)
        fig, ax = plt.subplots(2, 4, figsize=(20, 9))
        MED, MEAN = {}, {}
        for a, t in zip(ax.ravel(), C.KEY8):
            if t not in CATE:
                continue
            c = CATE[t]
            b = np.clip(np.digitize(DFI.loc[c.index, "DTC"], edges[1:-1]) + 1, 1, nb)
            data = [c.values[b == k] for k in range(1, nb + 1)]
            a.boxplot(data, showfliers=False)
            a.axhline(0, c="gray", ls="--")
            MED[t] = {f"faixa_{k}": float(np.median(v)) if len(v) else np.nan for k, v in enumerate(data, start=1)}
            MEAN[t] = {f"faixa_{k}": float(np.mean(v)) if len(v) else np.nan for k, v in enumerate(data, start=1)}
            for k, val in C.PAPER_DTC.get(t, {}).items():
                a.scatter(k, val, marker="x", c="r", zorder=3)
            a.set_title(f"{t} (x vermelho = {C.REF})")
            a.set_xticks(range(1, nb + 1))
            a.set_xticklabels([f"{k}\n({len(v)})" for k, v in enumerate(data, 1)])
        fig.suptitle("Faixas de DTC (km): " + " | ".join(f"{k}: {edges[k - 1]:.1f}–{edges[k]:.1f}" for k in range(1, nb + 1))
                     + f"   [{C.REF}: 0,51–33,72 km]")
        plt.tight_layout()
        plt.savefig(P["fig"] / "F6_dtc.png", dpi=150)
        plt.close(fig)
        MED, MEAN = pd.DataFrame(MED).T, pd.DataFrame(MEAN).T
        print("Medianas da CATE por faixa de DTC:\n" + MED.round(3).to_string())
        MED.to_csv(P["res"] / "T_dtc_medianas.csv")
        MEAN.to_csv(P["res"] / "T_dtc_medias_gate.csv")
        pd.DataFrame(dict(faixa=range(1, nb + 1), km_ini=edges[:-1], km_fim=edges[1:])).to_csv(
            P["res"] / "T_dtc_faixas.csv", index=False)

        # Fig. S1 — mapas de CATE
        mapas = [t for t in ("P_Tree", "ALB_Imp") if t in CATE]
        if mapas:
            fig, ax = plt.subplots(1, len(mapas), figsize=(8 * len(mapas), 7), squeeze=False)
            for a, t in zip(ax[0], mapas):
                g = E.blocks.merge(CATE[t].rename("cate"), left_on="block_id", right_index=True)
                q = np.nanquantile(np.abs(g.cate), .98)
                g.plot("cate", ax=a, cmap="RdBu_r", legend=True, vmin=-q, vmax=q,
                       legend_kwds=dict(shrink=.7, label=f"CATE de {t} (°C/%)"))
                a.set_title(f"CATE de {t} por bloco")
                a.axis("off")
            plt.tight_layout()
            plt.savefig(P["fig"] / "FS1_mapa_cate.png", dpi=150)
            plt.close(fig)

        # Quadro-resumo
        S = MAIN.reindex(columns=["n", "ate", "half_width", "ci_low", "ci_high", "significativo", "ate_dr", "se_econml",
                                  "sd_t_res", "moran_I", "moran_p", "robustness_value", "pulado"]).copy()
        S["artigo_ate"] = [C.PAPER_ATE.get(t, (np.nan, None))[0] for t in S.index]
        S["artigo_pm"] = [C.PAPER_ATE.get(t, (np.nan, None))[1] for t in S.index]
        S["artigo_sig"] = [t in C.PAPER_SIG for t in S.index]
        S["mesmo_sinal"] = np.sign(S.ate) == np.sign(S.artigo_ate)
        S["mesma_signif"] = S.significativo == S.artigo_sig
        S["artigo_sd_t_res"] = [C.PAPER_S3[t][5] for t in S.index]
        if "sem_ntl_aod" in set(R.variante):
            S["ate_sem_ntl_aod"] = R[R.variante == "sem_ntl_aod"].set_index("tratamento").ate.reindex(S.index)
            S["artigo_sem_ntl_aod"] = [C.PAPER_ATE_SEM.get(t, np.nan) for t in S.index]
        S.to_csv(P["res"] / "T_resumo_ate.csv")
        print(S[["n", "ate", "ci_low", "ci_high", "significativo", "artigo_ate", "artigo_sig"]].round(4).to_string())
        k8 = S.loc[[t for t in C.PAPER_SIG if t in S.index]]
        print(f"Efeitos significativos em {C.REF} ({len(k8)}): mesmo sinal {int(k8.mesmo_sinal.sum())}, "
              f"significativos aqui {int(k8.significativo.sum())}")
        cf = [t for t in C.CONFIG_T if t in S.index]
        print(f"Concordância de significância: {int(S.mesma_signif.sum())}/{len(S)} | "
              f"configuração significativa: {int(S.loc[cf].significativo.sum())}/{len(cf)}  [{C.REF}: 0/18]")
        if "ate_sem_ntl_aod" in S:
            ok = S.ate.notna() & S.ate_sem_ntl_aod.notna()
            r = np.corrcoef(S.ate[ok], S.ate_sem_ntl_aod[ok])[0, 1]
            rel = ((S.ate_sem_ntl_aod - S.ate) / S.ate.abs()).loc[k8.index].abs()
            print(f"Sem NTL/AOD: correlação dos ATEs {r:.3f} [{C.REF}: 0,990]; variação relativa nos principais "
                  f"{rel.min():.1%}–{rel.max():.1%} [{C.REF}: 2,7–8,1%]")
        import econml
        import lightgbm
        meta = dict(cidade=C.CIDADE, variante=C.VARIANTE, origem="notebook 00_aplicacao_Fortaleza.ipynb",
                    area=E.AREA_ORIGEM, centro=C.NOME_CENTRO, data=f"{datetime.datetime.now():%Y-%m-%d %H:%M}",
                    blocos=E.BLOCK_SOURCE, n_blocos_validos=int(DF.VALID.sum()), edificacoes=E.BLD_SRC.get("modo"),
                    landsat_cenas=E.META.get("landsat_cenas"), landsat_datas=E.META.get("datas"),
                    lst_offsets=E.META.get("offsets"), n_trees=C.CFG["n_trees"],
                    variantes=E.variantes, econml=econml.__version__, lightgbm=lightgbm.__version__,
                    nucleos=os.cpu_count(), cfg=C.CFG)
        save_json_atomic(meta, P["res"] / "metadados_execucao.json")
        E.RESUMO, E.CATE = S, CATE
    return E


# =============================================================================== mapa de conferência (geemap)
def mapa_conferencia(E, altura="850px"):
    """Mapa interativo (geemap): área de estudo e amostra de blocos sobre a LST do verão e o WorldCover."""
    import geemap
    import geopandas as gpd
    ee = ee_iniciar(E)
    _ee_base(E)
    m = geemap.Map(center=(C.AREA_CENTER[1], C.AREA_CENTER[0]), zoom=11, height=altura, ee_initialize=False)
    m.add_basemap("SATELLITE")
    lst = E._L8_RAW.map(_l8_prep(ee)).select("LST").mean()
    m.addLayer(lst, dict(min=26, max=46, palette=["313695", "74add1", "ffffbf", "fdae61", "f46d43", "a50026"]),
               f"LST média {C.CFG['period'][0]} a {C.CFG['period'][1]} (Landsat 8)", True, 0.5)
    m.addLayer(ee.ImageCollection("ESA/WorldCover/v100").first(), {}, "ESA WorldCover 2020", False)
    m.add_gdf(gpd.GeoDataFrame(geometry=[E.AREA_LL], crs=4326), layer_name="área de estudo",
              style=dict(color="#d7191c", weight=2, fillOpacity=0.0))
    if hasattr(E, "blocks"):
        amostra = E.blocks.sample(min(1500, len(E.blocks)), random_state=0).to_crs(4326)
        m.add_gdf(amostra[["block_id", "geometry"]], layer_name="blocos (amostra de 1.500)",
                  style=dict(color="#ffffff", weight=1, fillOpacity=0.0))
    b = E.AREA_LL.bounds
    m.fit_bounds([[b[1], b[0]], [b[3], b[2]]])
    return m
