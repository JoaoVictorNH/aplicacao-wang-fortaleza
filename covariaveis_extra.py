"""Covariáveis extras para Fortaleza: distância ao mar, distância a corpos d'água e renda (Censo 2022).

Entra como etapa "4b", logo depois de pc.etapa_fatores(E) no notebook:

    import covariaveis_extra as cx
    cx.etapa_covariaveis_extra(E)

Acrescenta três colunas a E.DF (uma linha por quarteirão):
    DMAR   distância média do quarteirão até o mar (km)
    DAGUA  distância média do quarteirão até a água interior mais próxima: rios, lagoas, açudes (km)
    RENDA  renda do responsável pelo domicílio no(s) setor(es) censitário(s) que cobrem o quarteirão (R$),
           média ponderada pela área de sobreposição

Não baixa nada do Earth Engine: usa o WorldCover que já está no cache (E.R10["WC"]), a grade de 10 m e os
quarteirões da etapa 2. A renda vem de arquivos do IBGE colocados à mão em dados_entrada/censo/ (ver
LEIA-ME_covariaveis_extra.md). O resultado fica em saidas/cache/covariaveis_extra.csv e só é recalculado
se os arquivos de entrada ou os parâmetros mudarem.

Opcional: linha de costa e rios do OpenStreetMap em dados_entrada/costa/ e dados_entrada/agua/. Se existirem,
são usados no lugar (costa) ou além (água) do WorldCover.
"""
from __future__ import annotations

import glob
import os
import re
import time

import numpy as np
import pandas as pd
from scipy import ndimage

import config as C
import pipeline_completo as pc
import wang_core as core

VERSAO = 1
WC_AGUA = 80                    # WorldCover: "Permanent water bodies" (inclui o mar junto à costa)

# parâmetros (podem ser mudados aqui; entram na assinatura do cache)
PAR = dict(
    abertura_mar_px=10,         # raio (px de 10 m) da "abertura" que separa o mar dos rios: canais < ~200 m saem do mar
    mar_min_km2=1.0,            # componente de água ligada à borda da grade com pelo menos isto é mar
    agua_min_px=10,             # manchas de água interior menores que 10 px (0,1 ha) são ruído e saem
    buffer_rio_osm_m=5.0,       # rios em linha do OSM viram faixa de 10 m de largura
)


def _arquivos(pasta, exts):
    return sorted(f for e in exts for f in glob.glob(os.path.join(str(pasta), f"*.{e}")))


def _assinatura_arquivos(fs):
    return [(os.path.basename(f), os.path.getsize(f)) for f in fs]


def _disco(r):
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return x * x + y * y <= r * r


# ------------------------------------------------------------------------------------------ mar e água
def mascaras_agua(wc, par=PAR):
    """Separa o mar da água interior a partir do WorldCover a 10 m.

    Mar = pixels de água ou sem dado (o WorldCover não cobre todo o oceano) ligados à borda da grade, com área
    grande, depois de uma "abertura" morfológica que corta rios e canais estreitos. A água interior é o resto da
    classe água (rios, lagoas, açudes), sem as manchas minúsculas.
    """
    agua_ou_vazio = (wc == WC_AGUA) | (wc == 0) | ~np.isfinite(wc)
    aberto = ndimage.binary_opening(agua_ou_vazio, structure=_disco(par["abertura_mar_px"]))
    lab, n = ndimage.label(aberto, structure=np.ones((3, 3), bool))
    borda = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    tam = np.bincount(lab.ravel(), minlength=n + 1)
    min_px = par["mar_min_km2"] * 1e6 / 100
    ids_mar = [i for i in borda if i > 0 and tam[i] >= min_px]
    mar = np.isin(lab, ids_mar)
    interior = (wc == WC_AGUA) & ~mar
    lab2, n2 = ndimage.label(interior, structure=np.ones((3, 3), bool))
    if n2:
        t2 = np.bincount(lab2.ravel(), minlength=n2 + 1)
        interior &= t2[lab2] >= par["agua_min_px"]
    return mar, interior


def _rasterizar_osm(fs, E, buffer_m):
    """Rasteriza na grade de 10 m linhas (buffer) e polígonos de água do OSM."""
    import geopandas as gpd
    from rasterio import features
    from rasterio.transform import from_origin
    gs = []
    for f in fs:
        g = gpd.read_file(f).to_crs(C.CFG["crs"]).geometry
        g = g[~g.is_empty & g.notna()]
        linhas = g.geom_type.isin(["LineString", "MultiLineString"])
        gs += list(g[linhas].buffer(buffer_m)) + list(g[~linhas])
    if not gs:
        return np.zeros((E.H10, E.W10), bool)
    return features.rasterize(((x, 1) for x in gs), out_shape=(E.H10, E.W10),
                              transform=from_origin(E.X0, E.Y1, 10, 10), fill=0, dtype="uint8").astype(bool)


def distancias(E, par=PAR):
    """DMAR e DAGUA (km) por quarteirão: média das distâncias dos pixels do quarteirão até o alvo."""
    wc = E.R10["WC"]
    mar, interior = mascaras_agua(wc, par)
    fontes = {}

    costa = _arquivos(C.ENTRADA / "costa", ("gpkg", "shp", "geojson"))
    if costa:                                           # linha de costa vetorial (OSM natural=coastline)
        import geopandas as gpd
        linha = gpd.GeoSeries(pd.concat([gpd.read_file(f).to_crs(C.CFG["crs"]).geometry for f in costa]),
                              crs=C.CFG["crs"]).union_all()
        rp = E.blocks.set_index("block_id").representative_point()
        dmar = pd.Series(rp.distance(linha).values / 1000, index=rp.index)
        fontes["mar"] = f"linha de costa vetorial: {[os.path.basename(f) for f in costa]}"
    else:
        if not mar.any():
            raise RuntimeError("Não encontrei o mar no WorldCover da grade. Coloque uma linha de costa do OSM em "
                               "dados_entrada/costa/ (ver LEIA-ME_covariaveis_extra.md).")
        d = ndimage.distance_transform_edt(~mar) * 10.0
        dmar = pd.Series(core.block_mean(E.BID, E.NB, d)[1:] / 1000, index=np.arange(1, E.NB + 1))
        fontes["mar"] = f"WorldCover classe 80 ligada à borda ({mar.mean():.1%} da grade)"

    agua_osm = _arquivos(C.ENTRADA / "agua", ("gpkg", "shp", "geojson"))
    if agua_osm:
        interior = interior | (_rasterizar_osm(agua_osm, E, par["buffer_rio_osm_m"]) & ~mar)
        fontes["agua"] = f"WorldCover + OSM {[os.path.basename(f) for f in agua_osm]}"
    else:
        fontes["agua"] = "WorldCover classe 80 sem o mar"
    if not interior.any():
        raise RuntimeError("Nenhum corpo d'água interior encontrado na grade.")
    d = ndimage.distance_transform_edt(~interior) * 10.0
    dagua = pd.Series(core.block_mean(E.BID, E.NB, d)[1:] / 1000, index=np.arange(1, E.NB + 1))
    E.MASCARA_MAR, E.MASCARA_AGUA = mar, interior
    return dmar, dagua, fontes


# ------------------------------------------------------------------------------------------ renda
def _ler_tabela_renda(f):
    """CSV do IBGE (pode estar dentro de .zip): separador ';', vírgula decimal, 'X' = dado sigiloso."""
    for enc in ("utf-8", "latin-1"):
        try:
            t = pd.read_csv(f, sep=";", dtype=str, encoding=enc)
            break
        except UnicodeDecodeError:
            continue
    if t.shape[1] == 1:                                  # alguns arquivos vêm com vírgula
        t = pd.read_csv(f, sep=",", dtype=str, encoding=enc)
    t.columns = [c.strip() for c in t.columns]
    return t


def _num(s):
    s = s.astype(str).str.strip().str.replace(".", "", regex=False).str.replace(",", ".", regex=False) \
        if s.astype(str).str.contains(",").any() else s.astype(str).str.strip()
    return pd.to_numeric(s, errors="coerce")             # 'X', '-', '' → NaN


def _codigo(s):
    return s.astype(str).map(lambda v: re.sub(r"\D", "", v)[:15])


def renda(E):
    """RENDA por quarteirão: média da renda dos setores censitários ponderada pela área de sobreposição.

    Setores sem renda divulgada (sigilo ou sem domicílios) recebem a renda do setor com dado mais próximo, para
    que nenhum quarteirão saia da análise. A coluna RENDA_IMPUTADA marca os quarteirões em que isso pesou.
    """
    import geopandas as gpd
    pasta = C.ENTRADA / "censo"
    malhas = _arquivos(pasta, ("gpkg", "shp", "geojson", "zip"))
    malhas = [f for f in malhas if not re.search(r"renda|rendimento|agregado", os.path.basename(f), re.I)]
    tabs = [f for f in _arquivos(pasta, ("csv", "zip")) if re.search(r"renda|rendimento|agregado",
                                                                     os.path.basename(f), re.I)]
    if not malhas or not tabs:
        raise FileNotFoundError(
            f"Faltam os arquivos do Censo 2022 em {pasta}: a malha de setores (ex.: CE_setores_CD2022.zip ou .gpkg) e "
            "a tabela de renda (Agregados_por_setores_renda_responsavel_*.zip ou .csv). Ver LEIA-ME_covariaveis_extra.md.")
    f_malha, f_tab = malhas[0], tabs[0]
    st = gpd.read_file(f_malha)
    st = st.to_crs(C.CFG["crs"])
    cod_m = next((c for c in st.columns if c.upper() == "CD_SETOR"), None)
    if cod_m is None:
        raise KeyError(f"A malha {os.path.basename(f_malha)} não tem a coluna CD_SETOR. Colunas: {list(st.columns)}")
    st = st[st.intersects(E.SA_UTM.buffer(2000))].copy()
    st["cod"] = _codigo(st[cod_m])

    t = _ler_tabela_renda(f_tab)
    cod_t = next((c for c in t.columns if c.upper() == "CD_SETOR"), None)
    col = next((c for c in C.RENDA_COLUNAS if c in t.columns), None)
    if cod_t is None or col is None:
        raise KeyError(f"A tabela {os.path.basename(f_tab)} precisa de CD_SETOR e de uma destas colunas "
                       f"{C.RENDA_COLUNAS}. Colunas encontradas: {list(t.columns)[:30]}")
    t = pd.DataFrame(dict(cod=_codigo(t[cod_t]), renda=_num(t[col]))).drop_duplicates("cod")
    st = st.merge(t, on="cod", how="left")
    st["renda_imp"] = np.nan
    n_set, n_sem = len(st), int(st.renda.isna().sum())
    print(f"Renda: coluna {col} de {os.path.basename(f_tab)} | {n_set:,} setores na área, {n_sem:,} sem valor "
          f"(sigilo ou sem domicílios) → recebem o setor vizinho com dado")
    if st.renda.notna().sum() == 0:
        raise ValueError("Nenhum setor da área teve renda reconhecida: confira se o código CD_SETOR da malha e o da "
                         "tabela são do mesmo Censo (2022).")
    com = st[st.renda.notna()]
    sem = st[st.renda.isna()]
    if len(sem):
        viz = gpd.sjoin_nearest(sem[["cod", "geometry"]].assign(geometry=sem.representative_point()),
                                com[["renda", "geometry"]], how="left").groupby(level=0).renda.first()
        st.loc[sem.index, "renda_imp"] = viz
    st["imputado"] = st.renda.isna()
    st["renda"] = st.renda.fillna(st.renda_imp)

    b = E.blocks[["block_id", "geometry"]]
    ov = gpd.overlay(b, st[["renda", "imputado", "geometry"]], how="intersection", keep_geom_type=True)
    ov["a"] = ov.area
    ov["ra"], ov["ia"] = ov.renda * ov.a, ov.imputado * ov.a
    g = ov.groupby("block_id")[["ra", "ia", "a"]].sum()
    r = (g.ra / g.a).reindex(range(1, E.NB + 1))
    imp = (g.ia / g.a).reindex(range(1, E.NB + 1))
    falta = r.isna()
    if falta.any():                                      # quarteirão fora de qualquer setor (raro: borda/mar)
        rp = b.set_index("block_id").representative_point()[falta[falta].index]
        nn = gpd.sjoin_nearest(gpd.GeoDataFrame(geometry=rp, crs=C.CFG["crs"]), com[["renda", "geometry"]])
        r[falta] = nn.groupby(level=0).renda.first().reindex(r[falta].index).values
        imp[falta] = 1.0
    fonte = dict(malha=os.path.basename(f_malha), tabela=os.path.basename(f_tab), coluna=col,
                 setores=n_set, setores_sem_valor=n_sem)
    return r, imp, fonte, _assinatura_arquivos([f_malha, f_tab])


# ------------------------------------------------------------------------------------------ etapa
def etapa_covariaveis_extra(E):
    """Etapa 4b: calcula (ou lê do cache) DMAR, DAGUA e RENDA e acrescenta a E.DF."""
    with pc.Etapa("4b. Covariáveis extras: distância ao mar, distância à água e renda (Censo 2022)"):
        cache = E.P["cache"] / "covariaveis_extra.csv"
        ent = {k: _assinatura_arquivos(_arquivos(C.ENTRADA / k, ("gpkg", "shp", "geojson", "zip", "csv")))
               for k in ("costa", "agua", "censo")}
        sig = pc.md5(dict(v=VERSAO, par=PAR, bid=E.BID_SIG, wc=str(np.nansum(E.R10["WC"])), ent=ent,
                          col=C.RENDA_COLUNAS, quer=C.COV_EXTRA))
        if cache.exists() and (pc.load_json(str(cache) + ".json", {}) or {}).get("sig") == sig:
            X = pd.read_csv(cache, index_col="block_id")
            print("Covariáveis extras lidas do cache:", cache)
        else:
            t0 = time.time()
            X = pd.DataFrame(index=pd.Index(np.arange(1, E.NB + 1), name="block_id"))
            fontes = {}
            if {"DMAR", "DAGUA"} & set(C.COV_EXTRA):
                X["DMAR"], X["DAGUA"], f = distancias(E)
                fontes.update(f)
            if "RENDA" in C.COV_EXTRA:
                X["RENDA"], X["RENDA_IMPUTADA"], f, _ = renda(E)
                fontes["renda"] = f
            X.to_csv(cache)
            pc.save_json_atomic(dict(sig=sig, fontes=fontes), str(cache) + ".json")
            print(f"Calculadas em {time.time() - t0:.0f}s → {cache}")
            for k, v in fontes.items():
                print(f"  {k}: {v}")
        X = X[[c for c in X.columns if c in C.COV_EXTRA or c == "RENDA_IMPUTADA"]]
        DF = E.DF.drop(columns=[c for c in X.columns if c in E.DF.columns])
        DF = DF.merge(X, left_on="block_id", right_index=True, how="left")
        DF["VALID"] = DF.VALID & DF[C.COV_EXTRA].notna().all(axis=1)
        E.DF = DF
        v = DF[DF.VALID]
        print(f"Quarteirões válidos: {int(DF.VALID.sum()):,}")
        print(v[C.COV_EXTRA].describe().T.round(3).to_string())
        if "RENDA_IMPUTADA" in v:
            print(f"Renda imputada pelo setor vizinho em {(v.RENDA_IMPUTADA > 0.5).mean():.1%} dos quarteirões")
        print("Correlação (Spearman) com a LST e os tratamentos principais:")
        cols = [c for c in ["LST", "P_Tree", "TH", "ALB_Imp", "ALB_Bld", "DTC", "NTL"] if c in v]
        print(v[C.COV_EXTRA + cols].corr(method="spearman").loc[C.COV_EXTRA, cols].round(2).to_string())
        _figura(E)
    return E


def _figura(E):
    import matplotlib.pyplot as plt
    gdf = E.blocks.merge(E.DF, on="block_id")
    gdf = gdf[gdf.VALID]
    fig, ax = plt.subplots(1, len(C.COV_EXTRA), figsize=(6.5 * len(C.COV_EXTRA), 6.5))
    ax = np.atleast_1d(ax)
    rot = dict(DMAR=("Distância ao mar (km)", "viridis"), DAGUA=("Distância à água interior (km)", "viridis"),
               RENDA=("Renda do responsável (R$)", "magma"))
    for a, c in zip(ax, C.COV_EXTRA):
        lab, cm = rot.get(c, (c, "viridis"))
        gdf.plot(c, ax=a, cmap=cm, legend=True, legend_kwds=dict(shrink=.7, label=lab))
        a.set_title(lab)
        a.axis("off")
    plt.tight_layout()
    plt.savefig(E.P["fig"] / "F1b_covariaveis_extra.png", dpi=150)
    plt.close(fig)
