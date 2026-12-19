"""Configuração da aplicação de Wang et al. (2026) a FORTALEZA, rodada pelo notebook 00_aplicacao_Fortaleza.ipynb.

Base: a replicação fiel de Pequim (repositório separado replicacao_wang_local). O método é o mesmo; mudam só
a cidade (área, quarteirões, prédios), a projeção UTM, o período das imagens e o centro usado na distância.
Cada mudança está marcada com "FORTALEZA" e explicada no LEIA-ME.md.

Os valores publicados no artigo (PAPER_*) são de PEQUIM. Ficam aqui só como referência para comparar;
não são "respostas certas" para Fortaleza.

Atenção: CFG entra nas assinaturas do cache. Mudar qualquer valor faz a etapa correspondente ser
refeita (novo download, novos fatores ou novas florestas).
"""
from __future__ import annotations

import os
from pathlib import Path

AQUI = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------- Earth Engine
GEE_PROJECT = os.environ.get("GEE_PROJECT", "")   # ID do projeto Cloud no Earth Engine (informado no notebook ou via env)
DOWNLOAD_THREADS = 6        # pedidos simultâneos ao Earth Engine (reduza para 2 se aparecer "Too many requests")

# ----------------------------------------------------------------------------- pastas
VARIANTE = "fortaleza"                    # FORTALEZA: nome usado nos arquivos (fatores_blocos_fortaleza.csv etc.)
ENTRADA = AQUI / "dados_entrada"          # blocos (Tang et al., 2025) e GBA: arquivos colocados à mão
AREA_DIR = AQUI / "area_estudo"           # delimitação da área de estudo (KML ou KMZ)
SAIDAS = AQUI / "saidas"                  # tudo o que a rodada produz (vazia = rodada do zero)


# ----------------------------------------------------------------------------- covariáveis extras (15/12/2026)
# Distância ao mar (DMAR, km), distância à água interior (DAGUA, km) e renda do responsável pelo domicílio
# (RENDA, R$, Censo 2022 por setor). Calculadas pela etapa 4b (covariaveis_extra.py). Com USAR_COV_EXTRA = True:
#   - as três entram em X_ALL, isto é, como confundidores de TODOS os 29 tratamentos;
#   - os resultados vão para saidas/resultados_fortaleza_cov e figuras_fortaleza_cov. A rodada anterior
#     (resultados_fortaleza) fica intacta, e o cache dos dados (Earth Engine, fatores) é reaproveitado.
# Com False, tudo volta a ser exatamente a rodada original.
USAR_COV_EXTRA = True
COV_EXTRA = ["DMAR", "DAGUA", "RENDA"]
# Colunas da tabela de renda do IBGE, na ordem de preferência. Conferir no dicionário de variáveis que acompanha o
# arquivo: V06006 = mediana do rendimento nominal mensal do responsável; V06004 = rendimento médio.
RENDA_COLUNAS = ["V06006", "V06004"]
RODADA = f"{VARIANTE}_cov" if USAR_COV_EXTRA else VARIANTE   # nome das pastas de resultados e figuras


def pastas() -> dict:
    p = dict(base=SAIDAS, cache=SAIDAS / "cache", res=SAIDAS / f"resultados_{RODADA}",
             fig=SAIDAS / f"figuras_{RODADA}")
    p["ajustes"] = p["res"] / "ajustes"
    for d in p.values():
        d.mkdir(parents=True, exist_ok=True)
    return p


# ----------------------------------------------------------------------------- cidade e área de estudo (H01)
CIDADE = "Fortaleza"
REF = "Pequim (artigo)"                   # rótulo dos valores publicados, usados só como referência
ARQUIVO_AREA = "Perimetro_Fortaleza"      # FORTALEZA: area_estudo/<ARQUIVO_AREA>.kml (limite municipal, IBGE 2304400)
NOME_AREA = "limite municipal de Fortaleza"
NOME_CENTRO = "Praça do Ferreira"         # FORTALEZA: marco zero do Centro (no artigo: Cidade Proibida)
CENTRO_LONLAT = (-38.5267, -3.7272)       # lon, lat da Praça do Ferreira
CRS_UTM = "EPSG:32724"                    # FORTALEZA: WGS 84 / UTM 24S (no artigo: UTM 50N, EPSG:32650)
AREA_CRS, AREA_CENTER, AREA_REF_KM2 = CRS_UTM, CENTRO_LONLAT, 312   # área do município ≈ 312 km² (IBGE)

# ----------------------------------------------------------------------------- blocos (H02, H24)
BLOCK_LEVEL = 5            # MSDCW L5 (quarteirões), o mesmo nível usado em Pequim. Fortaleza: Brazil_Fortaleza_L5

# ----------------------------------------------------------------------------- edificações (GBA)
GBA_HEIGHT_CANDS = ["height", "Height", "HEIGHT", "building_height", "bldg_height", "h", "mean_height", "height_m"]

# ----------------------------------------------------------------------------- execução
N_JOBS = -1                # núcleos da CPU para cada floresta causal (-1 = todos)
VARIANTES = ["principal", "placebo", "causa_comum", "subamostra", "sem_ntl_aod"]   # Fig. 3d e Fig. S3

CFG = dict(
    # FORTALEZA: estação seca ago–nov 2020 (fim do intervalo é exclusivo). No artigo: verão de Pequim, jun–ago 2020.
    # O ano 2020 fica igual porque WorldCover v100, copas ETH e luz noturna usados são de 2020.
    year=2020, period=("2020-08-01", "2020-12-01"),
    crs=CRS_UTM,                                            # FORTALEZA: WGS 84 / UTM 24S
    center_lonlat=CENTRO_LONLAT,                            # FORTALEZA: Praça do Ferreira, centro para DTC (Fig. 6)
    block_roads=["motorway", "trunk", "primary", "secondary", "tertiary"],   # só entra na assinatura do cache
    min_block_ha=0.0,                                       # H03: sem filtro de área, como na replicação de Pequim
    landsat_mask="padrao",          # Supl. S2: nuvem (bit 3) e sombra (bit 4); fill (bit 0) é inócuo
    landsat_composite="cenas",      # Supl. S2: média por pixel de todas as cenas de jun–ago
    landsat_dates="todas",
    landsat_min_clear=0.0,
    lst_norm=False,
    worldcover_map={10: "Tree", 20: "Grass", 30: "Grass", 40: "Crop", 50: "Imp", 60: "Bare", 70: "Bare",
                    80: "Water", 90: "Grass", 95: "Tree", 100: "Grass"},   # H06
    bld_thr=0.5, bld_only_builtup=False,                    # H07
    n_trees=2000, min_leaf=15, cv=5,                        # Sec. 3.5
    min_n=200,                                              # H21
    subset_frac=0.8, alpha=0.05, seed=0,                    # Sec. 3.6
    se_method="econml",                                     # H15
    builtup_pbld=10.0,                                      # Built-up = P_Bld > 10% (Fig. 5)
    dtc_bins=5,                                             # Fig. 6
)

# ----------------------------------------------------------------------------- tratamentos
LC_T = ["P_Tree", "P_Grass", "P_Crop", "P_Bare", "P_Water", "P_Bld"]          # P_Imp = base omitida
MORPH_T = ["BH", "BHsd", "TH"]
ALB_T = ["ALB_Imp", "ALB_Bld"]
CONFIG_T = [f"{m}_{c}" for m in ("PD", "LSI", "LPI") for c in ("Tree", "Grass", "Crop", "Bare", "Water", "Bld")]
TREATMENTS = LC_T + MORPH_T + ALB_T + CONFIG_T                                  # 29 efeitos (Sec. 4.1)
KEY8 = ["P_Tree", "P_Crop", "P_Water", "P_Bld", "BH", "BHsd", "ALB_Imp", "ALB_Bld"]

# Tabela S4: X = 6 proporções + Area, Peri, SI, AOD, DEM, DTC, Lon, Lat, BH, BHsd, TH, NTL (H13)
X_ALL = LC_T + ["Area", "Peri", "SI", "AOD", "DEM", "DTC", "Lon", "Lat", "BH", "BHsd", "TH", "NTL"]
if USAR_COV_EXTRA:
    X_ALL = X_ALL + COV_EXTRA                          # 18 + 3 = 21 covariáveis


def covariates_for(t):
    if t in LC_T or t in MORPH_T:
        return [c for c in X_ALL if c != t]
    if t in ALB_T or t in CONFIG_T:
        return list(X_ALL)
    raise KeyError(t)


COV = {t: covariates_for(t) for t in TREATMENTS}

# ----------------------------------------------------------------------------- valores publicados (PEQUIM)
# Só para comparar. Em Fortaleza os números podem (e devem) ser diferentes: outro clima, outra cidade.
PAPER_ATE = {
    "P_Tree": (-0.042, 0.011), "P_Grass": (-0.015, None), "P_Crop": (-0.034, 0.012), "P_Bare": (-0.019, None),
    "P_Water": (-0.050, 0.023), "P_Bld": (0.022, 0.014), "BH": (-0.054, 0.029), "BHsd": (-0.057, 0.046),
    "TH": (0.029, None), "ALB_Imp": (-0.140, 0.083), "ALB_Bld": (-0.088, 0.062),
    "PD_Tree": (-0.000, None), "PD_Bld": (-0.000, None), "LSI_Tree": (-0.024, None), "LSI_Bld": (0.030, None),
    "LPI_Tree": (0.004, None), "LPI_Bld": (0.007, None),
}
PAPER_SIG = {"P_Tree", "P_Crop", "P_Water", "P_Bld", "BH", "BHsd", "ALB_Imp", "ALB_Bld"}
PAPER_S3 = {
    "P_Tree": (8415, 15.72, 1.20, 14.72, 65.46, 11.565), "P_Grass": (2212, 77.84, 0.04, 0.74, 18.56, 6.297),
    "P_Crop": (4004, 59.90, 0.15, 6.45, 61.39, 10.452), "P_Bare": (3862, 61.32, 0.12, 2.27, 22.68, 6.678),
    "P_Water": (443, 95.56, 0.04, 3.76, 48.73, 10.140), "P_Bld": (9044, 9.42, 3.57, 26.36, 64.87, 10.624),
    "BH": (9025, 9.61, 3.11, 8.99, 22.71, 4.377), "BHsd": (8159, 18.28, 0.78, 3.77, 14.98, 2.771),
    "TH": (9063, 9.22, 5.61, 12.25, 16.19, 1.989), "ALB_Imp": (9164, 8.21, 11.34, 14.64, 18.79, 1.610),
    "ALB_Bld": (8432, 15.54, 11.58, 15.08, 20.68, 2.282),
    "PD_Tree": (8415, 15.72, 19.54, 106.61, 545.45, 184.898), "PD_Grass": (2215, 77.81, 2.18, 14.66, 121.61, 72.557),
    "PD_Crop": (4005, 59.89, 6.05, 26.32, 130.73, 65.813), "PD_Bare": (3862, 61.32, 6.15, 32.50, 145.25, 59.331),
    "PD_Water": (446, 95.53, 0.42, 4.30, 109.76, 44.539), "PD_Bld": (9044, 9.42, 34.64, 227.27, 783.85, 161.533),
    "LSI_Tree": (8415, 15.72, 1.00, 2.95, 8.19, 0.881), "LSI_Grass": (2215, 77.81, 1.00, 1.70, 6.83, 1.199),
    "LSI_Crop": (4005, 59.89, 1.00, 2.14, 7.63, 1.005), "LSI_Bare": (3862, 61.32, 1.00, 2.21, 9.08, 1.086),
    "LSI_Water": (446, 95.53, 1.00, 2.29, 5.88, 1.353), "LSI_Bld": (9044, 9.42, 1.20, 3.95, 13.00, 1.582),
    "LPI_Tree": (8415, 15.72, 0.62, 6.93, 60.92, 4.436), "LPI_Grass": (2212, 77.84, 0.03, 0.44, 12.78, 2.892),
    "LPI_Crop": (4004, 59.90, 0.12, 3.70, 57.64, 4.024), "LPI_Bare": (3862, 61.32, 0.09, 1.02, 16.19, 2.785),
    "LPI_Water": (443, 95.56, 0.03, 2.72, 46.57, 5.896), "LPI_Bld": (9044, 9.42, 0.85, 7.05, 60.11, 5.555),
}
PAPER_ATE_SEM = {"P_Tree": -0.044, "P_Grass": -0.016, "P_Crop": -0.036, "P_Bare": -0.020, "P_Water": -0.051,
                 "P_Bld": 0.021, "BH": -0.052, "BHsd": -0.061, "TH": 0.030, "ALB_Imp": -0.147, "ALB_Bld": -0.092,
                 "PD_Tree": -0.000, "PD_Bld": -0.000, "LSI_Tree": -0.028, "LSI_Bld": 0.028, "LPI_Tree": 0.003,
                 "LPI_Bld": 0.007}
PAPER_SLOPE = {"P_Tree": "+", "P_Crop": "+", "P_Water": "+", "P_Bld": "−", "BH": "−", "BHsd": "≈0",
               "ALB_Imp": "+", "ALB_Bld": "+"}
PAPER_DTC = {"P_Water": {1: -0.041, 5: -0.054}, "BHsd": {1: -0.088, 5: -0.029},
             "ALB_Imp": {1: -0.181, 5: -0.095}, "ALB_Bld": {1: -0.132, 5: -0.054},
             "P_Tree": {2: -0.050}, "P_Crop": {1: -0.041}}
