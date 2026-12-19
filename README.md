# Efeitos causais da paisagem urbana sobre a temperatura de superfície em Fortaleza

Aplicação a **Fortaleza (CE, Brasil)** do método de **Wang et al. (2026)**, que usa **florestas causais** (*generalized random forests*) para estimar quanto a temperatura de superfície (LST) de cada quarteirão mudaria se mudássemos uma característica da paisagem: mais árvores, prédios mais altos, telhados mais claros, outra forma das manchas de vegetação, e assim por diante.

> Wang, Q., Wang, H., Fan, H., & Wang, X. (2026). Estimating the causal effects of landscape interventions on urban thermal environments using generalized random forests. *Sustainable Cities and Society*, 149, 107809. https://doi.org/10.1016/j.scs.2026.107809

O artigo original estudou Pequim. Aqui o método é o mesmo (29 tratamentos, 18 covariáveis da Tabela S4, floresta causal com 2.000 árvores, 5 variantes de refutação); mudam a cidade, a projeção, o período das imagens e o centro usado na distância ao centro. Acrescentamos ainda três confundidores locais: distância ao mar, distância à água interior e renda (Censo 2022). As diferenças estão detalhadas em [`LEIA-ME.md`](LEIA-ME.md) e [`LEIA-ME_covariaveis_extra.md`](LEIA-ME_covariaveis_extra.md).

---

## Sumário

1. [O que tem no repositório](#1-o-que-tem-no-repositório)
2. [Fontes de dados](#2-fontes-de-dados)
3. [Como reproduzir, passo a passo](#3-como-reproduzir-passo-a-passo)
4. [Saídas esperadas e como conferir](#4-saídas-esperadas-e-como-conferir)
5. [Aplicar a outra cidade](#5-aplicar-a-outra-cidade)
6. [Referências de método e software](#6-referências-de-método-e-software)
7. [Como citar e licença](#7-como-citar-e-licença)

---

## 1. O que tem no repositório

```
.
├── 00_aplicacao_Fortaleza.ipynb   ← notebook principal: rode só ele, de cima para baixo
├── config.py                      ← parâmetros (área, projeção, período, centro, covariáveis, florestas)
├── pipeline_completo.py           ← as etapas 1 a 7 chamadas pelo notebook
├── covariaveis_extra.py           ← etapa 4b: distância ao mar, à água e renda
├── wang_core.py                   ← cálculos (métricas de paisagem, floresta causal, Moran, robustez)
├── requirements.txt               ← pacotes Python (versões da rodada de referência)
├── area_estudo/
│   └── Perimetro_Fortaleza.kml    ← limite municipal (Seuma/Prefeitura de Fortaleza)
├── dados_entrada/                 ← VAZIA no repositório: baixe os dados (seção 3.4)
│   ├── blocos/  gba/  censo/  costa/  agua/   (cada uma com um LEIA-ME)
└── saidas/
    ├── resultados_fortaleza/      ← rodada original (18 covariáveis)
    ├── figuras_fortaleza/
    ├── resultados_fortaleza_cov/  ← rodada com as 3 covariáveis extras (21 covariáveis)
    └── figuras_fortaleza_cov/
```

**O que não está no repositório e por quê**

| Item | Motivo | Como obter |
|---|---|---|
| `dados_entrada/gba/*.parquet` (199 MB) | acima do limite do GitHub; dado de terceiros | seção 3.4 |
| `dados_entrada/blocos/*` (12 MB) | dado de terceiros, redistribuição fica com a fonte | seção 3.4 |
| `dados_entrada/censo/*.zip` (24 MB) | dado público do IBGE, baixável na fonte | seção 3.4 |
| `saidas/cache/` (~45 MB) | rasters e tabelas intermediárias; o notebook recria | rode o notebook |
| credenciais do Earth Engine | pessoais; ficam fora da pasta | seção 3.3 |

---

## 2. Fontes de dados

### 2.1 Baixadas automaticamente do Google Earth Engine (durante a etapa 3)

| Dado | ID no Earth Engine | Uso no estudo | Citação | Licença |
|---|---|---|---|---|
| **Landsat 8 OLI/TIRS, Coleção 2, Nível 2** (USGS) | `LANDSAT/LC08/C02/T1_L2` | **LST** (banda `ST_B10`, desfecho) e **albedo** (bandas SR 2, 4, 5, 6, 7, fórmula de Liang, 2001) → `ALB_Imp`, `ALB_Bld`. Média de todas as cenas limpas de 01/08 a 30/11/2020 (máscara de nuvem e sombra pelo `QA_PIXEL`) | U.S. Geological Survey (2021). *Landsat 8-9 OLI/TIRS Collection 2 Level-2 Science Products*. https://doi.org/10.5066/P9OGBGM6 | domínio público |
| **ESA WorldCover 10 m 2020 v100** | `ESA/WorldCover/v100` | uso e cobertura da terra em 7 classes (árvore, gramínea, cultivo, solo exposto, água, impermeável, edificado) → proporções `P_*` e métricas de configuração `PD_*`, `LSI_*`, `LPI_*`; também separa mar e água interior na etapa 4b | Zanaga, D. et al. (2021). *ESA WorldCover 10 m 2020 v100*. https://doi.org/10.5281/zenodo.5571936 | CC BY 4.0 |
| **ETH Global Canopy Height 2020, 10 m** | `users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1` | altura das árvores → `TH` | Lang, N., Jetz, W., Schindler, K., & Wegner, J. D. (2023). A high-resolution canopy height model of the Earth. *Nature Ecology & Evolution*, 7, 1778–1789. https://doi.org/10.1038/s41559-023-02206-6 | CC BY 4.0 |
| **Copernicus DEM GLO-30** | `COPERNICUS/DEM/GLO30` | altitude → `DEM` | European Space Agency (2021). *Copernicus Global Digital Elevation Model*. https://doi.org/10.5270/ESA-c5d3d65 | licença Copernicus DEM (uso livre com atribuição) |
| **VIIRS DNB, compostos mensais (VCMSLCFG)** (NOAA/EOG) | `NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG` | luz noturna (`avg_rad`), média do período → `NTL` | Elvidge, C. D., Baugh, K., Zhizhin, M., Hsu, F. C., & Ghosh, T. (2017). VIIRS night-time lights. *International Journal of Remote Sensing*, 38(21), 5860–5879. https://doi.org/10.1080/01431161.2017.1342050 | uso livre com atribuição (Earth Observation Group, Colorado School of Mines) |
| **MODIS MAIAC MCD19A2 v061** | `MODIS/061/MCD19A2_GRANULES` | profundidade óptica de aerossóis a 550 nm (`Optical_Depth_055`) → `AOD` | Lyapustin, A., & Wang, Y. (2022). *MODIS/Terra+Aqua Land Aerosol Optical Depth Daily L2G Global 1km SIN Grid V061*. NASA EOSDIS LP DAAC. https://doi.org/10.5067/MODIS/MCD19A2.061 | dados NASA, uso livre |

### 2.2 Arquivos baixados à mão (colocar em `dados_entrada/`)

| Dado | Pasta | Uso no estudo | Onde baixar | Citação |
|---|---|---|---|---|
| **MSDCW: quarteirões urbanos multinível de 985 cidades**, nível L5, arquivo `Brazil_Fortaleza_L5` (.shp, .shx, .dbf, .prj, .cpg) | `dados_entrada/blocos/` | unidade de análise: 16.896 quarteirões dentro do município; `Area`, `Peri`, `SI` | https://figshare.com/articles/dataset/MSDCW_Dataset_and_Code/26021314 | Tang, J., Xu, L. et al. (2025). A dataset of multi-level street-block divisions of 985 cities worldwide. *Scientific Data*, 12. https://doi.org/10.1038/s41597-025-04704-7 |
| **GlobalBuildingAtlas (GBA)**, tile `w040_n00_w035_s05.parquet` (40°O–35°O, 0°–5°S) | `dados_entrada/gba/` | prédios com altura (~890 mil em Fortaleza) → `P_Bld`, `BH`, `BHsd` e métricas de configuração do edificado | mediaTUM: https://doi.org/10.14459/2025mp1782307 · código: https://github.com/zhu-xlab/GlobalBuildingAtlas | Zhu, X. X. et al. (2025). GlobalBuildingAtlas: an open global and complete dataset of building polygons, heights and LoD1 3D models. *Earth System Science Data*, 17, 6647–6668. https://doi.org/10.5194/essd-17-6647-2025 |
| **Censo Demográfico 2022: Agregados por Setores Censitários, Rendimento do Responsável** (`Agregados_por_setores_renda_responsavel_BR_..._csv.zip`) | `dados_entrada/censo/` | `RENDA` (mediana `V06006`, ou média `V06004`, do rendimento do responsável) | https://ftp.ibge.gov.br/Censos/Censo_Demografico_2022/ → `Agregados_por_Setores_Censitarios_Rendimento_do_Responsavel/` | IBGE (2023–2025). *Censo Demográfico 2022: agregados por setores censitários*. Rio de Janeiro: IBGE |
| **Malha de setores censitários 2022, Ceará** (`CE_setores_CD2022.zip`) | `dados_entrada/censo/` | liga a renda aos quarteirões | https://www.ibge.gov.br/geociencias/organizacao-do-territorio/malhas-territoriais/26565-malhas-de-setores-censitarios-divisoes-intramunicipais.html | IBGE (2023). *Malha de Setores Censitários 2022* |
| **Limite municipal de Fortaleza** (KML; código IBGE do município: 2304400) | `area_estudo/` (já incluído) | área de estudo (~312 km²) | Portal de Dados Abertos de Fortaleza, conjunto "Limite municipal" (Seuma): https://dados.fortaleza.ce.gov.br/dataset/limite-municipal | Prefeitura Municipal de Fortaleza, Secretaria Municipal do Urbanismo e Meio Ambiente (Seuma). *Limite municipal* [KML]. Portal de Dados Abertos de Fortaleza. Licença indicada no portal: "Outra (Aberta)" |
| *(opcional)* **OpenStreetMap**: linha de costa (`natural=coastline`), rios e lagoas (`waterway=*`, `natural=water`) | `dados_entrada/costa/`, `dados_entrada/agua/` | refina `DMAR` e `DAGUA` se o WorldCover falhar | QGIS + complemento QuickOSM, ou https://www.openstreetmap.org | © colaboradores do OpenStreetMap, ODbL |

> As licenças dos dados acima são as indicadas pelos provedores no momento da rodada. Confira a página de cada fonte antes de redistribuir os dados.

---

## 3. Como reproduzir, passo a passo

### 3.1 Requisitos

- Python 3.10 ou mais novo (a rodada de referência usou Python 3.14 no Windows 11).
- Uma conta Google com acesso ao **Google Earth Engine** (gratuito para uso acadêmico e não comercial).
- ~2 GB livres em disco e, idealmente, 8+ núcleos de CPU. A etapa das florestas é a mais demorada.

### 3.2 Baixar o código e instalar o ambiente

```bash
git clone <URL-deste-repositório>
cd aplicacao-wang-fortaleza
python -m venv .venv
# Windows:  .venv\Scripts\activate      Linux/macOS:  source .venv/bin/activate
pip install -r requirements.txt
```

Se `geopandas`/`rasterio` falharem no Windows, instale-os pelo conda-forge (`conda install -c conda-forge geopandas rasterio`) e depois rode o `pip install` de novo.

### 3.3 Configurar o Earth Engine (uma vez por computador)

1. Entre em https://code.earthengine.google.com/register e registre um **projeto Google Cloud** para uso não comercial. Anote o ID do projeto (ex.: `ee-meu-projeto`).
2. Informe esse ID ao notebook, de uma destas formas:
   - defina a variável de ambiente antes de abrir o Jupyter: `set GEE_PROJECT=ee-meu-projeto` (Windows) ou `export GEE_PROJECT=ee-meu-projeto` (Linux/macOS); **ou**
   - escreva o ID na primeira linha da célula "Earth Engine" do notebook.
3. Na primeira vez, a célula abre o navegador para você entrar com sua conta Google. A credencial fica salva no seu usuário do sistema, **fora** desta pasta, e não deve ser publicada.

### 3.4 Baixar os dados de entrada

Coloque os arquivos da seção 2.2 nas pastas indicadas:

```
dados_entrada/blocos/Brazil_Fortaleza_L5.shp  (.shx .dbf .prj .cpg)
dados_entrada/gba/w040_n00_w035_s05.parquet
dados_entrada/censo/Agregados_por_setores_renda_responsavel_BR_..._csv.zip   (pode ficar zipado)
dados_entrada/censo/CE_setores_CD2022.zip
```

- **Quarteirões:** no figshare do MSDCW, baixe o pacote do Brasil e copie só os arquivos `Brazil_Fortaleza_L5.*`.
- **GBA:** no mediaTUM, baixe o tile `w040_n00_w035_s05` (GeoParquet). O nome dos tiles indica o canto oeste/norte e leste/sul em graus.
- **Censo:** o nome da tabela de renda precisa conter "renda", "rendimento" ou "agregado"; o da malha **não** pode conter essas palavras. Confira no dicionário de variáveis do IBGE se `V06006`/`V06004` são mesmo a mediana/média do rendimento do responsável; se não, ajuste `RENDA_COLUNAS` em `config.py`.

### 3.5 Rodar o notebook

Abra o Jupyter **dentro da pasta do repositório** e rode `00_aplicacao_Fortaleza.ipynb` de cima para baixo:

| Seção do notebook | O que faz | Tempo aproximado |
|---|---|---|
| 0. Instalação e configuração | `%pip install` (só se faltar algo) e define `NUCLEOS` | — |
| Earth Engine | autentica e conecta ao seu projeto | < 1 min |
| 1. Área de estudo | lê `Perimetro_Fortaleza.kml` (limite da Seuma), projeta em UTM 24S (EPSG:32724) | < 1 min |
| 2. Blocos e grade de 10 m | recorta os quarteirões L5 dentro do município e rasteriza | < 1 min |
| *(mapa de conferência)* | geemap com quarteirões, LST e WorldCover; opcional | — |
| 3. Dados do Earth Engine e edificações | baixa Landsat, WorldCover, copas, DEM, NTL, AOD; lê os prédios do GBA | 10–30 min |
| 4. Fatores por bloco | calcula os 29 tratamentos e as covariáveis por quarteirão (Tabela S2) | < 1 min |
| 4b. Covariáveis extras | `DMAR`, `DAGUA`, `RENDA` (liga/desliga com `USAR_COV_EXTRA` em `config.py`) | poucos min |
| 5. Suporte dos tratamentos | Tabela S3: quantos quarteirões têm cada tratamento | < 1 min |
| 6. Florestas causais | 29 tratamentos × 5 variantes (principal, placebo, causa comum, subamostra, sem NTL/AOD) | 40–90 min com 16 núcleos |
| 7. Figuras e quadro-resumo | gera as figuras F1 a F6 e FS1 e as tabelas `T_*.csv` | 1–3 min |
| 8. Comparação | compara a rodada com e sem as covariáveis extras | < 1 min |

Tudo é guardado em cache: se a rodada parar, rode as células de novo e o que já foi baixado ou ajustado é reaproveitado. Qualquer mudança em `CFG` (`config.py`) faz a etapa correspondente ser refeita.

**Dicas:** para um primeiro resultado rápido, ponha `SO_PRINCIPAL = True` antes da etapa 6 (ajusta só a variante principal). Se o Earth Engine responder "Too many concurrent requests", reduza `DOWNLOAD_THREADS` em `config.py` para 2.

**Reproduzir só a rodada original (18 covariáveis):** ponha `USAR_COV_EXTRA = False` em `config.py`. Nesse caso os arquivos do censo não são necessários e os resultados vão para `saidas/resultados_fortaleza/`.

---

## 4. Saídas esperadas e como conferir

### 4.1 Números de controle (rodada de referência, dezembro de 2026)

| Etapa | O que deve aparecer |
|---|---|
| 1 | área ≈ 312 km² |
| 2 | 16.896 quarteirões, área mediana 0,8 ha |
| 3 | 22 cenas Landsat 8 em 14 datas, de 05/08 a 25/11/2020 |
| 4 | 16.893 quarteirões válidos; LST média entre ~30 e 40 °C |
| 5 | tratamentos raros (ex.: `P_Crop`, `P_Water`) podem ter menos de 200 quarteirões e ser pulados; isso é previsto |

Pequenas diferenças são normais se o Earth Engine tiver reprocessado alguma coleção. Os valores do artigo (`PAPER_*` em `config.py`) são **de Pequim** e aparecem nas tabelas só como referência, não como "resposta certa" para Fortaleza.

### 4.2 Arquivos gerados

Em `saidas/resultados_<rodada>/`:

| Arquivo | Conteúdo |
|---|---|
| `ajustes_todos.csv` | um registro por tratamento × variante: n, ATE, IC 95%, significância, ATE duplamente robusto, erro-padrão, I de Moran dos resíduos, valor de robustez |
| `T_resumo_ate.csv` | quadro-resumo da variante principal, lado a lado com Pequim |
| `T_descricao_fatores.csv` | estatísticas descritivas dos fatores |
| `TS3_suporte_tratamentos.csv` | suporte de cada tratamento (Tabela S3) |
| `T_dose_resposta.csv` | efeito marginal ao longo do nível do tratamento (Fig. 4) |
| `T_interacoes*.csv` | interações entre tratamentos (Fig. 5) |
| `T_dtc_*.csv` | efeitos por faixa de distância ao centro (Fig. 6) |
| `ajustes/<tratamento>__<variante>.json/.npz` | cada floresta ajustada (resumo e efeitos por quarteirão) |
| `metadados_execucao.json` | datas Landsat, número de blocos, fontes, data da rodada |

Em `saidas/figuras_<rodada>/`: `F1_area_lst_albedo.png` (área, LST e albedo), `F1b_covariaveis_extra.png`, `F3abc_ate.png` (efeitos médios), `F3d_refutacao.png` (testes de refutação), `F4_dose_resposta.png`, `F5_interacoes.png`, `F6_dtc.png` (distância ao centro) e `FS1_mapa_cate.png` (mapa dos efeitos por quarteirão).

Os resultados da rodada de referência já estão no repositório, para comparação.

---

## 5. Aplicar a outra cidade

Edite `config.py`:

1. **Área:** coloque o KML/KMZ do limite em `area_estudo/` e ajuste `ARQUIVO_AREA`, `NOME_AREA`, `AREA_REF_KM2`.
2. **Projeção:** `CRS_UTM` com a zona UTM da cidade.
3. **Centro:** `NOME_CENTRO` e `CENTRO_LONLAT` (lon, lat).
4. **Período:** `period` em `CFG`, escolhendo a estação mais quente e com menos nuvem.
5. **Quarteirões:** troque os arquivos em `dados_entrada/blocos/` pelos `<País>_<Cidade>_L5.*` do MSDCW.
6. **Prédios:** troque o tile do GBA pelo(s) que cobre(m) a cidade (o notebook avisa se faltar cobertura).
7. **Renda:** para cidades brasileiras, troque a malha de setores pela do estado; fora do Brasil, desligue `USAR_COV_EXTRA` ou adapte `covariaveis_extra.py`.

Para guardar uma rodada anterior, renomeie `saidas/` antes de começar.

---

## 6. Referências de método e software

- Athey, S., Tibshirani, J., & Wager, S. (2019). Generalized random forests. *The Annals of Statistics*, 47(2), 1148–1178. https://doi.org/10.1214/18-AOS1709
- Chernozhukov, V. et al. (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics Journal*, 21(1), C1–C68. https://doi.org/10.1111/ectj.12097
- Battocchi, K. et al. (2019). *EconML: A Python Package for ML-Based Heterogeneous Treatment Effects Estimation* (`CausalForestDML`). https://github.com/py-why/EconML
- Ke, G. et al. (2017). LightGBM: A highly efficient gradient boosting decision tree. *Advances in Neural Information Processing Systems*, 30. https://github.com/microsoft/LightGBM
- Liang, S. (2001). Narrowband to broadband conversions of land surface albedo I: Algorithms. *Remote Sensing of Environment*, 76(2), 213–238. https://doi.org/10.1016/S0034-4257(00)00205-4
- Gorelick, N. et al. (2017). Google Earth Engine: Planetary-scale geospatial analysis for everyone. *Remote Sensing of Environment*, 202, 18–27. https://doi.org/10.1016/j.rse.2017.06.031
- Wu, Q. (2020). geemap: A Python package for interactive mapping with Google Earth Engine. *Journal of Open Source Software*, 5(51), 2305. https://doi.org/10.21105/joss.02305

---

## 7. Como citar e licença

Se usar este código ou estes resultados, cite o artigo original (Wang et al., 2026), as fontes de dados da seção 2 e este repositório:

> [Autoria omitida para avaliação às cegas] (2026). *Aplicação de Wang et al. (2026) a Fortaleza: efeitos causais da paisagem urbana sobre a temperatura de superfície*. GitHub.

O código e a documentação estão sob a licença **MIT** (ver [`LICENSE`](LICENSE)). Os dados de entrada pertencem aos respectivos provedores e seguem as licenças deles.

Este repositório é uma aplicação independente e não tem vínculo com os autores do artigo original.
