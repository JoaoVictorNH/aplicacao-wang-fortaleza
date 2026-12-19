# Wang et al. (2026) aplicado a Fortaleza

Esta pasta aplica a Fortaleza o mesmo método da replicação fiel de Pequim (feita em um repositório separado, `replicacao_wang_local`, que **não foi alterada**). Para rodar, use **só o notebook `00_aplicacao_Fortaleza.ipynb`** no Jupyter.

## 1. O que mudou em relação a Pequim

| O quê | Pequim (artigo) | Fortaleza | Por quê |
|---|---|---|---|
| Área de estudo | 6º anel viário (~2.267 km²) | limite municipal, `area_estudo\Perimetro_Fortaleza.kml` (~312 km²) | Fortaleza não tem anéis viários. O município é um recorte oficial (IBGE 2304400), fácil de explicar e quase todo urbanizado |
| Projeção | UTM 50N (EPSG:32650) | UTM 24S (EPSG:32724) | Fortaleza (38,5° O) fica na zona UTM 24 Sul |
| Período das imagens | verão de Pequim, jun–ago 2020 | estação seca, **1º/ago a 30/nov de 2020** | No artigo o período é o mais quente e com céu limpo. Em Fortaleza isso é a estação seca: a quadra chuvosa (fev–mai) tem muita nuvem e poucas imagens limpas |
| Ano | 2020 | 2020 (igual) | WorldCover v100, alturas de copa ETH e luz noturna usados são de 2020 |
| Centro para a distância (DTC) | Cidade Proibida | Praça do Ferreira (−38,5267; −3,7272) | marco tradicional do Centro |
| Quarteirões | MSDCW L5 (Tang et al., 2025) | o mesmo conjunto: `Brazil_Fortaleza_L5` | 16.896 quarteirões dentro do município, mediana 0,8 ha |
| Prédios | GBA, 2 tiles | GBA, 1 tile: `w040_n00_w035_s05.parquet` | o tile de 5° × 5° entre 40° e 35° O e 0° e 5° S contém Fortaleza (~890 mil prédios) |
| Nomes das saídas | `*_fiel` | `*_fortaleza` | para não confundir com Pequim |

Os **valores do artigo** (`PAPER_*` em `config.py`) são de Pequim. Ficam nas tabelas e figuras com o rótulo "Pequim (artigo)", só para comparar. Fortaleza tem outro clima e outra cidade: números diferentes são esperados, não são erro.

O que **não** mudou: as 29 variáveis de tratamento, as 18 covariáveis da Tabela S4, a floresta causal (2.000 árvores, folha mínima 15, 5 dobras), as 5 variantes (principal, placebo, causa comum, subamostra, sem NTL/AOD), o mapa do WorldCover para 7 classes (mangue conta como árvore; dunas e areia como solo exposto) e todas as fórmulas.

## 2. O que tem na pasta

```
Aplicacao_Fortaleza\
├── 00_aplicacao_Fortaleza.ipynb   ← o notebook (único jeito de rodar)
├── config.py                      ← parâmetros (cidade, projeção, período, centro) e valores de Pequim
├── pipeline_completo.py           ← as 7 etapas chamadas pelo notebook
├── wang_core.py                   ← cálculos (igual ao de Pequim)
├── area_estudo\Perimetro_Fortaleza.kml
├── dados_entrada\blocos\          ← Brazil_Fortaleza_L5 (.shp .dbf .shx .prj .cpg)
├── dados_entrada\gba\             ← w040_n00_w035_s05.parquet
└── saidas\                        ← criada na primeira rodada
```

No repositório público os dados de entrada grandes **não** estão incluídos: veja no `README.md` como baixar cada um. Os dados de satélite vêm do Earth Engine durante a rodada.

## 3. Como rodar

1. Abra o **Jupyter** dentro desta pasta e abra `00_aplicacao_Fortaleza.ipynb`.
2. Se for outro computador ou outro ambiente Python, rode a célula de instalação (`%pip install …`) e reinicie o kernel. 
3. Rode as células em ordem. Na célula do Earth Engine, informe o ID do seu projeto em `GEE_PROJECT` (ou defina a variável de ambiente `GEE_PROJECT` antes de abrir o Jupyter).

A primeira rodada baixa tudo (10 a 30 minutos) e ajusta as 145 florestas (estimativa: 40 a 90 minutos com 16 núcleos, porque Fortaleza tem mais quarteirões que Pequim). Se parar no meio, rode as células de novo: o que já foi baixado ou ajustado é reaproveitado.

## 4. O que conferir enquanto roda

- **Etapa 1:** área ≈ 312 km² e nenhum aviso sobre a Praça do Ferreira.
- **Etapa 2:** 16.896 blocos.
- **Etapa 3:** a tabela de datas Landsat. Espere umas 7 a 8 datas por órbita entre agosto e novembro, a maioria com muitos pixels limpos. Se quase todas estiverem com pouca fração limpa, avise.
- **Etapa 4:** "blocos válidos" perto de 16 mil e LST média de uns 30 a 40 °C.
- **Etapa 5:** tratamentos raros em Fortaleza (provavelmente `P_Crop` e `P_Water`) podem ter poucos quarteirões. Com menos de 200, a floresta daquele tratamento é pulada; isso está previsto.

## 5. Para mudar algo

Edite `config.py`. As mudanças possíveis mais comuns:

- **Outro período:** `period=("2020-08-01", "2020-12-01")` em `CFG` (o fim é exclusivo).
- **Outro recorte:** coloque o KML/KMZ em `area_estudo\` e mude `ARQUIVO_AREA`, `NOME_AREA` e `AREA_REF_KM2`.
- **Outro centro:** `NOME_CENTRO` e `CENTRO_LONLAT`.
- **Outra cidade:** além dos itens acima, troque os quarteirões (`dados_entrada\blocos\<País>_<Cidade>_L5.*`, do MSDCW: https://figshare.com/articles/dataset/MSDCW_Dataset_and_Code/26021314), o tile do GBA da região e `CRS_UTM`.

Qualquer mudança em `CFG` faz a etapa correspondente ser refeita. Para guardar a rodada anterior, renomeie `saidas\` antes.

## 6. Problemas comuns

- **Erro de autenticação ou "project not registered" no Earth Engine:** confira `GEE_PROJECT` na célula do Earth Engine.
- **Download parado ou "Too many concurrent requests":** reduza `DOWNLOAD_THREADS` em `config.py` (por exemplo, para 2), reinicie o kernel e rode de novo.
- **Aviso "os arquivos do GBA não cobrem toda a área":** falta um tile do GBA. O aviso diz a faixa de longitude e latitude que ficou de fora.
- **Computador lento durante os modelos:** na célula de configuração, use `NUCLEOS = 8`.
