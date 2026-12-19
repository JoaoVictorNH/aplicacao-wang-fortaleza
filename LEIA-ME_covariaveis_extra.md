# Covariáveis extras: distância ao mar, distância à água e renda

*15/12/2026. Faz parte da análise de vulnerabilidades (`notas/analise_vulnerabilidades_metodologia.md`, item B1).*

## O que muda

Três novas covariáveis (confundidores) entram em **todos** os 29 modelos:

| Coluna | O que é | De onde vem | Por que entra |
|---|---|---|---|
| `DMAR` | Distância média do quarteirão até o mar (km) | WorldCover que já está no cache (água ligada à borda da grade = mar) ou, se você fornecer, uma linha de costa do OpenStreetMap | Representa a brisa marinha, que esfria a orla e está ligada ao tipo de ocupação |
| `DAGUA` | Distância média até a água interior mais próxima: rios, lagoas, açudes (km) | WorldCover (água que não é mar) + rios do OpenStreetMap, se você fornecer | A água esfria o entorno e influencia onde há vegetação |
| `RENDA` | Renda do responsável pelo domicílio (R$), Censo 2022 | IBGE: tabela de renda por setor censitário + malha de setores | Bairros de renda alta têm mais árvores, outros telhados e mais manutenção |

A coluna auxiliar `RENDA_IMPUTADA` indica a fração do quarteirão em que a renda veio do setor vizinho, porque o setor dele não tinha valor divulgado (sigilo ou ausência de domicílios). Ela não entra no modelo, serve só para conferência.

**O que fica igual:** nada é baixado de novo do Earth Engine e a tabela de fatores é reaproveitada. A rodada anterior (`saidas/resultados_fortaleza/`) não é apagada; a nova vai para `saidas/resultados_fortaleza_cov/` e `saidas/figuras_fortaleza_cov/`. Assim dá para comparar as duas.

## Arquivos envolvidos

| Arquivo | Ação |
|---|---|
| `covariaveis_extra.py` | **novo**: copiar para a pasta |
| `config.py` | **substitui** o atual (guarde uma cópia do antigo). Mudanças: bloco "covariáveis extras" e duas linhas em `X_ALL` |
| `00_aplicacao_Fortaleza.ipynb` | **substitui** o atual. A única mudança é uma nova seção "4b", logo depois da etapa 4 |

`pipeline_completo.py` e `wang_core.py` não mudam.

## Arquivos do IBGE (obrigatórios para a renda)

Crie a pasta `dados_entrada\censo\` e coloque nela **dois** arquivos:

1. **Tabela de renda por setor**: *Censo Demográfico 2022, Agregados por Setores Censitários, Rendimento do Responsável*. No servidor do IBGE: `https://ftp.ibge.gov.br/Censos/Censo_Demografico_2022/` → pasta `Agregados_por_Setores_Censitarios_Rendimento_do_Responsavel/` → arquivo `Agregados_por_setores_renda_responsavel_BR_..._csv.zip`. Pode deixar o `.zip` como está. O nome precisa conter "renda", "rendimento" ou "agregado".
2. **Malha de setores censitários 2022 do Ceará**: página "Malhas de setores censitários" do IBGE (Geociências → Organização do território → Malhas territoriais), arquivo do **CE** (ex.: `CE_setores_CD2022.zip` ou `.gpkg`). O nome **não** pode conter "renda", "rendimento" nem "agregado".

O código procura a coluna `CD_SETOR` nos dois arquivos e a renda na coluna `V06006` (mediana); se ela não existir, usa a `V06004` (média). **Confira no dicionário de variáveis que vem com a tabela** se esses códigos são mesmo a mediana e a média do rendimento do responsável. Se forem outros, troque `RENDA_COLUNAS` no `config.py`.

## Arquivos do OpenStreetMap (opcionais)

O mar e a água já saem do WorldCover. Use estes só se o mapa `F1b_covariaveis_extra.png` mostrar algo estranho, por exemplo rios faltando ou parte do mar não reconhecida:

- `dados_entrada\costa\`: linha de costa (`natural=coastline`) recortada para Fortaleza, em `.gpkg`, `.shp` ou `.geojson`. Se existir, substitui o mar do WorldCover.
- `dados_entrada\agua\`: rios e lagoas (`waterway=river|stream|canal` e `natural=water`). Se existir, é **somado** à água do WorldCover. Ajuda com rios estreitos, como o Cocó e o Maranguapinho em alguns trechos.

Para baixar no QGIS, use o complemento **QuickOSM**: a chave `natural`, o valor `coastline`, a área "Fortaleza", e exporte como GeoPackage. Repita para `waterway` e `natural=water`.

## Como rodar

1. Copie os arquivos e coloque os dados do IBGE.
2. Abra o notebook e rode do início. As etapas 1 a 4 só leem o cache. A 4b calcula as covariáveis em poucos minutos, imprime um resumo e desenha `F1b_covariaveis_extra.png`.
3. **Confira o mapa F1b** antes de seguir. A distância ao mar deve crescer da orla para o sul, e a renda deve ser mais alta em bairros como Aldeota e Meireles.
4. Rode as etapas 5 a 7. Todos os modelos são ajustados de novo (as covariáveis mudaram), então a etapa 6 leva o mesmo tempo da primeira rodada. Para testar mais rápido, rode antes só a variante principal com `E.variantes = ["principal"]` numa célula antes da etapa 6.

Para voltar à rodada original, ponha `USAR_COV_EXTRA = False` no `config.py`.

## Como ler o resultado

Compare `resultados_fortaleza_cov/ajustes_todos.csv` com `resultados_fortaleza/ajustes_todos.csv` para os quatro efeitos principais (P_Tree, TH, ALB_Imp, ALB_Bld):

- Se o efeito **mantém sinal e significância**, ele resiste aos três confundidores mais plausíveis. Esse resultado fortalece o artigo.
- Se o efeito **encolhe muito ou perde significância**, parte dele era brisa, água ou renda. Isso deve ser relatado.
- O `robustness_value` deve **subir** se as novas covariáveis explicarem parte da confusão que antes ficava oculta.

## Testado

O código foi testado no container com uma cidade sintética: mar em diagonal com parte sem dado, um rio de 50 a 80 m ligado ao mar, uma lagoa, ruído de 1 pixel, setores com valores "X" (sigilo), código de setor com sufixo "P" e vírgula decimal. O teste conferiu que o mar foi separado do rio, que a lagoa e o rio contaram como água interior, que o ruído foi descartado, que a renda foi imputada nos setores sigilosos e que o cache funcionou. Ainda não foi rodado com os dados reais de Fortaleza.
