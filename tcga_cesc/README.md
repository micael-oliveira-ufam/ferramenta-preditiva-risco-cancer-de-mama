# Pipeline TCGA-CESC (câncer do colo do útero)

Reproduz, para o TCGA-CESC, o pipeline feito para o METABRIC: análise em R, benchmark e treino em Python e
um painel com inferência no navegador. **Uso exclusivo em pesquisa e ensino; não é dispositivo médico.**

## Resultados principais

Coorte: 276 pacientes (232 escamosos, 44 adenocarcinomas), 68 óbitos, 463 dos 489 genes do painel METABRIC.

| Pergunta | Resultado |
|---|---|
| A expressão distingue a histologia? | Sim: 170 genes diferenciais; acurácia balanceada 0,90 e AUC 0,96 (validação cruzada) |
| Genes associados à sobrevida global | 3 com FDR < 0,05 (CXCL8, NCSTN, HSD17B10); 10 com FDR < 0,10; nenhum para óbito por câncer |
| Cox clínico | Linfonodo positivo HR 2,49 (1,21–5,13); não avaliado HR 2,70 (1,40–5,18) |
| C-index em 25 partições 70/30 (Cox) | clínico 0,635; combinado 0,618; genes 0,551; diferenças não significativas |
| Óbito em 3 anos, 16 modelos (validação aninhada) | melhor AUC 0,673 (IC 95% 0,580–0,766), Extra Trees combinado |
| Interação gene × radio/quimioterapia | nenhuma com FDR < 0,05 |

**O sinal prognóstico é fraco e as duas análises não concordam**: na AUC de 3 anos os genes superam as variáveis
clínicas; no C-index, que usa todo o seguimento, ocorre o contrário. O melhor modelo reduz o erro de Brier de 0,198
(mesmo risco para todas) para 0,188. Escolher o maior de 16 valores de AUC também é otimista. Nada foi validado em outra coorte.

## Diferenças em relação ao METABRIC

| Item | METABRIC | TCGA-CESC | Motivo |
|---|---|---|---|
| Desfecho | óbito em 10 anos | óbito em 3 anos | só 14 pacientes têm 10 anos de seguimento |
| Subtipo | PAM50 | histologia | PAM50 é específico de mama |
| Clínica | grau, tamanho, NPI | FIGO, grau, linfonodo, idade | variáveis disponíveis e pertinentes |
| Hiperparâmetros | busca na base inteira | busca dentro de cada dobra | evita otimismo na AUC |
| Calibração | isotônica | Platt com pesos IPCW | poucos eventos e muita censura precoce (137 de 276) |
| Confiabilidade | modelo combinado | cada modelo; "insuficiente" com < 10 eventos | grupos pequenos |

O painel de genes foi montado para mama: genes próprios do câncer cervical (e o tipo de HPV) não entram.

## Decisões que afetam a leitura

- Calibração e cortes de risco usam predições fora da amostra com os hiperparâmetros finais; AUC e Brier vêm da validação aninhada.
  Os tercis são, por isso, levemente otimistas.
- Modo simples: 5 genes de risco e 5 protetores. A AUC de 0,635 (0,539–0,731) refaz a escolha dos genes em cada dobra; com a lista
  já escolhida seria 0,762, valor enganoso. A regularização foi fixada em C = 0,1 **depois** de a primeira versão, com busca por dobra
  (AUC 0,601), produzir uma escala de risco quase constante.
- "Não avaliado" (linfonodo, grau) é categoria própria, não valor imputado como normal.
- Tratamento não foi randomizado: as interações da etapa 2 só geram hipóteses.

## Como executar

R ≥ 4.6 e Python 3.12. Os pacotes R são instalados pelo próprio script.

```
pip install -r requirements.txt
bash EXECUTAR_TUDO.sh          # Linux, macOS ou Git Bash
.\EXECUTAR_TUDO.ps1            # Windows PowerShell
```

| Etapa | Script | Tempo aproximado |
|---|---|---|
| 1 | `01_pipeline_R/cesc_pipeline.R` (limma, survival, glmnet, randomForest) | 4 min |
| 2 | `02_analises_complementares/analise_complementar.py` | 2 min |
| 3 | `03_benchmark_ml/benchmark.py` | 4 min |
| 4 | `04_treino_e_exportacao/treina_exporta.py` | 1 min |
| 5 | `05_figuras/gera_figuras.py` | 10 s |

`comum.py` define a coorte e `modelos.py` os algoritmos. `01b_verificacao_python/` refaz a etapa 1 em Python apenas como conferência:
os HR de Cox diferem do R em menos de 0,0001 e os 170 genes diferenciais são os mesmos. O LASSO difere no sorteio das dobras.

Painel: abra `07_plataforma/index.html`. A inferência em JavaScript reproduz scikit-learn/XGBoost com diferença máxima de 1e-7.

## Painel online

https://micael-oliveira-ufam.github.io/ferramenta-preditiva-risco-cancer-de-mama/tcga-cesc/

## Dados

- cBioPortal datahub, estudo `cesc_tcga_pan_can_atlas_2018` (MD5 conferido). `data_mrna_seq_v2_rsem.txt` (40 MB) é baixado se faltar.
- Mutações: API do GDC, projeto TCGA-CESC, 30 genes condutores (`mutacoes_gdc_TCGA-CESC.csv`).
- The Cancer Genome Atlas Research Network, *Nature* 2017; Hoadley et al., *Cell* 2018.
