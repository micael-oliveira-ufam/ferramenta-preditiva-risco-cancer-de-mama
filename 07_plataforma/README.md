# Painel METABRIC — Estratificação de Risco em Câncer de Mama

Aplicação web estática (HTML + JavaScript). Todo o cálculo, inclusive florestas e gradient boosting,
roda no navegador; nenhum dado é enviado a servidor e não há chave de API.

Origem: gerada no Google AI Studio e hospedada agora no **GitHub Pages**.
Endereço esperado após o primeiro deploy: https://micael-oliveira-ufam.github.io/ferramenta-preditiva-risco-cancer-de-mama/

## Arquivos que o site usa (raiz desta pasta)

| Arquivo | Função |
| --- | --- |
| `index.html` | Interface e lógica de inferência |
| `dados.js` | Modelos, curvas ROC, calibração e casos de exemplo (`window.MULTI`, `window.EXEMPLOS`) |
| `modelos.json` | Cópia para download dos modelos treinados |
| `exemplos.json`, `exemplos_entrada.csv` | Casos de exemplo da coorte |
| `ufam_logo.svg`, `marca_ufam_vetor_positivo.png` | Logotipo e favicon |

## Modos de uso

- **Modo simples** (padrão): 10 genes (`simples.js`), cada um com controle de **percentil** (0–100% da coorte METABRIC, convertido em z-score pelos quantis empíricos de `REFGENES`). O risco é recalculado na hora por uma regressão logística reduzida, com calibração de Platt. Genes desmarcados ou fora da lista contam como médios.
- **Modo avançado**: 16 modelos (clínico, expressão, combinado), curvas ROC e dados clínicos.
- **Tabela de genes**: ao carregar um caso, lista os 489 genes com z-score, percentil, nível e associação com a sobrevida (HR da tabela G01); tem busca, filtros e download em CSV.

O modelo reduzido é gerado por `04_treino_e_exportacao/modelo_simples.py` (validação cruzada aninhada; AUC aninhada ≈ 0,636, modesta). Nomes oficiais dos genes: `06_tabelas/G05_nomes_genes_mygene.csv` (MyGene.info).

## Publicar no GitHub Pages

1. No repositório: **Settings → Pages → Build and deployment → Source: GitHub Actions** (uma vez).
2. Qualquer push em `main` que altere `07_plataforma/**` executa `.github/workflows/pages.yml`
   (também dá para rodar manualmente em **Actions → Publicar painel no GitHub Pages → Run workflow**).

## Testar localmente

```bash
bash 07_plataforma/montar_site.sh _site     # copia só os arquivos listados acima
python3 -m http.server 8000 --directory _site
# abra http://localhost:8000/
```

(Abrir `index.html` direto com duplo clique também funciona, pois não há `fetch`.)

## Atenção: não use `vite build`

A pasta `public/` contém uma versão **antiga** dos dados (esquema `sobrevida`, sem `EXEMPLOS`),
incompatível com o `index.html` atual. Um `vite build` empacotaria esses dados e quebraria o painel.
O deploy usa apenas os arquivos da raiz desta pasta (via `montar_site.sh`).
Os arquivos `wrangler.toml` e `_headers` eram da publicação no Cloudflare e não são usados no GitHub Pages
(o Pages não lê `_headers`).

Uso exclusivo em pesquisa e ensino. Não é dispositivo médico.
