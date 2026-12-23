#!/usr/bin/env bash
# Monta a pasta estática publicável no GitHub Pages a partir de 07_plataforma/.
# Uso:  bash 07_plataforma/montar_site.sh [pasta_de_saida]   (padrão: _site)
#
# IMPORTANTE: copia os arquivos da RAIZ de 07_plataforma/ e NÃO usa 07_plataforma/public/
# nem `vite build`. A pasta public/ guarda uma versão antiga dos dados (esquema "sobrevida"),
# incompatível com o index.html atual (que lê sobrevida_base, algoritmos e roc).
set -euo pipefail

AQUI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAIDA="${1:-_site}"

ARQUIVOS=(
  index.html
  dados.js
  simples.js
  app_simples.js
  modelos.json
  exemplos.json
  exemplos_entrada.csv
  ufam_logo.svg
  marca_ufam_vetor_positivo.png
)

rm -rf "$SAIDA"
mkdir -p "$SAIDA"

for f in "${ARQUIVOS[@]}"; do
  origem="$AQUI/$f"
  # ufam_logo.svg só existe em public/ (usado como fallback do logotipo no index.html)
  if [[ "$f" == "ufam_logo.svg" ]]; then origem="$AQUI/public/ufam_logo.svg"; fi
  [[ -f "$origem" ]] || { echo "ERRO: arquivo ausente: $origem" >&2; exit 1; }
  cp "$origem" "$SAIDA/$f"
done

cp "$AQUI/resultados.html" "$AQUI/metodologia.html" "$SAIDA/"
cp -r "$AQUI/figuras" "$SAIDA/figuras"

# Segundo painel: TCGA-CESC, publicado em /tcga-cesc/
CESC="$AQUI/../tcga_cesc/07_plataforma"
mkdir -p "$SAIDA/tcga-cesc"
for f in index.html app.js app_simples.js dados.js simples.js modelos.json exemplos.json \
         exemplos_entrada.csv ufam_logo.svg marca_ufam_vetor_positivo.png; do
  [[ -f "$CESC/$f" ]] || { echo "ERRO: arquivo ausente: $CESC/$f" >&2; exit 1; }
  cp "$CESC/$f" "$SAIDA/tcga-cesc/$f"
done

cp "$CESC/resultados.html" "$CESC/metodologia.html" "$SAIDA/tcga-cesc/"
cp -r "$CESC/figuras" "$SAIDA/tcga-cesc/figuras"

# Impede o Jekyll do GitHub Pages de processar os arquivos
touch "$SAIDA/.nojekyll"

echo "Site montado em: $SAIDA"
du -sh "$SAIDA"
