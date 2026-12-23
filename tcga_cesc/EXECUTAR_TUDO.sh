#!/usr/bin/env bash
# Executa o pipeline TCGA-CESC na ordem correta.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONWARNINGS=ignore
cd "$(dirname "$0")"
Rscript 01_pipeline_R/cesc_pipeline.R
python3 02_analises_complementares/analise_complementar.py
python3 03_benchmark_ml/benchmark.py
python3 04_treino_e_exportacao/treina_exporta.py
python3 05_figuras/gera_figuras.py
echo "== Concluido =="
