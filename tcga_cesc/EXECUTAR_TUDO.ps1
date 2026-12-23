# Executa o pipeline TCGA-CESC na ordem correta (Windows).
# Se o R ou o Python nao estiverem no PATH: .\EXECUTAR_TUDO.ps1 -R D:\R\R-4.6.2\bin\Rscript.exe -Python C:\caminho\python.exe
param([string]$R = 'Rscript', [string]$Python = 'python')
$env:OMP_NUM_THREADS = '1'; $env:OPENBLAS_NUM_THREADS = '1'; $env:PYTHONWARNINGS = 'ignore'; $env:PYTHONIOENCODING = 'utf-8'
function Invoke-Etapa($exe, $script) {
    Write-Host "== $script =="
    & $exe (Join-Path $PSScriptRoot $script)
    if ($LASTEXITCODE -ne 0) { throw "Falhou: $script" }
}
Invoke-Etapa $R '01_pipeline_R\cesc_pipeline.R'
foreach ($s in '02_analises_complementares\analise_complementar.py', '03_benchmark_ml\benchmark.py', '04_treino_e_exportacao\treina_exporta.py', '05_figuras\gera_figuras.py') { Invoke-Etapa $Python $s }