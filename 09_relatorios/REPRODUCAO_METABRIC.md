# Reexecução do estudo METABRIC (dezembro de 2026)

O pipeline inteiro foi rodado do zero, com os mesmos dados e sementes e com versões atuais dos pacotes: R 4.6.2, limma 4.0.1, survival 3.8-13, glmnet 5.2, scikit-learn 1.10.0 e XGBoost 3.5.0. A execução publicada usou limma 3.58.1, survival 3.5-8 e glmnet 4.1-8. As tabelas do repositório continuam sendo as da execução publicada, exceto a validação dos 16 modelos, que foi substituída.

Das 62 tabelas intermediárias, 26 saíram iguais (diferença relativa de até 0,000001).

## Idêntico

- Exclusões, controle de qualidade e características clínicas (T02–T06).
- Expressão diferencial (T07–T09) e Random Forest de subtipo em R (T10, T11).
- Cox por gene na sobrevida global e no óbito por câncer, riscos proporcionais, Cox ajustado, Kaplan-Meier e Cox por subtipo (T12–T18).
- Grupos de risco e mutações (T22–T24).
- Cox por estágio e interação com tratamento (C01–C04, C08).
- Confiabilidade por subtipo e estágio, terços de risco e modo simples do painel, conferidos pelos valores impressos.

## Diferente, com a mesma conclusão

| Resultado | Publicado | Reexecutado |
| --- | --- | --- |
| Melhor classificador de subtipo (Gradient Boosting), acurácia | 78,7% | 78,4% |
| Melhor modelo de sobrevida do benchmark (rede neural, clínico), AUC | 0,736 | 0,736 |
| Maior mudança de AUC média no benchmark de sobrevida | – | 0,005 |
| Random Forest de 10 anos, genes / clínico / combinado, AUC | 0,653 / 0,730 / 0,715 | 0,654 / 0,731 / 0,713 |
| LASSO `lambda.min`, genes e C-index na validação | 65; 0,588 | 65; 0,588 |

As AUCs por grupo, calculadas em menos pacientes, mudam mais: até 0,044.

## Diferente de forma relevante: LASSO com `lambda.1se`

| | Publicado (glmnet 4.1-8) | Reexecutado (glmnet 5.2) |
| --- | --- | --- |
| Genes na partição principal | 12 | 0 |
| C-index médio da assinatura em 25 partições | 0,555 | 0,500 |
| C-index médio do modelo clínico | 0,655 | 0,655 |
| C-index médio combinado | 0,656 | 0,655 |

A regra `lambda.1se` escolhe o modelo mais simples cujo erro fica a até um erro-padrão do melhor. O glmnet 5.2 estima um erro-padrão cerca de duas vezes maior para o Cox do que um cálculo à parte, feito com o pacote `survival`. Com ele, o modelo sem nenhum gene passa a ser aceito. No cálculo à parte, em 4 partições, a regra selecionou de 3 a 10 genes, faixa parecida com a publicada. Não testamos o glmnet 4.1-8 diretamente.

A conclusão não muda: a assinatura gênica não melhora o modelo clínico. Mas a lista de genes e as frequências de seleção (tabelas T19b, T29–T32) dependem da versão do pacote e devem ser lidas com cautela.

## Correções de código

- `02_analises_complementares/parte_d_ajuste_er.py`: o script da tabela C08 não estava no repositório. Foi reconstruído a partir da descrição do relatório e reproduz a tabela. O ajuste usa penalização L2 de 0,01, que não estava documentada.
- `03_benchmark_ml/ml_tarefa2_sobrevida.py` e `04_treino_e_exportacao/exporta_modelos2.py` usam o argumento `penalty`, removido no scikit-learn 1.10. Use uma versão anterior; na reexecução, foi trocado por `l1_ratio=1`, que é equivalente.
