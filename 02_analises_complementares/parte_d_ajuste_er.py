#!/usr/bin/env python3
"""Interacao gene x hormonioterapia com ajuste adicional por ER, subtipo e quimioterapia (tabela C08).

Uso: python parte_d_ajuste_er.py <METABRIC_RNA_Mutation.csv> <C02_interacao_gene_tratamento.csv> <saida.csv>

O script original desta tabela nao foi guardado. Este foi reconstruido a partir da descricao do
relatorio e reproduz a tabela publicada. O Cox usa penalizacao L2 de 0,01 (lifelines), que encolhe
levemente os HR em direcao a 1; sem ela, os HR ficam um pouco mais distantes de 1.
"""
import sys

import pandas as pd
from lifelines import CoxPHFitter
from statsmodels.stats.multitest import multipletests

DADOS, C02, SAIDA = sys.argv[1:4]
PENALIZACAO = 0.01

d = pd.read_csv(DADOS, low_memory=False).rename(columns={"pam50_+_claudin-low_subtype": "subtipo"})
d = d[(d.cancer_type != "Breast Sarcoma") & (d.subtipo != "NC") & (d.overall_survival_months > 0)]
c02 = pd.read_csv(C02)
genes = c02[(c02.tratamento == "hormone_therapy") & (c02.fdr < 0.05)].sort_values("p_interacao").gene

base = pd.concat([
    pd.DataFrame(dict(tempo=d.overall_survival_months, evento=1 - d.overall_survival, trat=d.hormone_therapy,
                      er=(d.er_status == "Positive").astype(float))),
    d[["age_at_diagnosis", "neoplasm_histologic_grade", "tumor_size", "chemotherapy"]],
    pd.get_dummies(d.subtipo, drop_first=True).astype(float)], axis=1)

linhas = []
for g in genes:
    z = base.assign(gene=d[g], inter=d[g] * d.hormone_therapy).dropna()
    m = CoxPHFitter(penalizer=PENALIZACAO).fit(z, "tempo", "evento")
    linhas.append(dict(gene=g, HR_int_ajust=m.hazard_ratios_["inter"], p=m.summary.p["inter"], n=len(z)))
r = pd.DataFrame(linhas)
r["fdr"] = multipletests(r.p, method="fdr_bh")[1]
r.to_csv(SAIDA, index=False)
print(r.to_string(index=False))
