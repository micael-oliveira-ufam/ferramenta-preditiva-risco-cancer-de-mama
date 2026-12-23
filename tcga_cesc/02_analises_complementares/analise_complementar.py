#!/usr/bin/env python3
"""Etapa 2 - Cox por estagio, interacao gene x tratamento e Random Forest de mortalidade.

O TCGA nao randomizou tratamento e registra radio/quimioterapia sem um tempo zero comum:
as interacoes estao sujeitas a confundimento por indicacao e a vies de tempo imortal.
Sao geradoras de hipotese, nao evidencia de efeito do tratamento.
"""
import os
import sys
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from lifelines import CoxPHFitter
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c

warnings.filterwarnings("ignore")
OUT = c.pasta(c.BRUTOS, "complementares")


def fdr(p):
    return multipletests(p, method="fdr_bh")[1]


def cox(df, var, ident):
    s = CoxPHFitter().fit(df, "tempo", "evento").summary.loc[var]
    return dict(ident, HR=np.exp(s["coef"]), ic_inf=np.exp(s["coef lower 95%"]),
                ic_sup=np.exp(s["coef upper 95%"]), p=s["p"], n=len(df), eventos=int(df.evento.sum()))


def interacao(d, g, trat):
    s = d[["tempo", "evento", g, trat, "idade", "estagio_figo"]].rename(columns={g: "gene", trat: "trat"})
    s["gene_x_trat"] = s.gene * s.trat
    return cox(s, "gene_x_trat", dict(tratamento=trat, gene=g))


def rf(X, y):
    m = RandomForestClassifier(500, min_samples_leaf=5, class_weight="balanced", random_state=c.SEMENTE)
    cv = StratifiedKFold(5, shuffle=True, random_state=c.SEMENTE)
    return m, cross_val_predict(m, X, y, cv=cv, method="predict_proba")[:, 1]


def main():
    d, genes = c.carrega()
    par = Parallel(n_jobs=4)

    # C01 - por estagio
    r = []
    for e in ["I", "II", "III-IV"]:
        s = d[d.estagio_grp == e]
        q = pd.DataFrame(par(delayed(cox)(s[["tempo", "evento", g]], g, dict(estagio=e, gene=g)) for g in genes))
        q["fdr"] = fdr(q.p); r.append(q.sort_values("p"))
        print(f"estagio {e}: n={len(s)} eventos={int(s.evento.sum())} FDR<0,05: {(q.fdr < .05).sum()}", flush=True)
    pd.concat(r).to_csv(f"{OUT}/C01_cox_por_estagio_todos_genes.csv", index=False)

    # C02 - interacao; C03 - HR por estrato nos 12 genes de menor p no Cox global
    r = []
    for t in ["radioterapia", "quimioterapia"]:
        q = pd.DataFrame(par(delayed(interacao)(d, g, t) for g in genes))
        q["fdr"] = fdr(q.p); r.append(q.sort_values("p"))
        print(f"interacao {t}: tratadas={int(d[t].sum())} FDR<0,05: {(q.fdr < .05).sum()} "
              f"menor FDR={q.fdr.min():.3f}", flush=True)
    pd.concat(r).rename(columns={"HR": "HR_interacao"}).to_csv(f"{OUT}/C02_interacao_gene_tratamento.csv", index=False)
    geral = pd.DataFrame(par(delayed(cox)(d[["tempo", "evento", g]], g, dict(gene=g)) for g in genes))
    nucleo = list(geral.sort_values("p").gene[:12])
    q = pd.DataFrame([cox(d.loc[d[t] == v, ["tempo", "evento", g]], g,
                          dict(tratamento=t, estrato="tratada" if v else "sem registro", gene=g))
                      for t in ["radioterapia", "quimioterapia"] for v in [1, 0] for g in nucleo])
    q["fdr"] = fdr(q.p); q.to_csv(f"{OUT}/C03_cox_por_estrato_tratamento.csv", index=False)

    # C05 a C07 - Random Forest para obito em 3 anos
    s, _ = c.desfecho_horizonte(d); y = s.y.values
    conj = {f"genes ({len(genes)})": genes, "clinico": c.CLIN_FEATS, "combinado": genes + c.CLIN_FEATS}
    res = Parallel(n_jobs=3)(delayed(rf)(s[v].values, y) for v in conj.values())
    lin = []
    for nome, (_, p) in zip(conj, res):
        a = c.auc_ic(y, p)
        lin.append(dict(modelo=nome, AUC=a[0], ic_inf=a[1], ic_sup=a[2], n=len(y), eventos=int(y.sum())))
    pd.DataFrame(lin).to_csv(f"{OUT}/C06_rf_auc_mortalidade3a.csv", index=False)
    print(pd.DataFrame(lin).round(3).to_string(index=False))
    m = res[0][0].fit(s[genes].values, y)
    pd.DataFrame(dict(gene=genes, importancia_gini=m.feature_importances_)).sort_values(
        "importancia_gini", ascending=False).to_csv(f"{OUT}/C05_rf_mortalidade3a_importancia.csv", index=False)

    estratos = [(f"histologia {h}", s.subtipo == h) for h in c.CLASSES]
    estratos += [(f"estagio {e}", s.estagio_grp == e) for e in ["I", "II", "III-IV"]]
    lin = []
    for rot, k in estratos:
        yy = y[k]; ev = int(yy.sum()); reg = dict(estrato=rot, n=len(yy), eventos=ev)
        if min(ev, len(yy) - ev) >= 10:              # abaixo disso a AUC nao e interpretavel
            a = c.auc_ic(yy, res[0][1][k]); reg.update(AUC=a[0], ic_inf=a[1], ic_sup=a[2])
        lin.append(reg)
    pd.DataFrame(lin).to_csv(f"{OUT}/C07_rf_auc_por_estrato.csv", index=False)
    print(pd.DataFrame(lin).round(3).to_string(index=False))
    print("OK-COMPLEMENTARES")


if __name__ == "__main__":
    main()
