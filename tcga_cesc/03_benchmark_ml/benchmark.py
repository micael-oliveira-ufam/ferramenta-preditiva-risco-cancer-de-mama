#!/usr/bin/env python3
"""Etapa 3 - benchmark. Tarefa 1: histologia pela expressao. Tarefa 2: obito em 3 anos (16 modelos,
validacao aninhada 5 x 5 dobras). Grava as predicoes fora da amostra usadas na etapa 4."""
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
import xgboost as xgb
from joblib import Parallel, delayed
from lifelines.utils import concordance_index
from scipy import stats
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c
import modelos as M

OUT = c.pasta(c.BRUTOS, "benchmark"); S = c.SEMENTE

HIST = {
    "referencia (classe majoritaria)": lambda: DummyClassifier(),
    "logistica L2": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000)),
    "logistica L2 balanceada": lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000, class_weight="balanced")),
    "SVM linear": lambda: make_pipeline(StandardScaler(), SVC(kernel="linear", C=0.1, class_weight="balanced")),
    "SVM RBF": lambda: make_pipeline(StandardScaler(), SVC(C=10, class_weight="balanced")),
    "kNN (k=7)": lambda: make_pipeline(StandardScaler(), KNeighborsClassifier(7)),
    "random forest": lambda: RandomForestClassifier(300, class_weight="balanced_subsample", random_state=S),
    "extra trees": lambda: ExtraTreesClassifier(300, class_weight="balanced", random_state=S),
    "xgboost": lambda: xgb.XGBClassifier(n_estimators=200, learning_rate=0.05, max_depth=3, subsample=0.8, colsample_bytree=0.3, n_jobs=1, random_state=S),
}


def dobra_hist(nome, X, y, tr, te):
    m = HIST[nome]().fit(X[tr], y[tr])
    s = m.decision_function(X[te]) if hasattr(m, "decision_function") else m.predict_proba(X[te])[:, 1]
    return balanced_accuracy_score(y[te], m.predict(X[te])), roc_auc_score(y[te], s)


def nb(x, r):
    """t corrigido de Nadeau-Bengio; r = n_teste / n_treino."""
    t = x.mean() / np.sqrt(x.var(ddof=1) * (1 / len(x) + r)); return 2 * stats.t.sf(abs(t), len(x) - 1)


def main():
    warnings.filterwarnings("ignore"); t0 = time.time()
    d, genes = c.carrega()
    par = Parallel(n_jobs=c.N_PROC)

    # ---------------------------------------------------------------- tarefa 1
    X, y = d[genes].values, (d.subtipo == "Escamoso").astype(int).values
    cv = list(RepeatedStratifiedKFold(n_splits=5, n_repeats=3, random_state=S).split(X, y))
    r = np.array(par(delayed(dobra_hist)(n, X, y, tr, te) for n in HIST for tr, te in cv)).reshape(len(HIST), len(cv), 2)
    q = pd.DataFrame(dict(modelo=list(HIST), acuracia_balanceada=r[..., 0].mean(1), dp=r[..., 0].std(1, ddof=1), AUC=r[..., 1].mean(1)))
    i = int(q.acuracia_balanceada.values.argmax())
    q["p_vs_melhor"] = [np.nan if k == i else nb(r[i, :, 0] - r[k, :, 0], 0.25) for k in range(len(HIST))]
    q = q.sort_values("acuracia_balanceada", ascending=False)
    q.to_csv(f"{OUT}/M02_resumo_modelos_histologia.csv", index=False)
    print(q.round(3).to_string(index=False), f"\n[{time.time()-t0:.0f}s]", flush=True)

    # ---------------------------------------------------------------- tarefa 2
    s, cen = c.desfecho_horizonte(d); y, w = s.y.values, s.ipcw.values
    print(f"desfecho em 36 meses: n={len(s)} obitos={y.sum()} | censuradas antes: {len(cen)} | "
          f"risco KM={1 - c.km_em(d.tempo, d.evento, 36):.3f} bruto={y.mean():.3f} ponderado={np.average(y, weights=w):.3f}", flush=True)
    todas = pd.concat([s, cen], ignore_index=True)
    itens = [(cj, a, rep, k) for cj, a in M.TAREFAS for rep in range(M.REPETICOES) for k in range(5)]
    F = [M.dobras(y, rep) for rep in range(M.REPETICOES)]
    # os lentos primeiro, para equilibrar os processos
    ordem = sorted(range(len(itens)), key=lambda j: (itens[j][0] == "clinico", itens[j][1] == "logistica"))
    saida = par(delayed(M.ajusta_dobra)(a, s[M.colunas(cj, genes)].values, y, cen[M.colunas(cj, genes)].values, *F[rep][k])
                for cj, a, rep, k in (itens[j] for j in ordem))
    res = {itens[j]: v for j, v in zip(ordem, saida)}
    P = np.empty((len(M.TAREFAS), M.REPETICOES, len(todas)))
    for t, (cj, a) in enumerate(M.TAREFAS):
        for rep in range(M.REPETICOES):
            for k, (_, te) in enumerate(F[rep]):
                P[t, rep, te] = res[cj, a, rep, k][0]
            P[t, rep, len(s):] = np.mean([res[cj, a, rep, k][1] for k in range(5)], axis=0)
    assert np.isfinite(P).all()
    np.savez_compressed(f"{OUT}/oof_sobrevida.npz", P=P, tarefas=np.array(["|".join(t) for t in M.TAREFAS]),
                        paciente=todas.PATIENT_ID.values.astype(str), n_desfecho=len(s))

    lin = []
    for t, (cj, a) in enumerate(M.TAREFAS):
        p = P[t, 0, :len(s)]; au = c.auc_ic(y, p); reps = [roc_auc_score(y, P[t, k, :len(s)]) for k in range(M.REPETICOES)]
        cal = M.platt_cruzado(p, y, w, F[0])
        lin.append(dict(conjunto=cj, algoritmo=a, AUC=au[0], ic_inf=au[1], ic_sup=au[2], AUC_media_5rep=np.mean(reps),
                        AUC_min=min(reps), AUC_max=max(reps), C_index_276=concordance_index(todas.tempo, -P[t, 0], todas.evento),
                        brier_ipcw=M.brier(p, y, w), brier_calibrado=M.brier(cal, y, w)))
    q = pd.DataFrame(lin).sort_values("AUC", ascending=False)
    ref = np.average(y, weights=w); q["brier_risco_constante"] = ref * (1 - ref)
    q.to_csv(f"{OUT}/M11_resumo_modelos_sobrevida.csv", index=False)
    print(q.round(3).to_string(index=False), flush=True)

    # conjuntos comparados com o MESMO algoritmo (evita escolher o melhor de cada lado)
    lin = []; ix = {t: k for k, t in enumerate(M.TAREFAS)}
    for a in M.ALGS:
        for x, z in [("genes", "clinico"), ("combinado", "clinico"), ("combinado", "genes")]:
            if (x, a) in ix and (z, a) in ix:
                au, V = c.delong(y, P[ix[x, a], 0, :len(s)], P[ix[z, a], 0, :len(s)])
                dif = au[0] - au[1]; ep = np.sqrt(V[0, 0] + V[1, 1] - 2 * V[0, 1])
                lin.append(dict(algoritmo=a, comparacao=f"{x} - {z}", dif_AUC=dif, ic_inf=dif - 1.96 * ep, ic_sup=dif + 1.96 * ep,
                                p_delong=2 * stats.norm.sf(abs(dif / ep))))
    q = pd.DataFrame(lin); q.to_csv(f"{OUT}/M15_teste_delong.csv", index=False); print(q.round(3).to_string(index=False))
    print(f"OK-BENCHMARK [{time.time()-t0:.0f}s]")


if __name__ == "__main__":
    main()
