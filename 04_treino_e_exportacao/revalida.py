#!/usr/bin/env python3
"""Compara a validacao publicada do METABRIC com a validacao aninhada descrita no README.

publicada: hiperparametros escolhidos na base inteira; depois validacao cruzada em 5 dobras.
aninhada : a mesma busca (4 sorteios, 3 dobras internas, mesma grade) refeita so no treino de cada dobra.
Coorte, grades e modelos vem do proprio treina_exporta.py, sem copia.
Uso: python revalida.py <treina_exporta.py> <METABRIC_RNA_Mutation.csv> <pasta_saida> [n_sorteios]
"""
import json
import os
import sys
import time

import numpy as np
from joblib import Parallel, delayed
from sklearn.base import clone
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold

FONTE, DADOS, SAIDA = (os.path.abspath(p) for p in sys.argv[1:4])
SORTEIOS = [42, 1, 2, 3, 4][:int(sys.argv[4]) if len(sys.argv) > 4 else 5]    # 42 = dobras publicadas


def carrega():
    """Executa so as definicoes do script original (tudo antes do laco de treino)."""
    s = open(FONTE, encoding="utf-8").read()
    corte = s.index("t0 = time.time()\nfor cj, nome in TAREFAS:")
    s = s[:corte].replace('"dados/METABRIC_RNA_Mutation.csv"', repr(DADOS))
    for alvo in ('os.makedirs(OUT, exist_ok=True)', 'os.makedirs(PARCIAL, exist_ok=True)'):
        assert s.count(alvo) == 1
        s = s.replace(alvo, "pass")
    g = {"__name__": "original"}
    exec(compile(s, FONTE, "exec"), g)
    return g


_G = None


def G():
    global _G
    if _G is None:
        _G = carrega()
    return _G


def busca(cj, a, idx=None):
    g = G()
    X, y = g["CONJ"][cj][0], g["y"]
    if idx is not None:
        X, y = X[idx], y[idx]
    est, grade = g["grade"](a)
    return RandomizedSearchCV(est, grade, n_iter=4, cv=g["cv_in"], scoring="roc_auc", random_state=g["SEED"], n_jobs=1, refit=True).fit(X, y)


def dobras(semente):
    y = G()["y"]
    return list(StratifiedKFold(5, shuffle=True, random_state=semente).split(np.zeros(len(y)), y))


def fase1(cj, a):
    b = busca(cj, a)
    return cj, a, b.best_params_


def fase2(cj, a, hp, r, k):
    g = G()
    X, y = g["CONJ"][cj][0], g["y"]
    tr, te = dobras(SORTEIOS[r])[k]
    fixo = clone(g["grade"](a)[0]).set_params(**hp).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    b = busca(cj, a, tr)
    return cj, a, r, k, fixo, b.predict_proba(X[te])[:, 1], b.best_params_


def main():
    os.makedirs(SAIDA, exist_ok=True)
    t0 = time.time()
    g = G()
    y, T = g["y"], g["TAREFAS"]
    print(f"n={len(y)} obitos={int(y.sum())} modelos={len(T)}", flush=True)
    peso = {"gradient_boosting": 3, "random_forest": 5, "mlp": 2, "xgboost": 3, "extra_trees": 2, "logistica": 1}
    custo = lambda t: -peso[t[1]] * (1 if t[0] == "clinico" else 10)
    with Parallel(n_jobs=14) as par:
        hp = {(c, a): h for c, a, h in par(delayed(fase1)(*t) for t in sorted(T, key=custo))}
        print(f"busca na base inteira: {time.time() - t0:.0f}s", flush=True)
        jobs = [(c, a, hp[c, a], r, k) for c, a in sorted(T, key=custo) for r in range(len(SORTEIOS)) for k in range(5)]
        res = par(delayed(fase2)(*j) for j in jobs)
    pub = np.full((len(T), len(SORTEIOS), len(y)), np.nan)
    ani = pub.copy()
    esc = {}
    for c, a, r, k, f, n, h in res:
        i, te = T.index((c, a)), dobras(SORTEIOS[r])[k][1]
        pub[i, r, te], ani[i, r, te] = f, n
        esc.setdefault(f"{c}|{a}", []).append(dict(sorteio=SORTEIOS[r], dobra=k, hiper={q: str(v) for q, v in h.items()}))
    assert not np.isnan(pub).any() and not np.isnan(ani).any()
    np.savez_compressed(f"{SAIDA}/predicoes_fora_da_amostra.npz", y=y, publicada=pub, aninhada=ani, modelos=np.array([f"{c}|{a}" for c, a in T]))
    json.dump(dict(base_inteira={f"{c}|{a}": {q: str(v) for q, v in h.items()} for (c, a), h in hp.items()}, por_dobra=esc),
              open(f"{SAIDA}/hiperparametros.json", "w", encoding="utf-8"), indent=1)
    print(f"OK {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    import revalida                                   # os processos paralelos importam o modulo pelo nome
    revalida.main()
