"""Algoritmos, grades de hiperparametros e validacao aninhada (usados nas etapas 3 e 4).

Os mesmos seis algoritmos e tres conjuntos do METABRIC. Diferenca deliberada: a busca de
hiperparametros acontece DENTRO de cada dobra externa, nunca na base inteira.
"""
import warnings

import numpy as np
import xgboost as xgb
from sklearn.ensemble import ExtraTreesClassifier, GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

import comum as c

S = c.SEMENTE
REPETICOES = 5            # a primeira (semente 42) e a principal; as demais medem a instabilidade
ALGS = ["logistica", "random_forest", "extra_trees", "gradient_boosting", "xgboost", "mlp"]
TAREFAS = [(cj, a) for cj in ["clinico", "genes", "combinado"] for a in ALGS
           if a != "gradient_boosting" or cj == "clinico"]     # 16 modelos, como no METABRIC


def colunas(cj, genes):
    return {"clinico": c.CLIN_FEATS, "genes": genes, "combinado": genes + c.CLIN_FEATS}[cj]


def grade(nome):
    if nome == "logistica":
        return (Pipeline([("sc", StandardScaler()), ("m", LogisticRegression(max_iter=4000, random_state=S))]),
                {"m__C": [0.001, 0.01, 0.1, 1.0]})
    if nome == "random_forest":
        return (RandomForestClassifier(150, random_state=S, n_jobs=1, class_weight="balanced"),
                {"max_leaf_nodes": [8, 16], "min_samples_leaf": [3, 8, 15], "max_features": ["sqrt", 0.3]})
    if nome == "extra_trees":
        return (ExtraTreesClassifier(150, random_state=S, n_jobs=1, class_weight="balanced"),
                {"max_leaf_nodes": [8, 16], "min_samples_leaf": [3, 8], "max_features": ["sqrt", 0.3]})
    if nome == "gradient_boosting":
        return (GradientBoostingClassifier(random_state=S),
                {"n_estimators": [50, 120], "learning_rate": [0.03, 0.08], "max_depth": [1, 2], "subsample": [0.8, 1.0]})
    if nome == "xgboost":
        return (xgb.XGBClassifier(random_state=S, n_jobs=1, eval_metric="logloss", tree_method="hist"),
                {"n_estimators": [80, 200], "learning_rate": [0.03, 0.06], "max_depth": [2, 3], "subsample": [0.8],
                 "colsample_bytree": [0.3, 0.6], "reg_lambda": [1.0, 5.0], "min_child_weight": [3, 8]})
    if nome == "mlp":
        return (Pipeline([("sc", StandardScaler()), ("m", MLPClassifier(max_iter=600, random_state=S))]),
                {"m__hidden_layer_sizes": [(16,), (32,)], "m__alpha": [0.3, 1.0, 3.0, 10.0]})
    raise ValueError(nome)


def busca(nome, X, y):
    est, g = grade(nome)
    n = int(np.prod([len(v) for v in g.values()]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return RandomizedSearchCV(est, g, n_iter=min(6, n), scoring="roc_auc", random_state=S, n_jobs=1,
                                  cv=StratifiedKFold(3, shuffle=True, random_state=S + 1)).fit(X, y)


def dobras(y, rep):
    return list(StratifiedKFold(5, shuffle=True, random_state=S + 100 * rep).split(np.zeros(len(y)), y))


def ajusta_dobra(nome, X, y, Xc, tr, te):
    """Busca + ajuste so no treino; prediz a dobra de teste e as censuradas (nunca treinadas)."""
    m = busca(nome, X[tr], y[tr])
    return m.predict_proba(X[te])[:, 1], m.predict_proba(Xc)[:, 1]


logit = lambda p: np.log(np.clip(p, 1e-6, 1 - 1e-6) / (1 - np.clip(p, 1e-6, 1 - 1e-6)))
sig = lambda z: 1 / (1 + np.exp(-z))


def platt(p, y, w):
    """Recalibracao logistica ponderada por IPCW. Inclinacao <= 0 = sem sinal: risco constante."""
    m = LogisticRegression(C=1e6, max_iter=4000).fit(logit(p).reshape(-1, 1), y, sample_weight=w)
    a, b = float(m.coef_[0][0]), float(m.intercept_[0])
    return (a, b) if a > 0 else (0.0, float(logit(np.average(y, weights=w))))


def platt_cruzado(p, y, w, folds):
    """Calibrado honesto: a dobra avaliada nao participa do ajuste da calibracao."""
    q = np.empty(len(y))
    for tr, te in folds:
        a, b = platt(p[tr], y[tr], w[tr]); q[te] = sig(a * logit(p[te]) + b)
    return q


brier = lambda p, y, w: float(np.average((p - y) ** 2, weights=w))
