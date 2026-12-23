#!/usr/bin/env python3
"""Resume revalida.py: AUC publicada x aninhada e calibracao honesta x avaliada nos dados do ajuste.

Uso: python compara.py <pasta_resultados> <G04_metricas_16_modelos.csv>
Gera V01_auc_publicada_x_aninhada.csv, V02_calibracao.csv e validacao_aninhada.json (usado pelo site).
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import brier_score_loss, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold

P, G04 = sys.argv[1:3]
z = np.load(f"{P}/predicoes_fora_da_amostra.npz")
y, pub, ani, nomes = z["y"], z["publicada"], z["aninhada"], [str(m) for m in z["modelos"]]
g = pd.read_csv(G04)
site = {f"{r.conjunto}|{r.algoritmo}": r for r in g.itertuples()}


def delong(p):
    pos, neg = p[y == 1], p[y == 0]
    m, n = len(pos), len(neg)
    tz = stats.rankdata(np.r_[pos, neg])
    a = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
    v = np.var((tz[:m] - stats.rankdata(pos)) / n, ddof=1) / m + np.var(1 - (tz[m:] - stats.rankdata(neg)) / m, ddof=1) / n
    return a, a - 1.96 * np.sqrt(v), a + 1.96 * np.sqrt(v)


def hosmer(p):
    t = pd.DataFrame(dict(p=p, y=y)).groupby(pd.qcut(pd.Series(p).rank(method="first"), 10), observed=True).agg(n=("y", "size"), o=("y", "sum"), e=("p", "sum"))
    return float(((t.o - t.e) ** 2 / (t.e * (1 - t.e / t.n))).sum())


iso = lambda: IsotonicRegression(out_of_bounds="clip", y_min=0.01, y_max=0.99)


def cruzada(p):
    """Calibracao isotonica em que a dobra avaliada nao participa do ajuste."""
    q = np.empty(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=7).split(p.reshape(-1, 1), y):
        q[te] = iso().fit(p[tr], y[tr]).predict(p[te])
    return q


L, C, J = [], [], {}
for i, m in enumerate(nomes):
    ap = [roc_auc_score(y, pub[i, r]) for r in range(pub.shape[1])]
    aa = [roc_auc_score(y, ani[i, r]) for r in range(ani.shape[1])]
    a, lo, hi = delong(ani[i, 0])
    L.append(dict(modelo=m, AUC_no_site=site[m].AUC, AUC_refeita_mesmo_metodo=ap[0], AUC_aninhada=a, ic_inf=lo, ic_sup=hi,
                  aninhada_media=np.mean(aa), aninhada_min=min(aa), aninhada_max=max(aa), otimismo_medio=np.mean(np.array(ap) - aa)))
    p = ani[i, 0]
    dentro, fora = iso().fit(p, y).predict(p), cruzada(p)
    hd, hf = hosmer(dentro), hosmer(fora)
    # dentro: 10 grupos - 2 gl, como no original; fora: predicoes externas ao ajuste, 10 gl
    C.append(dict(modelo=m, brier_bruto=brier_score_loss(y, p), brier_calibrado_no_ajuste=brier_score_loss(y, dentro), brier_calibrado_cruzado=brier_score_loss(y, fora),
                  brier_risco_constante=y.mean() * (1 - y.mean()), hosmer_p_no_ajuste=stats.chi2.sf(hd, 8), hosmer_p_cruzado=stats.chi2.sf(hf, 10)))
    f, t, _ = roc_curve(y, p)
    k = np.unique(np.linspace(0, len(f) - 1, 110).astype(int))
    J[m] = dict(auc=round(a, 4), ic_inf=round(lo, 4), ic_sup=round(hi, 4), auc_media=round(float(np.mean(aa)), 4), auc_min=round(min(aa), 4), auc_max=round(max(aa), 4),
                brier=round(C[-1]["brier_bruto"], 4), brier_calibrado=round(C[-1]["brier_calibrado_cruzado"], 4), hosmer_p=round(float(C[-1]["hosmer_p_cruzado"]), 4),
                roc=dict(fpr=[round(float(v), 4) for v in f[k]], tpr=[round(float(v), 4) for v in t[k]]))
L, C = pd.DataFrame(L).sort_values("AUC_aninhada", ascending=False), pd.DataFrame(C)
L.round(6).to_csv(f"{P}/V01_auc_publicada_x_aninhada.csv", index=False)
C.round(6).to_csv(f"{P}/V02_calibracao.csv", index=False)
json.dump(J, open(f"{P}/validacao_aninhada.json", "w", encoding="utf-8"))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(L.round(4).to_string(index=False)); print(C.round(4).to_string(index=False))

# melhor combinado x melhor clinico, nas mesmas dobras
i, j = nomes.index(L.modelo.iloc[0]), nomes.index(L[L.modelo.str.startswith("clinico")].modelo.iloc[0])
rng = np.random.default_rng(42); v = []
for _ in range(2000):
    b = rng.integers(0, len(y), len(y)); v.append(roc_auc_score(y[b], ani[i, 0, b]) - roc_auc_score(y[b], ani[j, 0, b]))
d = roc_auc_score(y, ani[i, 0]) - roc_auc_score(y, ani[j, 0])
print(f"{nomes[i]} - {nomes[j]}: {d:.4f} IC95% bootstrap [{np.percentile(v, 2.5):.4f}, {np.percentile(v, 97.5):.4f}]")
json.dump(dict(melhor=nomes[i], melhor_clinico=nomes[j], dif=d, ic=[float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]), open(f"{P}/V03_melhor_x_clinico.json", "w"))
