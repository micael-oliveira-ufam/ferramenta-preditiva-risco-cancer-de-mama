#!/usr/bin/env python3
"""Etapa 4 - treino final dos 16 modelos, classificador de histologia, modo simples e exportacao.

O desempenho publicado vem das predicoes fora da amostra da etapa 3 (busca aninhada); aqui cada
algoritmo e reajustado na coorte inteira. A calibracao e os cortes de risco usam predicoes fora da
amostra com os hiperparametros do modelo final: na validacao aninhada a regularizacao muda de dobra
para dobra, e com ela a escala do escore, que deixaria de corresponder a do modelo publicado. A reimplementacao que roda no navegador e conferida
contra scikit-learn/xgboost em todas as pacientes."""
import json
import os
import sys

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from lifelines.statistics import multivariate_logrank_test
from lifelines.utils import concordance_index
from sklearn.base import clone
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_curve
from sklearn.model_selection import KFold, StratifiedKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c
import modelos as M

S = c.SEMENTE; H = c.HORIZONTE
K_LADO = 5                 # modo simples: 5 genes de risco + 5 protetores, como no METABRIC (fixado a priori)
KS = [3, 5, 8, 10]         # sensibilidade, apenas relatada
MIN_EV = 10                # menos que isso de obitos ou de sobreviventes: AUC do estrato nao e reportada
arr = lambda v, n=8: [round(float(x), n) for x in v]


# ---------------------------------------------------------------- serializacao e conferencia
def arvore_sk(t, prob=True):
    t = t.tree_
    v = t.value[:, 0, 1] / t.value[:, 0, :].sum(1) if prob else t.value[:, 0, 0]
    return dict(f=[max(int(x), -1) for x in t.feature], t=[float(x) if f >= 0 else 0 for x, f in zip(t.threshold, t.feature)],
                l=t.children_left.tolist(), r=t.children_right.tolist(), v=arr(v))


def arvores_xgb(m):
    out = []
    for dj in m.get_booster().get_dump(dump_format="json"):
        a = dict(f=[], t=[], l=[], r=[], v=[])
        def visita(n):
            i = len(a["f"]); [a[k].append(x) for k, x in zip("ftlrv", (-1, 0, -1, -1, 0))]
            if "leaf" in n:
                a["v"][i] = float(np.float32(n["leaf"])); return i
            a["f"][i] = int(str(n["split"]).lstrip("f")); a["t"][i] = float(np.float32(n["split_condition"]))
            f = {x["nodeid"]: x for x in n["children"]}
            a["l"][i] = visita(f[n["yes"]]); a["r"][i] = visita(f[n["no"]]); return i
        visita(json.loads(dj)); out.append(a)
    return out


def exporta(nome, m):
    if nome == "logistica":
        sc, lr = m.named_steps["sc"], m.named_steps["m"]
        return dict(tipo="linear", media=arr(sc.mean_), escala=arr(sc.scale_), coef=arr(lr.coef_[0]), intercepto=float(lr.intercept_[0]))
    if nome in ("random_forest", "extra_trees"):
        return dict(tipo="floresta", arvores=[arvore_sk(t) for t in m.estimators_])
    if nome == "gradient_boosting":
        q = float(m.init_.class_prior_[1])
        return dict(tipo="boosting_sk", base=float(np.log(q / (1 - q))), lr=float(m.learning_rate),
                    arvores=[arvore_sk(e[0], False) for e in m.estimators_])
    if nome == "xgboost":
        cfg = json.loads(m.get_booster().save_config())["learner"]["learner_model_param"]["base_score"]
        return dict(tipo="boosting_xgb", base=float(str(cfg).strip("[]")), arvores=arvores_xgb(m))
    sc, r = m.named_steps["sc"], m.named_steps["m"]
    return dict(tipo="mlp", media=arr(sc.mean_), escala=arr(sc.scale_), W=[[arr(l) for l in W] for W in r.coefs_[:-1]],
                b=[arr(b) for b in r.intercepts_[:-1]], Wout=arr(r.coefs_[-1][:, 0]), bout=float(r.intercepts_[-1][0]))


def prediz_js(p, X):
    """Mesma aritmetica do index.html: arvores comparam em float32 (<= no sklearn, < no xgboost)."""
    def desce(a, x):
        i = 0
        while a["l"][i] != -1:
            v, t = float(np.float32(x[a["f"][i]])), a["t"][i]
            i = a["l"][i] if (v < t if p["tipo"] == "boosting_xgb" else v <= t) else a["r"][i]
        return a["v"][i]
    out = []
    for x in X:
        if p["tipo"] == "floresta":
            out.append(np.mean([desce(a, x) for a in p["arvores"]])); continue
        if p["tipo"] == "linear":
            z = p["intercepto"] + sum((v - m) / e * k for v, m, e, k in zip(x, p["media"], p["escala"], p["coef"]))
        elif p["tipo"] == "boosting_sk":
            z = p["base"] + p["lr"] * sum(desce(a, x) for a in p["arvores"])
        elif p["tipo"] == "boosting_xgb":
            z = np.log(p["base"] / (1 - p["base"])) + sum(desce(a, x) for a in p["arvores"])
        else:
            h = (np.array(x) - p["media"]) / np.array(p["escala"])
            for W, b in zip(p["W"], p["b"]):
                h = np.maximum(np.array(W).T @ h + b, 0)
            z = np.dot(p["Wout"], h) + p["bout"]
        out.append(M.sig(z))
    return np.array(out)


# ---------------------------------------------------------------- resumos sobre a coorte
def tercis(p, d):
    q1, q2 = np.quantile(p, [1 / 3, 2 / 3])
    if q2 - q1 < 1e-9:
        return None
    g = np.where(p < q1, "baixo", np.where(p < q2, "medio", "alto")); out = {}
    for k in ["baixo", "medio", "alto"]:
        s = d[g == k]
        out[k] = dict(n=len(s), obitos=int(s.evento.sum()), obito_3a=1 - c.km_em(s.tempo, s.evento, H),
                      sobrevida_5a=c.km_em(s.tempo, s.evento, 60), mediana_os=c.km_mediana(s.tempo, s.evento))
    return dict(corte_baixo=float(q1), corte_alto=float(q2), grupos=out,
                logrank_p=float(multivariate_logrank_test(d.tempo, g, d.evento).p_value))


def confiab(p, y, grupo, niveis):
    out = {}
    for k in niveis:
        m = np.asarray(grupo == k); yy = y[m]; r = dict(n=int(m.sum()), eventos=int(yy.sum()))
        if min(yy.sum(), (1 - yy).sum()) < MIN_EV:
            r["insuficiente"] = True
        else:
            a, lo, hi = c.auc_bootstrap(yy, p[m]); r.update(auc=a, ic_inf=lo, ic_sup=hi, confiavel=bool(lo > 0.5))
        out[k] = r
    return out


def calib_tab(p, d, k=5):
    if np.ptp(p) < 1e-9:
        return []
    g = pd.qcut(pd.Series(p).rank(method="first"), k, labels=False).values
    return [dict(n=int((g == i).sum()), previsto=float(p[g == i].mean()),
                 observado=1 - c.km_em(d.tempo[g == i], d.evento[g == i], H)) for i in range(k)]


def treina(cj, a, X, y, Xc):
    b = M.busca(a, X, y); p = exporta(a, b.best_estimator_)
    erro = float(np.max(np.abs(prediz_js(p, X) - b.best_estimator_.predict_proba(X)[:, 1])))
    q = np.zeros(len(y) + len(Xc))                      # fora da amostra, hiperparametros finais
    for tr, te in M.dobras(y, 0):
        m = clone(b.best_estimator_).fit(X[tr], y[tr])
        q[te] = m.predict_proba(X[te])[:, 1]; q[len(y):] += m.predict_proba(Xc)[:, 1] / 5
    return {k.replace("m__", ""): v for k, v in b.best_params_.items()}, p, erro, q


# ---------------------------------------------------------------- modo simples
def escore_cox(X, t, e):
    """z do teste de escore de Cox (beta = 0) de cada coluna: ordena os genes sem ajustar 463 modelos."""
    U = np.zeros(X.shape[1]); I = np.zeros(X.shape[1])
    for i in np.where(e == 1)[0]:
        R = X[t >= t[i]]; U += X[i] - R.mean(0); I += R.var(0)
    return U / np.sqrt(I)


def lista(X, t, e, k):
    o = np.argsort(escore_cox(X, t, e)); return list(o[::-1][:k]) + list(o[:k])


def logistica(X, y):
    """Regularizacao fixa (C = 0,1): com 10 genes, busca-la em cada dobra so mudaria a escala do escore."""
    return M.grade("logistica")[0].set_params(m__C=0.1).fit(X, y)


def simples_oof(d, X, y, n, k, fixa=None):
    """n primeiras linhas tem desfecho; o resto sao censuradas. A lista de genes e refeita em cada
    dobra sem as pacientes avaliadas nela (inclusive as censuradas)."""
    p = np.empty(len(d)); t, e = d.tempo.values, d.evento.values
    cens = [te + n for _, te in KFold(5, shuffle=True, random_state=S).split(np.arange(len(d) - n))]
    for (tr, te), ce in zip(M.dobras(y, 0), cens):
        fora = np.r_[te, ce]; dentro = np.setdiff1d(np.arange(len(d)), fora)
        cols = fixa if fixa is not None else lista(X[dentro], t[dentro], e[dentro], k)
        p[fora] = logistica(X[tr][:, cols], y[tr]).predict_proba(X[fora][:, cols])[:, 1]
    return p


# ---------------------------------------------------------------- principal
def main():
    d, genes = c.carrega(); s, cen = c.desfecho_horizonte(d); n = len(s)
    t = pd.concat([s, cen], ignore_index=True); y, w = s.y.values, s.ipcw.values
    z = np.load(f"{c.BRUTOS}/benchmark/oof_sobrevida.npz")
    assert list(z["paciente"]) == list(t.PATIENT_ID) and list(z["tarefas"]) == ["|".join(q) for q in M.TAREFAS]
    P = z["P"]; bench = pd.read_csv(f"{c.BRUTOS}/benchmark/M11_resumo_modelos_sobrevida.csv").set_index(["conjunto", "algoritmo"])

    fin = Parallel(n_jobs=c.N_PROC)(delayed(treina)(cj, a, s[M.colunas(cj, genes)].values, y, cen[M.colunas(cj, genes)].values) for cj, a in M.TAREFAS)
    ALG, oof_cal = {}, {}
    for i, ((cj, a), (hp, par, erro, q)) in enumerate(zip(M.TAREFAS, fin)):
        assert erro < 1e-5, (cj, a, erro)
        ch = f"{cj}|{a}"; r = bench.loc[(cj, a)]
        pa, pb = M.platt(q[:n], y, w)
        if M.platt(P[i, 0, :n], y, w)[0] == 0:          # sem sinal na validacao aninhada: risco constante
            pa, pb = 0.0, float(M.logit(np.average(y, weights=w)))
        cal = M.sig(pa * M.logit(q) + pb); oof_cal[ch] = cal
        fpr, tpr, _ = roc_curve(y, P[i, 0, :n])
        ALG[ch] = dict(conjunto=cj, algoritmo=a, variaveis=M.colunas(cj, genes), hiper=hp, auc=r.AUC, ic_inf=r.ic_inf, ic_sup=r.ic_sup,
                       auc_media=r.AUC_media_5rep, auc_min=r.AUC_min, auc_max=r.AUC_max, c_index=r.C_index_276,
                       brier=r.brier_ipcw, brier_calibrado=r.brier_calibrado, brier_constante=r.brier_risco_constante,
                       roc=dict(fpr=arr(fpr, 4), tpr=arr(tpr, 4)), calibracao=dict(a=pa, b=pb), calib_tab=calib_tab(cal, t),
                       tercis=tercis(cal, t), conf_subtipo=confiab(P[i, 0, :n], y, s.subtipo, c.CLASSES),
                       conf_estagio=confiab(P[i, 0, :n], y, s.estagio_grp, ["I", "II", "III-IV"]), erro_verificacao=erro, **par)
        g = ALG[ch]["tercis"]
        print(f"{ch:28s} AUC={r.AUC:.3f} Platt a={pa:.2f} cortes={np.quantile(cal, 1/3):.2f}/{np.quantile(cal, 2/3):.2f} erro JS={erro:.0e} tercis(obito 3a)=" +
              ("sem sinal" if g is None else "/".join(f"{g['grupos'][k]['obito_3a']:.2f}" for k in g["grupos"]) + f" p={g['logrank_p']:.3f}"), flush=True)

    # histologia ------------------------------------------------------------------
    Xh, yh = d[genes].values, d.subtipo.values
    pipe = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000, class_weight="balanced"))
    ph = cross_val_predict(pipe, Xh, yh, cv=StratifiedKFold(5, shuffle=True, random_state=S))
    pipe.fit(Xh, yh); sc, lr = pipe[0], pipe[1]; assert list(lr.classes_) == c.CLASSES
    meio = lr.coef_[0] / 2; b0 = float(lr.intercept_[0]) / 2        # softmax de (-z/2, z/2) = logistica(z)
    SUB = dict(genes=genes, media=arr(sc.mean_), escala=arr(sc.scale_), classes=c.CLASSES, coef=[arr(-meio), arr(meio)], intercepto=[-b0, b0],
               acuracia_oof=float((ph == yh).mean()), acuracia_balanceada=float(balanced_accuracy_score(yh, ph)),
               acerto_por_classe={k: float((ph[yh == k] == k).mean()) for k in c.CLASSES}, n_por_classe={k: int((yh == k).sum()) for k in c.CLASSES})
    print("histologia:", {k: round(v, 3) for k, v in SUB["acerto_por_classe"].items()}, "balanceada", round(SUB["acuracia_balanceada"], 3))

    # modo simples ------------------------------------------------------------------
    X = t[genes].values; varr = []
    for k in KS:
        cols = lista(X, t.tempo.values, t.evento.values, k)
        pa_, pf = simples_oof(t, X, y, n, k), simples_oof(t, X, y, n, k, cols)
        a1, a2 = c.auc_ic(y, pa_[:n]), c.auc_ic(y, pf[:n])
        varr.append(dict(k_por_lado=k, n_genes=2 * k, auc_aninhada=a1[0], ic_aninhada=a1[1:], auc_lista_fixa=a2[0], ic_lista_fixa=a2[1:]))
        print(f"simples K={k}: aninhada {a1[0]:.3f} [{a1[1]:.3f}-{a1[2]:.3f}] | lista fixa (otimista) {a2[0]:.3f}")
        if k == K_LADO:
            esc, p_an, sel = varr[-1], pa_, cols
    m = logistica(X[:n][:, sel], y); sc, lr = m.named_steps["sc"], m.named_steps["m"]
    pa, pb = M.platt(p_an[:n], y, w)          # calibrado com as predicoes aninhadas, nao com a lista fixa
    cal = M.sig(pa * M.logit(p_an) + pb)
    r_cox = pd.read_csv(f"{c.BRUTOS}/pipeline_R_tabelas/T12_cox_univariado_OS_todos_genes.csv").set_index("gene")
    assert set(r_cox.index) == set(genes)
    best = max(ALG.values(), key=lambda q: q["auc"]); bg = max((q for q in ALG.values() if q["conjunto"] == "genes"), key=lambda q: q["auc"])
    bc = max((q for q in ALG.values() if q["conjunto"] == "clinico"), key=lambda q: q["auc"])
    risco_km = 1 - c.km_em(t.tempo, t.evento, H)
    META = dict(coorte="TCGA-CESC", n_coorte=len(t), obitos=int(t.evento.sum()), n=n, eventos_3a=int(y.sum()), censuradas=len(cen), horizonte_meses=H,
                risco_km=risco_km, n_genes_painel=len(genes), n_genes_modelo=2 * K_LADO, semente=S, melhor=f"{best['conjunto']}|{best['algoritmo']}",
                aviso="Uso exclusivo em pesquisa e ensino. Nao e dispositivo medico.")
    SIM = dict(meta=META, genes=[dict(id=genes[j], media=float(mu), escala=float(es), coef=float(cf), lado="risco" if i < K_LADO else "protetor")
                                 for i, (j, mu, es, cf) in enumerate(zip(sel, sc.mean_, sc.scale_, lr.coef_[0]))],
               intercepto=float(lr.intercept_[0]), calibracao=dict(a=pa, b=pb), tercis=tercis(cal, t), calib_tab=calib_tab(cal, t),
               auc_aninhada=esc["auc_aninhada"], ic_aninhada=esc["ic_aninhada"], auc_lista_fixa=esc["auc_lista_fixa"],
               c_index=concordance_index(t.tempo, -p_an, t.evento), varredura_k=varr,
               comparacao=dict(genes=bg["auc"], clinico=bc["auc"]))
    print("genes do modo simples:", [(g["id"], round(g["coef"], 2)) for g in SIM["genes"]], "Platt", round(pa, 2), "tercis", SIM["tercis"])

    nomes = c.painel_genes().set_index("gene"); Q = np.quantile(d[genes].values, np.linspace(0, 1, 101), axis=0)
    REF = {}
    for j, g in enumerate(genes):
        r = r_cox.loc[g]
        REF[g] = dict(q=arr(Q[:, j], 3), nome=nomes.nome[g], hr=round(r.HR, 3), hr_lo=round(r.IC95_inf, 3), hr_hi=round(r.IC95_sup, 3),
                      p=float(f"{r.valor_p:.3g}"), fdr=float(f"{r.fdr:.3g}"), dir="risco" if r.HR > 1 else "protetor")

    # exemplos: primeira paciente que cumpre cada criterio, definido sem olhar as predicoes ------------
    E = lambda q: s[q].iloc[0]
    casos = [
        ("Escamoso, FIGO I, linfonodo negativo", "Doença localizada, sem óbito em 3 anos.",
         E((s.subtipo == "Escamoso") & (s.estagio_figo == 1) & (s.linfonodo_positivo == 0) & (s.linfonodo_nao_avaliado == 0) & (s.y == 0))),
        ("Escamoso, linfonodo positivo, óbito", "Comprometimento linfonodal com óbito em até 3 anos.",
         E((s.subtipo == "Escamoso") & (s.linfonodo_positivo == 1) & (s.y == 1))),
        ("Escamoso, FIGO III–IV, óbito", "Doença avançada com óbito em até 3 anos.", E((s.subtipo == "Escamoso") & (s.estagio_figo >= 3) & (s.y == 1))),
        ("Adenocarcinoma, FIGO I, sem óbito", "Histologia menos frequente na coorte, evolução favorável.",
         E((s.subtipo == "Adenocarcinoma") & (s.estagio_figo == 1) & (s.y == 0))),
        ("Adenocarcinoma, óbito", "Poucos casos assim na coorte: a confiabilidade nesse grupo não pôde ser medida.", E((s.subtipo == "Adenocarcinoma") & (s.y == 1))),
        ("Escamoso, FIGO I, óbito precoce", "O caso difícil: estágio inicial e desfecho ruim.",
         E((s.subtipo == "Escamoso") & (s.estagio_figo == 1) & (s.linfonodo_positivo == 0) & (s.y == 1)))]
    assert len({r.PATIENT_ID for *_, r in casos}) == len(casos)
    EX, CONF, lin = [], [], []
    for rot, desc, r in casos:
        ex = {g: round(float(r[g]), 6) for g in genes}
        cl = {k: float(r[k]) for k in c.CLIN_VARS}; cl["subtipo"] = r.subtipo; pos = int(r.name)
        EX.append(dict(rotulo=rot, descricao=desc, clinico=cl, expressao=ex,
                       desfecho=dict(obito_3a=int(r.y), tempo_meses=round(float(r.tempo), 1), vital="obito" if r.evento else "viva"),
                       fora_da_amostra={**{k: round(float(v[pos]), 4) for k, v in oof_cal.items()}, "simples": round(float(cal[pos]), 4)}))
        v = {**ex, **cl, **{"sub_" + k: float(k == r.subtipo) for k in c.CLASSES}}
        ref = {}
        for ch, q in ALG.items():
            b = prediz_js(q, [[v[k] for k in q["variaveis"]]])[0]; ref[ch] = float(M.sig(q["calibracao"]["a"] * M.logit(b) + q["calibracao"]["b"]))
        xs = pd.DataFrame([[ex[g] for g in genes]]).values
        CONF.append(dict(modelos=ref, histologia=pipe.predict_proba(xs)[0].tolist(),
                         simples=float(M.sig(pa * M.logit(m.predict_proba(xs[:, sel])[:, 1])[0] + pb))))
        lin.append(dict(rotulo=rot, **cl, obito_3a=int(r.y), seguimento_meses=round(float(r.tempo), 1), **ex))

    multi = dict(meta=META, subtipo=SUB, algoritmos=ALG); pl = c.pasta(c.PLATAFORMA)
    mini = lambda o: json.dumps(o, ensure_ascii=False, separators=(",", ":"), default=float, allow_nan=False)
    for arq, txt in {"modelos.json": mini(multi), "exemplos.json": mini(EX), "dados.js": f"window.MULTI={mini(multi)};\nwindow.EXEMPLOS={mini(EX)};\n",
                     "simples.js": f"window.SIMPLES={mini(SIM)};\nwindow.REFGENES={mini(REF)};\n"}.items():
        with open(f"{pl}/{arq}", "w", encoding="utf-8", newline="\n") as f:
            f.write(txt)
        print(f"{arq}: {len(txt) / 1024:.0f} KB")
    pd.DataFrame(lin).to_csv(f"{pl}/exemplos_entrada.csv", index=False, encoding="utf-8")
    c.grava_json(CONF, f"{c.BRUTOS}/conferencia_js.json")
    with open(f"{c.BRUTOS}/modelo_simples_metricas.json", "w", encoding="utf-8") as f:
        json.dump(SIM, f, ensure_ascii=False, indent=1, default=float)
    print("OK-EXPORT")


if __name__ == "__main__":
    main()
