#!/usr/bin/env python3
"""Etapa 1 — pipeline principal TCGA-CESC (porta para Python os modulos do metabric_pipeline.R).

 M2 QC | M3 clinica por histologia | M4 expressao diferencial (t moderado, como o limma)
 M5 Random Forest | M6 Cox univariado OS/DSS/PFS | M7 Kaplan-Meier | M8 LASSO-Cox repetido
 M9 mutacoes | M10 integracao
"""
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test, proportional_hazard_test
from lifelines.utils import concordance_index
from scipy import stats
from scipy.special import digamma, polygamma
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import StratifiedKFold, train_test_split
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c

warnings.filterwarnings("ignore")
TAB = c.pasta(c.BRUTOS, "pipeline_principal")
FIG = c.pasta(c.FIGURAS, "pipeline_principal")
AZUL, TEAL, AMBAR, VERM, CINZA = "#0284C7", "#0D9488", "#D97706", "#DC2626", "#64748B"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 150, "savefig.bbox": "tight"})
N_REP = 25


def tab(x, nome, index=False):
    pd.DataFrame(x).to_csv(os.path.join(TAB, nome + ".csv"), index=index)


def fig(f, nome):
    f.savefig(os.path.join(FIG, nome + ".png")); plt.close(f)


fdr = lambda p: multipletests(p, method="fdr_bh")[1]


# ------------------------------------------------------------------ modelos
def cox_uni(t, e, x):
    """Cox univariado; devolve HR, IC 95% e p (Wald)."""
    s = CoxPHFitter().fit(pd.DataFrame({"t": t, "e": e, "x": x}), "t", "e").summary.loc["x"]
    return dict(HR=np.exp(s["coef"]), IC95_inf=np.exp(s["coef lower 95%"]),
                IC95_sup=np.exp(s["coef upper 95%"]), p=s["p"])


def cox_todos(d, genes, tcol, ecol):
    s = d.dropna(subset=[tcol, ecol]); s = s[s[tcol] > 0]
    r = Parallel(n_jobs=c.N_PROC)(delayed(cox_uni)(s[tcol].values, s[ecol].values, s[g].values) for g in genes)
    r = pd.DataFrame(r); r.insert(0, "gene", genes)
    r["fdr"] = fdr(r.p); r["n"] = len(s); r["eventos"] = int(s[ecol].sum())
    return r.sort_values("p").reset_index(drop=True)


def t_moderado(X, g):
    """Contraste g=1 menos g=0 com variancia moderada por Bayes empirico (Smyth 2004)."""
    a, b = X[g == 1], X[g == 0]; gl = len(X) - 2
    s2 = (((a - a.mean(0)) ** 2).sum(0) + ((b - b.mean(0)) ** 2).sum(0)) / gl
    z = np.log(s2); e = z - digamma(gl / 2) + np.log(gl / 2)
    alvo = np.var(e, ddof=1) - polygamma(1, gl / 2)
    if alvo > 0:                                    # inverte a trigama por Newton
        y = 0.5 + 1 / alvo
        for _ in range(50):
            tri = polygamma(1, y); y += tri * (1 - tri / alvo) / polygamma(2, y)
        d0 = 2 * y; s02 = np.exp(e.mean() + digamma(d0 / 2) - np.log(d0 / 2))
        s2p = (d0 * s02 + gl * s2) / (d0 + gl)
    else:
        d0 = np.inf; s2p = np.full_like(s2, np.exp(e.mean()))
    dif = a.mean(0) - b.mean(0); t = dif / np.sqrt(s2p * (1 / len(a) + 1 / len(b)))
    return dif, t, 2 * stats.t.sf(np.abs(t), min(gl + d0, 1e6))


class CoxLasso:
    """Cox com penalidade L1 (verossimilhanca parcial de Breslow, gradiente proximal acelerado)."""

    def __init__(self, X, t, e):
        o = np.argsort(-t, kind="mergesort"); self.X, t, self.e = X[o], t[o], e[o].astype(float)
        self.n = len(t)
        self.ult = np.searchsorted(-t, -t, side="right") - 1    # ultimo indice do grupo empatado
        self.pri = np.searchsorted(-t, -t, side="left")

    def perda(self, b, grad=False):
        eta = np.clip(self.X @ b, -50, 50); w = np.exp(eta); r = np.cumsum(w)[self.ult]
        f = -(self.e * (eta - np.log(r))).sum() / self.n
        if not grad:
            return f
        cum = np.cumsum((self.e / r)[::-1])[::-1][self.pri]
        return f, -(self.X.T @ (self.e - w * cum)) / self.n

    def lambdas(self, k=30, razao=0.05):
        m = np.abs(self.perda(np.zeros(self.X.shape[1]), True)[1]).max()
        return m * np.logspace(0, np.log10(razao), k)

    def caminho(self, lams, it=400, tol=1e-7):
        b = np.zeros(self.X.shape[1]); L = 1.0; saida = []
        for lam in lams:
            v, q = b.copy(), 1.0
            for _ in range(it):
                f, g = self.perda(v, True)
                while True:
                    u = v - g / L; novo = np.sign(u) * np.maximum(np.abs(u) - lam / L, 0); dl = novo - v
                    if self.perda(novo) <= f + g @ dl + L / 2 * dl @ dl + 1e-12:
                        break
                    L *= 2
                q2 = (1 + np.sqrt(1 + 4 * q * q)) / 2
                v = novo + (q - 1) / q2 * (novo - b)
                fim = np.abs(novo - b).max() < tol
                b, q = novo, q2
                if fim:
                    break
            saida.append(b.copy())
        return np.array(saida)


def lasso_cv(X, t, e, semente):
    """Lambda por validacao cruzada (deviance parcial de Verweij-van Houwelingen), como o cv.glmnet."""
    m = CoxLasso(X, t, e); lams = m.lambdas(); dev = np.zeros(len(lams))
    for tr, _ in StratifiedKFold(5, shuffle=True, random_state=semente).split(X, e):
        p = CoxLasso(X[tr], t[tr], e[tr]); B = p.caminho(lams)
        dev += [2 * (m.perda(b) * m.n - p.perda(b) * p.n) for b in B]
    i = int(np.argmin(dev))
    return m.caminho(lams[:i + 1])[-1], float(lams[i])


CLIN = ["idade", "estagio_figo", "linfonodo_positivo", "linfonodo_nao_avaliado", "sub_Escamoso"]


def repeticao(d, genes, k):
    """Uma particao 70/30: assinatura, clinico e combinado avaliados no 30% nunca visto."""
    tr, va = train_test_split(np.arange(len(d)), test_size=0.3, random_state=c.SEMENTE + k,
                              stratify=d.evento.astype(str) + d.subtipo)
    X, t, e = d[genes].values, d.tempo.values, d.evento.values
    b, _ = lasso_cv(X[tr], t[tr], e[tr], c.SEMENTE + k)
    f = d[CLIN + ["tempo", "evento"]].copy(); f["escore"] = X @ b
    ci = lambda r: concordance_index(t[va], -np.asarray(r), e[va])
    cl = CoxPHFitter(penalizer=0.01).fit(f.iloc[tr].drop(columns="escore"), "tempo", "evento")
    out = dict(rep=k, n_genes=int((b != 0).sum()), clinico=ci(cl.predict_partial_hazard(f.iloc[va])))
    if (b != 0).any():
        co = CoxPHFitter(penalizer=0.01).fit(f.iloc[tr], "tempo", "evento")
        out.update(assinatura=ci(f.escore.values[va]), combinado=ci(co.predict_partial_hazard(f.iloc[va])))
    else:                                            # nenhum gene escolhido: assinatura = acaso
        out.update(assinatura=0.5, combinado=out["clinico"])
    return out, b != 0


def plot_km(ax, d, grupos, cores, titulo, p):
    for (rot, s), cor in zip(grupos, cores):
        ts, S = c.km(s.tempo, s.evento); fim = s.tempo.max()
        ax.step(np.r_[0, ts, fim], np.r_[1, S, S[-1] if len(S) else 1], where="post", color=cor, lw=1.7,
                label=f"{rot} (n={len(s)}, {int(s.evento.sum())} óbitos)")
    ax.set_xlim(0, 120); ax.set_ylim(0, 1.02); ax.set_xlabel("meses"); ax.set_ylabel("sobrevida global")
    ax.set_title(f"{titulo}\nlog-rank p = {p:.2g}", fontsize=9.5, fontweight="bold")
    ax.legend(fontsize=7, frameon=False, loc="lower left")


def main():
    d, genes = c.carrega()
    X = d[genes].values
    esc = (d.subtipo == "Escamoso").values
    tab([dict(etapa=a, n=b) for a, b in d.attrs["fluxo"]], "T03_fluxograma_exclusoes")
    tab(dict(gene=d.attrs["genes_excluidos"]), "T04_genes_nao_avaliaveis")
    print("coorte:", d.attrs["fluxo"], "| genes:", len(genes), "| obitos:", int(d.evento.sum()), flush=True)
    seg = c.km_mediana(d.tempo, 1 - d.evento)
    print(f"seguimento mediano (KM reverso): {seg:.1f} meses")

    # M3 ------------------------------------------------------------ clinica
    lin = []
    for h, s in list(d.groupby("subtipo")) + [("Total", d)]:
        lin.append(dict(histologia=h, n=len(s), obitos=int(s.evento.sum()), idade_mediana=s.idade.median(),
                        FIGO_I=(s.estagio_grp == "I").mean(), FIGO_II=(s.estagio_grp == "II").mean(),
                        FIGO_III_IV=(s.estagio_grp == "III-IV").mean(),
                        N1_entre_avaliadas=s[s.linfonodo_nao_avaliado == 0].linfonodo_positivo.mean(),
                        grau3_entre_avaliadas=(s[s.grau_nao_avaliado == 0].grau == 3).mean(),
                        radioterapia=s.radioterapia.mean(), quimioterapia=s.quimioterapia.mean(),
                        sobrevida_3a_KM=c.km_em(s.tempo, s.evento, 36), sobrevida_5a_KM=c.km_em(s.tempo, s.evento, 60)))
    tab(lin, "T05_caracteristicas_clinicas_por_histologia"); print(pd.DataFrame(lin).round(3).T.to_string())
    te = [dict(variavel="idade", teste="Mann-Whitney", p=stats.mannwhitneyu(d.idade[esc], d.idade[~esc]).pvalue)]
    for v, s in [("estagio_grp", d), ("grau", d[d.grau_nao_avaliado == 0]),
                 ("linfonodo_positivo", d[d.linfonodo_nao_avaliado == 0]), ("radioterapia", d), ("quimioterapia", d)]:
        te.append(dict(variavel=v, teste="qui-quadrado", p=stats.chi2_contingency(pd.crosstab(s[v], s.subtipo)).pvalue))
    te = pd.DataFrame(te); te["fdr"] = fdr(te.p); tab(te, "T06_testes_clinica_histologia")

    # M4 ------------------------------------------------------------ expressao diferencial
    dif, t, p = t_moderado(X, (~esc).astype(int))
    de = pd.DataFrame(dict(gene=genes, dif_dp=dif, log2FC=dif * np.array([d.attrs["dp_log2"][g] for g in genes]),
                           t=t, p=p, fdr=fdr(p)))
    de["maior_em"] = np.where(de.dif_dp > 0, "Adenocarcinoma", "Escamoso")
    de["significativo"] = (de.fdr < 0.05) & (de.dif_dp.abs() >= 0.5)
    de = de.sort_values("p"); tab(de, "T07_expressao_diferencial_adeno_vs_escamoso")
    f, ax = plt.subplots(figsize=(6.4, 5))
    ax.scatter(de.log2FC, -np.log10(de.fdr), s=12, lw=0,
               c=np.where(~de.significativo, "#CBD5E1", np.where(de.dif_dp > 0, VERM, AZUL)))
    for _, r in de.head(16).iterrows():
        ax.annotate(r.gene.upper(), (r.log2FC, -np.log10(r.fdr)), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("log2 FC (adenocarcinoma − escamoso)"); ax.set_ylabel("−log10 FDR")
    ax.set_title(f"Expressão diferencial por histologia — {int(de.significativo.sum())} de {len(genes)} genes",
                 fontsize=10, fontweight="bold")
    fig(f, "P02_volcano_histologia")

    # heatmap dos 40 mais discriminantes
    top = list(de.gene[:40]); o = np.lexsort((d[top[0]], esc))
    f, ax = plt.subplots(figsize=(9, 7))
    im = ax.imshow(np.clip(d[top].values[o].T, -2.5, 2.5), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
    ax.set_yticks(range(40)); ax.set_yticklabels([g.upper() for g in top], fontsize=6.5); ax.set_xticks([])
    ax.axvline((~esc).sum() - .5, color="k", lw=1.2)
    ax.set_xlabel(f"adenocarcinoma (n={(~esc).sum()})  |  escamoso (n={esc.sum()})")
    f.colorbar(im, ax=ax, shrink=.6, label="z-score"); fig(f, "P03_heatmap_histologia")

    # M5 ------------------------------------------------------------ random forest
    rf = RandomForestClassifier(1000, oob_score=True, class_weight="balanced", random_state=c.SEMENTE,
                                n_jobs=c.N_PROC).fit(X, d.subtipo)
    pr = rf.classes_[rf.oob_decision_function_.argmax(1)]
    tab(pd.DataFrame(confusion_matrix(d.subtipo, pr, labels=c.CLASSES), index=c.CLASSES, columns=c.CLASSES),
        "T10_randomforest_matriz_confusao", True)
    imp = pd.DataFrame(dict(gene=genes, importancia_gini=rf.feature_importances_)).sort_values(
        "importancia_gini", ascending=False); tab(imp, "T11_randomforest_importancia_histologia")
    print(f"RF histologia: acuracia OOB {rf.oob_score_:.3f}, balanceada {balanced_accuracy_score(d.subtipo, pr):.3f}")

    # M6 ------------------------------------------------------------ Cox univariado
    cox = {k: cox_todos(d, genes, *cs) for k, cs in
           {"OS": ("tempo", "evento"), "DSS": ("tempo", "evento_dss"), "PFS": ("tempo_pfs", "evento_pfs")}.items()}
    for (k, r), n in zip(cox.items(), ["T12", "T13", "T13b"]):
        tab(r, f"{n}_cox_univariado_{k}_todos_genes")
        print(f"Cox {k}: n={r.n[0]} eventos={r.eventos[0]} | p<0,05: {(r.p < .05).sum()} | FDR<0,05: "
              f"{(r.fdr < .05).sum()} | FDR<0,10: {(r.fdr < .10).sum()} | menor FDR {r.fdr.min():.3g}")
    os_ = cox["OS"]; t20 = list(os_.gene[:20]); ph, aj = [], []
    for g in t20:
        s = d[["tempo", "evento", g]]
        ph.append(dict(gene=g, p_schoenfeld=float(np.ravel(proportional_hazard_test(
            CoxPHFitter().fit(s, "tempo", "evento"), s, time_transform="rank").p_value)[0])))
        r = CoxPHFitter().fit(d[["tempo", "evento", g] + CLIN], "tempo", "evento").summary.loc[g]
        aj.append(dict(gene=g, HR_ajustado=np.exp(r["coef"]), IC95_inf=np.exp(r["coef lower 95%"]),
                       IC95_sup=np.exp(r["coef upper 95%"]), p=r["p"]))
    tab(ph, "T14_teste_riscos_proporcionais_top20")
    aj = pd.DataFrame(aj); aj["fdr_entre_20"] = fdr(aj.p); tab(aj, "T15_cox_multivariado_ajustado_top20")
    cl = CoxPHFitter().fit(d[["tempo", "evento"] + CLIN], "tempo", "evento").summary
    tab(cl[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]], "T15b_cox_clinico_multivariado", True)
    print(cl[["exp(coef)", "p"]].round(4).to_string())

    # M7 ------------------------------------------------------------ Kaplan-Meier
    f, axes = plt.subplots(1, 2, figsize=(10.5, 4))
    lr = {}
    for ax, col, gs, cores, tit in [(axes[0], "subtipo", c.CLASSES, [AMBAR, AZUL], "Por histologia"),
                                    (axes[1], "estagio_grp", ["I", "II", "III-IV"], [TEAL, AMBAR, VERM], "Por estágio FIGO")]:
        lr[col] = multivariate_logrank_test(d.tempo, d[col], d.evento).p_value
        plot_km(ax, d, [(g, d[d[col] == g]) for g in gs], cores, tit, lr[col])
    fig(f, "P06_km_histologia_estagio"); print("log-rank:", lr)
    f, axes = plt.subplots(2, 2, figsize=(9.5, 7.6)); km4 = []
    for ax, g in zip(axes.flat, t20[:4]):
        a = d[g] > d[g].median(); q = logrank_test(d.tempo[a], d.tempo[~a], d.evento[a], d.evento[~a]).p_value
        km4.append(dict(gene=g, p_logrank=q))
        plot_km(ax, d, [("expressão alta", d[a]), ("expressão baixa", d[~a])], [VERM, TEAL], g.upper(), q)
    f.tight_layout(); fig(f, "P07_km_top4_genes"); tab(km4, "T17_logrank_top4_genes")

    # M8 ------------------------------------------------------------ LASSO-Cox, 25 particoes 70/30
    r = Parallel(n_jobs=c.N_PROC)(delayed(repeticao)(d, genes, k) for k in range(N_REP))
    rep = pd.DataFrame([a for a, _ in r]); tab(rep, "T29_validacao_repetida_25_particoes")
    cols = ["assinatura", "clinico", "combinado"]
    resumo = rep[cols].agg(["mean", "std", "min", "max"]).T; tab(resumo, "T30_resumo_validacao_repetida", True)
    pares = []
    for a, b in [("assinatura", "clinico"), ("combinado", "clinico")]:
        x = rep[a] - rep[b]                          # t corrigido de Nadeau-Bengio (particoes se sobrepoem)
        tt = x.mean() / np.sqrt(x.var(ddof=1) * (1 / N_REP + .3 / .7))
        pares.append(dict(comparacao=f"{a} - {b}", dif_media=x.mean(), t=tt, p=2 * stats.t.sf(abs(tt), N_REP - 1)))
    tab(pares, "T31_comparacao_pareada_modelos")
    est = pd.DataFrame(dict(gene=genes, frequencia=np.mean([b for _, b in r], axis=0))).sort_values(
        "frequencia", ascending=False); tab(est, "T32_estabilidade_selecao_lasso")
    b, lam = lasso_cv(X, d.tempo.values, d.evento.values, c.SEMENTE)
    tab(pd.DataFrame(dict(gene=genes, coef=b)).query("coef != 0").sort_values("coef"), "T19_assinatura_lasso_cox")
    print(resumo.round(3).to_string()); print(pd.DataFrame(pares).round(4).to_string(index=False))
    print("LASSO coorte inteira:", int((b != 0).sum()), "genes | mais estaveis:",
          est.head(8).set_index("gene").frequencia.to_dict())
    f, axes = plt.subplots(1, 2, figsize=(10.5, 4.6))
    axes[0].boxplot([rep[k] for k in cols], widths=.5)
    axes[0].set_xticks([1, 2, 3], ["Assinatura", "Clínico", "Combinado"])
    axes[0].axhline(.5, ls="--", color=CINZA, lw=1); axes[0].set_ylabel("C-index no 30% de validação")
    axes[0].set_title("25 partições aleatórias 70/30", fontsize=9.5, fontweight="bold")
    q = est.head(15)[::-1]; axes[1].barh(q.gene.str.upper(), q.frequencia * 100, color=AZUL)
    axes[1].set_xlabel("% das partições em que o LASSO escolheu o gene")
    axes[1].set_title("Estabilidade da seleção", fontsize=9.5, fontweight="bold"); f.tight_layout()
    fig(f, "P13_estabilidade_validacao_repetida")

    # M9 ------------------------------------------------------------ mutacoes
    m = pd.read_csv(os.path.join(c.DADOS, "mutacoes_gdc_TCGA-CESC.csv"))
    mg = [g for g in m.columns if g != "PATIENT_ID"]; q = d.merge(m, on="PATIENT_ID"); lin = []
    for g in mg:
        if q[g].mean() < 0.03:
            continue
        ct = pd.crosstab(q.subtipo, q[g]).reindex(index=c.CLASSES, columns=[0, 1], fill_value=0)
        r1 = dict(gene=g, n=len(q), freq=q[g].mean(), freq_adeno=q[q.subtipo == "Adenocarcinoma"][g].mean(),
                  freq_escamoso=q[q.subtipo == "Escamoso"][g].mean(), p_fisher=stats.fisher_exact(ct)[1])
        r1.update({k + "_OS": v for k, v in cox_uni(q.tempo, q.evento, q[g]).items()}); lin.append(r1)
    mu = pd.DataFrame(lin).sort_values("freq", ascending=False)
    mu["fdr_histologia"] = fdr(mu.p_fisher); mu["fdr_OS"] = fdr(mu.p_OS); tab(mu, "T23_mutacoes_histologia_e_sobrevida")
    print(mu[["gene", "freq", "freq_adeno", "freq_escamoso", "fdr_histologia", "HR_OS", "fdr_OS"]].head(10).round(3).to_string(index=False))
    f, ax = plt.subplots(figsize=(7, 5.4)); u = mu.head(16)[::-1]; y = np.arange(len(u))
    ax.barh(y + .2, u.freq_adeno * 100, .38, color=AMBAR, label="Adenocarcinoma")
    ax.barh(y - .2, u.freq_escamoso * 100, .38, color=AZUL, label="Escamoso")
    ax.set_yticks(y, u.gene); ax.set_xlabel("% de tumores com mutação não sinônima"); ax.legend(frameon=False)
    fig(f, "P11_mutacoes_por_histologia")

    # M10 ----------------------------------------------------------- integracao
    it = de[["gene", "dif_dp", "fdr", "maior_em"]].rename(columns={"fdr": "fdr_histologia"}).merge(
        os_[["gene", "HR", "IC95_inf", "IC95_sup", "p", "fdr"]].rename(columns={"p": "p_OS", "fdr": "fdr_OS"}), on="gene").merge(
        est.rename(columns={"frequencia": "estabilidade_lasso"}), on="gene").merge(imp, on="gene")
    tab(it.sort_values("p_OS"), "T25_integracao_histologia_prognostico")
    c.grava_json(dict(n=len(d), obitos=int(d.evento.sum()), genes=len(genes), seguimento_mediano=seg,
                      logrank={k: float(v) for k, v in lr.items()}, rf_oob=float(rf.oob_score_)),
                 os.path.join(TAB, "T27_resumo_execucao.json"), indent=1)
    print("OK-PRINCIPAL")


if __name__ == "__main__":
    main()
