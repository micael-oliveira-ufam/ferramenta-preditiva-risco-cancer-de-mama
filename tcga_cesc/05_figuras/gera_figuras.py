#!/usr/bin/env python3
"""Etapa 5 - figuras F01 a F08 e tabelas G01 a G04, a partir dos resultados ja gravados."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c

NOME = dict(logistica="Regressão logística", random_forest="Random Forest", extra_trees="Extra Trees",
            gradient_boosting="Gradient Boosting", xgboost="XGBoost", mlp="Rede neural")
COR = dict(logistica="#64748B", random_forest="#0D9488", extra_trees="#0284C7", gradient_boosting="#D97706", xgboost="#DC2626", mlp="#7C3AED")
CONJ = dict(clinico="Clínico", genes="Expressão gênica", combinado="Combinado")
VERM, TEAL, AMBAR = "#DC2626", "#0D9488", "#D97706"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight"})


def salva(f, nome):
    f.tight_layout(); f.savefig(f"{c.FIGURAS}/{nome}.png"); plt.close(f)


def main():
    M = json.load(open(f"{c.PLATAFORMA}/modelos.json", encoding="utf-8")); A = M["algoritmos"]; ME = M["meta"]; best = A[ME["melhor"]]
    tab = c.pasta(c.TABELAS); rot = lambda m: f"{NOME[m['algoritmo']]} · {CONJ[m['conjunto']].lower()}"

    # tabelas -------------------------------------------------------------------------
    r = pd.read_csv(f"{c.BRUTOS}/pipeline_R_tabelas/T12_cox_univariado_OS_todos_genes.csv").set_index("gene")
    s = pd.read_csv(f"{c.BRUTOS}/pipeline_R_tabelas/T13_cox_univariado_DSS_todos_genes.csv").set_index("gene")
    g = pd.DataFrame(dict(HR_os=r.HR, ic_inf=r.IC95_inf, ic_sup=r.IC95_sup, p_os=r.valor_p, fdr_os=r.fdr, HR_dss=s.HR, fdr_dss=s.fdr)).sort_values("p_os")
    g["direcao"] = np.where(g.HR_os > 1, "menor sobrevida (risco)", "maior sobrevida (protetor)")
    g["significativo_fdr5"] = g.fdr_os < 0.05; g["forca"] = np.log(g.HR_os).abs(); g.index.name = "gene"
    g[g.fdr_os < 0.10].to_csv(f"{tab}/G01_genes_sobrevida_fdr10.csv")
    g[g.HR_os < 1].head(20).to_csv(f"{tab}/G02_genes_maior_sobrevida_top20.csv"); g[g.HR_os > 1].head(20).to_csv(f"{tab}/G03_genes_menor_sobrevida_top20.csv")
    pd.DataFrame([dict(conjunto=m["conjunto"], algoritmo=m["algoritmo"], n_variaveis=len(m["variaveis"]), AUC=m["auc"], IC95_inf=m["ic_inf"], IC95_sup=m["ic_sup"],
                       AUC_media_5rep=m["auc_media"], AUC_min=m["auc_min"], AUC_max=m["auc_max"], C_index=m["c_index"], Brier_IPCW=m["brier"],
                       Brier_calibrado=m["brier_calibrado"], Brier_risco_constante=m["brier_constante"], erro_reimplementacao_js=m["erro_verificacao"],
                       hiperparametros=json.dumps(m["hiper"])) for m in A.values()]).sort_values("AUC", ascending=False).to_csv(f"{tab}/G04_metricas_16_modelos.csv", index=False)

    # F01 ROC ---------------------------------------------------------------------------
    f, ax = plt.subplots(1, 3, figsize=(12, 4.2), sharey=True)
    for x, k in zip(ax, CONJ):
        for m in sorted((m for m in A.values() if m["conjunto"] == k), key=lambda m: -m["auc"]):
            x.plot(m["roc"]["fpr"], m["roc"]["tpr"], color=COR[m["algoritmo"]], lw=1.5, label=f"{NOME[m['algoritmo']]} {m['auc']:.3f}")
        x.plot([0, 1], [0, 1], "--", color="#94A3B8", lw=1); x.set(title=CONJ[k], xlabel="1 − especificidade"); x.legend(fontsize=7, loc="lower right", frameon=False)
    ax[0].set_ylabel("Sensibilidade"); f.suptitle(f"Óbito em 3 anos, validação cruzada aninhada (n = {ME['n']}, {ME['eventos_3a']} óbitos)"); salva(f, "F01_curvas_roc")

    # F02 AUC ---------------------------------------------------------------------------
    o = sorted(A.values(), key=lambda m: m["auc"]); f, x = plt.subplots(figsize=(8, 5.4)); cc = dict(clinico=AMBAR, genes="#0284C7", combinado=TEAL)
    for i, m in enumerate(o):
        x.plot([m["ic_inf"], m["ic_sup"]], [i, i], color=cc[m["conjunto"]], lw=2.2, alpha=.45); x.plot(m["auc"], i, "o", color=cc[m["conjunto"]], ms=6)
        x.plot([m["auc_min"], m["auc_max"]], [i - .28] * 2, color="#334155", lw=1)
    x.axvline(.5, ls="--", color="#94A3B8"); x.set_yticks(range(len(o)), [rot(m) for m in o]); x.set_xlabel("AUC")
    x.set_title("AUC e IC 95% (linha fina: variação em 5 sorteios das dobras)", fontsize=10); salva(f, "F02_auc_ic95")

    # F03 calibracao --------------------------------------------------------------------
    f, x = plt.subplots(figsize=(4.8, 4.5)); q = best["calib_tab"]; mx = max(max(v["previsto"], v["observado"]) for v in q) * 1.2
    x.plot([0, mx], [0, mx], "--", color="#94A3B8"); x.plot([v["previsto"] for v in q], [v["observado"] for v in q], "o-", color=TEAL)
    x.set(xlabel="Risco previsto (3 anos)", ylabel="Óbito observado (Kaplan-Meier)", xlim=(0, mx), ylim=(0, mx)); x.set_title(f"Calibração por quintos\n{rot(best)}", fontsize=10); salva(f, "F03_calibracao")

    # F04 estratos ----------------------------------------------------------------------
    e = [(k, v) for k, v in best["conf_subtipo"].items()] + [("FIGO " + k, v) for k, v in best["conf_estagio"].items()]
    f, x = plt.subplots(figsize=(6.8, 3)); x.axvline(.5, ls="--", color="#94A3B8")
    for i, (k, v) in enumerate(e[::-1]):
        if v.get("insuficiente"):
            x.text(.52, i, "eventos insuficientes", va="center", color="#64748B", fontsize=8)
        else:
            cor = TEAL if v["confiavel"] else VERM; x.plot([v["ic_inf"], v["ic_sup"]], [i, i], color=cor, lw=3, alpha=.4); x.plot(v["auc"], i, "o", color=cor)
    x.set_yticks(range(len(e)), [f"{k} ({v['eventos']}/{v['n']})" for k, v in e[::-1]]); x.set(xlim=(.2, 1), xlabel="AUC (IC 95% por bootstrap)")
    x.set_title(f"Discriminação por grupo (óbitos/n) — {rot(best)}", fontsize=10); salva(f, "F04_confiabilidade_estratos")

    # F05 tercis ------------------------------------------------------------------------
    f, x = plt.subplots(figsize=(5.4, 3.8)); t = best["tercis"]
    for i, (k, cor) in enumerate([("baixo", TEAL), ("medio", AMBAR), ("alto", VERM)]):
        v = t["grupos"][k]["obito_3a"] * 100; x.bar(i, v, color=cor, width=.6); x.text(i, v + .8, f"{v:.0f}%", ha="center")
    x.set_xticks(range(3), [f"{a}\n(n = {t['grupos'][k]['n']})" for a, k in [("Baixo", "baixo"), ("Médio", "medio"), ("Alto", "alto")]])
    x.set(ylabel="Óbito em 3 anos, KM (%)"); x.set_title(f"Tercis de risco, fora da amostra\n{rot(best)}, log-rank p = {t['logrank_p']:.3f}", fontsize=10); salva(f, "F05_tercis_risco")

    # F06 genes -------------------------------------------------------------------------
    q = g.head(20)[::-1]; f, x = plt.subplots(figsize=(6.4, 5.4)); x.axvline(1, ls="--", color="#94A3B8")
    for i, (k, v) in enumerate(q.iterrows()):
        cor = VERM if v.HR_os > 1 else TEAL; x.plot([v.ic_inf, v.ic_sup], [i, i], color=cor, lw=2, alpha=.5)
        x.plot(v.HR_os, i, "o", color=cor, mfc=cor if v.fdr_os < .05 else "white")
    x.set_xscale("log"); x.set_xticks([.5, .7, 1, 1.5, 2], ["0,5", "0,7", "1", "1,5", "2"]); x.minorticks_off(); x.set_yticks(range(len(q)), [k.upper() for k in q.index], fontsize=8)
    x.set_xlabel("HR por +1 desvio-padrão"); x.set_title("20 genes de menor p na sobrevida global (cheio: FDR < 0,05)", fontsize=10); salva(f, "F06_genes_forest")

    # F08 histologia --------------------------------------------------------------------
    q = pd.read_csv(f"{c.BRUTOS}/benchmark/M02_resumo_modelos_histologia.csv")[::-1]; f, x = plt.subplots(figsize=(6.8, 3.6))
    x.barh(q.modelo, q.acuracia_balanceada, xerr=q.dp, color="#0284C7", alpha=.8); x.axvline(.5, ls="--", color="#94A3B8"); x.set(xlim=(.4, 1), xlabel="Acurácia balanceada (5 dobras × 3)")
    x.set_title("Histologia pela expressão: adenocarcinoma × escamoso", fontsize=10); salva(f, "F08_benchmark_histologia")
    print("OK-FIGURAS")


if __name__ == "__main__":
    main()
