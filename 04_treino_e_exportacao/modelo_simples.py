#!/usr/bin/env python3
"""Modelo reduzido (poucos genes) para o 'Modo simples' do painel.

Uso: python3 modelo_simples.py <raiz_do_repositorio>

O que faz (semente 42 em todas as etapas aleatorias):
 1. Reconstroi a coorte de 10 anos do treina_exporta.py (n = 1560, 702 obitos).
 2. Compara, para K genes de risco + K genes protetores, duas estimativas de AUC:
    - ANINHADA (honesta): dentro de cada dobra externa, os genes sao escolhidos so com os
      dados de treino (estatistica t de Welch obito x sobrevivente) e o C da regressao
      logistica e escolhido por validacao interna;
    - LISTA FIXA: os K primeiros genes das tabelas G02 (protetores) e G03 (risco) do estudo,
      ranqueados na coorte inteira. E otimista (a escolha dos genes viu os dados de teste),
      mas e a lista que o painel oferece, por isso e reportada ao lado.
 3. Escolhe o menor K cuja AUC aninhada fica a ate TOLERANCIA_AUC da melhor.
 4. Ajusta o modelo final (lista fixa), calibra por regressao logistica (Platt, 2 parametros,
    curva suave, adequada a controles deslizantes) sobre as predicoes fora da amostra e calcula
    cortes de tercis e grupos de risco.
 5. Confere a reimplementacao que roda no navegador (padronizar -> soma ponderada -> logistica
    -> calibracao de Platt) contra o scikit-learn.
 6. Exporta 07_plataforma/simples.js (window.SIMPLES, window.REFGENES) e
    08_resultados_brutos/modelo_simples_metricas.json.
"""
import sys, json, warnings
import numpy as np, pandas as pd
from scipy import stats
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GridSearchCV
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import roc_auc_score, brier_score_loss

assert len(sys.argv) == 2, "uso: modelo_simples.py <raiz_do_repositorio>"
RAIZ = sys.argv[1].rstrip("/")

# ---- parametros explicitos (nenhum padrao escondido) ----
SEMENTE = 42
KS = [3, 4, 5, 6, 8, 10]          # genes por lado (risco / protetor) avaliados
TOLERANCIA_AUC = 0.005            # escolha minha: menor K ate 0,005 da melhor AUC aninhada
GRADE_C = [0.01, 0.05, 0.1, 0.5, 1.0]   # mesma grade do treina_exporta.py
N_DOBRAS_EXT, N_DOBRAS_INT = 5, 3
HORIZONTE_MESES = 120
N_QUANTIS = 101                   # percentis 0..100 por gene, para o controle deslizante
ESPERADO_N, ESPERADO_EVENTOS = 1560, 702

# ---------------------------------------------------------------- dados
d = pd.read_csv(f"{RAIZ}/00_dados_entrada/METABRIC_RNA_Mutation.csv", low_memory=False)
d = d.rename(columns={"pam50_+_claudin-low_subtype": "subtipo"})
d = d[(d["cancer_type"] != "Breast Sarcoma") & (d["subtipo"] != "NC") &
      (d["overall_survival_months"] > 0)].reset_index(drop=True)
clin_end = list(d.columns).index("death_from_cancer")
expr = [c for c in d.columns[clin_end + 1:] if not c.endswith("_mut")]
assert len(expr) == 489, len(expr)
d["evento"] = 1 - d["overall_survival"]
d["tempo"] = d["overall_survival_months"]
clin_vars = ["age_at_diagnosis", "neoplasm_histologic_grade", "tumor_size",
             "lymph_nodes_examined_positive", "nottingham_prognostic_index"]
d10 = d[(d["tempo"] >= HORIZONTE_MESES) | (d["evento"] == 1)].dropna(subset=clin_vars).reset_index(drop=True)
d10["obito10"] = ((d10["evento"] == 1) & (d10["tempo"] < HORIZONTE_MESES)).astype(int)
y = d10["obito10"].values
assert len(d10) == ESPERADO_N and int(y.sum()) == ESPERADO_EVENTOS, (len(d10), int(y.sum()))
X_all = d10[expr].values.astype(float)
assert np.isfinite(X_all).all(), "expressao com valores ausentes"
idx = {g: i for i, g in enumerate(expr)}
print(f"coorte: n={len(d10)}, obitos em 10 anos={int(y.sum())}, genes={len(expr)}")

g02 = pd.read_csv(f"{RAIZ}/06_tabelas/G02_genes_maior_sobrevida.csv")  # protetores, por forca
g03 = pd.read_csv(f"{RAIZ}/06_tabelas/G03_genes_menor_sobrevida.csv")  # risco, por forca
g01 = pd.read_csv(f"{RAIZ}/06_tabelas/G01_genes_sobrevida_significativos.csv")
nomes = pd.read_csv(f"{RAIZ}/06_tabelas/G05_nomes_genes_mygene.csv").fillna("")
for g in list(g02.gene) + list(g03.gene):
    assert g in idx, g

# ---------------------------------------------------------------- utilitarios
def delong(yv, p):
    pos = p[yv == 1]; neg = p[yv == 0]; m, n = len(pos), len(neg)
    def midrank(x):
        s = np.argsort(x); xs = x[s]; N = len(x); T = np.zeros(N); i = 0
        while i < N:
            j = i
            while j < N - 1 and xs[j + 1] == xs[i]: j += 1
            T[i:j + 1] = 0.5 * (i + j) + 1; i = j + 1
        o = np.empty(N); o[s] = T; return o
    tx, ty, tz = midrank(pos), midrank(neg), midrank(np.r_[pos, neg])
    auc = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
    v01 = (tz[:m] - tx) / n; v10 = 1 - (tz[m:] - ty) / m
    return float(auc), float(np.var(v01, ddof=1) / m + np.var(v10, ddof=1) / n)

def auc_ic(yv, p):
    a, v = delong(yv, p); s = np.sqrt(v)
    return a, a - 1.96 * s, a + 1.96 * s

def novo_modelo(semente_cv):
    pipe = Pipeline([("sc", StandardScaler()),
                     ("m", LogisticRegression(max_iter=4000, random_state=SEMENTE))])
    return GridSearchCV(pipe, {"m__C": GRADE_C}, scoring="roc_auc", refit=True,
                        cv=StratifiedKFold(N_DOBRAS_INT, shuffle=True, random_state=semente_cv),
                        n_jobs=1)

def escolhe_genes_treino(Xtr, ytr, k):
    """k genes de risco e k protetores, so com dados de treino (t de Welch obito x sobrevivente)."""
    t, _ = stats.ttest_ind(Xtr[ytr == 1], Xtr[ytr == 0], axis=0, equal_var=False)
    assert np.isfinite(t).all()
    ordem = np.argsort(t)
    return list(ordem[-k:]) + list(ordem[:k])  # k mais positivos (risco) + k mais negativos (protetores)

cv_ext = StratifiedKFold(N_DOBRAS_EXT, shuffle=True, random_state=SEMENTE)

def oof(selecao):
    """Predicoes fora da amostra. selecao(Xtr, ytr, k) -> indices de colunas."""
    p = np.full(len(y), np.nan)
    for tr, te in cv_ext.split(X_all, y):
        cols = selecao(X_all[tr], y[tr])
        gs = novo_modelo(SEMENTE + 1).fit(X_all[tr][:, cols], y[tr])
        p[te] = gs.predict_proba(X_all[te][:, cols])[:, 1]
    assert np.isfinite(p).all()
    return p

# ---------------------------------------------------------------- comparar K
resultados = []
for k in KS:
    p_aninhada = oof(lambda Xtr, ytr, k=k: escolhe_genes_treino(Xtr, ytr, k))
    lista = [idx[g] for g in list(g03.gene[:k]) + list(g02.gene[:k])]
    p_fixa = oof(lambda Xtr, ytr, lista=lista: lista)
    a1 = auc_ic(y, p_aninhada); a2 = auc_ic(y, p_fixa)
    resultados.append({"k_por_lado": k, "n_genes": 2 * k,
                       "auc_aninhada": a1[0], "ic_aninhada": [a1[1], a1[2]],
                       "auc_lista_fixa": a2[0], "ic_lista_fixa": [a2[1], a2[2]]})
    print(f"K={k:2d} ({2*k:2d} genes)  AUC aninhada {a1[0]:.4f} [{a1[1]:.4f}-{a1[2]:.4f}]   "
          f"AUC lista fixa {a2[0]:.4f} [{a2[1]:.4f}-{a2[2]:.4f}]", flush=True)

melhor = max(r["auc_aninhada"] for r in resultados)
K = min(r["k_por_lado"] for r in resultados if r["auc_aninhada"] >= melhor - TOLERANCIA_AUC)
esc = next(r for r in resultados if r["k_por_lado"] == K)
print(f"K escolhido = {K} por lado (melhor AUC aninhada {melhor:.4f}, tolerancia {TOLERANCIA_AUC})")

# ---------------------------------------------------------------- modelo final
genes_risco = list(g03.gene[:K]); genes_prot = list(g02.gene[:K])
genes = genes_risco + genes_prot
cols = [idx[g] for g in genes]
Xs = X_all[:, cols]
gs = novo_modelo(SEMENTE + 1).fit(Xs, y)
sc = gs.best_estimator_.named_steps["sc"]; lr = gs.best_estimator_.named_steps["m"]
media = sc.mean_; escala = sc.scale_; coef = lr.coef_[0]; interc = float(lr.intercept_[0])
print("C escolhido:", gs.best_params_, "| coeficientes (padronizados):",
      {g: round(float(c), 3) for g, c in zip(genes, coef)})

p_oof = oof(lambda Xtr, ytr: cols)               # fora da amostra, lista fixa, C escolhido por dobra
logit = lambda p: np.log(p / (1 - p))
platt = LogisticRegression(C=1e6, max_iter=4000).fit(logit(p_oof).reshape(-1, 1), y)
platt_a = float(platt.coef_[0][0]); platt_b = float(platt.intercept_[0])
cal = platt.predict_proba(logit(p_oof).reshape(-1, 1))[:, 1]
auc_f, lo_f, hi_f = auc_ic(y, p_oof)
q = pd.qcut(pd.Series(cal).rank(method="first"), 10)
tt = pd.DataFrame({"p": cal, "y": y}).groupby(q, observed=True).agg(
    n=("y", "size"), obs=("y", "sum"), esp=("p", "sum"))
hl = float((((tt.obs - tt.esp) ** 2) / (tt.esp * (1 - tt.esp / tt.n))).sum())
hl_p = float(stats.chi2.sf(hl, len(tt) - 2))
brier_bruto = float(brier_score_loss(y, p_oof)); brier_cal = float(brier_score_loss(y, cal))
print(f"modelo final: AUC lista fixa {auc_f:.4f}; Brier {brier_bruto:.4f} -> {brier_cal:.4f}; H-L p={hl_p:.3f}; Platt a={platt_a:.3f} b={platt_b:.3f}")
calib = {"tipo": "platt", "a": round(platt_a, 6), "b": round(platt_b, 6)}
calib_decis = [{"n": int(r.n), "previsto": float(r.esp / r.n), "observado": float(r.obs / r.n)} for r in tt.itertuples()]

# tercis de risco e sobrevida mediana (Kaplan-Meier, sem dependencias extras)
def km_mediana(tempo, evento):
    o = np.argsort(tempo); t = tempo[o]; e = evento[o]
    s = 1.0; n = len(t)
    for u in np.unique(t[e == 1]):
        em_risco = (t >= u).sum(); mortes = ((t == u) & (e == 1)).sum()
        s *= 1 - mortes / em_risco
        if s <= 0.5: return float(u)
    return None

c_baixo, c_alto = [float(v) for v in np.quantile(cal, [1 / 3, 2 / 3])]
grupo = np.where(cal < c_baixo, "baixo", np.where(cal < c_alto, "medio", "alto"))
tercis = {"corte_baixo": c_baixo, "corte_alto": c_alto, "grupos": {}}
for gname in ["baixo", "medio", "alto"]:
    m = grupo == gname
    tercis["grupos"][gname] = {
        "n": int(m.sum()), "obito10_obs": float(y[m].mean()),
        "mediana_os": km_mediana(d10["tempo"].values[m], d10["evento"].values[m].astype(int))}
print("tercis:", json.dumps(tercis))

# ---------------------------------------------------------------- conferencia da reimplementacao (JS)
media_r = [round(float(v), 6) for v in media]; escala_r = [round(float(v), 6) for v in escala]
coef_r = [round(float(v), 6) for v in coef]; interc_r = round(interc, 6)
def logit_js(x):
    return interc_r + sum(((x[j] - media_r[j]) / escala_r[j]) * coef_r[j] for j in range(len(genes)))
sig = lambda z: 1 / (1 + np.exp(-z))
z_js = np.array([logit_js(x) for x in Xs])
cal_js = sig(calib["a"] * z_js + calib["b"])
cal_sk = platt.predict_proba(logit(gs.best_estimator_.predict_proba(Xs)[:, 1]).reshape(-1, 1))[:, 1]
erro = float(np.max(np.abs(cal_js - cal_sk)))
print(f"erro maximo reimplementacao (probabilidade calibrada): {erro:.2e}")
assert erro < 1e-5, erro

# ---------------------------------------------------------------- referencia de todos os genes
quantis = np.quantile(X_all, np.linspace(0, 1, N_QUANTIS), axis=0)   # (101, 489)
assert quantis.shape == (N_QUANTIS, 489)
sg = g01.set_index("gene")
nm = nomes.set_index("gene_metabric")
ref = {}
for g in expr:
    e = {"q": [round(float(v), 2) for v in quantis[:, idx[g]]]}
    if nm.loc[g, "nome"]: e["nome"] = nm.loc[g, "nome"]
    if g in sg.index:
        r = sg.loc[g]
        e["hr"] = round(float(r["HR_os"]), 3); e["hr_lo"] = round(float(r["ic_inf"]), 3)
        e["hr_hi"] = round(float(r["ic_sup"]), 3); e["fdr"] = float(f"{float(r['fdr_os']):.3g}")
        e["dir"] = "risco" if float(r["HR_os"]) > 1 else "protetor"
    ref[g] = e

simples_genes = []
for g, mu, es, cf in zip(genes, media_r, escala_r, coef_r):
    simples_genes.append({"id": g, "media": mu, "escala": es, "coef": cf,
                          "lado": "risco" if g in genes_risco else "protetor"})

# comparacao com o modelo de 489 genes (tabela G04 ja existente no repositorio)
g04 = pd.read_csv(f"{RAIZ}/06_tabelas/G04_metricas_16_modelos.csv")
ref489 = g04[(g04.conjunto == "genes")].sort_values("AUC", ascending=False)
comparacao = {"melhor_489_genes": {"algoritmo": ref489.iloc[0]["algoritmo"], "auc": float(ref489.iloc[0]["AUC"]),
                                   "ic": [float(ref489.iloc[0]["IC95_inf"]), float(ref489.iloc[0]["IC95_sup"])]},
              "clinico_melhor_auc": float(g04[g04.conjunto == "clinico"].AUC.max())}

saida = {
    "meta": {"coorte": "METABRIC", "n": int(len(y)), "eventos_10a": int(y.sum()), "semente": SEMENTE,
             "k_por_lado": K, "n_genes": 2 * K, "C": float(gs.best_params_["m__C"]),
             "aviso": "Uso exclusivo em pesquisa e ensino. Nao e dispositivo medico."},
    "genes": simples_genes, "intercepto": interc_r, "calibracao": calib, "calibracao_decis": calib_decis,
    "tercis": tercis,
    "auc_aninhada": round(esc["auc_aninhada"], 4),
    "ic_aninhada": [round(v, 4) for v in esc["ic_aninhada"]],
    "auc_lista_fixa": round(auc_f, 4), "ic_lista_fixa": [round(lo_f, 4), round(hi_f, 4)],
    "brier": round(brier_bruto, 4), "brier_calibrado": round(brier_cal, 4), "hosmer_p": round(hl_p, 4),
    "erro_verificacao": erro, "comparacao": comparacao, "varredura_k": resultados,
}
with open(f"{RAIZ}/07_plataforma/simples.js", "w", encoding="utf-8") as f:
    f.write("window.SIMPLES=" + json.dumps(saida, ensure_ascii=False, separators=(",", ":")) + ";\n")
    f.write("window.REFGENES=" + json.dumps(ref, ensure_ascii=False, separators=(",", ":")) + ";\n")
with open(f"{RAIZ}/08_resultados_brutos/modelo_simples_metricas.json", "w", encoding="utf-8") as f:
    json.dump(saida, f, ensure_ascii=False, indent=1)
print("gravado: 07_plataforma/simples.js e 08_resultados_brutos/modelo_simples_metricas.json")
