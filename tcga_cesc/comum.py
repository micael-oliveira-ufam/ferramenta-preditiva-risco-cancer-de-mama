#!/usr/bin/env python3
"""Base comum do pipeline TCGA-CESC: aquisicao, coorte analitica, painel de genes e estatistica.

Todas as etapas importam daqui, para que a definicao da coorte exista num unico lugar.
Adaptacoes em relacao ao METABRIC (justificadas no README): desfecho de 36 meses,
histologia no lugar do PAM50, estagio FIGO/linfonodo/grau no lugar de NPI/tamanho,
e pesos IPCW para corrigir a censura precoce.
"""
import hashlib
import json
import os
import urllib.request

import numpy as np
import pandas as pd

RAIZ = os.path.dirname(os.path.abspath(__file__))
DADOS = os.path.join(RAIZ, "00_dados_entrada")
BRUTOS = os.path.join(RAIZ, "08_resultados_brutos")
TABELAS = os.path.join(RAIZ, "06_tabelas")
FIGURAS = os.path.join(RAIZ, "05_figuras")
PLATAFORMA = os.path.join(RAIZ, "07_plataforma")
SEMENTE = 42
HORIZONTE = 36.0          # meses; fixado pela disponibilidade de seguimento, antes de qualquer AUC
N_PROC = 8                # processos paralelos (metade de uma maquina de 16 threads)

URL = ("https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/"
       "cesc_tcga_pan_can_atlas_2018/")
MD5 = {
    "data_clinical_patient.txt": "21ff9491741b931bde8e225456fdc906",
    "data_clinical_sample.txt": "73b72e8bc17c1f306b7c25853451e3d9",
    "data_mrna_seq_v2_rsem.txt": "179d45cbbd9fb7c579a3b54f1f2379cc",
    "data_timeline_status.txt": "32669fc463701303e1c26c16389afbd7",
    "data_timeline_treatment.txt": "907adab93ab1d7e429356f0031937f8e",
}
CLASSES = ["Adenocarcinoma", "Escamoso"]
CLIN_VARS = ["idade", "estagio_figo", "grau", "grau_nao_avaliado",
             "linfonodo_positivo", "linfonodo_nao_avaliado"]
CLIN_FEATS = CLIN_VARS + ["sub_" + c for c in CLASSES]


def pasta(*partes):
    p = os.path.join(*partes)
    os.makedirs(p, exist_ok=True)
    return p


def garante_dados():
    """Baixa do datahub oficial do cBioPortal o que faltar e confere o MD5 de tudo."""
    pasta(DADOS)
    for nome, md5 in MD5.items():
        alvo = os.path.join(DADOS, nome)
        if not os.path.exists(alvo):
            print("baixando", nome, flush=True)
            urllib.request.urlretrieve(URL + nome, alvo)
        with open(alvo, "rb") as f:
            obtido = hashlib.md5(f.read()).hexdigest()
        if obtido != md5:
            raise RuntimeError(f"MD5 divergente em {nome}: {obtido} (esperado {md5})")


def painel_genes():
    """Os 489 genes do painel METABRIC, com nome e Entrez ID (tabela G05 do repositorio)."""
    p = pd.read_csv(os.path.join(DADOS, "painel_489_genes.csv")).fillna({"nome": ""})
    assert len(p) == 489 and p.gene.is_unique
    return p


def carrega():
    """Devolve (coorte, genes). A coorte traz clinica, desfechos e z-scores (colunas = genes)."""
    garante_dados()
    le = lambda n: pd.read_csv(os.path.join(DADOS, n), sep="\t", comment="#", low_memory=False)
    d = le("data_clinical_patient.txt").merge(le("data_clinical_sample.txt"), on="PATIENT_ID",
                                               validate="one_to_one")

    # estagio FIGO: vem da linha do tempo clinica (o campo AJCC esta vazio neste estudo)
    st = le("data_timeline_status.txt")
    st = st.dropna(subset=["CLINICAL_STAGE"]).drop_duplicates(["PATIENT_ID", "CLINICAL_STAGE"])
    assert st.PATIENT_ID.is_unique, "paciente com mais de um estagio clinico"
    d["figo_texto"] = d.PATIENT_ID.map(st.set_index("PATIENT_ID").CLINICAL_STAGE)
    romano = d.figo_texto.str.upper().str.extract(r"(?:STAGE\s*)?(IV|III|II|I)", expand=False)
    d["estagio_figo"] = romano.map({"I": 1.0, "II": 2.0, "III": 3.0, "IV": 4.0})
    d["estagio_grp"] = romano.map({"I": "I", "II": "II", "III": "III-IV", "IV": "III-IV"})

    # histologia: rotulo do PanCanAtlas; onde falta, o diagnostico detalhado
    pan = d.SUBTYPE.map({"CESC_SquamousCarcinoma": "Escamoso", "CESC_AdenoCarcinoma": "Adenocarcinoma"})
    det = np.where(d.CANCER_TYPE_DETAILED == "Cervical Squamous Cell Carcinoma", "Escamoso", "Adenocarcinoma")
    d["subtipo"] = pan.fillna(pd.Series(det, index=d.index))

    d["idade"] = d.AGE.astype(float)
    grau = d.GRADE.map({"G1": 1.0, "G2": 2.0, "G3": 3.0, "G4": 3.0})   # 1 caso G4 agrupado a G3
    d["grau_nao_avaliado"] = grau.isna().astype(float)
    d["grau"] = grau.fillna(2.0)                 # valor neutro; a ausencia tem indicador proprio
    d["linfonodo_positivo"] = (d.PATH_N_STAGE == "N1").astype(float)
    d["linfonodo_nao_avaliado"] = (~d.PATH_N_STAGE.isin(["N0", "N1"])).astype(float)
    for c in CLASSES:
        d["sub_" + c] = (d.subtipo == c).astype(float)

    d["tempo"] = d.OS_MONTHS.astype(float)
    d["evento"] = d.OS_STATUS.str.startswith("1").astype(int)
    d["evento_dss"] = d.DSS_STATUS.str.slice(0, 1).map({"0": 0.0, "1": 1.0})
    d["tempo_pfs"] = d.PFS_MONTHS.astype(float)
    d["evento_pfs"] = d.PFS_STATUS.str.startswith("1").astype(int)

    # tratamento inicial (linha do tempo): so agentes sistemicos e radioterapia registrados
    tr = le("data_timeline_treatment.txt")
    d["radioterapia"] = d.PATIENT_ID.isin(tr[tr.TREATMENT_TYPE == "Radiation Therapy"].PATIENT_ID).astype(int)
    d["quimioterapia"] = d.PATIENT_ID.isin(tr[tr.TREATMENT_TYPE == "Chemotherapy"].PATIENT_ID).astype(int)

    # expressao: painel casado por Entrez ID (13 genes tem simbolo antigo no TCGA)
    p = painel_genes()
    e = le("data_mrna_seq_v2_rsem.txt")
    e = e[e.Entrez_Gene_Id.isin(p.entrez)].drop_duplicates("Entrez_Gene_Id").set_index("Entrez_Gene_Id")
    amostras = [s for s in d.SAMPLE_ID if s in e.columns]
    m = np.log2(e[amostras].astype(float).clip(lower=0) + 1).T
    m.columns = [p.set_index("entrez").gene[i] for i in m.columns]

    fluxo = [("pacientes no estudo", len(d))]
    d = d[d.SAMPLE_ID.isin(amostras)]
    fluxo.append(("com RNA-seq do tumor primario", len(d)))
    d = d[d.tempo > 0]
    fluxo.append(("com seguimento > 0", len(d)))
    d = d[d.estagio_figo.notna() & d.idade.notna()].reset_index(drop=True)
    fluxo.append(("com estagio FIGO e idade", len(d)))

    m = m.loc[d.SAMPLE_ID]
    # gene avaliavel: expresso (RSEM > 1) em pelo menos 20% das amostras da coorte
    ok = (m > 1).mean() >= 0.20
    genes = [g for g in p.gene if g in m.columns and ok[g]]
    z = (m[genes] - m[genes].mean()) / m[genes].std(ddof=0)
    d = pd.concat([d, z.reset_index(drop=True)], axis=1)
    d.attrs["fluxo"] = fluxo
    d.attrs["genes_excluidos"] = [g for g in p.gene if g not in genes]
    d.attrs["media_log2"] = m[genes].mean().to_dict()
    d.attrs["dp_log2"] = m[genes].std(ddof=0).to_dict()
    return d, genes


# ------------------------------------------------------------------ desfecho e censura
def km(tempo, evento):
    """Kaplan-Meier: (tempos de evento, S logo apos cada tempo)."""
    tempo = np.asarray(tempo, float); evento = np.asarray(evento, int)
    ts = np.unique(tempo[evento == 1]); s = 1.0; S = []
    for t in ts:
        s *= 1 - ((tempo == t) & (evento == 1)).sum() / (tempo >= t).sum()
        S.append(s)
    return ts, np.array(S)


def km_em(tempo, evento, t, antes=False):
    ts, S = km(tempo, evento)
    i = np.searchsorted(ts, t, side="left" if antes else "right") - 1
    return 1.0 if i < 0 else float(S[i])


def km_mediana(tempo, evento):
    ts, S = km(tempo, evento)
    return float(ts[np.argmax(S <= 0.5)]) if (S <= 0.5).any() else None


def desfecho_horizonte(d, h=HORIZONTE):
    """Subcoorte com desfecho determinado em h meses, com y e peso IPCW.

    Descartar as censuradas antes de h (como no METABRIC) superestima o risco absoluto
    quando a censura e precoce. O peso 1/G(t), G = KM da censura, corrige isso."""
    y = ((d.evento == 1) & (d.tempo < h)).astype(int)
    det = (y == 1) | (d.tempo >= h)
    cens = 1 - d.evento
    G = np.array([km_em(d.tempo, cens, min(t, h), antes=True) for t in d.tempo])
    s = d[det].copy()
    s["y"] = y[det]
    s["ipcw"] = 1 / G[det.values]
    return s.reset_index(drop=True), d[~det].reset_index(drop=True)


# ------------------------------------------------------------------ estatistica
def _midrank(x):
    s = np.argsort(x, kind="mergesort"); xs = x[s]; N = len(x); T = np.zeros(N); i = 0
    while i < N:
        j = i
        while j < N - 1 and xs[j + 1] == xs[i]:
            j += 1
        T[i:j + 1] = 0.5 * (i + j) + 1; i = j + 1
    o = np.empty(N); o[s] = T
    return o


def delong(y, *preds):
    """AUCs e matriz de covariancia de DeLong para uma ou mais predicoes pareadas."""
    y = np.asarray(y); m, n = int((y == 1).sum()), int((y == 0).sum())
    aucs, V01, V10 = [], [], []
    for p in preds:
        p = np.asarray(p, float); pos, neg = p[y == 1], p[y == 0]
        tz = _midrank(np.r_[pos, neg])
        aucs.append((tz[:m].sum() - m * (m + 1) / 2) / (m * n))
        V01.append((tz[:m] - _midrank(pos)) / n); V10.append(1 - (tz[m:] - _midrank(neg)) / m)
    return np.array(aucs), np.atleast_2d(np.cov(V01)) / m + np.atleast_2d(np.cov(V10)) / n


def auc_ic(y, p):
    a, S = delong(y, p); e = 1.96 * np.sqrt(S[0, 0])
    return float(a[0]), float(max(0, a[0] - e)), float(min(1, a[0] + e))


def auc_bootstrap(y, p, B=1500):
    from scipy.stats import rankdata
    y = np.asarray(y); p = np.asarray(p, float); rng = np.random.default_rng(SEMENTE); v = []
    def auc(yy, pp):
        r = rankdata(pp); m = yy.sum(); n = len(yy) - m
        return (r[yy == 1].sum() - m * (m + 1) / 2) / (m * n)
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(y):
            v.append(auc(y[i], p[i]))
    return float(auc(y, p)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def grava_json(obj, caminho, **kw):
    with open(caminho, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, **kw)
