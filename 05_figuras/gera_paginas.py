#!/usr/bin/env python3
"""Gera resultados.html e metodologia.html dos dois paineis a partir das tabelas do repositorio.
Uso: python gera_paginas.py <raiz_do_repositorio>
Os numeros vem dos CSV; o texto descreve o que os scripts executam."""
import csv
import html
import json
import os
import re
import shutil
import sys

R = os.path.abspath(sys.argv[1])
GIT = "https://github.com/micael-oliveira-ufam/ferramenta-preditiva-risco-cancer-de-mama/blob/main/"
ALG = dict(logistica="Regressão logística", random_forest="Random Forest", extra_trees="Extra Trees", gradient_boosting="Gradient Boosting", xgboost="XGBoost", mlp="Rede neural (MLP)")
CONJ = dict(clinico="Clínico", genes="Genes", combinado="Combinado")
E = html.escape


def le(p):
    with open(os.path.join(R, p), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def n(v, d=3):
    if v in ("", "NA", None):
        return "–"
    return f"{float(v):.{d}f}".replace(".", ",").replace("-", "−")


def p(v):
    if v in ("", "NA", None):
        return "–"
    v = float(v)
    if v >= 0.001:
        return n(v, 3)
    a, b = f"{v:.1e}".split("e")
    return f"{a.replace('.', ',')}×10<sup>{int(b)}</sup>".replace("-", "−")


def ic(r, a, b, d=2):
    return "não estimável" if float(r[b]) > 1e3 else f"{n(r[a], d)}–{n(r[b], d)}"


G = lambda s: f"<i>{E(s.upper())}</i>"


def tab(cab, linhas, legenda):
    c = "".join(f"<th{'' if i == 0 else ' class=n'}>{x}</th>" for i, x in enumerate(cab))
    l = "".join("<tr>" + "".join(f"<td{'' if i == 0 else ' class=n'}>{x}</td>" for i, x in enumerate(r)) + "</tr>" for r in linhas)
    return f'<figure class="tb"><figcaption>{legenda}</figcaption><div class="rola"><table><tr>{c}</tr>{l}</table></div></figure>'


def fig(arq, legenda):
    return f'<figure><a href="figuras/{arq}"><img loading="lazy" src="figuras/{arq}" alt="{E(legenda.split(". ")[0])}"></a><figcaption>{legenda}</figcaption></figure>'


def sec(ident, titulo, *corpo):
    return f'<section id="{ident}"><h2>{titulo}</h2>{"".join(corpo)}</section>'


P = lambda *x: "".join(f"<p>{i}</p>" for i in x)
UL = lambda *x: "<ul>" + "".join(f"<li>{i}</li>" for i in x) + "</ul>"
cod = lambda c, t=None: f'<a href="{GIT}{c}"><code>{t or os.path.basename(c)}</code></a>'

CSS = """
.pagina{max-width:900px;margin:0 auto;padding:28px 24px 60px}
.pagina h2{font-size:21px;margin:38px 0 10px;padding-top:14px;border-top:1px solid var(--linha);letter-spacing:0;text-transform:none;color:var(--papel)}
.pagina h3{font-size:16px;margin:22px 0 6px;letter-spacing:0;text-transform:none;color:var(--papel)}
.pagina p,.pagina li{font-size:15px;line-height:1.65;color:var(--papel-2);max-width:74ch}
.pagina li{margin:5px 0}.pagina a{color:var(--ufam-azul-escuro)}
.pagina figure{margin:18px 0 26px}.pagina figure img{max-width:100%;height:auto;border:1px solid var(--linha);border-radius:6px;background:#fff}
.pagina figcaption{font-size:13.5px;color:var(--papel-2);margin:6px 0;line-height:1.5}
.rola{overflow-x:auto;border:1px solid var(--linha);border-radius:6px;background:#fff}
.rola table{border-collapse:collapse;width:100%;font-size:13.5px}.rola th,.rola td{padding:7px 11px;text-align:left;border-bottom:1px solid var(--linha);vertical-align:top;text-transform:none;letter-spacing:0}
.rola th{background:var(--tinta-4);color:var(--papel);font-weight:600}.rola .n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.pagina .compara td,.pagina .compara th{text-align:left;white-space:normal;font-family:inherit}
.rola table{margin:0}.navp a[aria-current]{background:var(--ufam-azul);color:#fff}
.indice{columns:2;column-gap:32px;padding-left:20px;margin:8px 0 0}.indice li{break-inside:avoid}
.navp{display:flex;flex-wrap:wrap;gap:10px;margin:16px 0 0}
.caixa{border:1px solid var(--alerta-borda);background:var(--alerta-bg);border-radius:6px;padding:12px 16px;margin:16px 0}.caixa p{margin:4px 0}
.formula{font-family:'IBM Plex Mono',monospace;font-size:13.5px;background:var(--tinta-4);border-radius:6px;padding:10px 14px;overflow-x:auto;white-space:nowrap}
code{font-family:'IBM Plex Mono',monospace;font-size:.92em}
@media(max-width:600px){.indice{columns:1}.pagina{padding:20px 14px 40px}}
"""


def pagina(saida, css_painel, coorte, titulo, intro, atual, outro, secoes):
    ids = [(s.split('id="')[1].split('"')[0], s.split("<h2>")[1].split("</h2>")[0]) for s in secoes]
    nav = "".join(f'<a class="btn-github-topo" href="{h}"{" aria-current=page" if h == atual else ""}>{t}</a>' for h, t in
                  [("./", "Painel de inferência"), ("resultados.html", "Resultados"), ("metodologia.html", "Metodologia estatística"), outro])
    doc = f"""<!DOCTYPE html>
<html lang="pt-BR"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{titulo} — {coorte} | FCF/UFAM</title><link rel="icon" type="image/svg+xml" href="ufam_logo.svg">
<link href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500;600&family=IBM+Plex+Sans:wght@400;500;600;700&family=IBM+Plex+Sans+Condensed:wght@600;700&display=swap" rel="stylesheet">
<style>{css_painel}{CSS}</style></head><body>
<header><div class="pagina" style="padding-bottom:20px"><span class="inst-title">Universidade Federal do Amazonas · Faculdade de Ciências Farmacêuticas</span>
<h1><span class="sub">{coorte}</span>{titulo}</h1><p>{intro}</p><nav class="navp" aria-label="Páginas">{nav}</nav></div></header>
<main class="pagina" style="padding-top:8px"><p><strong>Uso exclusivo em pesquisa e ensino.</strong> Não é dispositivo médico e não deve orientar decisão clínica.</p>
<ol class="indice">{"".join(f'<li><a href="#{i}">{t}</a></li>' for i, t in ids)}</ol>{"".join(secoes)}</main></body></html>
"""
    with open(saida, "w", encoding="utf-8", newline="\n") as f:
        f.write(doc)


def css_de(index):
    s = open(index, encoding="utf-8").read()
    return s[s.index("<style>") + 7:s.index("</style>")]


def figuras(origens, pasta_site):
    """Copia para o site apenas as figuras citadas em resultados.html."""
    destino = os.path.join(pasta_site, "figuras")
    os.makedirs(destino, exist_ok=True)
    usadas = set(re.findall(r'src="figuras/([^"]+)"', open(os.path.join(pasta_site, "resultados.html"), encoding="utf-8").read()))
    for pref, pasta in origens:
        for f in os.listdir(os.path.join(R, pasta)):
            if pref + f in usadas:
                shutil.copy(os.path.join(R, pasta, f), os.path.join(destino, pref + f))
    assert usadas <= set(os.listdir(destino)), usadas - set(os.listdir(destino))


def modelos(T, brier, extra):
    r = [[f"{CONJ[t['conjunto']]} · {ALG[t['algoritmo']]}", n(t["AUC"]), f"{n(t['lo'])}–{n(t['hi'])}", f"{n(t['mi'])}–{n(t['ma'])}", n(t["br"])] for t in T]
    return tab(["Modelo", "AUC", "IC 95%", "Variação em 5 sorteios", "Brier calibrado"], r, f"<b>Desempenho dos 16 modelos</b>, em validação cruzada aninhada. {extra} O Brier de quem atribui o mesmo risco a todas é {n(brier)}.")


# ================================================================== textos comuns
DIF = [("Pacientes", "1.897 (1.098 óbitos)", "276 (68 óbitos)"),
       ("Expressão", "Microarranjo, z-scores já prontos na fonte; 489 genes", "RNA-seq, log2(RSEM + 1) e z-score na coorte; 463 dos 489 genes"),
       ("Classe do tumor", "6 subtipos PAM50/claudin-low", "Histologia: adenocarcinoma × escamoso"),
       ("Variáveis clínicas dos modelos", "Idade, grau, tamanho, linfonodos, NPI, subtipo", "Idade, FIGO, grau, linfonodo, histologia, com indicador de “não avaliado”"),
       ("Horizonte do desfecho", "Óbito em 10 anos (1.560 com desfecho conhecido)", "Óbito em 3 anos (139 com desfecho conhecido)"),
       ("Censura antes do horizonte", "Pacientes excluídas, sem correção", "Excluídas do treino, com pesos IPCW na calibração e no Brier"),
       ("Expressão diferencial", "limma em z-scores; cada subtipo contra a média dos demais", "limma em log2; adenocarcinoma contra escamoso"),
       ("LASSO-Cox repetido", "Penalidade <code>lambda.1se</code>", "Penalidade <code>lambda.min</code>"),
       ("Comparação das 25 partições", "Wilcoxon pareado (otimista)", "Nadeau-Bengio corrigido, com Wilcoxon ao lado"),
       ("Busca de hiperparâmetros", "4 combinações, 3 dobras internas", "Até 6 combinações, 3 dobras internas; grades com modelos mais simples"),
       ("Validação dos 16 modelos", "Aninhada, 5 dobras, 5 sorteios", "Aninhada, 5 dobras, 5 sorteios"),
       ("Calibração", "Isotônica", "Platt ponderada (2 parâmetros), por haver poucos óbitos"),
       ("Confiabilidade por grupo e tercis", "Regressão logística com seleção L1, sobre o conjunto combinado", "Calculados para cada um dos 16 modelos")]


def comparacao():
    return sec("comparacao", "Os dois estudos usam o mesmo método?",
               P("A estrutura é a mesma: as mesmas cinco etapas, o mesmo painel de genes, os mesmos seis algoritmos, os mesmos três conjuntos de variáveis e o mesmo tipo de validação. "
                 "Alguns passos mudam porque as doenças, os dados disponíveis e o número de óbitos são diferentes. <strong>Por isso, as AUCs dos dois painéis não devem ser comparadas diretamente.</strong>"),
               tab(["Item", "METABRIC (mama)", "TCGA-CESC (colo do útero)"], DIF, "<b>O que muda entre os estudos</b>").replace('class="tb"', 'class="tb compara"'))


ALGOS = UL("<b>Regressão logística</b> com penalidade L2 e variáveis padronizadas.", "<b>Random Forest</b> e <b>Extra Trees</b>, 150 árvores, com peso inverso à frequência da classe.",
           "<b>Gradient Boosting</b>, só no conjunto clínico, pelo custo com centenas de genes.", "<b>XGBoost</b>, com árvores rasas (profundidade 2 ou 3) e penalidade L2.",
           "<b>Rede neural</b> com uma camada oculta, ativação ReLU e penalidade L2.")
ANINHADA = """<ol><li>As pacientes são divididas em 5 dobras externas, com a mesma proporção de óbitos em cada uma.</li>
<li>Em cada rodada, 4 dobras formam o treino. Só nelas uma busca aleatória testa combinações de hiperparâmetros, com 3 dobras internas, e escolhe a de maior AUC.</li>
<li>O modelo escolhido é ajustado nas 4 dobras e prediz a quinta, que não participou de nenhuma decisão.</li>
<li>Ao final, cada paciente tem uma predição feita por um modelo que nunca a viu. A AUC é calculada sobre todas essas predições.</li>
<li>Todo o processo é repetido com 5 sorteios diferentes das dobras, para medir quanto o resultado depende do sorteio.</li></ol>"""
AUCTXT = P("A <b>AUC</b> é a probabilidade de o modelo atribuir risco maior a uma paciente que morreu do que a uma que sobreviveu: 0,5 equivale ao acaso e 1 à separação perfeita. "
           "O intervalo de confiança de 95% usa o método de <b>DeLong</b>, que estima a variância da AUC a partir dos postos das predições. Ele não inclui a incerteza do sorteio das dobras, mostrada à parte.",
           "O <b>escore de Brier</b> é a média do quadrado da diferença entre o risco previsto e o desfecho (0 ou 1). Quanto menor, melhor. Só tem sentido comparado ao de quem atribui o mesmo risco a todas.")
COX = P("O modelo de <b>riscos proporcionais de Cox</b> estima como o risco instantâneo de óbito varia com a expressão, usando também as pacientes censuradas (vivas no último contato):") + \
    '<p class="formula">h(t | x) = h<sub>0</sub>(t) · exp(β·x)&nbsp;&nbsp;&nbsp;HR = exp(β)</p>' + \
    P("Como a expressão está em z-score, o <b>hazard ratio (HR)</b> é o efeito de +1 desvio-padrão: HR 1,20 significa risco instantâneo 20% maior; HR 0,80, 20% menor. Ajusta-se um modelo por gene, com teste de Wald.")
FDR = P("Testar centenas de genes produz falsos positivos por acaso: com 489 testes e p &lt; 0,05, cerca de 24 seriam esperados mesmo sem nenhum efeito. "
        "Os valores de p são corrigidos pelo método de <b>Benjamini-Hochberg</b>. Um gene com FDR &lt; 0,05 pertence a uma lista em que se espera até 5% de falsos positivos.")
JS = P("Os 16 modelos finais são ajustados com todas as pacientes do conjunto e exportados como coeficientes e árvores. O navegador refaz a conta, sem enviar dados a nenhum servidor. "
       "Cada modelo exportado foi conferido contra o scikit-learn ou o XGBoost; a maior diferença está abaixo de 0,00001.")


# ================================================================== METABRIC
def metabric():
    B = "08_resultados_brutos/"; RT = B + "pipeline_R_tabelas/"; V = B + "validacao_aninhada/"; pl = os.path.join(R, "07_plataforma")
    css = css_de(os.path.join(pl, "index.html")); outro = ("tcga-cesc/resultados.html", "Resultados TCGA-CESC →"); outro2 = ("tcga-cesc/metodologia.html", "Metodologia TCGA-CESC →")
    os_, ph, aj, rep, par, est = (le(RT + f) for f in ["T12_cox_univariado_OS_todos_genes.csv", "T14_teste_riscos_proporcionais_top20.csv", "T15_cox_multivariado_ajustado_top20.csv",
                                  "T30_resumo_validacao_repetida.csv", "T31_comparacao_pareada_modelos.csv", "T32_estabilidade_selecao_lasso.csv"])
    dss = {r["gene"]: r for r in le(RT + "T13_cox_univariado_DSS_todos_genes.csv")}
    sig = [r for r in os_ if float(r["fdr"]) < .05]; viol = sum(r["pressuposto"] == "Violado" for r in ph)
    v1, v2 = le(V + "V01_auc_publicada_x_aninhada.csv"), {r["modelo"]: r for r in le(V + "V02_calibracao.csv")}
    T = [dict(conjunto=r["modelo"].split("|")[0], algoritmo=r["modelo"].split("|")[1], AUC=r["AUC_aninhada"], lo=r["ic_inf"], hi=r["ic_sup"], mi=r["aninhada_min"], ma=r["aninhada_max"],
              br=v2[r["modelo"]]["brier_calibrado_cruzado"]) for r in v1]
    d3 = json.load(open(os.path.join(R, V, "V03_melhor_x_clinico.json")))
    ot = [float(r["otimismo_medio"]) for r in v1]; m0 = T[0]; g0 = next(t for t in T if t["conjunto"] == "genes"); c0 = next(t for t in T if t["conjunto"] == "clinico")
    cox = lambda L: [[G(r["gene"]), n(r["HR"], 2), ic(r, "IC95_inf", "IC95_sup"), p(r["valor_p"]), p(r["fdr"]), n(dss[r["gene"]]["HR"], 2)] for r in L]
    cb = ["Gene", "HR", "IC 95%", "p", "FDR", "HR, óbito por câncer"]
    mutc = {r["gene"]: r for r in le(RT + "T24_cox_mutacoes_OS.csv")}; ms = sorted((r for r in mutc.values() if float(r["fdr"]) < .05), key=lambda r: float(r["fdr"]))
    inter = le(B + "complementares/C02_interacao_gene_tratamento.csv"); ih = [r for r in inter if r["tratamento"] == "hormone_therapy" and float(r["fdr"]) < .05]
    cest = le(B + "complementares/C01_cox_por_estagio_todos_genes.csv"); ne = {e: sum(r["estagio"] == e and float(r["fdr"]) < .05 for r in cest) for e in ["I", "II", "III-IV"]}
    clin = le(RT + "T05_caracteristicas_clinicas_por_subtipo.csv"); de = {r["subtipo"]: r for r in le(RT + "T08_resumo_expressao_diferencial.csv")}
    sub = le(B + "benchmark_ml/M02_resumo_modelos_subtipo.csv"); cc = {r["subtipo"]: r for r in le(RT + "T16_mediana_sobrevida_por_subtipo.csv")}
    S = [
        sec("sintese", "Síntese", UL(
            f"<b>{len(sig)} dos 489 genes</b> associam-se à sobrevida global (FDR &lt; 0,05): {sum(float(r['HR']) < 1 for r in sig)} com maior e {sum(float(r['HR']) > 1 for r in sig)} com menor sobrevida.",
            f"<b>Predição de óbito em 10 anos:</b> o melhor dos 16 modelos ({ALG[m0['algoritmo']]}, {CONJ[m0['conjunto']].lower()}) tem AUC {n(m0['AUC'])} (IC 95% {n(m0['lo'])}–{n(m0['hi'])}).",
            f"<b>Os genes acrescentam pouco às variáveis clínicas:</b> a diferença para o melhor modelo clínico é {n(d3['dif'])} (IC 95% {n(d3['ic'][0])} a {n(d3['ic'][1])}).",
            "<b>Nada foi validado em outra coorte.</b>")),
        sec("coorte", "Pacientes", tab(["Subtipo", "n", "Óbitos", "Idade mediana", "Grau 3", "Linfonodo +", "Sobrevida mediana (meses)"],
            [[E(r["subtipo"]), r["n"], f"{r['obitos_totais']} ({n(r['perc_obitos'], 0)}%)", n(r["idade_mediana"], 0), n(r["perc_G3"], 0) + "%", n(r["perc_N_positivo"], 0) + "%", n(cc[r["subtipo"]]["median"], 0)] for r in clin],
            "<b>Características por subtipo</b> (1.897 pacientes, 1.098 óbitos)"), fig("R_F01_distribuicao_subtipos.png", "<b>Subtipos e proporção de óbitos.</b>")),
        sec("diferencial", "Genes que distinguem os subtipos", tab(["Subtipo", "Genes diferenciais", "Mais expressos", "Menos expressos"],
            [[E(k.replace("claudin.low", "claudin-low")), r["signif_FDR_e_efeito"], r["super"], r["sub"]] for k, r in de.items()], "<b>Expressão diferencial</b>: FDR &lt; 0,01 e diferença de pelo menos 0,5 desvio-padrão"),
            fig("R_F02_volcano_por_subtipo.png", "<b>Volcano por subtipo.</b> Cada ponto é um gene."), fig("R_F03_heatmap_genes_discriminantes.png", "<b>Genes mais discriminantes.</b> Expressão média por subtipo."),
            P(f"Entre 11 classificadores de subtipo, o melhor foi {E(sub[0]['modelo'])}, com acurácia de {n(float(sub[0]['acuracia_media']) * 100, 1)}% e acurácia balanceada de {n(float(sub[0]['balanceada_media']) * 100, 1)}%."),
            fig("F08_matriz_confusao_subtipo.png", "<b>Matriz de confusão do melhor classificador.</b> Os erros se concentram entre subtipos próximos.")),
        sec("sobrevida", "Genes associados à sobrevida", tab(cb, cox([r for r in os_ if float(r["HR"]) > 1][:12]), "<b>Maior expressão, menor sobrevida</b> (12 de menor p)"),
            tab(cb, cox([r for r in os_ if float(r["HR"]) < 1][:12]), "<b>Maior expressão, maior sobrevida</b> (12 de menor p)"),
            P(f"A lista completa está em {cod('06_tabelas/G01_genes_sobrevida_significativos.csv')}. Em {viol} dos 20 genes de menor p, o efeito muda ao longo do tempo (riscos não proporcionais); nesses, o HR é uma média do período."),
            fig("F06_genes_forest.png", "<b>Hazard ratios e IC 95%.</b>"), fig("R_F06_km_subtipos.png", "<b>Sobrevida global por subtipo.</b> Kaplan-Meier."),
            fig("R_F07_km_top4_genes.png", "<b>Sobrevida pelos quatro genes de menor p</b>, divididos pela mediana de expressão."),
            fig("R_F08_heatmap_cox_estratificado.png", "<b>O efeito depende do subtipo.</b> Cox refeito dentro de cada grupo.")),
        sec("assinatura", "Assinatura multigênica", tab(["Modelo", "C-index médio", "Desvio-padrão", "Mínimo–máximo"], [[E(r["modelo"]), n(r["C_index_medio"]), n(r["desvio_padrao"]), f"{n(r['minimo'])}–{n(r['maximo'])}"] for r in rep],
            "<b>Discriminação em 25 partições 70/30</b>"), P(f"Somar a assinatura às variáveis clínicas muda o C-index em {n(par[0]['diferenca_media'], 4)} (p = {p(par[0]['valor_p_wilcoxon'])}). Os genes selecionados com mais frequência foram "
            + ", ".join(f"{G(r['gene'])} ({n(r['freq_selecao_perc'], 0)}%)" for r in est[:4]) + "."), fig("R_F13_estabilidade_validacao_repetida.png", "<b>C-index e estabilidade da seleção de genes.</b>"),
            fig("R_F09_km_grupos_risco_validacao.png", "<b>Grupos de risco da assinatura</b> nos 30% da coorte não usados no ajuste.")),
        sec("modelos", "Os 16 modelos de óbito em 10 anos", modelos(T, v2[v1[0]["modelo"]]["brier_risco_constante"], "1.560 pacientes, 702 óbitos."),
            P(f"O melhor modelo só com genes tem AUC {n(g0['AUC'])}; o melhor clínico, {n(c0['AUC'])}. Escolher o maior de 16 valores também é um pouco otimista."),
            fig("F01_curvas_roc.png", "<b>Curvas ROC</b> dos 16 modelos, na validação aninhada."),
            fig("F04_confiabilidade_estratos.png", "<b>Discriminação por grupo</b>, na regressão logística com seleção L1. No Basal e no estágio III–IV o intervalo inclui 0,5: a predição não se distingue do acaso."),
            fig("F05_tercis_risco.png", "<b>Desfecho por terço de risco previsto</b>, no mesmo modelo.")),
        sec("mutacoes", "Mutações", tab(["Gene", "Frequência", "HR", "IC 95%", "p", "FDR"], [[G(r["gene"]), n(r["freq_perc"], 1) + "%", n(r["HR"], 2), ic(r, "IC95_inf", "IC95_sup"), p(r["valor_p"]), p(r["fdr"])] for r in ms],
            f"<b>Mutações associadas à sobrevida</b> (FDR &lt; 0,05, entre {len(mutc)} genes com frequência de pelo menos 2%)"), fig("R_F11_mutacoes_por_subtipo.png", "<b>Frequência de mutações por subtipo.</b>")),
        sec("complementares", "Estágio e tratamento", UL(f"<b>Por estágio:</b> {ne['I']} gene(s) no estágio I, {ne['II']} no II e {ne['III-IV']} no III–IV com FDR &lt; 0,05.",
            f"<b>Hormonioterapia:</b> {len(ih)} genes com interação (FDR &lt; 0,05). <b>Quimioterapia e radioterapia:</b> nenhum.",
            "O tratamento não foi sorteado. Essas interações podem refletir quem recebeu cada tratamento, e não o efeito dele: servem para gerar hipóteses."),
            tab(["Gene", "HR da interação", "p", "FDR"], [[G(r["gene"]), n(r["HR_interacao"], 2), p(r["p_interacao"]), p(r["fdr"])] for r in ih], "<b>Interação gene × hormonioterapia</b>"),
            fig("F07_genes_ml_e_estagio.png", "<b>Importância dos genes no Random Forest e genes do estágio II.</b>")),
    ]
    pagina(os.path.join(pl, "resultados.html"), css, "METABRIC", "Resultados", "Câncer de mama: 1.897 pacientes, 489 genes. Clique em uma figura para ampliá-la.", "resultados.html", outro, S)
    figuras([("", "05_figuras"), ("R_", "05_figuras/pipeline_R_figuras")], pl)
    M = [
        sec("visao", "Visão geral", P("O estudo pergunta quais genes acompanham o subtipo e a sobrevida e se eles melhoram a predição de óbito em 10 anos. São cinco etapas, com semente aleatória 42:"),
            f"<ol><li>{cod('01_pipeline_R/metabric_pipeline.R')} (R): controle de qualidade, expressão diferencial, sobrevida, LASSO-Cox e mutações.</li>"
            f"<li>{cod('02_analises_complementares/analise_complementar.py')}: análises por estágio e por tratamento.</li><li>{cod('03_benchmark_ml/ml_tarefa1_subtipo.py')} e {cod('03_benchmark_ml/ml_tarefa2_sobrevida.py')}: comparação de algoritmos.</li>"
            f"<li>{cod('04_treino_e_exportacao/treina_exporta.py')}: os 16 modelos do painel; {cod('04_treino_e_exportacao/revalida.py')}: validação aninhada.</li><li>{cod('05_figuras/gera_figuras.py')}: figuras e tabelas.</li></ol>"),
        sec("dados", "Pacientes e dados", P("Os dados são do METABRIC (Curtis et al., <i>Nature</i> 2012; Pereira et al., <i>Nat Commun</i> 2016): 1.904 pacientes, 489 genes de expressão, já em z-score, e o estado de mutação de 173 genes. O arquivo é conferido por MD5.",
            "Saíram 1 sarcoma e 6 tumores sem subtipo definido, restando <b>1.897 pacientes</b>."), UL("<b>Sobrevida global:</b> do diagnóstico ao óbito por qualquer causa.", "<b>Óbito por câncer:</b> só as mortes pela doença contam; as demais são censuradas.",
            "<b>Óbito em 10 anos</b> (modelos do painel): entram as 1.560 pacientes com dados clínicos completos que morreram ou foram seguidas por pelo menos 120 meses.")),
        sec("descritiva", "Comparação clínica entre subtipos", P("Variáveis categóricas: qui-quadrado de Pearson. Variáveis numéricas: Kruskal-Wallis. Os 14 valores de p são corrigidos por Benjamini-Hochberg.")),
        sec("fdr", "Correção para múltiplos testes", FDR),
        sec("limma", "Expressão diferencial", P("Um modelo linear por gene (<b>limma</b>) compara cada subtipo com a média dos outros cinco. A variância de cada gene é estabilizada com a informação dos demais (Bayes empírico moderado, com tendência média-variância e versão robusta a valores extremos).",
            "Um gene é diferencial com FDR &lt; 0,01 <b>e</b> diferença de pelo menos 0,5 desvio-padrão. O segundo critério evita destacar efeitos mínimos, que uma coorte grande torna significativos.")),
        sec("rf", "Classificação do subtipo", P("Um Random Forest de 500 árvores mede a importância dos genes pela queda do índice de Gini, com erro estimado nas amostras fora de cada árvore. À parte, 10 algoritmos e uma referência são comparados em 5 dobras repetidas 3 vezes, "
            "com o teste t corrigido de Nadeau-Bengio. O erro do melhor é estudado com McNemar, qui-quadrado e Mann-Whitney.", "No painel, o subtipo vem de uma regressão logística multinomial com penalidade L2 (C = 0,1).")),
        sec("cox", "Sobrevida gene a gene", COX, P(f"Para os 20 genes de menor p, os resíduos de Schoenfeld testam se o efeito é constante no tempo. <strong>Em {viol} dos 20 ele não é</strong>, então o HR deve ser lido como média do período.",
            "Os mesmos 20 genes são reavaliados com ajuste por idade, grau, tamanho, linfonodo, subtipo, quimioterapia, hormonioterapia e radioterapia. Os 12 primeiros são refeitos dentro de cada subtipo com pelo menos 15 óbitos.")),
        sec("km", "Curvas de sobrevida", P("As curvas usam o estimador de <b>Kaplan-Meier</b> e são comparadas pelo teste de <b>log-rank</b>. Nos genes, o corte é a mediana. Como os quatro genes mostrados foram escolhidos por terem o menor p, o p dessas curvas é otimista.")),
        sec("lasso", "Assinatura multigênica", P("O <b>LASSO-Cox</b> ajusta todos os genes juntos e zera os coeficientes dos menos úteis. A penalidade é escolhida por validação cruzada em 10 dobras. O ajuste usa 70% das pacientes, com sorteio estratificado por subtipo e óbito, e a avaliação usa os outros 30%.",
            "A medida é o <b>C-index</b>: a proporção de pares de pacientes em que a de maior risco previsto morre antes (0,5 = acaso). São comparados a assinatura, o modelo clínico (idade, grau, tamanho, linfonodo, subtipo) e os dois juntos.",
            "Uma única divisão pode ser sorte. Por isso, tudo é refeito em <b>25 partições</b>, com a penalidade mais conservadora (<code>lambda.1se</code>). O Wilcoxon pareado entre elas supõe partições independentes, o que não é verdade, e seu p é otimista.",
            "<b>Este resultado depende da versão do pacote.</b> Os números mostrados são do glmnet 4.1-8. Refeita no glmnet 5.2, que estima um erro maior na validação cruzada, a mesma regra não seleciona gene algum nas 25 partições, e a assinatura cai para 0,5. "
            "A conclusão é a mesma nas duas versões: a assinatura não melhora o modelo clínico.")),
        sec("mut", "Mutações", P("São testados os genes mutados em pelo menos 2% das pacientes. A diferença entre subtipos usa o teste exato de Fisher, com 20.000 simulações; a associação com a sobrevida, Cox univariado. Os dois conjuntos são corrigidos por Benjamini-Hochberg.")),
        sec("tratamento", "Estágio e interação com tratamento", P("Por estágio, o Cox é refeito em I, II e III–IV, com correção em cada grupo. Para cada gene e tratamento, um Cox inclui gene, tratamento e o produto dos dois, com ajuste por idade, grau e tamanho. O teste do produto pergunta se o efeito do gene difere entre tratadas e não tratadas.",
            "Os 14 genes com interação na hormonioterapia são reavaliados com ajuste também por receptor de estrogênio, subtipo e quimioterapia, em um Cox com penalização L2 de 0,01. Os 14 continuam com FDR &lt; 0,05, mas foram escolhidos na mesma coorte: " + cod("02_analises_complementares/parte_d_ajuste_er.py") + ".",
            "O tratamento não foi aleatorizado: há confundimento por indicação.")),
        sec("algoritmos", "Os 16 modelos do painel", P("Três conjuntos de variáveis (11 clínicas, 489 genes e os dois juntos) são combinados com seis algoritmos:"), ALGOS),
        sec("validacao", "Validação cruzada aninhada", ANINHADA, '<div class="caixa">' + P("<strong>Correção desta versão.</strong> Até a versão anterior, os hiperparâmetros eram escolhidos com a base inteira antes da validação, ao contrário do que o texto dizia. "
            f"A validação foi refeita. O efeito médio nas AUCs, por modelo, ficou entre {n(min(ot), 4)} e {n(max(ot), 4)}. O melhor modelo passou de AUC 0,749 para {n(m0['AUC'])}; parte dessa mudança vem da versão mais nova da biblioteca XGBoost. "
            f"As predições do painel não mudaram. Detalhes em {cod(V + 'V01_auc_publicada_x_aninhada.csv')}.") + "</div>", AUCTXT),
        sec("calibracao", "Calibração", P("Um modelo pode ordenar bem e errar o valor do risco. A <b>regressão isotônica</b> converte a saída em probabilidade, mantendo a ordem. Nas métricas, ela é ajustada em 4/5 das predições e avaliada no quinto restante.",
            "O teste de <b>Hosmer-Lemeshow</b> compara óbitos previstos e observados em 10 grupos; p baixo indica descalibração. A versão anterior avaliava a calibração nos mesmos dados do ajuste, o que dava valores de p próximos de 1 e pouco informativos.")),
        sec("grupos", "Confiabilidade por grupo e terços de risco", P("As AUCs por subtipo e estágio e os terços de risco vêm de <b>um modelo próprio</b>: regressão logística sobre o conjunto combinado, com seleção L1 e calibração dentro de cada dobra. "
            "O painel mostra esses mesmos valores qualquer que seja o algoritmo escolhido. O IC 95% usa 1.500 reamostragens (bootstrap). Se inclui 0,5, o grupo é marcado como não confiável.")),
        sec("simples", "Modo simples (10 genes)", P("Regressão logística com 5 genes de risco e 5 protetores. Na estimativa aninhada, os genes são escolhidos de novo em cada dobra, só com o treino, pelo teste t de Welch. A lista oferecida no painel foi definida com a coorte inteira; por isso, a AUC mostrada é a aninhada. A calibração é logística (Platt).")),
        sec("inferencia", "Cálculo no navegador", JS),
        comparacao(),
        sec("limites", "Limitações", UL("Sem validação em outra coorte.", "A exclusão de pacientes censuradas antes de 10 anos, sem correção por pesos, tende a superestimar o risco absoluto.", "Coorte antiga, em grande parte anterior ao trastuzumabe.",
            "O óbito em 10 anos inclui mortes por outras causas, e a idade pesa na predição.", "Estudo observacional: associação não é causa.", "O estudo foi reexecutado do zero com pacotes atuais. Expressão diferencial, Cox, Kaplan-Meier e mutações deram os mesmos valores; o LASSO e os modelos de árvores variam com a versão. Detalhes em " + cod("09_relatorios/REPRODUCAO_METABRIC.md") + ".")),
    ]
    pagina(os.path.join(pl, "metodologia.html"), css, "METABRIC", "Metodologia estatística", "Como cada número do painel foi obtido, com os limites de cada método.", "metodologia.html", outro2, M)


# ================================================================== TCGA-CESC
def cesc():
    Z = "tcga_cesc/"; B = Z + "08_resultados_brutos/"; RT = B + "pipeline_R_tabelas/"; pl = os.path.join(R, "tcga_cesc", "07_plataforma")
    css = css_de(os.path.join(pl, "index.html")); outro = ("../resultados.html", "← Resultados METABRIC"); outro2 = ("../metodologia.html", "← Metodologia METABRIC")
    L = {k: le(RT + f) for k, f in dict(os="T12_cox_univariado_OS_todos_genes.csv", dss="T13_cox_univariado_DSS_todos_genes.csv", pfs="T13b_cox_univariado_PFS_todos_genes.csv", ph="T14_teste_riscos_proporcionais_top20.csv",
         cl="T15b_cox_clinico_multivariado.csv", ch="T05_caracteristicas_clinicas_por_histologia.csv", de="T07_expressao_diferencial_adeno_vs_escamoso.csv", rep="T30_resumo_validacao_repetida.csv", par="T31_comparacao_pareada_modelos.csv",
         est="T32_estabilidade_selecao_lasso.csv", mut="T23_mutacoes_histologia_e_sobrevida.csv", fl="T03_fluxograma_exclusoes.csv", lr="T16_logrank_histologia_estagio.csv").items()}
    f5 = lambda k, c=.05: sum(float(r["fdr"]) < c for r in L[k]); viol = sum(r["pressuposto"] == "Violado" for r in L["ph"]); de = [r for r in L["de"] if r["significativo"] == "TRUE"]
    g4 = le(Z + "06_tabelas/G04_metricas_16_modelos.csv"); T = [dict(conjunto=r["conjunto"], algoritmo=r["algoritmo"], AUC=r["AUC"], lo=r["IC95_inf"], hi=r["IC95_sup"], mi=r["AUC_min"], ma=r["AUC_max"], br=r["Brier_calibrado"]) for r in g4]
    m0 = T[0]; g0 = next(t for t in T if t["conjunto"] == "genes"); c0 = next(t for t in T if t["conjunto"] == "clinico")
    M2 = le(B + "benchmark/M02_resumo_modelos_histologia.csv"); c1 = le(B + "complementares/C01_cox_por_estagio_todos_genes.csv"); c2 = le(B + "complementares/C02_interacao_gene_tratamento.csv")
    ne = {e: sum(r["estagio"] == e and float(r["fdr"]) < .05 for r in c1) for e in ["I", "II", "III-IV"]}; mf = {t: min(float(r["fdr"]) for r in c2 if r["tratamento"] == t) for t in ["radioterapia", "quimioterapia"]}
    rot = {"idade": "Idade (por ano)", "estagio_figo": "Estágio FIGO (por nível)", "ln3N+": "Linfonodo positivo × negativo", "ln3Não avaliado": "Linfonodo não avaliado × negativo", "subtipoEscamoso": "Escamoso × adenocarcinoma"}
    S = [
        sec("sintese", "Síntese", UL(f"<b>Histologia:</b> {len(de)} dos 463 genes distinguem adenocarcinoma de escamoso, com acurácia balanceada de {n(M2[0]['acuracia_balanceada'], 2)}.",
            f"<b>Sobrevida global:</b> {f5('os')} genes com FDR &lt; 0,05 ({', '.join(G(r['gene']) for r in L['os'][:f5('os')])}) e {f5('os', .1)} com FDR &lt; 0,10. Para óbito por câncer, {f5('dss') or 'nenhum'}.",
            f"<b>Óbito em 3 anos:</b> o melhor dos 16 modelos ({ALG[m0['algoritmo']]}, {CONJ[m0['conjunto']].lower()}) tem AUC {n(m0['AUC'])} (IC 95% {n(m0['lo'])}–{n(m0['hi'])}). É um sinal fraco.",
            f"<b>As análises não concordam sobre genes e clínica.</b> Na AUC de 3 anos os genes vão melhor ({n(g0['AUC'])} contra {n(c0['AUC'])}); no C-index, que usa todo o seguimento, a clínica vai melhor ({n(L['rep'][1]['C_index_medio'])} contra {n(L['rep'][0]['C_index_medio'])}).",
            "<b>Nada foi validado em outra coorte.</b>")),
        sec("coorte", "Pacientes", tab(["", "n", "Óbitos", "Idade mediana", "FIGO I", "FIGO III–IV", "Sobrevida 3 anos", "Sobrevida 5 anos"], [[E(r["subtipo"]), r["n"], r["obitos"], n(r["idade_mediana"], 0), n(r["perc_FIGO_I"], 0) + "%", n(r["perc_FIGO_III_IV"], 0) + "%",
            n(r["sobrevida_3a_KM"], 1) + "%", n(r["sobrevida_5a_KM"], 1) + "%"] for r in L["ch"]], "<b>Características por histologia</b>"), fig("R_F01_distribuicao_histologia.png", "<b>Histologia e estágio FIGO.</b>")),
        sec("diferencial", "Genes que distinguem as histologias", tab(["Gene", "log2 da razão", "Diferença (DP)", "FDR", "Maior em"], [[G(r["gene"]), n(r["log2FC"], 2), n(r["diff_z"], 2), p(r["fdr"]), r["maior_em"]] for r in de[:15]],
            f"<b>15 genes de menor p</b>, entre {len(de)} diferenciais"), fig("R_F02_volcano_histologia.png", "<b>Volcano.</b> Cada ponto é um gene."), fig("R_F03_heatmap_genes_discriminantes.png", "<b>40 genes mais discriminantes.</b> Cada coluna é uma paciente."),
            fig("F08_benchmark_histologia.png", "<b>Comparação de classificadores da histologia.</b>")),
        sec("sobrevida", "Genes associados à sobrevida", tab(["Gene", "HR", "IC 95%", "p", "FDR"], [[G(r["gene"]), n(r["HR"], 2), ic(r, "IC95_inf", "IC95_sup"), p(r["valor_p"]), p(r["fdr"])] for r in L["os"][:20]], "<b>20 genes de menor p</b> na sobrevida global. Só os de FDR baixo resistem à correção."),
            fig("F06_genes_forest.png", "<b>Hazard ratios e IC 95%.</b>"), fig("R_F07_km_top4_genes.png", "<b>Sobrevida pelos quatro genes de menor p</b>, divididos pela mediana."),
            tab(["Variável", "HR", "IC 95%", "p"], [[rot.get(r["termo"], E(r["termo"])), n(r["HR"], 2), ic(r, "IC95_inf", "IC95_sup"), p(r["valor_p"])] for r in L["cl"]], "<b>Modelo clínico</b> (Cox multivariado)"),
            fig("R_F06b_km_estagio.png", f"<b>Sobrevida por estágio FIGO.</b> Log-rank p = {p(L['lr'][1]['p_logrank'])}."), fig("R_F06_km_histologia.png", f"<b>Sobrevida por histologia.</b> Log-rank p = {p(L['lr'][0]['p_logrank'])}.")),
        sec("assinatura", "Assinatura multigênica", tab(["Modelo", "C-index médio", "Desvio-padrão", "Mínimo–máximo"], [[E(r["modelo"]), n(r["C_index_medio"]), n(r["desvio_padrao"]), f"{n(r['minimo'])}–{n(r['maximo'])}"] for r in L["rep"]], "<b>Discriminação em 25 partições 70/30</b>"),
            P(f"As diferenças não são significativas: combinado contra clínico, p = {p(L['par'][0]['p_nadeau_bengio'])}; genes contra clínico, p = {p(L['par'][1]['p_nadeau_bengio'])}. Genes selecionados com mais frequência: "
              + ", ".join(f"{G(r['gene'])} ({n(r['freq_selecao_perc'], 0)}%)" for r in L["est"][:4]) + "."), fig("R_F13_estabilidade_validacao_repetida.png", "<b>C-index e estabilidade da seleção de genes.</b>")),
        sec("modelos", "Os 16 modelos de óbito em 3 anos", modelos(T, g4[0]["Brier_risco_constante"], "139 pacientes com desfecho conhecido, 52 óbitos."), P("Modelos clínicos com AUC perto de 0,5 não se distinguem do acaso, e o painel avisa isso."),
            fig("F01_curvas_roc.png", "<b>Curvas ROC.</b>"), fig("F03_calibracao.png", "<b>Calibração do melhor modelo.</b> Risco previsto contra observado."), fig("F04_confiabilidade_estratos.png", "<b>Discriminação por grupo.</b> Com menos de 10 óbitos a AUC não é calculada."),
            fig("F05_tercis_risco.png", "<b>Óbito em 3 anos por terço de risco previsto.</b>")),
        sec("mutacoes", "Mutações", tab(["Gene", "Adenocarcinoma", "Escamoso", "FDR, histologia", "HR, sobrevida", "IC 95%", "FDR, sobrevida"], [[G(r["gene"]), n(r["freq_adeno"], 1) + "%", n(r["freq_escamoso"], 1) + "%", p(r["fdr_histologia"]),
            "–" if float(r["IC95_sup"]) > 1e3 else n(r["HR"], 2), ic(r, "IC95_inf", "IC95_sup"), p(r["fdr_OS"])] for r in L["mut"][:18]], "<b>18 genes mais mutados</b>. “Não estimável”: sem óbitos entre as portadoras."), fig("R_F11_mutacoes_por_histologia.png", "<b>Frequência de mutações por histologia.</b>")),
        sec("complementares", "Estágio e tratamento", UL(f"<b>Por estágio:</b> {ne['I']} gene(s) no I, {ne['II']} no II e {ne['III-IV']} no III–IV com FDR &lt; 0,05.", f"<b>Interação com tratamento:</b> nenhuma. Menor FDR: {n(mf['radioterapia'], 2)} na radioterapia e {n(mf['quimioterapia'], 2)} na quimioterapia.")),
    ]
    pagina(os.path.join(pl, "resultados.html"), css, "TCGA-CESC", "Resultados", "Câncer do colo do útero: 276 pacientes, 463 genes. Clique em uma figura para ampliá-la.", "resultados.html", outro, S)
    figuras([("", Z + "05_figuras"), ("R_", Z + "05_figuras/pipeline_R_figuras")], pl)
    C = Z
    M = [
        sec("visao", "Visão geral", P("O estudo pergunta quais genes acompanham a histologia e a sobrevida e se eles melhoram a predição de óbito em 3 anos. São cinco etapas, com semente aleatória 42:"),
            f"<ol><li>{cod(C + '01_pipeline_R/cesc_pipeline.R')} (R 4.6.2): controle de qualidade, expressão diferencial, sobrevida, LASSO-Cox e mutações.</li><li>{cod(C + '02_analises_complementares/analise_complementar.py')}: estágio e tratamento.</li>"
            f"<li>{cod(C + '03_benchmark_ml/benchmark.py')}: comparação de algoritmos.</li><li>{cod(C + '04_treino_e_exportacao/treina_exporta.py')}: modelos do painel.</li><li>{cod(C + '05_figuras/gera_figuras.py')}: figuras e tabelas.</li></ol>",
            P("A etapa 1 foi refeita em Python, só como conferência: os HRs diferem em menos de 0,0001 e os genes diferenciais são os mesmos.")),
        sec("dados", "Pacientes e dados", P("Dados clínicos e RNA-seq: cBioPortal, estudo <code>cesc_tcga_pan_can_atlas_2018</code>, com MD5 conferido. Mutações: API do GDC."), tab(["Etapa", "Pacientes"], [[E(r["etapa"]), r["n_restante"]] for r in L["fl"]], "<b>Seleção das pacientes</b>"),
            UL("<b>Genes:</b> o painel de 489 genes do METABRIC, casado pelo identificador Entrez. Ficaram os 463 expressos (RSEM &gt; 1) em ao menos 20% das amostras. O painel foi montado para mama: genes próprios do câncer cervical e o tipo de HPV não entram.",
               "<b>Expressão:</b> log2(RSEM + 1), depois padronizada em z-score na própria coorte. Isso usa todas as pacientes, inclusive as de teste, mas não usa o desfecho.",
               "<b>“Não avaliado”</b> (linfonodo, grau) é uma categoria própria, e não um valor presumido normal.", "<b>Desfechos:</b> sobrevida global, óbito por câncer, sobrevida livre de progressão e óbito em 3 anos.")),
        sec("horizonte", "Horizonte de 3 anos e censura", P("O seguimento mediano é de 30 meses, e só 14 pacientes chegam a 10 anos. O horizonte de 36 meses foi fixado por esse motivo, antes de calcular qualquer AUC.",
            "Das 276 pacientes, 139 têm o desfecho em 3 anos conhecido; as outras 137 saíram do acompanhamento antes, vivas. Ignorá-las superestimaria o risco. A calibração e o Brier usam <b>pesos pelo inverso da probabilidade de censura (IPCW)</b>:"),
            '<p class="formula">w<sub>i</sub> = 1 / G(min(t<sub>i</sub>, 36))&nbsp;&nbsp;&nbsp;G = Kaplan-Meier da censura</p>', P("O método supõe que a saída do estudo não depende do risco.")),
        sec("descritiva", "Comparação clínica entre histologias", P("Variáveis categóricas: teste exato de Fisher. Idade: Mann-Whitney. Correção de Benjamini-Hochberg.")),
        sec("fdr", "Correção para múltiplos testes", FDR),
        sec("limma", "Expressão diferencial", P("Um modelo linear por gene (<b>limma</b>), em log2(RSEM + 1), compara adenocarcinoma e escamoso, com variâncias estabilizadas por Bayes empírico (tendência média-variância, versão robusta). Usa-se log2, e não o z-score, para preservar a relação entre média e variância.",
            "Um gene é diferencial com FDR &lt; 0,01 <b>e</b> diferença de pelo menos 0,5 desvio-padrão.")),
        sec("rf", "Classificação da histologia", P("Como 84% dos tumores são escamosos, a medida principal é a <b>acurácia balanceada</b>, a média dos acertos nas duas classes. O Random Forest (1.000 árvores) sorteia o mesmo número de cada classe. Oito classificadores e uma referência são comparados em 5 dobras repetidas 3 vezes, com o teste de Nadeau-Bengio.")),
        sec("cox", "Sobrevida gene a gene", COX, P(f"Para os 20 genes de menor p, os resíduos de Schoenfeld testam se o efeito é constante no tempo ({viol} dos 20 violam o pressuposto). Eles também são ajustados por idade, FIGO, linfonodo e histologia. A correção desse ajuste considera só os 20, já escolhidos pelo p, e é otimista.")),
        sec("km", "Curvas de sobrevida", P("Estimador de <b>Kaplan-Meier</b> e teste de <b>log-rank</b>. Nos genes, o corte é a mediana. Como os quatro genes foram escolhidos pelo menor p, o p dessas curvas é otimista.")),
        sec("lasso", "Assinatura multigênica", P("O <b>LASSO-Cox</b> ajusta todos os genes juntos e zera os menos úteis, com a penalidade escolhida em 10 dobras. A avaliação usa <b>25 partições</b> 70/30, estratificadas por histologia e óbito; em cada uma, a seleção de genes é refeita só no treino.",
            "O <b>C-index</b> é a proporção de pares em que a paciente de maior risco previsto morre antes (0,5 = acaso). As partições se sobrepõem, e o teste t corrigido de <b>Nadeau-Bengio</b> leva isso em conta.")),
        sec("mut", "Mutações", P("De 30 genes condutores, são testados os mutados em pelo menos 3% das pacientes: Fisher exato para a histologia e Cox univariado para a sobrevida, com Benjamini-Hochberg.")),
        sec("tratamento", "Estágio e interação com tratamento", P("Por estágio, o Cox é refeito em I, II e III–IV. Para o tratamento, um Cox inclui gene, tratamento e o produto dos dois, ajustado por idade e FIGO.",
            "O tratamento não foi aleatorizado, e só quem viveu o bastante pôde recebê-lo (viés de tempo imortal). Os resultados servem para gerar hipóteses.")),
        sec("algoritmos", "Os 16 modelos do painel", P("Três conjuntos de variáveis (8 clínicas, 463 genes e os dois juntos) são combinados com seis algoritmos:"), ALGOS),
        sec("validacao", "Validação cruzada aninhada", ANINHADA, AUCTXT, P("As AUCs de dois modelos nas mesmas pacientes são comparadas pelo teste de DeLong pareado, sem correção para múltiplas comparações.")),
        sec("calibracao", "Calibração", P("Com 52 óbitos, usa-se a calibração de <b>Platt</b>, de apenas dois parâmetros, ponderada por IPCW:"), '<p class="formula">p calibrado = 1 / (1 + exp(−(a · logit(p) + b)))</p>',
            P("Se a inclinação <i>a</i> for zero ou negativa, o modelo não tem sinal, e o painel mostra o risco médio da coorte. O Brier calibrado é medido em dobras que não entraram no ajuste. Já a curva de calibração e os terços usam as mesmas predições fora da amostra do ajuste final, e são um pouco otimistas.")),
        sec("grupos", "Confiabilidade por grupo e terços de risco", P("Para cada modelo, a AUC é calculada por histologia e estágio, com 1.500 reamostragens (bootstrap). São exigidos 10 óbitos e 10 sobreviventes; abaixo disso o painel informa “insuficiente”. Se o intervalo inclui 0,5, o grupo é marcado como não confiável.")),
        sec("simples", "Modo simples (10 genes)", P("Regressão logística com 5 genes de risco e 5 protetores. A AUC mostrada refaz a escolha dos genes em cada dobra: 0,635 (IC 95% 0,539–0,731). Com a lista já escolhida, seria 0,762, valor enganoso.",
            "A penalidade foi fixada em C = 0,1 depois de uma primeira versão, com busca em cada dobra (AUC 0,601), ter produzido uma escala de risco quase constante. É uma decisão tomada após ver o resultado.")),
        sec("inferencia", "Cálculo no navegador", JS),
        comparacao(),
        sec("limites", "Limitações", UL("Coorte pequena: 68 óbitos no total e 10 em adenocarcinoma.", "Sem validação em outra coorte.", "Escolher o melhor de 16 modelos é otimista.", "Painel de genes desenhado para câncer de mama; sem informação de HPV.", "Seguimento curto e muita censura.", "Estudo observacional: associação não é causa.")),
    ]
    pagina(os.path.join(pl, "metodologia.html"), css, "TCGA-CESC", "Metodologia estatística", "Como cada número do painel foi obtido, com os limites de cada método.", "metodologia.html", outro2, M)


metabric()
cesc()
print("OK-PAGINAS")
