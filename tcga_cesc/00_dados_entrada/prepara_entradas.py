#!/usr/bin/env python3
"""Etapa 0 — monta as duas entradas derivadas (ja versionadas; so rode para refaze-las):
   painel_489_genes.csv        painel METABRIC com Entrez ID
   mutacoes_gdc_TCGA-CESC.csv  mutacoes nao sinonimas em genes condutores (API do GDC)

Uso: python prepara_entradas.py <caminho de G05_nomes_genes_mygene.csv do repositorio METABRIC>
"""
import json
import os
import sys
import urllib.request

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import comum as c

# simbolos atualizados depois do congelamento do TCGA: gene -> (Entrez, simbolo antigo esperado)
ANTIGOS = {"rad51d": (5892, "RAD51L3"), "cxcl8": (3576, "IL8"), "izumo1r": (390243, "FOLR4"),
           "kmt2c": (58508, "MLL3"), "kmt2d": (8085, "MLL2"), "tubb4a": (10382, "TUBB4"),
           "tubb4b": (10383, "TUBB2C"), "adgra2": (25960, "GPR124"), "afdn": (4301, "MLLT4"),
           "agmo": (392636, "TMEM195"), "large1": (9215, "LARGE"), "ackr3": (57007, "CXCR7"),
           "ugt2b17": (7367, "UGT2B17")}
# condutores descritos no artigo do TCGA de cancer cervical (Nature 2017) + supressores do painel
GENES_MUT = ["PIK3CA", "EP300", "FBXW7", "PTEN", "HLA-A", "HLA-B", "NFE2L2", "ARID1A", "KRAS", "MAPK1",
             "ERBB3", "ERBB2", "CASP8", "TGFBR2", "SHKBP1", "TP53", "STK11", "KMT2C", "KMT2D", "CREBBP",
             "RB1", "NF1", "BRCA1", "BRCA2", "NOTCH1", "FAT1", "SMAD4", "CTNNB1", "LATS1", "B2M"]
NAO_SINONIMAS = {"missense_variant", "stop_gained", "frameshift_variant", "splice_acceptor_variant",
                 "splice_donor_variant", "inframe_deletion", "inframe_insertion", "start_lost", "stop_lost",
                 "protein_altering_variant"}


def painel(g05):
    n = pd.read_csv(g05).rename(columns={"gene_metabric": "gene"})
    e = pd.read_csv(os.path.join(c.DADOS, "data_mrna_seq_v2_rsem.txt"), sep="\t",
                    usecols=["Hugo_Symbol", "Entrez_Gene_Id"])
    e["s"] = e.Hugo_Symbol.str.lower()
    unico = e.dropna(subset=["s"]).drop_duplicates(["s", "Entrez_Gene_Id"])
    mapa = unico[~unico.s.duplicated(keep=False)].set_index("s").Entrez_Gene_Id
    por_id = e.set_index("Entrez_Gene_Id").Hugo_Symbol
    n["entrez"] = [ANTIGOS[g][0] if g in ANTIGOS else mapa.get(g) for g in n.gene]
    for g, (i, s) in ANTIGOS.items():
        print(f"  {g}: Entrez {i} no TCGA = {por_id.get(i, 'AUSENTE')} (esperado {s})")
    print("sem correspondencia:", list(n[n.entrez.isna()].gene))
    n["entrez"] = n.entrez.astype("Int64")
    n[["gene", "simbolo_oficial", "entrez", "nome"]].to_csv(os.path.join(c.DADOS, "painel_489_genes.csv"), index=False)


def gdc(endpoint, corpo):
    r = urllib.request.Request("https://api.gdc.cancer.gov/" + endpoint, json.dumps(corpo).encode(),
                               {"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(r, timeout=90))["data"]


def mutacoes():
    igual = lambda f, v: {"op": "in", "content": {"field": f, "value": v}}
    casos = gdc("cases", {"size": 1000, "fields": "submitter_id", "filters": {"op": "and", "content": [
        igual("project.project_id", ["TCGA-CESC"]), igual("files.data_type", ["Masked Somatic Mutation"])]}})
    ids = sorted(h["submitter_id"] for h in casos["hits"])
    assert len(ids) == casos["pagination"]["total"]
    t = "ssm.consequence.transcript."
    r = gdc("ssm_occurrences", {"size": 10000, "fields": ",".join(
        ["case.submitter_id", t + "gene.symbol", t + "is_canonical", t + "consequence_type"]),
        "filters": {"op": "and", "content": [igual("case.project.project_id", ["TCGA-CESC"]),
                                             igual(t + "gene.symbol", GENES_MUT)]}})
    assert len(r["hits"]) == r["pagination"]["total"]
    m = pd.DataFrame(0, index=pd.Index(ids, name="PATIENT_ID"), columns=GENES_MUT)
    for h in r["hits"]:
        for q in h["ssm"]["consequence"]:
            x = q["transcript"]
            if x.get("is_canonical") and x["gene"]["symbol"] in GENES_MUT and x["consequence_type"] in NAO_SINONIMAS:
                m.loc[h["case"]["submitter_id"], x["gene"]["symbol"]] = 1
    m.to_csv(os.path.join(c.DADOS, "mutacoes_gdc_TCGA-CESC.csv"))
    print(len(ids), "pacientes sequenciadas;", (m.mean() * 100).round(1).sort_values(ascending=False).head(10).to_dict())


if __name__ == "__main__":
    c.garante_dados()
    painel(sys.argv[1])
    mutacoes()
