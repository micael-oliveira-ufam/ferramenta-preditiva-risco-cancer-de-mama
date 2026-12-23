#!/usr/bin/env Rscript
# =============================================================================
# PIPELINE TCGA-CESC — genes associados à histologia e ao prognóstico no câncer
# do colo do útero. Adaptação do metabric_pipeline.R (mesmos módulos e numeração
# de tabelas/figuras).
#
# Dados: cBioPortal, estudo cesc_tcga_pan_can_atlas_2018 (RNA-seq RSEM) e
#        mutações do GDC (mutacoes_gdc_TCGA-CESC.csv, já incluído).
# Uso:   Rscript cesc_pipeline.R          (CESC_NREP=3 para um teste rápido)
#
# O que muda em relação ao METABRIC, e por quê:
#  - subtipo PAM50 -> histologia (escamoso x adenocarcinoma): PAM50 é de mama;
#  - grau/tamanho/NPI -> estágio FIGO, linfonodo e grau;
#  - limma em log2(RSEM+1): o z-score da própria coorte tem média zero em todos
#    os genes, o que inutilizaria a tendência média-variância (trend = TRUE);
#  - Random Forest com sorteio balanceado: 84% dos tumores são escamosos;
#  - validação repetida em lambda.min: com ~48 óbitos no treino, lambda.1se
#    quase sempre devolve um modelo vazio;
#  - teste pareado corrigido (Nadeau-Bengio) ao lado do Wilcoxon, porque as 25
#    partições se sobrepõem e o Wilcoxon as trata como independentes.
# =============================================================================

## MÓDULO 0 — AMBIENTE ---------------------------------------------------------
t_inicio <- Sys.time()
options(stringsAsFactors = FALSE, scipen = 6, timeout = max(900, getOption("timeout")))
msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
DIR <- if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg[1]))) else getwd()
RAIZ      <- normalizePath(file.path(DIR, ".."), winslash = "/")
DIR_DADOS <- file.path(RAIZ, "00_dados_entrada")
DIR_TAB   <- file.path(RAIZ, "08_resultados_brutos", "pipeline_R_tabelas")
DIR_FIG   <- file.path(RAIZ, "05_figuras", "pipeline_R_figuras")
for (p in c(DIR_DADOS, DIR_TAB, DIR_FIG)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

PKGS_CRAN <- c("data.table", "dplyr", "tidyr", "purrr", "forcats", "survival", "survminer",
               "glmnet", "randomForest", "ggplot2", "ggrepel", "RColorBrewer",
               "viridis", "pheatmap", "patchwork", "cowplot", "statmod")
falta <- PKGS_CRAN[!vapply(PKGS_CRAN, requireNamespace, logical(1), quietly = TRUE)]
if (length(falta)) install.packages(falta, repos = "https://cloud.r-project.org")
if (!requireNamespace("limma", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("limma", ask = FALSE, update = FALSE)
}
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(purrr); library(forcats)
  library(limma); library(survival); library(survminer); library(glmnet); library(randomForest)
  library(ggplot2); library(ggrepel); library(RColorBrewer)
  library(viridis); library(pheatmap); library(patchwork); library(cowplot)
})
set.seed(42)
PAR <- list(fdr_de = 0.01, lfc_de = 0.50, fdr_cox = 0.05, prop_treino = 0.70, n_arvores = 1000,
            n_folds_cv = 10, freq_min_mut = 0.03, horizonte = 36, n_proc = 8)
N_REP <- as.integer(Sys.getenv("CESC_NREP", unset = "25"))
VERM <- "#D7263D"; AZUL <- "#1B98E0"

salvar_tab <- function(x, nome) { fwrite(as.data.frame(x), file.path(DIR_TAB, paste0(nome, ".csv"))); invisible(x) }
salvar_fig <- function(p, nome, w = 9, h = 6)
  ggsave(file.path(DIR_FIG, paste0(nome, ".png")), p, width = w, height = h, dpi = 150, bg = "white")

## MÓDULO 1 — AQUISIÇÃO E INTEGRIDADE ------------------------------------------
URL <- paste0("https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/",
              "cesc_tcga_pan_can_atlas_2018/")
MD5 <- c(data_clinical_patient.txt   = "21ff9491741b931bde8e225456fdc906",
         data_clinical_sample.txt    = "73b72e8bc17c1f306b7c25853451e3d9",
         data_mrna_seq_v2_rsem.txt   = "179d45cbbd9fb7c579a3b54f1f2379cc",
         data_timeline_status.txt    = "32669fc463701303e1c26c16389afbd7",
         data_timeline_treatment.txt = "907adab93ab1d7e429356f0031937f8e")
for (f in names(MD5)) {
  alvo <- file.path(DIR_DADOS, f)
  if (!file.exists(alvo)) { msg("Baixando ", f); download.file(paste0(URL, f), alvo, mode = "wb", quiet = TRUE) }
  if (unname(tools::md5sum(alvo)) != MD5[[f]]) stop("MD5 divergente em ", f)
}
le <- function(f, ...) as.data.frame(fread(file.path(DIR_DADOS, f), sep = "\t", quote = "",
                                           na.strings = c("", "NA"), showProgress = FALSE, ...))
pac <- le("data_clinical_patient.txt", skip = "PATIENT_ID\t")
amo <- le("data_clinical_sample.txt",  skip = "PATIENT_ID\t")
sta <- le("data_timeline_status.txt");  trt <- le("data_timeline_treatment.txt")
painel <- fread(file.path(DIR_DADOS, "painel_489_genes.csv"))
rna <- le("data_mrna_seq_v2_rsem.txt")
stopifnot(!anyDuplicated(pac$PATIENT_ID), !anyDuplicated(amo$PATIENT_ID), nrow(painel) == 489)
salvar_tab(data.frame(arquivo = names(MD5), md5 = unname(MD5), confere = TRUE), "T01_integridade_dados")

## MÓDULO 2 — QC E PRÉ-PROCESSAMENTO -------------------------------------------
dt <- inner_join(pac, amo, by = "PATIENT_ID")
est <- sta %>% filter(!is.na(CLINICAL_STAGE)) %>% distinct(PATIENT_ID, CLINICAL_STAGE)
stopifnot(!anyDuplicated(est$PATIENT_ID))
rom <- regmatches(toupper(est$CLINICAL_STAGE), regexpr("(IV|III|II|I)(?=[ABC0-9]*$)", toupper(est$CLINICAL_STAGE), perl = TRUE))
stopifnot(length(rom) == nrow(est))
dt$estagio_figo <- unname(c(I = 1, II = 2, III = 3, IV = 4)[rom[match(dt$PATIENT_ID, est$PATIENT_ID)]])
dt$estagio <- factor(c("I", "II", "III-IV", "III-IV")[dt$estagio_figo], levels = c("I", "II", "III-IV"))
dt$subtipo <- factor(ifelse(dt$CANCER_TYPE_DETAILED == "Cervical Squamous Cell Carcinoma",
                            "Escamoso", "Adenocarcinoma"), levels = c("Adenocarcinoma", "Escamoso"))
stopifnot(all(is.na(dt$SUBTYPE) | (dt$SUBTYPE == "CESC_SquamousCarcinoma") == (dt$subtipo == "Escamoso")))
dt$idade  <- as.numeric(dt$AGE)
dt$grau   <- factor(c(G1 = "G1", G2 = "G2", G3 = "G3", G4 = "G3")[dt$GRADE])
dt$ln_pos <- factor(c(N0 = "N0", N1 = "N+")[dt$PATH_N_STAGE], levels = c("N0", "N+"))
dt$ln3    <- fct_na_value_to_level(dt$ln_pos, "Não avaliado")
dt$os_meses   <- as.numeric(dt$OS_MONTHS);  dt$os_evento  <- as.integer(substr(dt$OS_STATUS, 1, 1))
dt$dss_evento <- as.integer(substr(dt$DSS_STATUS, 1, 1))
dt$pfs_meses  <- as.numeric(dt$PFS_MONTHS); dt$pfs_evento <- as.integer(substr(dt$PFS_STATUS, 1, 1))
dt$radio  <- dt$PATIENT_ID %in% trt$PATIENT_ID[which(trt$TREATMENT_TYPE == "Radiation Therapy")]
dt$quimio <- dt$PATIENT_ID %in% trt$PATIENT_ID[which(trt$TREATMENT_TYPE == "Chemotherapy")]
salvar_tab(as.data.frame.matrix(table(dt$OS_STATUS, dt$DSS_STATUS, useNA = "ifany")), "T02_auditoria_codificacao_evento")

exc <- data.frame(etapa = "Pacientes no estudo", n_restante = nrow(dt))
filtra <- function(d, ok, etapa) { d <- d[which(ok), ]; exc <<- rbind(exc, data.frame(etapa = etapa, n_restante = nrow(d))); d }
dt <- filtra(dt, dt$SAMPLE_ID %in% names(rna), "Com RNA-seq do tumor primário")
dt <- filtra(dt, dt$os_meses > 0, "Com seguimento > 0")
dt <- filtra(dt, !is.na(dt$estagio_figo) & !is.na(dt$idade), "Com estágio FIGO e idade")
salvar_tab(exc, "T03_fluxograma_exclusoes"); print(exc)

# expressão: painel casado por Entrez ID (13 genes têm símbolo antigo no TCGA)
rna <- rna[rna$Entrez_Gene_Id %in% painel$entrez & !duplicated(rna$Entrez_Gene_Id), ]
LOG <- log2(pmax(as.matrix(rna[, dt$SAMPLE_ID]), 0) + 1)
rownames(LOG) <- painel$gene[match(rna$Entrez_Gene_Id, painel$entrez)]
LOG <- LOG[intersect(painel$gene, rownames(LOG)), ]
LOG <- LOG[rowMeans(LOG > 1) >= 0.20, ]                      # expresso em ao menos 20% das amostras
dp  <- sqrt(rowMeans((LOG - rowMeans(LOG))^2))
EXPR <- (LOG - rowMeans(LOG)) / dp
salvar_tab(data.frame(gene = rownames(LOG), media_log2 = rowMeans(LOG), dp_log2 = dp), "T04_qc_expressao_por_gene")
salvar_tab(data.frame(gene = setdiff(painel$gene, rownames(LOG))), "T04b_genes_nao_avaliaveis")
msg("MÓDULO 2 — coorte: ", nrow(dt), " pacientes | ", sum(dt$os_evento), " óbitos | ", nrow(EXPR), " genes")

## MÓDULO 3 — CLÍNICA POR HISTOLOGIA -------------------------------------------
sobrev <- function(t, e, m) round(100 * summary(survfit(Surv(t, e) ~ 1), times = m, extend = TRUE)$surv, 1)
resume <- function(d) d %>% summarise(
  n = n(), obitos = sum(os_evento), idade_mediana = median(idade),
  perc_FIGO_I = 100 * mean(estagio == "I"), perc_FIGO_II = 100 * mean(estagio == "II"),
  perc_FIGO_III_IV = 100 * mean(estagio == "III-IV"),
  perc_N_positivo_entre_avaliadas = 100 * mean(ln_pos == "N+", na.rm = TRUE),
  perc_G3_entre_avaliadas = 100 * mean(grau == "G3", na.rm = TRUE),
  perc_radioterapia = 100 * mean(radio), perc_quimioterapia = 100 * mean(quimio),
  sobrevida_3a_KM = sobrev(os_meses, os_evento, 36), sobrevida_5a_KM = sobrev(os_meses, os_evento, 60), .groups = "drop")
tab_hist <- bind_rows(resume(group_by(dt, subtipo)) %>% mutate(subtipo = as.character(subtipo)),
                      resume(dt) %>% mutate(subtipo = "Total"))
salvar_tab(tab_hist, "T05_caracteristicas_clinicas_por_histologia"); print(as.data.frame(tab_hist), digits = 3)
testes <- bind_rows(
  map_dfr(c("estagio", "grau", "ln_pos", "radio", "quimio"), function(v)
    data.frame(variavel = v, teste = "Exato de Fisher", valor_p = fisher.test(table(dt[[v]], dt$subtipo), workspace = 2e7)$p.value)),
  data.frame(variavel = "idade", teste = "Mann-Whitney", valor_p = wilcox.test(idade ~ subtipo, dt)$p.value))
testes$valor_p_fdr <- p.adjust(testes$valor_p, "BH"); salvar_tab(testes, "T06_testes_associacao_clinica_histologia")
t2 <- tab_hist[1:2, ]
salvar_fig(
  ggplot(t2, aes(subtipo, n, fill = subtipo)) + geom_col() + geom_text(aes(label = n), vjust = -.3) +
    labs(title = "A. Distribuição por histologia", x = NULL, y = "Pacientes (n)") +
  ggplot(dplyr::count(dt, subtipo, estagio), aes(subtipo, n, fill = estagio)) + geom_col(position = "fill") +
    scale_fill_brewer(palette = "OrRd", name = "FIGO") + labs(title = "B. Estágio FIGO", x = NULL, y = "Proporção") &
    theme_cowplot(10), "F01_distribuicao_histologia", 10, 4.5)

## MÓDULO 4 — EXPRESSÃO DIFERENCIAL (limma) ------------------------------------
design <- model.matrix(~ 0 + subtipo, dt); colnames(design) <- levels(dt$subtipo)
fit2 <- eBayes(contrasts.fit(lmFit(LOG, design), makeContrasts(Adenocarcinoma - Escamoso, levels = design)),
               trend = TRUE, robust = TRUE)
tt <- topTable(fit2, number = Inf, sort.by = "P")
de <- data.frame(gene = rownames(tt), log2FC = tt$logFC, diff_z = tt$logFC / dp[rownames(tt)], media_expr = tt$AveExpr,
                 estatistica_t = tt$t, valor_p = tt$P.Value, fdr = tt$adj.P.Val, B = tt$B)
de$maior_em <- ifelse(de$diff_z > 0, "Adenocarcinoma", "Escamoso")
de$significativo <- de$fdr < PAR$fdr_de & abs(de$diff_z) >= PAR$lfc_de
salvar_tab(de, "T07_expressao_diferencial_adeno_vs_escamoso")
salvar_tab(dplyr::count(dplyr::filter(de, significativo), maior_em, name = "genes"), "T08_resumo_expressao_diferencial")
salvar_fig(ggplot(de, aes(log2FC, -log10(valor_p))) +
  geom_point(aes(color = ifelse(significativo, paste("Maior em", maior_em), "Não significativo")), size = 1.3, alpha = .7) +
  geom_text_repel(data = head(de, 18), aes(label = toupper(gene)), size = 2.7, max.overlaps = 30) +
  scale_color_manual(values = c("Maior em Adenocarcinoma" = VERM, "Maior em Escamoso" = AZUL, "Não significativo" = "grey75"), name = NULL) +
  labs(title = "Expressão diferencial por histologia (limma-trend)", x = "log2 FC (adenocarcinoma − escamoso)", y = "−log10(p)") +
  theme_cowplot(10) + theme(legend.position = "bottom"), "F02_volcano_histologia", 7.5, 6)
g_hm <- head(de$gene[de$significativo], 40); ord <- order(dt$subtipo, EXPR[g_hm[1], ])
png(file.path(DIR_FIG, "F03_heatmap_genes_discriminantes.png"), 1700, 1500, res = 170)
m_hm <- pmin(pmax(EXPR[g_hm, ord], -2.5), 2.5); colnames(m_hm) <- dt$PATIENT_ID[ord]
pheatmap(m_hm, cluster_cols = FALSE, show_colnames = FALSE, fontsize_row = 6, labels_row = toupper(g_hm), border_color = NA,
         annotation_col = data.frame(Histologia = dt$subtipo[ord], row.names = dt$PATIENT_ID[ord]),
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)); invisible(dev.off())
msg("MÓDULO 4 — ", sum(de$significativo), " genes diferenciais entre histologias")

## MÓDULO 5 — RANDOM FOREST -----------------------------------------------------
set.seed(42); nmin <- min(table(dt$subtipo))
rf <- randomForest(t(EXPR), dt$subtipo, ntree = PAR$n_arvores, importance = TRUE, sampsize = c(nmin, nmin), strata = dt$subtipo)
conf <- as.data.frame.matrix(rf$confusion); salvar_tab(cbind(histologia_real = rownames(conf), conf), "T10_randomforest_matriz_confusao")
imp <- data.frame(gene = rownames(rf$importance), importance(rf)[, c("MeanDecreaseAccuracy", "MeanDecreaseGini")])
imp <- imp[order(-imp$MeanDecreaseGini), ]; imp$posicao <- seq_len(nrow(imp)); salvar_tab(imp, "T11_randomforest_importancia_genes")
erro_oob <- unname(100 * rf$err.rate[PAR$n_arvores, "OOB"]); bal <- 100 * (1 - mean(conf$class.error))
msg("MÓDULO 5 — erro OOB ", round(erro_oob, 1), "% | acurácia balanceada ", round(bal, 1), "%")
salvar_fig(ggplot(head(imp, 25), aes(MeanDecreaseGini, fct_reorder(toupper(gene), MeanDecreaseGini))) + geom_col(fill = AZUL) +
  labs(title = "Top 25 genes discriminantes de histologia (Random Forest)", x = "Queda média do índice de Gini", y = NULL) +
  theme_cowplot(10), "F04_importancia_randomforest", 7, 6.5)

## MÓDULO 6 — COX UNIVARIADO ----------------------------------------------------
linha_cox <- function(m, k = 1) { s <- summary(m)
  data.frame(HR = s$conf.int[k, 1], IC95_inf = s$conf.int[k, 3], IC95_sup = s$conf.int[k, 4],
             z = s$coefficients[k, "z"], valor_p = s$coefficients[k, "Pr(>|z|)"], n = s$n, eventos = s$nevent, row.names = NULL) }
cox_univar <- function(tempo, evento) {
  r <- map_dfr(rownames(EXPR), function(g) cbind(gene = g, linha_cox(coxph(Surv(tempo, evento) ~ EXPR[g, ]))))
  r$fdr <- p.adjust(r$valor_p, "BH"); r[order(r$valor_p), ] }
cox_os  <- salvar_tab(cox_univar(dt$os_meses, dt$os_evento),   "T12_cox_univariado_OS_todos_genes")
cox_dss <- salvar_tab(cox_univar(dt$os_meses, dt$dss_evento),  "T13_cox_univariado_DSS_todos_genes")
pfs <- ifelse(dt$pfs_meses > 0, dt$pfs_meses, NA)
cox_pfs <- salvar_tab(cox_univar(pfs, dt$pfs_evento), "T13b_cox_univariado_PFS_todos_genes")
for (k in c("cox_os", "cox_dss", "cox_pfs")) { r <- get(k)
  msg("MÓDULO 6 — ", k, ": n=", r$n[1], " eventos=", r$eventos[1], " | FDR<0,05: ", sum(r$fdr < .05), " | FDR<0,10: ", sum(r$fdr < .10)) }
top20 <- head(cox_os$gene, 20)
salvar_tab(map_dfr(top20, function(g) { z <- cox.zph(coxph(Surv(os_meses, os_evento) ~ EXPR[g, ], dt))$table
  data.frame(gene = g, p_zph = z[1, "p"], pressuposto = ifelse(z[1, "p"] > .05, "Atendido", "Violado")) }), "T14_teste_riscos_proporcionais_top20")
aj <- map_dfr(top20, function(g) cbind(gene = g, linha_cox(coxph(Surv(os_meses, os_evento) ~ EXPR[g, ] + idade + estagio_figo + ln3 + subtipo, dt))))
aj$fdr_entre_20 <- p.adjust(aj$valor_p, "BH"); salvar_tab(aj, "T15_cox_multivariado_ajustado_top20")
mc <- coxph(Surv(os_meses, os_evento) ~ idade + estagio_figo + ln3 + subtipo, dt)
clin <- cbind(termo = names(coef(mc)), linha_cox(mc, seq_along(coef(mc)))); salvar_tab(clin, "T15b_cox_clinico_multivariado"); print(clin, digits = 3)
fp <- head(cox_os, 25)
salvar_fig(ggplot(fp, aes(HR, fct_reorder(toupper(gene), HR), color = ifelse(HR > 1, "Pior sobrevida", "Melhor sobrevida"))) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey40") + geom_errorbar(aes(xmin = IC95_inf, xmax = IC95_sup), width = .25, orientation = "y") +
  geom_point(aes(shape = fdr < .05), size = 2.6) + scale_x_continuous(trans = "log2") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "FDR < 0,05") +
  scale_color_manual(values = c("Pior sobrevida" = VERM, "Melhor sobrevida" = AZUL), name = NULL) +
  labs(title = "Os 25 genes de menor p na sobrevida global (Cox univariado)", subtitle = "HR por +1 desvio-padrão; círculo vazio = não resiste à correção para múltiplos testes",
       x = "Hazard ratio (escala log2)", y = NULL) + theme_cowplot(10) + theme(legend.position = "bottom"), "F05_forest_cox_univariado_OS", 8.5, 7.5)

## MÓDULO 7 — KAPLAN-MEIER ------------------------------------------------------
p_lr <- function(f, d) { s <- survdiff(f, d); pchisq(s$chisq, length(s$n) - 1, lower.tail = FALSE) }
curva <- function(f, d, tit, labs, pal) ggsurvplot(surv_fit(f, data = d), data = d, pval = TRUE, risk.table = TRUE, xlim = c(0, 120),
  break.time.by = 24, palette = pal, legend.title = "", legend.labs = labs, title = tit, xlab = "Tempo (meses)", ylab = "Sobrevida global",
  risk.table.height = .28, ggtheme = theme_cowplot(10))
lr <- c(histologia = p_lr(Surv(os_meses, os_evento) ~ subtipo, dt), estagio = p_lr(Surv(os_meses, os_evento) ~ estagio, dt))
salvar_tab(data.frame(comparacao = names(lr), p_logrank = lr), "T16_logrank_histologia_estagio")
for (k in 1:2) {
  g <- if (k == 1) curva(Surv(os_meses, os_evento) ~ subtipo, dt, "Sobrevida global por histologia", levels(dt$subtipo), c("#F2A65A", AZUL))
       else curva(Surv(os_meses, os_evento) ~ estagio, dt, "Sobrevida global por estágio FIGO", levels(dt$estagio), c("#2E933C", "#F2A65A", VERM))
  png(file.path(DIR_FIG, c("F06_km_histologia.png", "F06b_km_estagio.png")[k]), 1500, 1300, res = 170); print(g); invisible(dev.off()) }
kms <- lapply(top20[1:4], function(g) { d <- transform(dt, grp = factor(ifelse(EXPR[g, ] > median(EXPR[g, ]), "Alta", "Baixa"), levels = c("Baixa", "Alta")))
  list(p = curva(Surv(os_meses, os_evento) ~ grp, d, toupper(g), c("Baixa", "Alta"), c(AZUL, VERM))$plot,
       t = data.frame(gene = g, valor_p_logrank = p_lr(Surv(os_meses, os_evento) ~ grp, d))) })
salvar_fig(wrap_plots(lapply(kms, `[[`, "p"), ncol = 2), "F07_km_top4_genes", 10, 8); salvar_tab(map_dfr(kms, "t"), "T17_logrank_top4_genes")

## MÓDULO 8 — LASSO-COX (coorte inteira) ----------------------------------------
X <- t(EXPR); y <- Surv(dt$os_meses, dt$os_evento)
set.seed(42); cvfit <- cv.glmnet(X, y, family = "cox", nfolds = PAR$n_folds_cv)
cf <- as.matrix(coef(cvfit, s = "lambda.min"))[, 1]
ass <- data.frame(gene = names(cf)[cf != 0], coeficiente = cf[cf != 0]); ass$HR_por_DP <- exp(ass$coeficiente)
ass <- ass[order(-abs(ass$coeficiente)), ]; salvar_tab(ass, "T19_assinatura_lasso_cox_coeficientes")
msg("MÓDULO 8 — assinatura na coorte inteira: ", nrow(ass), " genes (lambda.min)")

## MÓDULO 8b — VALIDAÇÃO REPETIDA (partições 70/30) ------------------------------
base <- dt[, c("os_meses", "os_evento", "idade", "estagio_figo", "ln3", "subtipo")]
estrato <- interaction(dt$subtipo, dt$os_evento, drop = TRUE)
repete <- function(r) {
  library(survival); library(glmnet); set.seed(1000 + r)
  itr <- sort(unlist(lapply(split(seq_len(nrow(base)), estrato), function(i) sample(i, max(1, floor(prop * length(i)))))))
  cvr <- cv.glmnet(X[itr, ], Surv(base$os_meses[itr], base$os_evento[itr]), family = "cox", nfolds = nf)
  sel <- as.matrix(coef(cvr, s = "lambda.min"))[, 1] != 0
  d <- base; d$escore <- as.numeric(predict(cvr, X, s = "lambda.min"))
  C <- function(lp) unname(concordance(Surv(os_meses, os_evento) ~ lp, d[-itr, ], reverse = TRUE)$concordance)
  f0 <- Surv(os_meses, os_evento) ~ idade + estagio_figo + ln3 + subtipo
  cl <- C(predict(coxph(f0, d[itr, ]), d[-itr, ], type = "lp"))
  if (!any(sel)) return(list(perf = data.frame(rep = r, n_genes = 0, C_gene = .5, C_clinico = cl, C_combinado = cl), sel = sel))
  list(perf = data.frame(rep = r, n_genes = sum(sel), C_gene = C(d$escore[-itr]), C_clinico = cl,
       C_combinado = C(predict(coxph(update(f0, ~ . + escore), d[itr, ]), d[-itr, ], type = "lp"))), sel = sel) }
prop <- PAR$prop_treino; nf <- PAR$n_folds_cv
cl <- parallel::makeCluster(PAR$n_proc); parallel::clusterExport(cl, c("X", "base", "estrato", "prop", "nf"))
res <- parallel::parLapplyLB(cl, seq_len(N_REP), repete); parallel::stopCluster(cl)
perf <- map_dfr(res, "perf"); salvar_tab(perf, "T29_validacao_repetida_25_particoes")
cs <- c("C_gene", "C_clinico", "C_combinado")
resumo <- data.frame(modelo = c("Assinatura gênica", "Clínico", "Combinado"), C_index_medio = colMeans(perf[cs]),
                     desvio_padrao = sapply(perf[cs], sd), minimo = sapply(perf[cs], min), maximo = sapply(perf[cs], max), row.names = NULL)
salvar_tab(resumo, "T30_resumo_validacao_repetida"); print(resumo, digits = 3)
pares <- map_dfr(list(c("C_combinado", "C_clinico"), c("C_gene", "C_clinico")), function(p) { x <- perf[[p[1]]] - perf[[p[2]]]
  tnb <- mean(x) / sqrt(var(x) * (1 / N_REP + (1 - prop) / prop))
  data.frame(comparacao = paste(p, collapse = " - "), diferenca_media = mean(x), p_nadeau_bengio = 2 * pt(-abs(tnb), N_REP - 1),
             p_wilcoxon_otimista = suppressWarnings(wilcox.test(x)$p.value)) })
salvar_tab(pares, "T31_comparacao_pareada_modelos"); print(pares, digits = 3)
estab <- data.frame(gene = rownames(EXPR), freq_selecao_perc = 100 * rowMeans(sapply(res, `[[`, "sel"))) %>%
  left_join(cox_os[, c("gene", "HR", "fdr")], by = "gene") %>% arrange(-freq_selecao_perc)
salvar_tab(estab, "T32_estabilidade_selecao_lasso")
fa <- perf %>% select(all_of(cs)) %>% pivot_longer(everything()) %>%
  mutate(name = factor(name, cs, c("Assinatura", "Clínico", "Combinado"))) %>% ggplot(aes(name, value, fill = name)) +
  geom_hline(yintercept = .5, linetype = 2) + geom_boxplot(alpha = .8, outliers = FALSE) + geom_jitter(width = .12, size = .8) +
  labs(title = paste0("A. C-index em ", N_REP, " partições"), x = NULL, y = "C-index (30% de validação)") + theme_cowplot(10) + theme(legend.position = "none")
fb <- ggplot(head(estab, 20), aes(freq_selecao_perc, fct_reorder(toupper(gene), freq_selecao_perc), fill = ifelse(HR > 1, "HR > 1", "HR < 1"))) +
  geom_col() + scale_fill_manual(values = c("HR > 1" = VERM, "HR < 1" = AZUL), name = NULL) +
  labs(title = "B. Estabilidade da seleção", x = "% das partições", y = NULL) + theme_cowplot(10)
salvar_fig(fa + fb, "F13_estabilidade_validacao_repetida", 11, 6)

## MÓDULO 9 — MUTAÇÕES -----------------------------------------------------------
mut <- as.data.frame(fread(file.path(DIR_DADOS, "mutacoes_gdc_TCGA-CESC.csv"))); dm <- inner_join(dt, mut, by = "PATIENT_ID")
gm <- names(mut)[-1]; gm <- gm[colMeans(dm[gm]) >= PAR$freq_min_mut]
mu <- map_dfr(gm, function(g) { q <- 100 * tapply(dm[[g]], dm$subtipo, mean)
  cbind(data.frame(gene = g, freq_perc = 100 * mean(dm[[g]]), freq_adeno = q[["Adenocarcinoma"]], freq_escamoso = q[["Escamoso"]],
                   p_fisher = fisher.test(table(dm[[g]], dm$subtipo))$p.value), linha_cox(coxph(Surv(os_meses, os_evento) ~ dm[[g]], dm))) })
mu$fdr_histologia <- p.adjust(mu$p_fisher, "BH"); mu$fdr_OS <- p.adjust(mu$valor_p, "BH"); mu <- mu[order(-mu$freq_perc), ]
salvar_tab(mu, "T23_mutacoes_histologia_e_sobrevida")
salvar_fig(head(mu, 18) %>% select(gene, freq_perc, Adenocarcinoma = freq_adeno, Escamoso = freq_escamoso) %>% pivot_longer(3:4) %>%
  ggplot(aes(name, fct_reorder(gene, freq_perc), fill = value)) + geom_tile(color = "white") + geom_text(aes(label = sprintf("%.1f%%", value)), size = 3) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "%", begin = .25) + labs(title = "Mutações não sinônimas por histologia", x = NULL, y = NULL) +
  theme_cowplot(10), "F11_mutacoes_por_histologia", 6.5, 6.5)
msg("MÓDULO 9 — ", length(gm), " genes testados | FDR<0,05: histologia ", sum(mu$fdr_histologia < .05), ", sobrevida ", sum(mu$fdr_OS < .05))

## MÓDULO 10 — INTEGRAÇÃO E METADADOS ---------------------------------------------
integra <- de %>% select(gene, diff_z, fdr_histologia = fdr, maior_em) %>%
  inner_join(cox_os %>% select(gene, HR_OS = HR, IC95_inf, IC95_sup, p_OS = valor_p, fdr_OS = fdr), by = "gene") %>%
  left_join(estab %>% select(gene, freq_selecao_perc), by = "gene") %>% left_join(imp %>% select(gene, posicao_RF = posicao), by = "gene") %>% arrange(p_OS)
salvar_tab(integra, "T25_integracao_histologia_prognostico")
salvar_fig(ggplot(integra, aes(diff_z, log2(HR_OS))) + geom_hline(yintercept = 0, color = "grey60") + geom_vline(xintercept = 0, color = "grey60") +
  geom_point(aes(size = -log10(p_OS), color = fdr_OS < .10), alpha = .6) + geom_text_repel(data = head(integra, 14), aes(label = toupper(gene)), size = 2.8) +
  scale_color_manual(values = c(`TRUE` = VERM, `FALSE` = "grey65"), name = "FDR (OS) < 0,10") +
  labs(title = "Especificidade histológica × efeito prognóstico", x = "Δ z-score (adenocarcinoma − escamoso)", y = "log2(HR), sobrevida global") +
  theme_cowplot(10), "F12_integracao_histologia_prognostico", 8.5, 6)
seg <- unname(summary(survfit(Surv(os_meses, 1 - os_evento) ~ 1, dt))$table["median"])
exec <- data.frame(parametro = c("R", "Pacientes", "Óbitos", "Óbitos por câncer", "Genes", "Seguimento mediano (KM reverso, meses)", "Genes diferenciais por histologia",
    "Genes OS FDR<0,05", "Genes OS FDR<0,10", "Genes na assinatura LASSO", "C-index assinatura", "C-index clínico", "C-index combinado", "Erro OOB RF (%)", "Partições"),
  valor = c(R.version.string, nrow(dt), sum(dt$os_evento), sum(dt$dss_evento, na.rm = TRUE), nrow(EXPR), round(seg, 1), sum(de$significativo),
    sum(cox_os$fdr < .05), sum(cox_os$fdr < .10), nrow(ass), round(resumo$C_index_medio, 4), round(erro_oob, 2), N_REP))
salvar_tab(exec, "T27_resumo_execucao"); print(exec)
writeLines(capture.output(sessionInfo()), file.path(RAIZ, "08_resultados_brutos", "sessionInfo_R.txt"))
msg("PIPELINE CONCLUÍDA em ", round(as.numeric(difftime(Sys.time(), t_inicio, units = "secs"))), " s")
