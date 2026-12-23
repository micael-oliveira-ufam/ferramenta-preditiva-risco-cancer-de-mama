/* Painel TCGA-CESC, modo avancado: 16 modelos, inferencia inteira no navegador.
   Depende de dados.js (MULTI, EXEMPLOS). Derivado do painel METABRIC. */
(function(){
"use strict";
var MU=window.MULTI, EX=window.EXEMPLOS, ME=MU.meta, SUB=MU.subtipo, ALG=MU.algoritmos;
var expressao={}, temExpressao=false, exemploAtual=null;
var conjunto=ME.melhor.split("|")[0], algoritmo=ME.melhor.split("|")[1], ocultas={};
var $=function(id){return document.getElementById(id);};
var fmt=function(v,d){return Number(v).toFixed(d===undefined?3:d).replace(".",",");};
var pct=function(v){return (v*100).toFixed(1).replace(".",",");};
var CLIN=["idade","figo","grau","linfo","subtipo"], NG=SUB.genes.length;
document.querySelectorAll("[data-m]").forEach(function(e){
  var v=ME[e.dataset.m]; e.textContent=e.dataset.f==="pct"?pct(v)+"%":String(v);});

var INFO={
 logistica:["Regressão logística","Cada variável recebe um peso; a soma vira probabilidade pela função logística. É o modelo mais transparente e serve de referência: se um método complexo não a supera, não há ganho em complicar. Com muito mais genes do que óbitos, depende de regularização forte."],
 random_forest:["Random Forest","Média de 150 árvores de decisão, cada uma treinada num reamostreio das pacientes e vendo só um sorteio das variáveis a cada divisão. A média cancela parte do ruído de cada árvore e captura interações sem que se precise declará-las."],
 extra_trees:["Extra Trees","Variante da floresta em que os pontos de corte são sorteados em vez de otimizados. Aumenta o viés de cada árvore e reduz a variância do conjunto; costuma ajudar quando há muitas variáveis de sinal fraco."],
 gradient_boosting:["Gradient Boosting","Árvores rasas construídas em sequência: cada uma corrige o erro das anteriores e entra com peso pequeno. Mais sensível a sobreajuste do que a floresta, sobretudo com poucos óbitos."],
 xgboost:["XGBoost","Gradient boosting com regularização explícita das folhas e amostragem de linhas e colunas a cada rodada, o que permite usá-lo em centenas de colunas."],
 mlp:["Rede neural (MLP)","As variáveis passam por uma camada oculta com ativação não linear e uma saída logística. Exige padronização e penalização forte; com uma amostra deste tamanho, é o modelo mais propenso a instabilidade."]
};
var CORES={logistica:"#64748B",random_forest:"#0D9488",extra_trees:"#0284C7",gradient_boosting:"#D97706",xgboost:"#DC2626",mlp:"#7C3AED"};
var NOMES_CONJ={clinico:["Clínico","idade, FIGO, grau, linfonodo e histologia"],genes:["Expressão gênica",NG+" genes do painel"],
                combinado:["Clínico + expressão",ALG["combinado|logistica"].variaveis.length+" variáveis"]};

/* ---------- inferencia ---------- */
var sig=function(z){return 1/(1+Math.exp(-z));};
function logit(p){p=Math.min(1-1e-6,Math.max(1e-6,p)); return Math.log(p/(1-p));}
/* sklearn e xgboost comparam em float32: <= no primeiro, < no segundo */
function desce(a,x,estrito){var i=0; while(a.l[i]!==-1){var v=Math.fround(x[a.f[i]]);
  i=(estrito?v<a.t[i]:v<=a.t[i])?a.l[i]:a.r[i];} return a.v[i];}
function bruto(m,x){
  var i,z,xgb=m.tipo==="boosting_xgb";
  if(m.arvores){z=0; for(i=0;i<m.arvores.length;i++) z+=desce(m.arvores[i],x,xgb);
    if(m.tipo==="floresta") return z/m.arvores.length;
    return sig(xgb?Math.log(m.base/(1-m.base))+z:m.base+m.lr*z);}
  var h=x.map(function(v,j){return (v-m.media[j])/m.escala[j];});
  if(m.tipo==="linear"){z=m.intercepto; for(i=0;i<h.length;i++) z+=h[i]*m.coef[i]; return sig(z);}
  m.W.forEach(function(W,c){h=m.b[c].map(function(b,k){var s=b; for(var q=0;q<h.length;q++) s+=W[q][k]*h[q]; return s>0?s:0;});});
  z=m.bout; for(i=0;i<h.length;i++) z+=m.Wout[i]*h[i]; return sig(z);
}
function calibra(m,b){return sig(m.calibracao.a*logit(b)+m.calibracao.b);}
function histologia(ex){
  var sc=SUB.intercepto.slice();
  SUB.genes.forEach(function(g,j){var x=((g in ex?ex[g]:0)-SUB.media[j])/SUB.escala[j]; sc.forEach(function(_,k){sc[k]+=x*SUB.coef[k][j];});});
  var mx=Math.max.apply(null,sc), e=sc.map(function(s){return Math.exp(s-mx);}), so=e.reduce(function(a,b){return a+b;},0);
  return e.map(function(v){return v/so;});
}
function predizModelo(ch,ex,cl){
  var m=ALG[ch]; return calibra(m,bruto(m,m.variaveis.map(function(n){return n in cl?cl[n]:(n in ex?ex[n]:0);})));
}

/* ---------- entrada clinica ---------- */
function dec(v){v=String(v).trim().replace(",","."); return v!==""&&isFinite(v)?Number(v):NaN;}
function clinico(){
  var g=$("grau").value, l=$("linfo").value, s=$("subtipo").value, i=dec($("idade").value), f=$("figo").value, falta=[];
  if(!(i>=15&&i<=110)) falta.push("idade (15 a 110 anos)"); if(!f) falta.push("estágio FIGO"); if(!g) falta.push("grau"); if(!l) falta.push("linfonodo"); if(!s) falta.push("histologia");
  var o={idade:i,estagio_figo:Number(f),grau:g==="na"?2:Number(g),grau_nao_avaliado:g==="na"?1:0,
         linfonodo_positivo:l==="1"?1:0,linfonodo_nao_avaliado:l==="na"?1:0};
  SUB.classes.forEach(function(k){o["sub_"+k]=k===s?1:0;});
  return {v:o,falta:falta};
}
function preencheClinico(o){
  var tem=function(k){return o[k]!==undefined&&o[k]!==null&&o[k]!=="";};
  if(tem("idade")) $("idade").value=String(o.idade).replace(".",",");
  if(tem("estagio_figo")) $("figo").value=String(Number(o.estagio_figo));
  if(Number(o.grau_nao_avaliado)===1) $("grau").value="na"; else if(tem("grau")) $("grau").value=String(Number(o.grau));
  if(Number(o.linfonodo_nao_avaliado)===1) $("linfo").value="na"; else if(tem("linfonodo_positivo")) $("linfo").value=String(Number(o.linfonodo_positivo));
  if(tem("subtipo")) $("subtipo").value=o.subtipo;
}

/* ---------- exemplos ---------- */
function limpaSel(){exemploAtual=null; document.querySelectorAll(".ex").forEach(function(x){x.classList.remove("sel");});}
function status(cls,t){$("statusGenes").className="status "+cls; $("statusGenes").textContent=t;}
EX.forEach(function(e){
  var b=document.createElement("button"); b.className="ex"; b.type="button"; b.innerHTML="<b>"+e.rotulo+"</b><span>"+e.descricao+"</span>";
  b.addEventListener("click",function(){
    limpaSel(); exemploAtual=e; b.classList.add("sel"); preencheClinico(e.clinico);
    expressao=Object.assign({},e.expressao); temExpressao=true;
    status("ok",NG+" genes carregados do caso “"+e.rotulo+"”."); calcula();});
  $("exemplos").appendChild(b);});
function mostraDesfecho(){
  var s=$("statusDesfecho"); if(!exemploAtual){s.innerHTML="<b>ℹ️ Desfecho real da coorte:</b> disponível ao carregar um caso de exemplo."; return;}
  var d=exemploAtual.desfecho, f=exemploAtual.fora_da_amostra[conjunto+"|"+algoritmo];
  s.innerHTML="<b>📌 Desfecho real (“"+exemploAtual.rotulo+"”):</b> "+(d.obito_3a?"óbito em até 3 anos":"sem óbito em 3 anos")+
    " · seguimento de "+fmt(d.tempo_meses,1)+" meses · situação final: "+(d.vital==="obito"?"óbito":"viva")+
    ".<br><b>Atenção:</b> esta paciente participou do treino, então o número ao lado é otimista. Quando ela ficou de fora do ajuste, o mesmo algoritmo estimou <b>"+pct(f)+"%</b>.";
}

/* ---------- leitura da expressao ---------- */
function aceita(nv,msg){expressao=nv; temExpressao=true; limpaSel(); status("ok",msg); return true;}
function celulas(l,sep){var r=[],c="",q=false; for(var i=0;i<l.length;i++){if(l[i]==='"') q=!q; else if(l[i]===sep&&!q){r.push(c.trim()); c="";} else c+=l[i];} r.push(c.trim()); return r;}
function leExpressao(){
  var txt=$("colar").value.trim(), G={}; SUB.genes.forEach(function(g){G[g]=1;});
  if(!txt){status("erro","Cole os valores no campo acima ou carregue um caso de exemplo."); return false;}
  var nv={}, n=0, fora=[], poe=function(k,v){k=String(k).toLowerCase().trim(); v=dec(v); if(isNaN(v)) return; if(G[k]){nv[k]=v; n++;} else fora.push(k);};
  var resto=function(){return n<NG?" Os outros "+(NG-n)+" ficaram na média da coorte (z = 0).":"";};
  if(txt[0]==="{"){try{var o=JSON.parse(txt), ex=o.expressao||o; Object.keys(ex).forEach(function(k){poe(k,ex[k]);});
    if(n){if(o.clinico) preencheClinico(o.clinico); return aceita(nv,n+" genes lidos do JSON."+resto());}}catch(e){}}
  var re=/([a-z0-9_\-]+)\s*[:=]\s*([+-]?\d+(?:[.,]\d+)?(?:e[+-]?\d+)?)/gi, m, pares=0;
  while((m=re.exec(txt))){pares++; poe(m[1],m[2]);}
  if(n) return aceita(nv,n+" gene(s) lidos."+resto()+(fora.length?" Ignorados (fora do painel): "+fora.slice(0,4).join(", ")+".":""));
  if(pares){status("erro","Nenhum dos genes informados faz parte do painel: "+fora.slice(0,4).join(", ")+"."); return false;}
  var L=txt.replace(/^\ufeff/,"").split(/\r?\n/).filter(function(l){return l.trim();}), sep=/\t/.test(L[0])?"\t":/;/.test(L[0])?";":",";
  if(L.length>1){
    var cab=celulas(L[0],sep).map(function(s){return s.toLowerCase();}), v=celulas(L[1],sep), cl={};
    if(cab.some(function(h){return G[h];})){
      cab.forEach(function(h,i){if(G[h]) poe(h,v[i]); else cl[h]=v[i];});
      if(n){preencheClinico(cl); return aceita(nv,n+" genes lidos da primeira paciente da planilha."+resto());}}
  }
  var toks=/[\s;]/.test(txt)&&!/,\s/.test(txt)?txt.split(/[\s;]+/):txt.split(/[\s,;]+/), nums=toks.filter(Boolean).map(dec);
  if(nums.length===NG&&!nums.some(isNaN)){SUB.genes.forEach(function(g,i){nv[g]=nums[i];}); return aceita(nv,NG+" genes lidos na ordem da planilha de exemplo.");}
  status("erro","Não reconheci o formato. Use gene=valor (ex.: aurka=1,2, mmp3=0,8), a planilha com cabeçalho ou exatamente "+NG+" números na ordem da planilha (encontrei "+nums.length+" itens).");
  return false;
}
$("btPredizerGenes").addEventListener("click",function(){if(leExpressao()){calcula(); $("pct").scrollIntoView({behavior:"smooth",block:"nearest"});}});
$("btZerar").addEventListener("click",function(){expressao={}; temExpressao=false; limpaSel(); $("colar").value=""; status("","Nenhum valor de expressão carregado."); calcula();});
$("btCarregarCsv").addEventListener("click",function(){$("arquivoCsv").click();});
$("arquivoCsv").addEventListener("change",function(ev){
  var f=ev.target.files[0]; if(!f) return; var r=new FileReader();
  r.onload=function(){$("colar").value=String(r.result); if(leExpressao()) calcula();}; r.readAsText(f); ev.target.value="";});
$("subtipo").innerHTML='<option value="">Não informado</option>'+SUB.classes.map(function(c){return "<option>"+c+"</option>";}).join("");

/* ---------- seletores ---------- */
var doConj=function(k){return Object.keys(ALG).filter(function(c){return c.indexOf(k+"|")===0;}).sort(function(a,b){return ALG[b].auc-ALG[a].auc;});};
function opcao(nome,val,on,t,d,auc,sub,fn){
  var l=document.createElement("label"); l.className="mod"+(on?" on":"");
  l.innerHTML='<input type="radio" name="'+nome+'" value="'+val+'" '+(on?"checked":"")+'><span><span class="t">'+t+'</span> <span class="d">'+d+'</span></span><span class="auc">'+auc+(sub?"<small>"+sub+"</small>":"")+'</span>';
  l.querySelector("input").addEventListener("change",fn); return l;}
function monta(){
  var ec=$("seletorConjunto"), ea=$("seletorAlg"); ec.innerHTML=ea.innerHTML="";
  ["clinico","genes","combinado"].forEach(function(k){var b=doConj(k)[0];
    ec.appendChild(opcao("conj",k,k===conjunto,NOMES_CONJ[k][0],NOMES_CONJ[k][1],"AUC "+fmt(ALG[b].auc),"melhor: "+INFO[b.split("|")[1]][0],function(){conjunto=k; monta(); calcula();}));});
  if(!ALG[conjunto+"|"+algoritmo]) algoritmo=doConj(conjunto)[0].split("|")[1];
  doConj(conjunto).forEach(function(ch){var m=ALG[ch],k=ch.split("|")[1];
    ea.appendChild(opcao("alg",k,k===algoritmo,INFO[k][0],m.variaveis.length+" variáveis · IC 95% "+fmt(m.ic_inf)+"–"+fmt(m.ic_sup),"AUC "+fmt(m.auc),"",function(){algoritmo=k; monta(); calcula();}));});
  var bc=$("badgeClinico"), g=conjunto==="genes"; bc.textContent=g?"Não usados neste modelo":"Necessários no modelo atual"; bc.className="badge-opc"+(g?"":" req");
  var m=ALG[conjunto+"|"+algoritmo], mg=ALG[ME.melhor];
  $("notaAlg").textContent="Hiperparâmetros: "+JSON.stringify(m.hiper).replace(/[{}"]/g,"").replace(/,/g,", ")+". Repetindo a validação com 5 sorteios de dobras, a AUC variou de "+fmt(m.auc_min)+" a "+fmt(m.auc_max)+
    " (média "+fmt(m.auc_media)+"). Erro de Brier calibrado "+fmt(m.brier_calibrado)+"; dar a todas o mesmo risco médio daria "+fmt(m.brier_constante)+"."+
    (m!==mg&&m.ic_sup>=mg.ic_inf?" O intervalo se sobrepõe ao do modelo de maior AUC ("+INFO[mg.algoritmo][0]+", "+NOMES_CONJ[mg.conjunto][0].toLowerCase()+"): a diferença não é conclusiva.":"");
  roc(); explica(); tabela(); calibracao();
}

/* ---------- ROC ---------- */
function roc(){
  var L=40,B=250,W=245,p=['<rect x="40" y="0" width="245" height="250" fill="#F8FAFC" stroke="#E2E8F0"/>'];
  for(var i=1;i<5;i++) p.push('<path d="M'+(L+W*i/5)+',0V'+B+'M'+L+','+(B*i/5)+'H'+(L+W)+'" stroke="#E2E8F0" stroke-width=".6"/>');
  p.push('<path d="M'+L+','+B+'L'+(L+W)+',0" stroke="#94A3B8" stroke-dasharray="4,3"/>');
  doConj(conjunto).reverse().forEach(function(ch){if(ocultas[ch]) return; var k=ch.split("|")[1], r=ALG[ch].roc, s=k===algoritmo;
    p.push('<path d="'+r.fpr.map(function(f,i){return (i?"L":"M")+(L+f*W).toFixed(1)+","+(B-r.tpr[i]*B).toFixed(1);}).join("")+'" fill="none" stroke="'+CORES[k]+'" stroke-width="'+(s?2.8:1.3)+'" opacity="'+(s?1:.5)+'"/>');});
  p.push('<g fill="#64748B" font-size="10.5" text-anchor="middle"><text x="162" y="280">1 − especificidade</text><text x="13" y="125" transform="rotate(-90 13 125)">sensibilidade</text><text x="40" y="266">0</text><text x="285" y="266">1</text><text x="31" y="250">0</text><text x="31" y="10">1</text></g>');
  $("roc").innerHTML=p.join(""); var lg=$("legRoc"); lg.innerHTML="";
  doConj(conjunto).forEach(function(ch){var k=ch.split("|")[1], it=document.createElement("button"); it.type="button";
    it.className="it"+(ocultas[ch]?" off":"")+(k===algoritmo?" atual":""); it.setAttribute("aria-pressed",!ocultas[ch]);
    it.innerHTML='<span class="sw" style="background:'+CORES[k]+'"></span><span class="nm">'+INFO[k][0]+'</span><span class="vl">'+fmt(ALG[ch].auc)+'</span>';
    it.addEventListener("click",function(){ocultas[ch]=!ocultas[ch]; roc();}); lg.appendChild(it);});
}

/* ---------- resultado ---------- */
function barra(nome,o,foco){
  var e=function(v){return Math.min(100,Math.max(0,(v-0.2)/0.8*100));}, ruim=o.confiavel?"":" ruim";
  var c=o.insuficiente?'<span class="barra"><i class="acaso" style="left:'+e(.5)+'%"></i></span><span class="v">insuficiente</span>':
    '<span class="barra"><i class="acaso" style="left:'+e(.5)+'%"></i><i class="ic'+ruim+'" style="left:'+e(o.ic_inf)+'%;width:'+(e(o.ic_sup)-e(o.ic_inf))+'%"></i><i class="pt'+ruim+'" style="left:'+e(o.auc)+'%"></i></span><span class="v">'+fmt(o.auc,2)+' ['+fmt(o.ic_inf,2)+'–'+fmt(o.ic_sup,2)+']</span>';
  return '<div class="linha-auc'+(foco?" foco":"")+'"><span>'+nome+'<small style="display:block;color:var(--papel-3)">'+o.eventos+" óbitos / "+o.n+'</small></span>'+c+'</div>';
}
/* a marca acompanha os tercis: cada terco da barra vai de um corte ao proximo */
function posicao(p,t){var a=t.corte_baixo,b=t.corte_alto; return p<a?p/a*100/3:p<b?(1+(p-a)/(b-a))*100/3:(2+(p-b)/(1-b))*100/3;}
var NG3={baixo:"Baixo",medio:"Médio",alto:"Alto"};
function calcula(){resultado(); mostraDesfecho(); document.dispatchEvent(new Event("painel:mudou"));}
function resultado(){
  var ch=conjunto+"|"+algoritmo, m=ALG[ch], cl=clinico(), sub=$("subtipo").value, est={1:"I",2:"II",3:"III-IV",4:"III-IV"}[$("figo").value], t=m.tercis;
  $("escalaSubtipo").innerHTML=Object.keys(m.conf_subtipo).map(function(k){return barra(k,m.conf_subtipo[k],k===sub);}).join("");
  $("escalaEstagio").innerHTML=Object.keys(m.conf_estagio).map(function(k){return barra("FIGO "+k.replace("-","–"),m.conf_estagio[k],k===est);}).join("");
  $("legMeio").textContent=t?"cortes em "+pct(t.corte_baixo)+"% e "+pct(t.corte_alto)+"%":"sem estratificação";
  hist();
  var pe=$("pct"), ve=$("veredito"), segs=document.querySelectorAll("#trilho .seg");
  var ver=function(c,ic,h){ve.className="veredito "+c; ve.querySelector(".ic").textContent=ic; $("vTexto").innerHTML=h;};
  segs.forEach(function(s){s.classList.remove("on");}); $("marca").style.left="-10px"; $("tabTercil").innerHTML="";
  var vazio=function(h){pe.className="numero vazio"; pe.textContent="Aguardando dados"; ver("neutro","◎",h);};
  if(conjunto!=="clinico"&&!temExpressao) return vazio("<b>Faltam valores de expressão gênica.</b> Carregue um caso de exemplo ou cole os z-scores.");
  if(conjunto!=="genes"&&cl.falta.length) return vazio("<b>Faltam dados clínicos:</b> "+cl.falta.join(", ")+". Campo em branco não é tratado como zero; se o exame não foi feito, escolha “Não avaliado”.");
  var p=predizModelo(ch,expressao,cl.v); pe.className="numero"; pe.innerHTML=pct(p)+"<small>%</small>";
  if(!t) return ver("nao","⊘","<b>Este modelo não encontrou sinal.</b> Fora da amostra, a predição não acompanhou o desfecho; o valor mostrado é apenas o risco médio da coorte, igual para todas.");
  var g=p<t.corte_baixo?"baixo":p<t.corte_alto?"medio":"alto", o=t.grupos[g];
  segs.forEach(function(s){s.classList.toggle("on",s.dataset.g===g);}); $("marca").style.left="calc("+posicao(p,t)+"% - 1px)";
  $("tabTercil").innerHTML='<tr><th>Grupo de risco</th><th>Óbito em 3 anos (Kaplan-Meier)</th><th>Sobrevida em 5 anos</th></tr><tr><td>'+NG3[g]+' <span class="chip">n = '+o.n+'</span></td><td class="n">'+pct(o.obito_3a)+'%</td><td class="n">'+pct(o.sobrevida_5a)+'%</td></tr>';
  var faixa="AUC "+fmt(m.auc)+", IC 95% "+fmt(m.ic_inf)+"–"+fmt(m.ic_sup), c=sub?m.conf_subtipo[sub]:null;
  if(m.ic_inf<=0.5) ver("nao","⊘","<b>Não confiável.</b> No conjunto da coorte este modelo não se distingue de um sorteio ("+faixa+"). Ignore o número acima.");
  else if(c&&c.insuficiente) ver("nao","⊘","<b>Confiabilidade desconhecida em "+sub+".</b> Houve só "+c.eventos+" óbitos em "+c.n+" pacientes desse grupo, pouco para medir a discriminação. Na coorte inteira: "+faixa+".");
  else if(c&&!c.confiavel) ver("nao","⊘","<b>Não confiável em "+sub+".</b> Nesse grupo o IC 95% da AUC vai de "+fmt(c.ic_inf)+" a "+fmt(c.ic_sup)+" e inclui 0,5.");
  else ver("neutro","◎","<b>Sinal modesto.</b> Na coorte, "+faixa+(c?"; em "+sub+", AUC "+fmt(c.auc)+" ("+fmt(c.ic_inf)+"–"+fmt(c.ic_sup)+")":"")+". Serve para ordenar grupos, não como probabilidade individual.");
}
function hist(){
  var a=$("subtipoSaida"), pr=$("probs"), cs=$("confSubtipo");
  if(!temExpressao){a.textContent="Carregue valores de expressão gênica para classificar a histologia."; pr.innerHTML=cs.textContent=""; return;}
  var o=histologia(expressao).map(function(v,i){return [v,SUB.classes[i]];}).sort(function(x,y){return y[0]-x[0];}), k=o[0][1];
  a.innerHTML='Histologia predita: <strong style="font-size:17px;color:var(--ufam-azul-escuro)">'+k+'</strong>';
  pr.innerHTML=o.map(function(q,i){return '<div class="prob'+(i?"":" top")+'"><span>'+(q[1]==="Adenocarcinoma"?"Adenocarc.":q[1])+'</span><span class="pb"><i style="width:'+(q[0]*100).toFixed(1)+'%"></i></span><span class="v dado">'+pct(q[0])+'%</span></div>';}).join("");
  cs.className="status"; cs.textContent="Na validação cruzada, o classificador acertou "+SUB.classes.map(function(c){return pct(SUB.acerto_por_classe[c])+"% dos casos de "+c.toLowerCase()+" (n = "+SUB.n_por_classe[c]+")";}).join(" e ")+
    "."+(o[0][0]<0.7?" Aqui a probabilidade é baixa: classificação incerta.":"");
}

/* ---------- textos e tabelas ---------- */
function explica(){
  $("explica").innerHTML=Object.keys(INFO).map(function(k){var m=ALG[conjunto+"|"+k];
    return '<div class="alg'+(k===algoritmo?" atual":"")+'"><h4>'+INFO[k][0]+"</h4><p>"+INFO[k][1]+'</p><div class="met">'+(m?"Neste conjunto: AUC "+fmt(m.auc)+" (IC 95% "+fmt(m.ic_inf)+"–"+fmt(m.ic_sup)+")":"Treinado só no conjunto clínico, como no painel METABRIC; aqui o XGBoost representa o boosting.")+"</div></div>";}).join("");
}
function tabela(){
  var ch=Object.keys(ALG).sort(function(a,b){return ALG[b].auc-ALG[a].auc;}), er=Math.max.apply(null,ch.map(function(c){return ALG[c].erro_verificacao;}));
  $("tabelaTudo").innerHTML='<div style="overflow-x:auto"><table><tr><th>Conjunto</th><th>Algoritmo</th><th>AUC</th><th>IC 95%</th><th>5 sorteios</th><th>C-index</th><th>Brier</th></tr>'+ch.map(function(c){var m=ALG[c];
    return '<tr'+(c===conjunto+"|"+algoritmo?' class="destaque"':"")+"><td>"+NOMES_CONJ[m.conjunto][0]+"</td><td>"+INFO[m.algoritmo][0]+'</td><td class="n">'+fmt(m.auc)+'</td><td class="n">'+fmt(m.ic_inf,2)+"–"+fmt(m.ic_sup,2)+'</td><td class="n">'+fmt(m.auc_min,2)+"–"+fmt(m.auc_max,2)+'</td><td class="n">'+fmt(m.c_index)+'</td><td class="n">'+fmt(m.brier_calibrado)+"</td></tr>";}).join("")+
    '</table></div><p class="nota">AUC nas '+ME.n+" pacientes com desfecho conhecido em 3 anos ("+ME.eventos_3a+" óbitos); C-index nas "+ME.n_coorte+". Um modelo que desse a todas o mesmo risco teria Brier "+fmt(ALG[ch[0]].brier_constante)+
    ". O cálculo em JavaScript reproduz o scikit-learn/XGBoost com diferença máxima de "+er.toExponential(0)+" antes da calibração.</p>";
}
function calibracao(){
  var c=ALG[conjunto+"|"+algoritmo].calib_tab;
  $("calibracao").innerHTML=c.length?'<table><tr><th>Quinto de risco</th><th>n</th><th>Previsto</th><th>Observado (KM)</th></tr>'+c.map(function(r,i){return "<tr><td>"+(i+1)+'º</td><td class="n">'+r.n+'</td><td class="n">'+pct(r.previsto)+'%</td><td class="n">'+pct(r.observado)+"%</td></tr>";}).join("")+
    '</table><p class="nota">Predições fora da amostra, com os hiperparâmetros do modelo final. A calibração (Platt, 2 parâmetros) foi ajustada nessas mesmas predições, o que a favorece um pouco, e pondera as pacientes pela chance de terem sido perdidas de vista (IPCW).</p>':'<p class="nota">Modelo sem sinal: todas recebem o risco médio.</p>';
}

CLIN.forEach(function(id){["input","change"].forEach(function(ev){$(id).addEventListener(ev,function(){if(exemploAtual) limpaSel(); calcula();});});});
window.PAINEL={nGenes:NG,predizModelo:predizModelo,histologia:histologia,posicao:posicao,
  estado:function(){return {expressao:expressao,tem:temExpressao,exemplo:exemploAtual};},
  carregaExemplo:function(i){document.querySelectorAll("#exemplos .ex")[i].click();}};
monta(); calcula();
})();
