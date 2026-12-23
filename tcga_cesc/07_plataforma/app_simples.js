/* Modo simples + tabela de genes do caso carregado.
   Depende de: simples.js (SIMPLES, REFGENES), dados.js (EXEMPLOS) e do painel principal (PAINEL).
   O modo simples NAO altera o estado do modo avancado: ele so le o caso carregado. */
(function(){
"use strict";
var S=window.SIMPLES, R=window.REFGENES, EX=window.EXEMPLOS, P=window.PAINEL;
if(!S||!R||!EX||!P) throw new Error("app_simples.js: simples.js, dados.js ou PAINEL ausente");
var $=function(id){return document.getElementById(id);};
var fmt=function(v,d){return Number(v).toFixed(d===undefined?2:d).replace(".",",");};
var fmtS=function(v,d){var s=fmt(v,d); if(/^-?0[,.]?0*$/.test(s)) return fmt(0,d); return (v>0?"+":"")+s;};
var pc1=function(v){return (v*100).toFixed(1).replace(".",",");};
var sig=function(z){return 1/(1+Math.exp(-z));};
var esc=function(s){return String(s).replace(/[&<>"]/g,function(c){return {"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c];});};

/* ---------- percentil <-> z (quantis empiricos da coorte, 101 pontos por gene) ---------- */
function zDePct(g,p){
  var q=R[g].q, x=Math.min(100,Math.max(0,p)), i=Math.floor(x), f=x-i;
  return i>=100?q[100]:q[i]+(q[i+1]-q[i])*f;
}
function pctDeZ(g,z){
  var q=R[g].q;
  if(z<=q[0]) return 0; if(z>=q[100]) return 100;
  var lo=0, hi=100;
  while(hi-lo>1){var m=(lo+hi)>>1; if(q[m]<=z) lo=m; else hi=m;}
  return q[hi]===q[lo]?lo:lo+(z-q[lo])/(q[hi]-q[lo]);
}

/* ---------- modelo reduzido ---------- */
function predizSimples(vals,usar){
  var z=S.intercepto, contrib={};
  S.genes.forEach(function(g){
    var c=usar[g.id]?g.coef*(vals[g.id]-g.media)/g.escala:0;
    contrib[g.id]=c; z+=c;});
  return {p:sig(S.calibracao.a*z+S.calibracao.b), contrib:contrib};
}
function grupoDe(p){return !S.tercis?null:p<S.tercis.corte_baixo?"baixo":(p<S.tercis.corte_alto?"medio":"alto");}

/* ---------- estado ---------- */
var pct={}, usar={}, exemploIdx=null, lastExpr=null, rotuloPerfil="";
S.genes.forEach(function(g){pct[g.id]=50; usar[g.id]=true;});

/* ---------- cartoes de genes ---------- */
function montaCartoes(){
  var h="";
  S.genes.forEach(function(g){
    var r=R[g.id], risco=r.dir==="risco", sinal=r.fdr<0.10;
    var tag='<span class="tag '+(risco?"r":"p")+'">'+(risco?"expressão alta → pior sobrevida":"expressão alta → melhor sobrevida")+'</span>';
    var aviso="";
    if((risco&&g.coef<=0)||(!risco&&g.coef>=0))
      aviso='<div class="gaviso">Neste modelo, o peso deste gene tem sentido oposto ao da associação isolada: o efeito é ajustado pelos demais genes.</div>';
    else if(Math.abs(g.coef)<0.02)
      aviso='<div class="gaviso">Peso próximo de zero no modelo: mexer neste gene quase não altera o resultado.</div>';
    h+='<div class="gcard" id="gc_'+g.id+'">'+
      '<div class="gtop"><input type="checkbox" id="us_'+g.id+'" checked aria-label="Usar o gene '+g.id+'">'+
      '<div><div class="gnome">'+g.id+tag+'</div><div class="gdesc">'+esc(r.nome||"")+
      ' · HR '+fmt(r.hr)+' (IC 95% '+fmt(r.hr_lo)+'–'+fmt(r.hr_hi)+') por +1 DP · FDR '+fmt(r.fdr,2)+(sinal?'':' (inconclusivo)')+' · peso no modelo '+fmtS(g.coef,3)+'</div></div></div>'+
      '<div class="grow"><input type="range" min="0" max="100" step="1" value="50" id="sl_'+g.id+'" aria-label="Percentil de expressão de '+g.id+'">'+
      '<input type="number" min="0" max="100" step="1" value="50" id="nm_'+g.id+'" aria-label="Percentil (%) de '+g.id+'"></div>'+
      '<div class="gleg"><span>0% (baixa)</span><span>50%</span><span>100% (alta)</span></div>'+
      '<div class="gler" id="gl_'+g.id+'"></div>'+aviso+'</div>';
  });
  $("gcards").innerHTML=h;
  S.genes.forEach(function(g){
    var id=g.id;
    $("sl_"+id).addEventListener("input",function(){defPct(id,Number(this.value));});
    $("nm_"+id).addEventListener("input",function(){
      var v=Number(this.value); if(this.value===""||isNaN(v)) return;
      defPct(id,Math.min(100,Math.max(0,v)));});
    $("us_"+id).addEventListener("change",function(){usar[id]=this.checked; modificado(); atualiza();});
  });
}
function defPct(id,v){
  pct[id]=v; $("sl_"+id).value=v;
  if(document.activeElement!==$("nm_"+id)) $("nm_"+id).value=Math.round(v);
  modificado(); atualiza();
}
function modificado(){
  if(exemploIdx!==null||rotuloPerfil){
    document.querySelectorAll("#chipsExemplos .chipbt,#chipsPerfis .chipbt").forEach(function(b){b.classList.remove("on");});
    $("notaPartida").textContent="Valores modificados manualmente. A tabela de genes abaixo continua mostrando o caso carregado, sem as suas alterações.";
    exemploIdx=null; rotuloPerfil="";
  }
}

/* ---------- resultado ---------- */
function valores(){
  var v={}; S.genes.forEach(function(g){v[g.id]=zDePct(g.id,pct[g.id]);}); return v;
}
function atualiza(){
  var vals=valores(), r=predizSimples(vals,usar), grp=grupoDe(r.p), G=grp&&S.tercis.grupos[grp];
  S.genes.forEach(function(g){
    var z=vals[g.id], p=pct[g.id];
    var nivel=z>=1.5?"muito alta":z>=0.5?"alta":z<=-1.5?"muito baixa":z<=-0.5?"baixa":"típica";
    $("gl_"+g.id).innerHTML="Percentil <b>"+Math.round(p)+"%</b> · expressão <b>"+nivel+"</b>"+
      " (z = "+fmtS(z,2)+"; maior que a de "+Math.round(p)+"% das pacientes)"+(usar[g.id]?"":" · <i>desligado: tratado como médio</i>");
    $("gc_"+g.id).classList.toggle("off",!usar[g.id]);
  });
  var pe=$("sPct"); pe.className="numero"; pe.innerHTML=pc1(r.p)+"<small>%</small>";
  document.querySelectorAll("#sTrilho .seg").forEach(function(s){s.classList.toggle("on",s.dataset.g===grp);});
  if(!grp){$("sFrase").textContent="Fora da amostra, este modelo reduzido não acompanhou o desfecho: o valor acima é o risco médio da coorte."; $("sContrib").innerHTML=""; return;}
  $("sMarca").style.left="calc("+P.posicao(r.p,S.tercis)+"% - 1px)";
  $("sLegMeio").textContent="cortes em "+pc1(S.tercis.corte_baixo)+"% e "+pc1(S.tercis.corte_alto)+"%";
  var nome={baixo:"baixo",medio:"intermediário",alto:"alto"}[grp];
  $("sFrase").innerHTML="Com estes valores, o modelo coloca o perfil no grupo de risco <b>"+nome+"</b>. "+
    "Entre as "+G.n+" pacientes da coorte que o modelo classificou nesse grupo, <b>"+pc1(G.obito_3a)+"%</b> morreram em até 3 anos "+
    "(estimativa de Kaplan-Meier; sobrevida em 5 anos: "+pc1(G.sobrevida_5a)+"%). Isto descreve o grupo, não prevê o que acontecerá com uma pessoa.";
  var mx=0.25; S.genes.forEach(function(g){mx=Math.max(mx,Math.abs(r.contrib[g.id]));});
  var ch='<h3>O que está empurrando o risco</h3>';
  S.genes.map(function(g){return g;}).sort(function(a,b){return Math.abs(r.contrib[b.id])-Math.abs(r.contrib[a.id]);}).forEach(function(g){
    var c=r.contrib[g.id], w=Math.abs(c)/mx*50;
    ch+='<div class="crow"><span class="dado" style="text-transform:uppercase">'+g.id+'</span><span class="cbar"><i class="'+(c>=0?"r":"p")+'" style="'+
      (c>=0?"left:50%":"right:50%")+';width:'+w.toFixed(1)+'%"></i></span><span class="dado" style="text-align:right">'+fmtS(c,2)+'</span></div>';});
  ch+='<p class="nota" style="margin-top:6px">Barras vermelhas aumentam o risco; verdes diminuem (escala logística do modelo). Genes desligados ou em percentil típico contribuem perto de zero.</p>';
  $("sContrib").innerHTML=ch;
}

/* ---------- confiabilidade (texto fixo, com os numeros do treino) ---------- */
$("sConfiab").innerHTML="<b>Quão confiável é?</b> Este modelo reduzido usa só "+S.genes.length+" genes e tem discriminação <b>"+(S.ic_aninhada[0]>0.5?"modesta":"indistinguível do acaso")+"</b>: AUC "+
  fmt(S.auc_aninhada,3)+" (IC 95% "+fmt(S.ic_aninhada[0],3)+"–"+fmt(S.ic_aninhada[1],3)+"), estimada por validação cruzada aninhada (a escolha dos genes é refeita em cada dobra; 0,5 = acaso). "+
  "No modo avançado, o melhor modelo só de genes chega a "+fmt(S.comparacao.genes,3)+" e o melhor clínico a "+fmt(S.comparacao.clinico,3)+". "+
  "O percentil é a posição na coorte TCGA-CESC (não em outra população). Uso exclusivo em pesquisa e ensino; não é dispositivo médico.";

/* ---------- pontos de partida ---------- */
function montaChips(){
  EX.forEach(function(e,i){
    var b=document.createElement("button"); b.type="button"; b.className="chipbt"; b.textContent=e.rotulo; b.title=e.descricao;
    b.addEventListener("click",function(){P.carregaExemplo(i);});
    $("chipsExemplos").appendChild(b);});
  [["Perfil típico (tudo em 50%)",function(g){return 50;}],
   ["Perfil de maior risco",function(g){return R[g.id].dir==="risco"?85:15;}],
   ["Perfil de menor risco",function(g){return R[g.id].dir==="risco"?15:85;}]].forEach(function(d){
    var b=document.createElement("button"); b.type="button"; b.className="chipbt expl"; b.textContent=d[0];
    b.addEventListener("click",function(){
      S.genes.forEach(function(g){usar[g.id]=true; $("us_"+g.id).checked=true; pct[g.id]=d[1](g); $("sl_"+g.id).value=pct[g.id]; $("nm_"+g.id).value=pct[g.id];});
      document.querySelectorAll("#chipsExemplos .chipbt,#chipsPerfis .chipbt").forEach(function(x){x.classList.remove("on");});
      b.classList.add("on"); exemploIdx=null; rotuloPerfil=d[0];
      $("notaPartida").textContent="Perfil hipotético: genes de risco e protetores colocados nos percentis indicados. Não corresponde a uma paciente real.";
      atualiza();});
    $("chipsPerfis").appendChild(b);});
}

/* ---------- sincroniza com o caso carregado no painel principal ---------- */
function sincroniza(){
  var st=P.estado();
  document.querySelectorAll("#chipsExemplos .chipbt").forEach(function(b,i){b.classList.toggle("on",st.exemplo===EX[i]);});
  if(st.expressao===lastExpr){return;}
  lastExpr=st.expressao;
  document.querySelectorAll("#chipsPerfis .chipbt").forEach(function(b){b.classList.remove("on");});
  if(st.tem){
    var faltam=0;
    S.genes.forEach(function(g){
      usar[g.id]=true; $("us_"+g.id).checked=true;
      var v; if(g.id in st.expressao){v=pctDeZ(g.id,st.expressao[g.id]);} else {v=50; faltam++;}
      pct[g.id]=v; $("sl_"+g.id).value=Math.round(v); $("nm_"+g.id).value=Math.round(v);});
    exemploIdx=st.exemplo?EX.indexOf(st.exemplo):null; rotuloPerfil="";
    var d=st.exemplo&&st.exemplo.desfecho;
    $("notaPartida").innerHTML=(st.exemplo?"Paciente real da coorte carregada: <b>"+esc(st.exemplo.rotulo)+"</b>. Desfecho real: "+
      (d.obito_3a?"óbito em até 3 anos":"sem óbito em 3 anos")+" (seguimento de "+fmt(d.tempo_meses,1)+" meses). Ela participou do treino; quando ficou de fora, este modelo estimou "+pc1(st.exemplo.fora_da_amostra.simples)+"%. ":"Expressão carregada manualmente. ")+
      (faltam?faltam+" dos "+S.genes.length+" genes não constavam nos dados e ficaram em 50%.":"")+" Ajuste os controles para ver o efeito de cada gene.";
  } else {
    S.genes.forEach(function(g){pct[g.id]=50; usar[g.id]=true; $("us_"+g.id).checked=true; $("sl_"+g.id).value=50; $("nm_"+g.id).value=50;});
    exemploIdx=null; rotuloPerfil=""; $("notaPartida").textContent="Nenhum caso carregado: todos os genes em 50%.";
  }
  atualiza(); montaTabelaGenes();
  var n=Object.keys(st.expressao).length;
  var av=$("avisoParcial");
  if(st.tem&&n<P.nGenes){av.hidden=false; av.innerHTML="<b>Atenção:</b> só "+n+" dos "+P.nGenes+" genes foram informados. Os modelos de expressão e combinado do modo avançado tratam os genes ausentes como médios (z = 0), o que reduz a confiança. O modo simples foi feito para esta situação."; }
  else av.hidden=true;
}

/* ---------- tabela de genes do caso ---------- */
var linhas=[];
function nivelDe(z){return z>=2?"muito alta":z>=1?"alta":z<=-2?"muito baixa":z<=-1?"baixa":"típica";}
function montaTabelaGenes(){
  var st=P.estado();
  $("secGenes").hidden=!st.tem;
  if(!st.tem){linhas=[]; return;}
  var ids=S.genes.map(function(g){return g.id;});
  linhas=Object.keys(st.expressao).map(function(g){
    var z=st.expressao[g], r=R[g]||{};
    return {gene:g,nome:r.nome||"",z:z,p:R[g]?pctDeZ(g,z):NaN,nivel:nivelDe(z),hr:r.hr,lo:r.hr_lo,hi:r.hr_hi,p1:r.p,fdr:r.fdr,dir:r.dir||"",simples:ids.indexOf(g)>=0};
  }).sort(function(a,b){return Math.abs(b.z)-Math.abs(a.z);});
  $("tgTitulo").textContent="🧬 Genes e valores de expressão"+(st.exemplo?" — "+st.exemplo.rotulo:" do caso carregado");
  $("tgBadge").textContent=linhas.length+" genes";
  if(!$("detGenes").dataset.visto){$("detGenes").open=true; $("detGenes").dataset.visto="1";}
  if(st.exemplo) $("detGenes").open=true;
  desenhaTabela();
}
function filtradas(){
  var q=$("tgBusca").value.trim().toLowerCase(), s=$("tgSig").checked, e=$("tgExt").checked, m=$("tgSim").checked;
  return linhas.filter(function(l){
    return (!q||l.gene.indexOf(q)>=0||l.nome.toLowerCase().indexOf(q)>=0)&&(!s||l.fdr<0.10)&&(!e||Math.abs(l.z)>=1)&&(!m||l.simples);});
}
function desenhaTabela(){
  var f=filtradas(), h='<tr><th>Gene</th><th>Nome</th><th style="text-align:right">z-score</th><th style="text-align:right">Percentil</th><th>Nível</th><th>Associação com sobrevida (HR por +1 DP)</th></tr>';
  f.forEach(function(l){
    var cls=l.nivel.indexOf("alta")>=0?"nv-alto":l.nivel.indexOf("baixa")>=0?"nv-baixo":"";
    var as=l.hr===undefined?"—":(l.fdr<0.10?(l.dir==="risco"?"<b>↑ risco</b> · ":"<b>↓ protetor</b> · "):'<span style="color:var(--papel-3)">inconclusiva · </span>')+"HR "+fmt(l.hr)+" ("+fmt(l.lo)+"–"+fmt(l.hi)+"), FDR "+(l.fdr<0.001?"&lt; 0,001":fmt(l.fdr,3));
    h+='<tr><td class="dado" style="text-transform:uppercase"><b>'+esc(l.gene)+'</b>'+(l.simples?' <span class="badge-opc">modo simples</span>':'')+'</td><td>'+esc(l.nome)+
      '</td><td class="n">'+fmtS(l.z,2)+'</td><td class="n">'+(isNaN(l.p)?"—":Math.round(l.p)+"%")+'</td><td class="'+cls+'">'+l.nivel+'</td><td>'+as+'</td></tr>';});
  $("tgTabela").innerHTML=h; $("tgContagem").textContent=f.length+" de "+linhas.length+" genes";
}
["tgBusca","tgSig","tgExt","tgSim"].forEach(function(id){$(id).addEventListener("input",desenhaTabela); $(id).addEventListener("change",desenhaTabela);});
$("tgCsv").addEventListener("click",function(){
  var f=filtradas(), rows=[["gene","nome","z_score","percentil_coorte","nivel","HR_por_1DP","IC_inf","IC_sup","FDR_os","direcao"]];
  f.forEach(function(l){rows.push([l.gene,'"'+l.nome.replace(/"/g,'""')+'"',l.z,isNaN(l.p)?"":l.p.toFixed(1),l.nivel,l.hr===undefined?"":l.hr,l.lo===undefined?"":l.lo,l.hi===undefined?"":l.hi,l.fdr===undefined?"":l.fdr,l.dir]);});
  var blob=new Blob(["\ufeff"+rows.map(function(r){return r.join(",");}).join("\n")],{type:"text/csv;charset=utf-8"});
  var a=document.createElement("a"); a.href=URL.createObjectURL(blob); a.download="genes_do_caso.csv"; document.body.appendChild(a); a.click();
  setTimeout(function(){URL.revokeObjectURL(a.href); a.remove();},500);
});

/* ---------- abas ---------- */
function modo(m){
  var simples=m==="simples";
  $("modoSimples").hidden=!simples; $("modoAvancado").hidden=simples;
  $("abaSimples").setAttribute("aria-selected",simples); $("abaAvancado").setAttribute("aria-selected",!simples);
  window.scrollTo({top:0});
}
$("abaSimples").addEventListener("click",function(){modo("simples");});
$("abaAvancado").addEventListener("click",function(){modo("avancado");});
$("btParaAvancado").addEventListener("click",function(){modo("avancado");});

/* ---------- inicio ---------- */
montaCartoes(); montaChips();
document.addEventListener("painel:mudou",sincroniza);
$("notaPartida").textContent="Nenhum caso carregado: todos os genes em 50%.";
atualiza(); sincroniza();
window.SIMPLES_UI={pct:pct,usar:usar,predizSimples:predizSimples,zDePct:zDePct,pctDeZ:pctDeZ};
})();
