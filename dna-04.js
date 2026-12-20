

function showOligoAnalysis(seq,name,partner){
  navTo('showOligoAnalysis',[seq,name,partner]);
  var s=String(seq).toUpperCase().replace(/[^ACGT]/g,'');
  var ions=primerIons({});
  var tm=tmNN(s,{}), th=nnThermo(s);
  var hp=hairpinScan(s), sd=dimerScan(s,s);
  var h='<h2>'+T('Oligo analizi')+(name?' — '+esc(name):'')+'</h2>';
  h+="<div class=\"pcode\">5'-"+s+"-3'</div>";
  h+='<div class="kv"><span class="k">Tm</span><span class="v"><b>'+(tm?tm.toFixed(1):'—')+' °C</b> · '+
     esc(BUFFERS[PRIMER_DEF.buffer]?BUFFERS[PRIMER_DEF.buffer].n:T('özel'))+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk / GC')+'</span><span class="v">'+s.length+' nt · '+gcPct(s).toFixed(0)+'%</span></div>';
  if(th) h+='<div class="kv"><span class="k">ΔH / ΔS</span><span class="v m">'+th.dh.toFixed(1)+
     ' kcal/mol · '+th.ds.toFixed(1)+' cal/mol·K</span></div>';

  h+=oligoInPlasmid(s);
  h+='<h3 class="sub">'+T('Saç tokası (hairpin)')+'</h3>';
  if(hp.best&&hp.best.dg<-0.1){
    h+='<div class="kv"><span class="k">ΔG 37 °C</span><span class="v"><b class="'+dgCls(hp.best.dg,-2,-3.5)+'">'+
       hp.best.dg.toFixed(2)+' kcal/mol</b></span></div>';
    h+='<div class="kv"><span class="k">'+T('Sap / ilmek')+'</span><span class="v">'+hp.best.stem+' bp · '+hp.best.loop+' nt</span></div>';
    h+='<div class="pcode sm">'+s+'<br>'+hp.best.dots+'</div>';
  } else h+='<div class="note">'+T('Kayda değer saç tokası yok.')+'</div>';

  h+='<h3 class="sub">'+T('Kendi kendine dimer')+'</h3>';
  if(sd.best&&sd.best.dg<-0.1){
    h+='<div class="kv"><span class="k">ΔG 37 °C</span><span class="v"><b class="'+dgCls(sd.best.dg,-6,-9)+'">'+
       sd.best.dg.toFixed(2)+' kcal/mol</b></span></div>';
    h+='<pre class="aln">'+esc(dimerArt(sd.best))+'</pre>';
    if(sd.best3&&sd.best3!==sd.best)
      h+='<div class="kv"><span class="k">'+T("3' uç dimeri")+'</span><span class="v"><b class="'+
         dgCls(sd.best3.dg,-5,-8)+'">'+sd.best3.dg.toFixed(2)+'</b></span></div>'+
         '<pre class="aln">'+esc(dimerArt(sd.best3))+'</pre>';
  } else h+='<div class="note">'+T('Kayda değer dimer yok.')+'</div>';

  if(partner){
    var pr=String(partner).toUpperCase().replace(/[^ACGT]/g,'');
    var hd=dimerScan(s,pr);
    h+='<h3 class="sub">'+T('Eş primerle dimer (hetero)')+'</h3>';
    if(hd.best&&hd.best.dg<-0.1){
      h+='<div class="kv"><span class="k">ΔG 37 °C</span><span class="v"><b class="'+dgCls(hd.best.dg,-6,-9)+'">'+
         hd.best.dg.toFixed(2)+' kcal/mol</b></span></div>';
      h+='<pre class="aln">'+esc(dimerArt(hd.best))+'</pre>';
    } else h+='<div class="note">'+T('Kayda değer hetero-dimer yok.')+'</div>';
  }

  h+='<div class="note">'+T('ΔG değerleri en-yakın-komşu DNA parametreleriyle (SantaLucia & Hicks 2004) hesaplanır; IDT OligoAnalyzer\'ın kendi algoritması değildir. Eşik: hairpin ≤ −3,5 ve dimer ≤ −9 kcal/mol sorunlu sayılır.')+'</div>';
  h+='<button class="btn sec" onclick="showBlast('+JSON.stringify(s).replace(/"/g,'&quot;')+')">'+T('Plazmitte ara (BLAST)')+'</button>';
  h+='<button class="btn sec" onclick="showTmOpts()">'+T('Tm koşulları')+'</button>';
  openSheet(h);
}

/* ---- Plazmid içi BLAST ---- */
function showBlast(q){
  navTo('showBlast',[q]);
  var s=String(q||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(!s){ sheetError(T('Aranacak dizi yok.')); return; }
  if(!P||!P.seq){ sheetError(T('Önce bir dizi açın.')); return; }
  var r=primerSpecificity(s,P.seq,P.circular);
  var h='<h2>'+T('Plazmitte ara')+'</h2>';
  h+="<div class=\"pcode\">5'-"+s+"-3'</div>";
  var vm={ok:[T('Tek ve özgül'),'good'],multi:[T('Birden çok tam eşleşme'),'bad'],
           risk:[T('Yan bağlanma riski'),'warn'],none:[T('Tam eşleşme yok'),'warn']}[r.verdict];
  h+='<div class="kv"><span class="k">'+T('Sonuç')+'</span><span class="v"><b class="'+vm[1]+'">'+vm[0]+'</b></span></div>';
  h+='<div class="kv"><span class="k">'+T('Tam eşleşme')+'</span><span class="v">'+r.perfect.length+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Riskli kısmi')+'</span><span class="v">'+r.risky.length+'</span></div>';
  if(!r.hits.length) h+='<div class="note">'+T('Hiç eşleşme bulunamadı.')+'</div>';
  for(var i=0;i<Math.min(r.hits.length,12);i++){
    var x=r.hits[i];
    var fe=featureAt(x.start);
    h+='<div class="bhit'+(x.full?' full':'')+'" onclick="gotoSel('+(x.start+1)+','+x.len+')">'+
       '<b>'+(x.strand>0?'→':'←')+' '+num(x.start+1)+'–'+num(x.end+1)+'</b>'+
       '<span>'+x.len+' bp · '+(x.ident*100).toFixed(0)+'% · '+T("3' uç")+' '+x.tail3+'/8'+
       (x.full?' · <i>'+T('tam')+'</i>':'')+'</span>'+
       (fe?'<em>'+esc(fe)+'</em>':'')+'</div>';
  }
  h+='<div class="note">'+T('Seed-and-extend (11-mer tohum, boşluksuz uzatma); gerçek BLAST değildir ve yalnızca açık dizide arar. 3′ uç sütunu, primerin son 8 bazından kaçının eşleştiğini gösterir — yanlış priming için belirleyici olan budur.')+'</div>';
  openSheet(h);
}
function featureAt(pos){
  if(!P||!P.features)return null;
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    if(f.type==='primer_bind')continue;
    if(pos+1>=f.start&&pos+1<=f.end) return f.name;
  }
  return null;
}
function gotoSel(p,len){
  SEL={a:p-1,b:p-1+(len||1)};
  closeSheet(); setTab('seq'); setSelBar();
  setTimeout(function(){ renderSeqWindow(true); scrollSeqTo(p-1); },80);
}

function renderPrimers(){
  var p=document.getElementById('p-prim');
  if(!P){ p.innerHTML=emptyMsg(); return; }
  var ps=primers();
  var h='<div class="sechead">'+ps.length+' '+T('primer')+'</div>';
  if(!ps.length){
    h+='<div class="empty">'+T('Bu dizide primer yok.')+'<br><br>'+
       T('Dizi sekmesinde bir bölge seçip “Primer ekle” diyebilir ya da aşağıdan yeni primer tasarlayabilirsiniz.')+'</div>';
  } else {
    h+='<div class="list">';
    for(var i=0;i<ps.length;i++){
      var f=ps[i], inf=primerInfo(f), idx=P.features.indexOf(f);
      /* dosyada kayıtlı tam dizi varsa (5′ kuyruk dahil) onu göster */
      if(f.primerSeq&&f.primerSeq.length>=inf.seq.length){
        inf={seq:f.primerSeq, len:f.primerSeq.length, gc:gcPct(f.primerSeq), tm:tmNN(f.primerSeq,{})};
      }
      var tailN=f.primerSeq?f.primerSeq.length-(f.end-f.start+1):0;
      h+='<div class="row" data-prim="'+idx+'"><div class="swatch" style="background:'+colFor(f)+'"></div>'+
        '<div class="main"><div class="nm">'+esc(f.name)+
        (f.unbound?' <i class="tag bad">'+T('bağlanmıyor')+'</i>':
         tailN>0?' <i class="tag">'+tailN+' nt '+T('kuyruk')+'</i>':'')+'</div>'+
        '<div class="meta m">'+esc(trunc(inf.seq,30))+'</div>'+
        '<div class="meta">'+(f.unbound?T('bu dizide bağlanma yeri yok'):
          num(f.start)+'–'+num(f.end)+' · '+T(f.strand===-1?'ters':'düz'))+'</div></div>'+
        '<div class="rt"><b>'+(inf.tm?inf.tm.toFixed(1):'—')+'°C</b><br>'+
        inf.len+' nt<br>GC '+inf.gc.toFixed(0)+'%</div></div>';
    }
    h+='</div>';
  }
  var selN=(SEL&&SEL.b>SEL.a)?(SEL.b-SEL.a):0;
  h+='<div style="padding:0 14px 20px">';
  if(selN){
    h+='<div class="sechead">'+T('Seçili bölge')+' · '+num(SEL.a+1)+'–'+num(SEL.b)+' · '+num(selN)+' nt</div>';
    h+='<button class="btn" onclick="showDesign('+SEL.a+','+SEL.b+')">'+
       T('Bu bölgeyi çoğaltacak primerleri tasarla')+'</button>';
    if(selN>=14&&selN<=60)
      h+='<button class="btn sec" onclick="showAddPrimer()">'+
         T('Bu diziyi doğrudan primer olarak ekle')+'</button>';
    else
      h+='<div class="note sm">'+T('Diziyi doğrudan primer yapmak için 14–60 nt arası bir bölge seçin.')+'</div>';
  }
  h+='<div class="sechead">'+T('Yeni')+'</div>';
  h+='<button class="btn'+(selN?' sec':'')+'" onclick="showDesign()">'+T('Primer tasarla')+'</button>';
  h+='<button class="btn sec" onclick="showManualPrimer()">'+T('Kendi dizimi primer olarak gir')+'</button>';
  h+='</div>';
  p.innerHTML=h;
}

/* bir primerin eş primeri: ters yönde, en yakın olan */
function partnerOf(idx){
  var f=P.features[idx]; if(!f) return '';
  var best=null,bd=1e9;
  for(var i=0;i<P.features.length;i++){
    var g=P.features[i];
    if(i===idx||g.type!=='primer_bind'||g.strand===f.strand) continue;
    var d=Math.abs(g.start-f.start);
    if(d<bd){bd=d;best=g;}
  }
  return best?primerSeq(best):'';
}
function showPrimerSheet(idx){
  navTo('showPrimerSheet',[idx]);
  var f=P.features[idx]; if(!f)return;
  var inf=primerInfo(f);
  selected=idx; renderMap();
  var h='<h2 style="border-left:4px solid '+colFor(f)+';padding-left:9px">'+esc(f.name)+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Dizi')+" (5'→3')</span><span class=\"v m\">"+inf.seq+'</span></div>';
  h+='<div class="kv"><span class="k">Tm</span><span class="v"><b>'+(inf.tm?inf.tm.toFixed(1)+' °C':'—')+'</b></span></div>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v">'+inf.len+' nt</span></div>';
  h+='<div class="kv"><span class="k">GC</span><span class="v">'+inf.gc.toFixed(0)+'%</span></div>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(f.start)+'–'+num(f.end)+
     ' · '+T(f.strand===-1?'ters iplik':'düz iplik')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T("3' dimer")+'</span><span class="v">'+inf.dimer+' nt</span></div>';
  h+='<div class="kv"><span class="k">'+T('Saç tokası')+'</span><span class="v">'+inf.hairpin+' bp</span></div>';
  var bf=BUFFERS[PRIMER_DEF.buffer];
  h+='<div class="note">'+T('Tm: nearest-neighbour (SantaLucia & Hicks 2004)')+' · '+
     esc(bf?bf.n:T('özel'))+' · '+PRIMER_DEF.conc+' nM. '+
     '<a href="#" onclick="closeSheet();showTmOpts();return false">'+T('Koşulları değiştir')+'</a></div>';
  h+='<button class="btn sec" onclick="closeSheet();showOligoAnalysis('+JSON.stringify(inf.seq).replace(/"/g,'&quot;')+','+
     JSON.stringify(f.name).replace(/"/g,'&quot;')+','+JSON.stringify(partnerOf(idx)).replace(/"/g,'&quot;')+')">'+
     T('Oligo analizi (hairpin / dimer)')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet();showBlast('+JSON.stringify(inf.seq).replace(/"/g,'&quot;')+')">'+
     T('Plazmitte ara (BLAST)')+'</button>';
  h+='<button class="btn" onclick="copyPrimer(this,'+idx+')">'+T('Diziyi kopyala')+'</button>';
  h+='<button class="btn sec" onclick="selectFeature('+idx+')">'+T('Dizide göster')+'</button>';
  h+='<button class="btn dng" onclick="deleteFeature('+idx+')">'+T('Primeri sil')+'</button>';
  openSheet(h);
}
function copyPrimer(btn,idx){ copy(primerSeq(P.features[idx]),btn,T('Kopyalandı ✓')); }

/* seçimden primer ekle */
var AP={st:1};
function showAddPrimer(){
  navTo('showAddPrimer',[]);
  if(!SEL){ sheetError(T('Önce dizide bir bölge seçin.')); return; }
  var s=P.seq.slice(SEL.a,SEL.b);
  var tmF=tmNN(s,{}), tmR=tmNN(rc(s),{});
  var h='<h2>'+T('Primer ekle')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
     ' · '+num(SEL.b-SEL.a)+' nt</span></div>';
  h+='<div class="kv"><span class="k">Tm</span><span class="v">'+(tmF?tmF.toFixed(1):'—')+' °C · GC '+
     gcPct(s).toFixed(0)+'%</span></div>';
  h+='<label class="fl">'+T('Ad')+'</label><input class="inp" id="pmName" placeholder="'+T('primer')+' 1">';
  h+='<label class="fl">'+T('Yön')+'</label><select class="inp" id="pmStrand" onchange="AP.st=+this.value;showAddPrimer()">'+
     '<option value="1"'+(AP.st!==-1?' selected':'')+'>'+T('İleri (düz iplik)')+" — 5'-"+esc(trunc(s,18))+"-3'</option>"+
     '<option value="-1"'+(AP.st===-1?' selected':'')+'>'+T('Geri (ters tamamlayıcı)')+" — 5'-"+esc(trunc(rc(s),18))+"-3'</option></select>";
  /* 5′ kuyruk: enzim bölgesi, etiket, elle baz… */
  var w=(AP.st===-1)?'R':'F';
  h+=tailBox(w,'showAddPrimer()');
  var core=(AP.st===-1)?rc(s):s, full=tailSeq(w)+core;
  h+='<h3 class="sub">'+T('Sonuç')+'</h3>';
  h+=oligoRow(AP.st===-1?'R':'F',full,
      (tailSeq(w).length?T('kuyruk')+' '+tailSeq(w).length+' + ':'')+core.length+' nt '+T('oturan')+
      ' · Tm '+((AP.st===-1?tmR:tmF)||0).toFixed(1)+' °C ('+T('oturan kısım')+')');
  h+='<button class="btn" onclick="doAddPrimer()">'+T('Ekle')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
}
function doAddPrimer(){
  var nm=(document.getElementById('pmName').value||'').trim()||T('primer');
  var st=AP.st||1;
  var w=(st===-1)?'R':'F', tail=tailSeq(w);
  var core=P.seq.slice(SEL.a,SEL.b); if(st===-1) core=rc(core);
  addFeature(nm,'primer_bind',st,SEL.a,SEL.b,
             tail?(tail.length+" nt 5\u2032 "+T('kuyruk')+': '+tail):'');
  if(tail){
    var f=P.features[P.features.length-1];
    for(var i=P.features.length-1;i>=0;i--) if(P.features[i].name===nm){ f=P.features[i]; break; }
    f.primerSeq=tail+core;
  }
  PTAIL.F=[]; PTAIL.R=[];
  closeSheet(); setTab('prim');
}
/* Dizisi elle girilen primer (plazmitte bağlanma yeri aranır) */
var MP={seq:'',name:''};
function showManualPrimer(){
  navTo('showManualPrimer',[]);
  var h='<h2>'+T('Kendi primerim')+'</h2>';
  h+='<div class="note">'+T('Dizisini yapıştırın; plazmitte nereye oturduğunu bulup primer olarak kaydeder.')+'</div>';
  h+='<label class="fl">'+T('Ad')+'</label><input class="inp" id="mpName" value="'+esc(MP.name)+'">';
  h+='<label class="fl">'+T('Dizi (5′→3′)')+'</label>'+
     '<textarea class="inp m" id="mpSeq" rows="3" autocapitalize="characters" autocorrect="off" '+
     'spellcheck="false">'+esc(MP.seq)+'</textarea>';
  h+='<button class="btn sec" onclick="MP.seq=document.getElementById(\'mpSeq\').value;'+
     'MP.name=document.getElementById(\'mpName\').value;showManualPrimer()">'+T('Kontrol et')+'</button>';
  var q=String(MP.seq||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(q.length>=12&&P){
    var F=annealSite(P.seq,P.circular,q,1), R=annealSite(P.seq,P.circular,q,-1);
    var best=null,st=1;
    if(F&&(!R||F.n>=R.n)){best=F;st=1;}
    if(R&&(!F||R.n>F.n)){best=R;st=-1;}
    if(!best) h+='<div class="err">'+T('Bu plazmitte 12 nt veya üzeri eşleşme yok.')+'</div>';
    else{
      h+='<div class="kv"><span class="k">'+T('Bağlanma')+'</span><span class="v">'+
         (st>0?'→ '+T('artı iplik'):'← '+T('eksi iplik'))+' · '+num(best.at+1)+'–'+num(best.at+best.n)+
         ' · '+best.n+'/'+q.length+' nt'+(best.hits>1?' · <b class="bad">'+best.hits+' '+T('yer')+'</b>':'')+
         '</span></div>';
      h+='<div class="kv"><span class="k">Tm</span><span class="v">'+
         (best.tm?best.tm.toFixed(1):'—')+' °C · GC '+gcPct(q).toFixed(0)+'%</span></div>';
      if(best.tail) h+='<div class="note">'+best.tail.length+' nt 5\u2032 '+T('kuyruk')+
         ' <b class="m">'+best.tail+'</b> — '+T('kalıba oturmuyor, üründe taşınır.')+'</div>';
      h+='<button class="btn" onclick="doManualPrimer('+best.at+','+best.n+','+st+')">'+T('Primer olarak ekle')+'</button>';
    }
  }
  openSheet(h);
}
function doManualPrimer(at,n,st){
  var q=String(MP.seq||'').toUpperCase().replace(/[^ACGT]/g,'');
  var nm=(MP.name||'').trim()||T('primer');
  addFeature(nm,'primer_bind',st,at,at+n,'');
  for(var i=P.features.length-1;i>=0;i--) if(P.features[i].name===nm){ P.features[i].primerSeq=q; break; }
  MP={seq:'',name:''};
  closeSheet(); setTab('prim');
}

/* ---------- tasarım penceresi ---------- */
var DESIGN=null;
function showDesign(preA,preB){
  navTo('showDesign',[preA,preB]);
  var a=(preA!==undefined)?preA:(SEL?SEL.a:0);
  var b=(preB!==undefined)?preB:(SEL?SEL.b:Math.min(P.len,1000));
  var h='<h2>'+T('Primer tasarla')+'</h2>';
  h+='<div class="note">'+T('Hedef bölgenin iki ucuna ileri ve geri primer aranır. Bölgeyi dizide seçerek ya da aşağıdan yazarak belirleyin.')+'</div>';
  h+='<label class="fl">'+T('Hedef bölge')+'</label><div style="display:flex;gap:8px">'+
     '<input class="inp" id="dgA" inputmode="numeric" value="'+(a+1)+'">'+
     '<input class="inp" id="dgB" inputmode="numeric" value="'+b+'"></div>';
  h+='<label class="fl">Tm (°C) — '+T('en az / hedef / en çok')+'</label><div style="display:flex;gap:6px">'+
     '<input class="inp" id="dgTmMin" inputmode="decimal" value="'+PRIMER_DEF.tmMin+'">'+
     '<input class="inp" id="dgTmOpt" inputmode="decimal" value="'+PRIMER_DEF.tmOpt+'">'+
     '<input class="inp" id="dgTmMax" inputmode="decimal" value="'+PRIMER_DEF.tmMax+'"></div>';
  h+='<label class="fl">'+T('Uzunluk (nt)')+'</label><div style="display:flex;gap:8px">'+
     '<input class="inp" id="dgLmin" inputmode="numeric" value="'+PRIMER_DEF.lenMin+'">'+
     '<input class="inp" id="dgLmax" inputmode="numeric" value="'+PRIMER_DEF.lenMax+'"></div>';
  h+='<label class="fl">GC (%)</label><div style="display:flex;gap:8px">'+
     '<input class="inp" id="dgGmin" inputmode="numeric" value="'+PRIMER_DEF.gcMin+'">'+
     '<input class="inp" id="dgGmax" inputmode="numeric" value="'+PRIMER_DEF.gcMax+'"></div>';
  h+='<label class="fl">'+T('Na⁺ (mM) / primer (nM)')+'</label><div style="display:flex;gap:8px">'+
     '<input class="inp" id="dgNa" inputmode="numeric" value="'+PRIMER_DEF.na+'">'+
     '<input class="inp" id="dgConc" inputmode="numeric" value="'+PRIMER_DEF.conc+'"></div>';
  h+='<label class="fl"><input type="checkbox" id="dgClamp" checked> '+T("3' GC kelepçesi iste")+'</label>';
  h+='<h3 class="sub">'+T('5′ kuyruklar (isteğe bağlı)')+'</h3>';
  h+='<div class="note sm">'+T('Enzim bölgesi, etiket, linker ya da elle baz ekleyin — tasarlanan her çifte uygulanır.')+'</div>';
  h+=tailBox('F','showDesign('+(preA!==undefined?preA:'undefined')+','+(preB!==undefined?preB:'undefined')+')');
  h+=tailBox('R','showDesign('+(preA!==undefined?preA:'undefined')+','+(preB!==undefined?preB:'undefined')+')');
  h+='<button class="btn" onclick="runDesign()">'+T('Tasarla')+'</button>';
  h+='<div id="dgOut"></div>';
  openSheet(h);
  if(DESIGN&&DESIGN.pairs&&DESIGN.pairs.length) renderDesign(DESIGN,0);
}
function runDesign(){
  var a=parseInt(document.getElementById('dgA').value,10)-1;
  var b=parseInt(document.getElementById('dgB').value,10);
  if(!isFinite(a)||!isFinite(b)||b<=a){ document.getElementById('dgOut').innerHTML=
    '<div class="err">'+T('Geçerli bir bölge girin.')+'</div>'; return; }
  a=Math.max(0,a); b=Math.min(P.len,b);
  var opts={
    tmMin:parseFloat(document.getElementById('dgTmMin').value),
    tmOpt:parseFloat(document.getElementById('dgTmOpt').value),
    tmMax:parseFloat(document.getElementById('dgTmMax').value),
    lenMin:parseInt(document.getElementById('dgLmin').value,10),
    lenMax:parseInt(document.getElementById('dgLmax').value,10),
    gcMin:parseFloat(document.getElementById('dgGmin').value),
    gcMax:parseFloat(document.getElementById('dgGmax').value),
    na:parseFloat(document.getElementById('dgNa').value),
    conc:parseFloat(document.getElementById('dgConc').value),
    gcClamp:document.getElementById('dgClamp').checked
  };
  var t0=Date.now();
  var r=designPrimers(P.seq,a,b,opts);
  DESIGN=r;
  renderDesign(r,Date.now()-t0);
}
function renderDesign(r,ms){
  var h='';
  if(!r.pairs.length){ h='<div class="err">'+T('Bu ölçütlerle aday bulunamadı. Tm veya uzunluk aralığını genişletin.')+'</div>'; }
  else{
    h+='<div class="sechead">'+T('En iyi çiftler')+'</div>';
    for(var i=0;i<r.pairs.length;i++){
      var pr=r.pairs[i];
      h+='<div class="pcard">'+
        '<div class="ph"><b>'+T('Çift')+' '+(i+1)+'</b><span>'+T('ürün')+' '+num(pr.product)+' bp · ΔTm '+
        pr.dtm.toFixed(1)+'°C'+(pr.cross>=5?' · '+T('çapraz dimer')+' '+pr.cross:'')+'</span></div>'+
        primerLine(pr.f,'F',i,tailSeq('F'))+primerLine(pr.r,'R',i,tailSeq('R'))+
        '<button class="btn sec" style="margin-top:8px" onclick="addPair('+i+')">'+
        T('İkisini de ekle')+'</button></div>';
    }
    h+='<div class="note">'+ms+' ms · '+T('Tm: nearest-neighbour (SantaLucia), girilen tuz ve primer derişimiyle.')+'</div>';
  }
  var el=document.getElementById('dgOut');
  if(el) el.innerHTML=h;
}
function primerLine(p,tag,pi,tail){
  tail=tail||'';
  return '<div class="pline"><span class="tag'+(tag==='R'?' r':'')+'">'+tag+'</span>'+
    '<code>'+(tail?'<i style="color:#e0a96d;font-style:normal">'+tail+'</i>':'')+p.seq+'</code>'+
    '<div class="pmeta">'+(tail?T('kuyruk')+' '+tail.length+' + ':'')+
    p.tm.toFixed(1)+'°C · '+p.len+' nt · GC '+p.gc.toFixed(0)+'%'+
    (p.dgHp<-0.5?' · ΔGhp '+p.dgHp.toFixed(1):'')+
    (p.dgSd<-0.5?' · ΔGdim '+p.dgSd.toFixed(1):'')+
    (p.warn.length?' · <i>'+esc(p.warn.join(', '))+'</i>':'')+
    '</div>'+
    '<div class="pmeta"><a href="#" onclick="closeSheet();showOligoAnalysis('+
      JSON.stringify(p.seq).replace(/"/g,'&quot;')+',\''+tag+'\');return false">'+
      T('analiz')+'</a> · <a href="#" onclick="closeSheet();showBlast('+
      JSON.stringify(p.seq).replace(/"/g,'&quot;')+');return false">'+T('plazmitte ara')+'</a>'+
      (tail?' · '+T('toplam')+' '+(tail.length+p.len)+' nt':'')+'</div>'+
    '</div>';
}
function addPair(i){
  var pr=DESIGN.pairs[i];
  var base=primers().length;
  var tf=tailSeq('F'), tr=tailSeq('R');
  function put(nm,st,a,b,tm,tail,core){
    addFeature(nm,'primer_bind',st,a,b,'Tm '+tm.toFixed(1)+'°C'+
      (tail?' · '+tail.length+" nt 5\u2032 "+T('kuyruk'):''));
    if(tail) for(var k=P.features.length-1;k>=0;k--)
      if(P.features[k].name===nm){ P.features[k].primerSeq=tail+core; break; }
  }
  put(T('primer')+' '+(base+1)+'F',1,pr.f.start,pr.f.end,pr.f.tm,tf,pr.f.seq);
  put(T('primer')+' '+(base+2)+'R',-1,pr.r.start,pr.r.end,pr.r.tm,tr,pr.r.seq);
  PTAIL.F=[]; PTAIL.R=[];
  closeSheet(); setTab('prim');
}

var LIBRARY = [{"name":"EGFP","type":"CDS","desc":"Enhanced green fluorescent protein","seq":"ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCAAGCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAG"},{"name":"ATP7B","type":"CDS","desc":"Human copper-transporting ATPase 2 (1465 aa)","seq":"ATGCCTGAACAGGAGAGACAGATCACAGCCAGAGAAGGGGCCAGTCGGAAAATCTTATCTAAGCTTTCTTTGCCTACCCGTGCCTGGGAACCAGCAATGAAGAAGAGTTTTGCTTTTGACAATGTTGGCTATGAAGGTGGTCTGGATGGCCTGGGCCCTTCTTCTCAGGTGGCCACCAGCACAGTCAGGATCTTGGGCATGACTTGCCAGTCATGTGTGAAGTCCATTGAGGACAGGATTTCCAATTTGAAAGGCATCATCAGCATGAAGGTTTCCCTGGAACAAGGCAGTGCCACTGTGAAATATGTGCCATCGGTTGTGTGCCTGCAACAGGTTTGCCATCAAATTGGGGACATGGGCTTCGAGGCCAGCATTGCAGAAGGAAAGGCAGCCTCCTGGCCCTCAAGGTCCTTGCCTGCCCAGGAGGCTGTGGTCAAGCTCCGGGTGGAGGGCATGACCTGCCAGTCCTGTGTCAGCTCCATTGAAGGCAAGGTCCGGAAACTGCAAGGAGTAGTGAGAGTCAAAGTCTCACTCAGCAACCAAGAGGCCGTCATCACTTATCAGCCTTATCTCATTCAGCCCGAAGACCTCAGGGACCATGTAAATGACATGGGATTTGAAGCTGCCATCAAGAGCAAAGTGGCTCCCTTAAGCCTGGGACCAATTGATATTGAGCGGTTACAAAGCACTAACCCAAAGAGACCTTTATCTTCTGCTAACCAGAATTTTAATAATTCTGAGACCTTGGGGCACCAAGGAAGCCATGTGGTCACCCTCCAACTGAGAATAGATGGAATGCATTGTAAGTCTTGCGTCTTGAATATTGAAGAAAATATTGGCCAGCTCCTAGGGGTTCAAAGTATTCAAGTCTCCTTGGAGAACAAAACTGCCCAAGTAAAGTATGACCCTTCTTGTACCAGCCCAGTGGCTCTGCAGAGGGCTATCGAGGCACTTCCACCTGGGAATTTTAAAGTTTCTCTTCCTGATGGAGCCGAAGGGAGTGGGACAGATCACAGGTCTTCCAGTTCTCATTCCCCTGGCTCCCCACCGAGAAACCAGGTCCAGGGCACATGCAGTACCACTCTGATTGCCATTGCCGGCATGACCTGTGCATCCTGTGTCCATTCCATTGAAGGCATGATCTCCCAACTGGAAGGGGTGCAGCAAATATCGGTGTCTTTGGCCGAAGGGACTGCAACAGTTCTTTATAATCCCGCTGTAATTAGCCCAGAAGAACTCAGAGCTGCTATAGAAGACATGGGATTTGAGGCTTCAGTCGTTTCTGAAAGCTGTTCTACTAACCCTCTTGGAAACCACAGTGCTGGGAATTCCATGGTGCAAACTACAGATGGTACACCTACATCTCTGCAGGAAGTGGCTCCCCACACTGGGAGGCTCCCTGCAAACCATGCCCCGGACATCTTGGCAAAGTCCCCACAATCAACCAGAGCAGTGGCACCGCAGAAGTGCTTCTTACAGATCAAAGGCATGACCTGTGCATCCTGTGTGTCTAACATAGAAAGGAATCTGCAGAAAGAAGCTGGTGTTCTCTCCGTGTTGGTTGCCTTGATGGCAGGAAAGGCAGAGATCAAGTATGACCCAGAGGTCATCCAGCCCCTCGAGATAGCTCAGTTCATCCAGGACCTGGGTTTTGAGGCAGCAGTCATGGAGGACTACGCAGGCTCCGATGGCAACATTGAGCTGACAATCACAGGGATGACCTGCGCGTCCTGTGTCCACAACATAGAGTCCAAACTCACGAGGACAAATGGCATCACTTATGCCTCCGTTGCCCTTGCCACCAGCAAAGCCCTTGTTAAGTTTGACCCGGAAATTATCGGTCCACGGGATATTATCAAAATTATTGAGGAAATTGGCTTTCATGCTTCCCTGGCCCAGAGAAACCCCAACGCTCATCACTTGGACCACAAGATGGAAATAAAGCAGTGGAAGAAGTCTTTCCTGTGCAGCCTGGTGTTTGGCATCCCTGTCATGGCCTTAATGATCTATATGCTGATACCCAGCAACGAGCCCCACCAGTCCATGGTCCTGGACCACAACATCATTCCAGGACTGTCCATTCTAAATCTCATCTTCTTTATCTTGTGTACCTTTGTCCAGCTCCTCGGTGGGTGGTACTTCTACGTTCAGGCCTACAAATCTCTGAGACACAGGTCAGCCAACATGGACGTGCTCATCGTCCTGGCCACAAGCATTGCTTATGTTTATTCTCTGGTCATCCTGGTGGTTGCTGTGGCTGAGAAGGCGGAGAGGAGCCCTGTGACATTCTTCGACACGCCCCCCATGCTCTTTGTGTTCATTGCCCTGGGCCGGTGGCTGGAACACTTGGCAAAGAGCAAAACCTCAGAAGCCCTGGCTAAACTCATGTCTCTCCAAGCCACAGAAGCCACCGTTGTGACCCTTGGTGAGGACAATTTAATCATCAGGGAGGAGCAAGTCCCCATGGAGCTGGTGCAGCGGGGCGATATCGTCAAGGTGGTCCCTGGGGGAAAGTTTCCAGTGGATGGGAAAGTCCTGGAAGGCAATACCATGGCTGATGAGTCCCTCATCACAGGAGAAGCCATGCCAGTCACTAAGAAACCCGGAAGCACTGTAATTGCGGGGTCTATAAATGCACATGGCTCTGTGCTCATTAAAGCTACCCACGTGGGCAATGACACCACTTTGGCTCAGATTGTGAAACTGGTGGAAGAGGCTCAGATGTCAAAGGCACCCATTCAGCAGCTGGCTGACCGGTTTAGTGGATATTTTGTCCCATTTATCATCATCATGTCAACTTTGACGTTGGTGGTATGGATTGTAATCGGTTTTATCGATTTTGGTGTTGTTCAGAAATACTTTCCTAACCCCAACAAGCACATCTCCCAGACAGAGGTGATCATCCGGTTTGCTTTCCAGACGTCCATCACGGTGCTGTGCATTGCCTGCCCCTGCTCCCTGGGGCTGGCCACGCCCACGGCTGTCATGGTGGGCACCGGGGTGGCCGCGCAGAACGGCATCCTCATCAAGGGAGGCAAGCCCCTGGAGATGGCGCACAAGATAAAGACTGTGATGTTTGACAAGACTGGCACCATTACCCATGGCGTCCCCAGGGTCATGCGGGTGCTCCTGCTGGGGGATGTGGCCACACTGCCCCTCAGGAAGGTTCTGGCTGTGGTGGGGACTGCGGAGGCCAGCAGTGAACACCCCTTGGGCGTGGCAGTCACCAAATACTGTAAAGAGGAACTTGGAACAGAGACCTTGGGATACTGCACGGACTTCCAGGCAGTGCCAGGCTGTGGAATTGGGTGCAAAGTCAGCAACGTGGAAGGCATCCTGGCCCACAGTGAGCGCCCTTTGAGTGCACCGGCCAGTCACCTGAATGAGGCTGGCAGCCTTCCCGCAGAAAAAGATGCAGCCCCCCAGACCTTCTCTGTGCTGATTGGAAACCGTGAGTGGCTGAGGCGCAACGGTTTAACCATTTCTAGCGATGTCAGTGACGCTATGACAGACCACGAGATGAAAGGACAGACAGCCATCCTGGTGGCTATTGACGGTGTGCTCTGTGGGATGATCGCAATCGCAGACGCTGTCAAGCAGGAGGCTGCCCTGGCTGTGCACACGCTGCAGAGCATGGGTGTGGACGTGGTTCTGATCACGGGGGACAACCGGAAGACAGCCAGAGCTATTGCCACCCAGGTTGGCATCAACAAAGTCTTTGCAGAGGTGCTGCCTTCGCACAAGGTGGCCAAGGTCCAGGAGCTCCAGAATAAAGGGAAGAAAGTCGCCATGGTGGGGGATGGGGTCAATGACTCCCCGGCCTTGGCCCAGGCAGACATGGGTGTGGCCATTGGCACCGGCACGGATGTGGCCATCGAGGCAGCCGACGTCGTCCTTATCAGAAATGATTTGCTGGATGTGGTGGCTAGCATTCACCTTTCCAAGAGGACTGTCCGAAGGATACGCATCAACCTGGTCCTGGCACTGATTTATAACCTGGTTGGGATACCCATTGCAGCAGGTGTCTTCATGCCCATCGGCATTGTGCTGCAGCCCTGGATGGGCTCAGCGGCCATGGCAGCCTCCTCTGTGTCTGTGGTGCTCTCATCCCTGCAGCTCAAGTGCTATAAGAAGCCTGACCTGGAGAGGTATGAGGCACAGGCGCATGGCCACATGAAGCCCCTGACGGCATCCCAGGTCAGTGTGCACATAGGCATGGATGACAGGTGGCGGGACTCCCCCAGGGCCACACCATGGGACCAGGTCAGCTATGTCAGCCAGGTGTCGCTGTCCTCCCTGACGTCCGACAAGCCATCTCGGCACAGCGCTGCAGCAGACGATGATGGGGACAAGTGGTCTCTGCTCCTGAATGGCAGGGATGAGGAGCAGTACATC"},{"name":"PuroR","type":"CDS","desc":"Puromycin N-acetyltransferase (pac)","seq":"ATGACCGAGTACAAGCCCACGGTGCGCCTCGCCACCCGCGACGACGTCCCCAGGGCCGTACGCACCCTCGCCGCCGCGTTCGCCGACTACCCCGCCACGCGCCACACCGTCGATCCGGACCGCCACATCGAGCGGGTCACCGAGCTGCAAGAACTCTTCCTCACGCGCGTCGGGCTCGACATCGGCAAGGTGTGGGTCGCGGACGACGGCGCCGCGGTGGCGGTCTGGACCACGCCGGAGAGCGTCGAAGCGGGGGCGGTGTTCGCCGAGATCGGCCCGCGCATGGCCGAGTTGAGCGGTTCCCGGCTGGCCGCGCAGCAACAGATGGAAGGCCTCCTGGCGCCGCACCGGCCCAAGGAGCCCGCGTGGTTCCTGGCCACCGTCGGCGTCTCGCCCGACCACCAGGGCAAGGGTCTGGGCAGCGCCGTCGTGCTCCCCGGAGTGGAGGCGGCCGAGCGCGCCGGGGTGCCCGCCTTCCTGGAGACCTCCGCGCCCCGCAACCTCCCCTTCTACGAGCGGCTCGGCTTCACCGTCACCGCCGACGTCGAGGTGCCCGAAGGACCGCGCACCTGGTGCATGACCCGCAAGCCCGGTGCCTGA"},{"name":"AmpR","type":"CDS","desc":"Beta-lactamase (bla)","seq":"ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTATTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGACCGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTGGGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCAATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAACAATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCCGGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATTGCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTCAGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTCACTGATTAAGCATTGGTAA"},{"name":"MMLV LTR","type":"LTR","desc":"Moloney murine leukemia virus long terminal repeat","seq":"CTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGAACAGCTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGTCCCCAGATGCGGTCCAGCCCTCAGCAGTTTCTAGAGAACCATCAGATGTTTCCAGGGTGCCCCAAGGACCTGAAATGACCCTGTGCCTTATTTGAACTAACCAATCAGTTCGCTTCTCGCTTCTGTTCGCGCGCTTCTGCTCCCCGAGCTCAATAAAAGAGCCCACAACCCCTCACTCGGGGCGCCAGTCCTCCGATTGACTGAGTCGCCCGGGTACCCGTGTATCCAATAAACCCTCTTGCAGTTGCATCCGACTTGTGGTCTCGCTGTTCCTTGGGAGGGTCTCCTCTGAGTGATTGACTACCCGTCAGCGGGGGTCTTTCA"},{"name":"ori","type":"rep_origin","desc":"High-copy-number pUC/pMB1 origin of replication","seq":"TTGAGATCCTTTTTTTCTGCGCGTAATCTGCTGCTTGCAAACAAAAAAACCACCGCTACCAGCGGTGGTTTGTTTGCCGGATCAAGAGCTACCAACTCTTTTTCCGAAGGTAACTGGCTTCAGCAGAGCGCAGATACCAAATACTGTTCTTCTAGTGTAGCCGTAGTTAGGCCACCACTTCAAGAACTCTGTAGCACCGCCTACATACCTCGCTCTGCTAATCCTGTTACCAGTGGCTGCTGCCAGTGGCGATAAGTCGTGTCTTACCGGGTTGGACTCAAGACGATAGTTACCGGATAAGGCGCAGCGGTCGGGCTGAACGGGGGGTTCGTGCACACAGCCCAGCTTGGAGCGAACGACCTACACCGAACTGAGATACCTACAGCGTGAGCTATGAGAAAGCGCCACGCTTCCCGAAGGGAGAAAGGCGGACAGGTATCCGGTAAGCGGCAGGGTCGGAACAGGAGAGCGCACGAGGGAGCTTCCAGGGGGAAACGCCTGGTATCTTTATAGTCCTGTCGGGTTTCGCCACCTCTGACTTGAGCGTCGATTTTTGTGATGCTCGTCAGGGGGGCGGAGCCTATGGAAA"}];
var SAMPLE_NAME = "GFP-ATP7B / pBABE-puro";
var SAMPLE_SEQ  = "CTGCAGCCTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGAACAGCTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGTCCCCAGATGCGGTCCAGCCCTCAGCAGTTTCTAGAGAACCATCAGATGTTTCCAGGGTGCCCCAAGGACCTGAAATGACCCTGTGCCTTATTTGAACTAACCAATCAGTTCGCTTCTCGCTTCTGTTCGCGCGCTTCTGCTCCCCGAGCTCAATAAAAGAGCCCACAACCCCTCACTCGGGGCGCCAGTCCTCCGATTGACTGAGTCGCCCGGGTACCCGTGTATCCAATAAACCCTCTTGCAGTTGCATCCGACTTGTGGTCTCGCTGTTCCTTGGGAGGGTCTCCTCTGAGTGATTGACTACCCGTCAGCGGGGGTCTTTCATTTGGGGGCTCGTCCGGGATCGGGAGACCCCTGCCCAGGGACCACCGACCCACCACCGGGAGGCAAGCTGGCCAGCAACTTATCTGTGTCTGTCCGATTGTCTAGTGTCTATGACTGATTTTATGCGCCTGCGTCGGTACTAGTTAGCTAACTAGCTCTGTATCTGGCGGACCCGTGGTGGAACTGACGAGTTCTGAACACCCGGCCGCAACCCTGGGAGACGTCCCAGGGACTTTGGGGGCCGTTTTTGTGGCCCGACCTGAGGAAGGGAGTCGATGTGGAATCCGACCCCGTCAGGATATGTGGTTCTGGTAGGAGACGAGAACCTAAAACAGTTCCCGCCTCCGTCTGAATTTTTGCTTTCGGTTTGGAACCGAAGCCGCGCGTCTTGTCTGCTGCAGCGCTGCAGCATCGTTCTGTGTTGTCTCTGTCTGACTGTGTTTCTGTATTTGTCTGAAAATTAGGGCCAGACTGTTACCACTCCCTTAAGTTTGACCTTAGGTCACTGGAAAGATGTCGAGCGGATCGCTCACAACCAGTCGGTAGATGTCAAGAAGAGACGTTGGGTTACCTTCTGCTCTGCAGAATGGCCAACCTTTAACGTCGGATGGCCGCGAGACGGCACCTTTAACCGAGACCTCATCACCCAGGTTAAGATCAAGGTCTTTTCACCTGGCCCGCATGGACACCCAGACCAGGTCCCCTACATCGTGACCTGGGAAGCCTTGGCTTTTGACCCCCCTCCCTGGGTCAAGCCCTTTGTACACCCTAAGCCTCCGCCTCCTCTTCCTCCATCCGCCCCGTCTCTCCCCCTTGAACCTCCTCGTTCGACCCCGCCTCGATCCTCCCTTTATCCAGCCCTCACTCCTTCTCTAGGCGCCGGCCGGATCCCCGGTCGCCACCATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCAAGCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTCCGGACTCAGATCCATGCCTGAACAGGAGAGACAGATCACAGCCAGAGAAGGGGCCAGTCGGAAAATCTTATCTAAGCTTTCTTTGCCTACCCGTGCCTGGGAACCAGCAATGAAGAAGAGTTTTGCTTTTGACAATGTTGGCTATGAAGGTGGTCTGGATGGCCTGGGCCCTTCTTCTCAGGTGGCCACCAGCACAGTCAGGATCTTGGGCATGACTTGCCAGTCATGTGTGAAGTCCATTGAGGACAGGATTTCCAATTTGAAAGGCATCATCAGCATGAAGGTTTCCCTGGAACAAGGCAGTGCCACTGTGAAATATGTGCCATCGGTTGTGTGCCTGCAACAGGTTTGCCATCAAATTGGGGACATGGGCTTCGAGGCCAGCATTGCAGAAGGAAAGGCAGCCTCCTGGCCCTCAAGGTCCTTGCCTGCCCAGGAGGCTGTGGTCAAGCTCCGGGTGGAGGGCATGACCTGCCAGTCCTGTGTCAGCTCCATTGAAGGCAAGGTCCGGAAACTGCAAGGAGTAGTGAGAGTCAAAGTCTCACTCAGCAACCAAGAGGCCGTCATCACTTATCAGCCTTATCTCATTCAGCCCGAAGACCTCAGGGACCATGTAAATGACATGGGATTTGAAGCTGCCATCAAGAGCAAAGTGGCTCCCTTAAGCCTGGGACCAATTGATATTGAGCGGTTACAAAGCACTAACCCAAAGAGACCTTTATCTTCTGCTAACCAGAATTTTAATAATTCTGAGACCTTGGGGCACCAAGGAAGCCATGTGGTCACCCTCCAACTGAGAATAGATGGAATGCATTGTAAGTCTTGCGTCTTGAATATTGAAGAAAATATTGGCCAGCTCCTAGGGGTTCAAAGTATTCAAGTCTCCTTGGAGAACAAAACTGCCCAAGTAAAGTATGACCCTTCTTGTACCAGCCCAGTGGCTCTGCAGAGGGCTATCGAGGCACTTCCACCTGGGAATTTTAAAGTTTCTCTTCCTGATGGAGCCGAAGGGAGTGGGACAGATCACAGGTCTTCCAGTTCTCATTCCCCTGGCTCCCCACCGAGAAACCAGGTCCAGGGCACATGCAGTACCACTCTGATTGCCATTGCCGGCATGACCTGTGCATCCTGTGTCCATTCCATTGAAGGCATGATCTCCCAACTGGAAGGGGTGCAGCAAATATCGGTGTCTTTGGCCGAAGGGACTGCAACAGTTCTTTATAATCCCGCTGTAATTAGCCCAGAAGAACTCAGAGCTGCTATAGAAGACATGGGATTTGAGGCTTCAGTCGTTTCTGAAAGCTGTTCTACTAACCCTCTTGGAAACCACAGTGCTGGGAATTCCATGGTGCAAACTACAGATGGTACACCTACATCTCTGCAGGAAGTGGCTCCCCACACTGGGAGGCTCCCTGCAAACCATGCCCCGGACATCTTGGCAAAGTCCCCACAATCAACCAGAGCAGTGGCACCGCAGAAGTGCTTCTTACAGATCAAAGGCATGACCTGTGCATCCTGTGTGTCTAACATAGAAAGGAATCTGCAGAAAGAAGCTGGTGTTCTCTCCGTGTTGGTTGCCTTGATGGCAGGAAAGGCAGAGATCAAGTATGACCCAGAGGTCATCCAGCCCCTCGAGATAGCTCAGTTCATCCAGGACCTGGGTTTTGAGGCAGCAGTCATGGAGGACTACGCAGGCTCCGATGGCAACATTGAGCTGACAATCACAGGGATGACCTGCGCGTCCTGTGTCCACAACATAGAGTCCAAACTCACGAGGACAAATGGCATCACTTATGCCTCCGTTGCCCTTGCCACCAGCAAAGCCCTTGTTAAGTTTGACCCGGAAATTATCGGTCCACGGGATATTATCAAAATTATTGAGGAAATTGGCTTTCATGCTTCCCTGGCCCAGAGAAACCCCAACGCTCATCACTTGGACCACAAGATGGAAATAAAGCAGTGGAAGAAGTCTTTCCTGTGCAGCCTGGTGTTTGGCATCCCTGTCATGGCCTTAATGATCTATATGCTGATACCCAGCAACGAGCCCCACCAGTCCATGGTCCTGGACCACAACATCATTCCAGGACTGTCCATTCTAAATCTCATCTTCTTTATCTTGTGTACCTTTGTCCAGCTCCTCGGTGGGTGGTACTTCTACGTTCAGGCCTACAAATCTCTGAGACACAGGTCAGCCAACATGGACGTGCTCATCGTCCTGGCCACAAGCATTGCTTATGTTTATTCTCTGGTCATCCTGGTGGTTGCTGTGGCTGAGAAGGCGGAGAGGAGCCCTGTGACATTCTTCGACACGCCCCCCATGCTCTTTGTGTTCATTGCCCTGGGCCGGTGGCTGGAACACTTGGCAAAGAGCAAAACCTCAGAAGCCCTGGCTAAACTCATGTCTCTCCAAGCCACAGAAGCCACCGTTGTGACCCTTGGTGAGGACAATTTAATCATCAGGGAGGAGCAAGTCCCCATGGAGCTGGTGCAGCGGGGCGATATCGTCAAGGTGGTCCCTGGGGGAAAGTTTCCAGTGGATGGGAAAGTCCTGGAAGGCAATACCATGGCTGATGAGTCCCTCATCACAGGAGAAGCCATGCCAGTCACTAAGAAACCCGGAAGCACTGTAATTGCGGGGTCTATAAATGCACATGGCTCTGTGCTCATTAAAGCTACCCACGTGGGCAATGACACCACTTTGGCTCAGATTGTGAAACTGGTGGAAGAGGCTCAGATGTCAAAGGCACCCATTCAGCAGCTGGCTGACCGGTTTAGTGGATATTTTGTCCCATTTATCATCATCATGTCAACTTTGACGTTGGTGGTATGGATTGTAATCGGTTTTATCGATTTTGGTGTTGTTCAGAAATACTTTCCTAACCCCAACAAGCACATCTCCCAGACAGAGGTGATCATCCGGTTTGCTTTCCAGACGTCCATCACGGTGCTGTGCATTGCCTGCCCCTGCTCCCTGGGGCTGGCCACGCCCACGGCTGTCATGGTGGGCACCGGGGTGGCCGCGCAGAACGGCATCCTCATCAAGGGAGGCAAGCCCCTGGAGATGGCGCACAAGATAAAGACTGTGATGTTTGACAAGACTGGCACCATTACCCATGGCGTCCCCAGGGTCATGCGGGTGCTCCTGCTGGGGGATGTGGCCACACTGCCCCTCAGGAAGGTTCTGGCTGTGGTGGGGACTGCGGAGGCCAGCAGTGAACACCCCTTGGGCGTGGCAGTCACCAAATACTGTAAAGAGGAACTTGGAACAGAGACCTTGGGATACTGCACGGACTTCCAGGCAGTGCCAGGCTGTGGAATTGGGTGCAAAGTCAGCAACGTGGAAGGCATCCTGGCCCACAGTGAGCGCCCTTTGAGTGCACCGGCCAGTCACCTGAATGAGGCTGGCAGCCTTCCCGCAGAAAAAGATGCAGCCCCCCAGACCTTCTCTGTGCTGATTGGAAACCGTGAGTGGCTGAGGCGCAACGGTTTAACCATTTCTAGCGATGTCAGTGACGCTATGACAGACCACGAGATGAAAGGACAGACAGCCATCCTGGTGGCTATTGACGGTGTGCTCTGTGGGATGATCGCAATCGCAGACGCTGTCAAGCAGGAGGCTGCCCTGGCTGTGCACACGCTGCAGAGCATGGGTGTGGACGTGGTTCTGATCACGGGGGACAACCGGAAGACAGCCAGAGCTATTGCCACCCAGGTTGGCATCAACAAAGTCTTTGCAGAGGTGCTGCCTTCGCACAAGGTGGCCAAGGTCCAGGAGCTCCAGAATAAAGGGAAGAAAGTCGCCATGGTGGGGGATGGGGTCAATGACTCCCCGGCCTTGGCCCAGGCAGACATGGGTGTGGCCATTGGCACCGGCACGGATGTGGCCATCGAGGCAGCCGACGTCGTCCTTATCAGAAATGATTTGCTGGATGTGGTGGCTAGCATTCACCTTTCCAAGAGGACTGTCCGAAGGATACGCATCAACCTGGTCCTGGCACTGATTTATAACCTGGTTGGGATACCCATTGCAGCAGGTGTCTTCATGCCCATCGGCATTGTGCTGCAGCCCTGGATGGGCTCAGCGGCCATGGCAGCCTCCTCTGTGTCTGTGGTGCTCTCATCCCTGCAGCTCAAGTGCTATAAGAAGCCTGACCTGGAGAGGTATGAGGCACAGGCGCATGGCCACATGAAGCCCCTGACGGCATCCCAGGTCAGTGTGCACATAGGCATGGATGACAGGTGGCGGGACTCCCCCAGGGCCACACCATGGGACCAGGTCAGCTATGTCAGCCAGGTGTCGCTGTCCTCCCTGACGTCCGACAAGCCATCTCGGCACAGCGCTGCAGCAGACGATGATGGGGACAAGTGGTCTCTGCTCCTGAATGGCAGGGATGAGGAGCAGTACATCTGATGACTTCAGGCAGGCGGGCCGGGGCAGGGACTTGCCTCCACTCACCATAAGCTGAGCAGGACAGCCGGATCCCAGTGTGGTGGTACGTAGGAATTCGCCAGCACAGTGGTCGACCCTGTGGAATGTGTGTCAGTTAGGGTGTGGAAAGTCCCCAGGCTCCCCAGCAGGCAGAAGTATGCAAAGCATGCATCTCAATTAGTCAGCAACCAGGTGTGGAAAGTCCCCAGGCTCCCCAGCAGGCAGAAGTATGCAAAGCATGCATCTCAATTAGTCAGCAACCATAGTCCCGCCCCTAACTCCGCCCATCCCGCCCCTAACTCCGCCCAGTTCCGCCCATTCTCCGCCCCATGGCTGACTAATTTTTTTTATTTATGCAGAGGCCGAGGCCGCCTCGGCCTCTGAGCTATTCCAGAAGTAGTGAGGAGGCTTTTTTGGAGGCCTAGGCTTTTGCAAAAAGCTTACCATGACCGAGTACAAGCCCACGGTGCGCCTCGCCACCCGCGACGACGTCCCCAGGGCCGTACGCACCCTCGCCGCCGCGTTCGCCGACTACCCCGCCACGCGCCACACCGTCGATCCGGACCGCCACATCGAGCGGGTCACCGAGCTGCAAGAACTCTTCCTCACGCGCGTCGGGCTCGACATCGGCAAGGTGTGGGTCGCGGACGACGGCGCCGCGGTGGCGGTCTGGACCACGCCGGAGAGCGTCGAAGCGGGGGCGGTGTTCGCCGAGATCGGCCCGCGCATGGCCGAGTTGAGCGGTTCCCGGCTGGCCGCGCAGCAACAGATGGAAGGCCTCCTGGCGCCGCACCGGCCCAAGGAGCCCGCGTGGTTCCTGGCCACCGTCGGCGTCTCGCCCGACCACCAGGGCAAGGGTCTGGGCAGCGCCGTCGTGCTCCCCGGAGTGGAGGCGGCCGAGCGCGCCGGGGTGCCCGCCTTCCTGGAGACCTCCGCGCCCCGCAACCTCCCCTTCTACGAGCGGCTCGGCTTCACCGTCACCGCCGACGTCGAGGTGCCCGAAGGACCGCGCACCTGGTGCATGACCCGCAAGCCCGGTGCCTGACGCCCGCCCCACGACCCGCAGCGCCCGACCGAAAGGAGCGCACGACCCCATGCATCGATAAAATAAAAGATTTTATTTAGTCTCCAGAAAAAGGGGGGAATGAAAGACCCCACCTGTAGGTTTGGCAAGCTAGCTTAAGTAACGCCATTTTGCAAGGCATGGAAAAATACATAACTGAGAATAGAGAAGTTCAGATCAAGGTCAGGAACAGATGGAACAGCTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGAACAGCTGAATATGGGCCAAACAGGATATCTGTGGTAAGCAGTTCCTGCCCCGGCTCAGGGCCAAGAACAGATGGTCCCCAGATGCGGTCCAGCCCTCAGCAGTTTCTAGAGAACCATCAGATGTTTCCAGGGTGCCCCAAGGACCTGAAATGACCCTGTGCCTTATTTGAACTAACCAATCAGTTCGCTTCTCGCTTCTGTTCGCGCGCTTCTGCTCCCCGAGCTCAATAAAAGAGCCCACAACCCCTCACTCGGGGCGCCAGTCCTCCGATTGACTGAGTCGCCCGGGTACCCGTGTATCCAATAAACCCTCTTGCAGTTGCATCCGACTTGTGGTCTCGCTGTTCCTTGGGAGGGTCTCCTCTGAGTGATTGACTACCCGTCAGCGGGGGTCTTTCACATGCAGCATGTATCAAAATTAATTTGGTTTTTTTTCTTAAGTATTTACATTAAATGGCCATAGTTGCATTAATGAATCGGCCAACGCGCGGGGAGAGGCGGTTTGCGTATTGGGCGCTCTTCCGCTTCCTCGCTCACTGACTCGCTGCGCTCGGTCGTTCGGCTGCGGCGAGCGGTATCAGCTCACTCAAAGGCGGTAATACGGTTATCCACAGAATCAGGGGATAACGCAGGAAAGAACATGTGAGCAAAAGGCCAGCAAAAGGCCAGGAACCGTAAAAAGGCCGCGTTGCTGGCGTTTTTCCATAGGCTCCGCCCCCCTGACGAGCATCACAAAAATCGACGCTCAAGTCAGAGGTGGCGAAACCCGACAGGACTATAAAGATACCAGGCGTTTCCCCCTGGAAGCTCCCTCGTGCGCTCTCCTGTTCCGACCCTGCCGCTTACCGGATACCTGTCCGCCTTTCTCCCTTCGGGAAGCGTGGCGCTTTCTCATAGCTCACGCTGTAGGTATCTCAGTTCGGTGTAGGTCGTTCGCTCCAAGCTGGGCTGTGTGCACGAACCCCCCGTTCAGCCCGACCGCTGCGCCTTATCCGGTAACTATCGTCTTGAGTCCAACCCGGTAAGACACGACTTATCGCCACTGGCAGCAGCCACTGGTAACAGGATTAGCAGAGCGAGGTATGTAGGCGGTGCTACAGAGTTCTTGAAGTGGTGGCCTAACTACGGCTACACTAGAAGAACAGTATTTGGTATCTGCGCTCTGCTGAAGCCAGTTACCTTCGGAAAAAGAGTTGGTAGCTCTTGATCCGGCAAACAAACCACCGCTGGTAGCGGTGGTTTTTTTGTTTGCAAGCAGCAGATTACGCGCAGAAAAAAAGGATCTCAAGAAGATCCTTTGATCTTTTCTACGGGGTCTGACGCTCAGTGGAACGAAAACTCACGTTAAGGGATTTTGGTCATGAGATTATCAAAAAGGATCTTCACCTAGATCCTTTTGCGGCCGCAAATCAATCTAAAGTATATATGAGTAAACTTGGTCTGACAGTTACCAATGCTTAATCAGTGAGGCACCTATCTCAGCGATCTGTCTATTTCGTTCATCCATAGTTGCCTGACTCCCCGTCGTGTAGATAACTACGATACGGGAGGGCTTACCATCTGGCCCCAGTGCTGCAATGATACCGCGAGACCCACGCTCACCGGCTCCAGATTTATCAGCAATAAACCAGCCAGCCGGAAGGGCCGAGCGCAGAAGTGGTCCTGCAACTTTATCCGCCTCCATCCAGTCTATTAATTGTTGCCGGGAAGCTAGAGTAAGTAGTTCGCCAGTTAATAGTTTGCGCAACGTTGTTGCCATTGCTACAGGCATCGTGGTGTCACGCTCGTCGTTTGGTATGGCTTCATTCAGCTCCGGTTCCCAACGATCAAGGCGAGTTACATGATCCCCCATGTTGTGCAAAAAAGCGGTTAGCTCCTTCGGTCCTCCGATCGTTGTCAGAAGTAAGTTGGCCGCAGTGTTATCACTCATGGTTATGGCAGCACTGCATAATTCTCTTACTGTCATGCCATCCGTAAGATGCTTTTCTGTGACTGGTGAGTACTCAACCAAGTCATTCTGAGAATAGTGTATGCGGCGACCGAGTTGCTCTTGCCCGGCGTCAATACGGGATAATACCGCGCCACATAGCAGAACTTTAAAAGTGCTCATCATTGGAAAACGTTCTTCGGGGCGAAAACTCTCAAGGATCTTACCGCTGTTGAGATCCAGTTCGATGTAACCCACTCGTGCACCCAACTGATCTTCAGCATCTTTTACTTTCACCAGCGTTTCTGGGTGAGCAAAAACAGGAAGGCAAAATGCCGCAAAAAAGGGAATAAGGGCGACACGGAAATGTTGAATACTCATACTCTTCCTTTTTCAATATTATTGAAGCATTTATCAGGGTTATTGTCTCATGAGCGGATACATATTTGAATGTATTTAGAAAAATAAACAAATAGGGGTTCCGCGCACATTTCCCCGAAAAGTGCCAC";

/* ---------- dil ---------- */
var LANG='tr';
try{ var _l=localStorage.getItem('plazmit:lang'); if(_l==='en'||_l==='tr')LANG=_l; }catch(e){}