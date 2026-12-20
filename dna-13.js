
function loadParts(then){
  if(PARTS){ then&&then(); return; }
  if(PL.loading) return;
  PL.loading=true; PARTSERR=null;
  var done=function(){ PL.loading=false; then&&then(); };
  try{
    partsFetch().then(function(j){
      PARTS=j;
      /* arama için küçük harf önbelleği */
      for(var i=0;i<PARTS.p.length;i++){
        var x=PARTS.p[i];
        x._k=((x.n||'')+' '+(x.d||'')+' '+(x.c||'')).toLowerCase();
      }
      done();
    }).catch(function(e){ PARTSERR=String(e.message||e); done(); });
  }catch(e){ PARTSERR=String(e); done(); }
}
function partSeq(x){
  if(x.s) return x.s;
  if(x.aa) return backTranslate(x.aa,ORG);
  return '';
}
function backTranslate(aa,org){
  var out='';
  for(var i=0;i<aa.length;i++){
    var c=bestCodon(aa[i],org);
    out+=c||'NNN';
  }
  return out;
}
function partLen(x){ return x.s?x.s.length:(x.aa?x.aa.length*3:0); }
function catName(c){
  if(!PARTS) return c;
  for(var i=0;i<PARTS.cats.length;i++) if(PARTS.cats[i][0]===c) return T(PARTS.cats[i][1]);
  return c;
}
function showParts(){
  navTo('showParts',[]);
  if(!PARTS){
    openSheet('<h2>'+T('Parça kütüphanesi')+'</h2><div class="note">'+
      (PARTSERR?('<b class="bad">'+T('Kütüphane yüklenemedi')+'</b>: '+esc(PARTSERR)):
                T('Kütüphane indiriliyor…'))+'</div>');
    if(!PARTSERR) loadParts(function(){ if(NAV_CUR&&NAV_CUR.f==='showParts') showParts(); });
    return;
  }
  var h='<h2>'+T('Parça kütüphanesi')+'</h2>';
  h+='<div class="note sm">'+PARTS.p.length+' '+T('parça')+' · '+
     T('promoter, UTR, polyA, etiket, linker, hedefleme sinyali, raportör, markör…')+'</div>';
  h+=searchBox('plq',PL.q,T('parça ara — ad ya da açıklama'));
  /* kategori çipleri */
  var counts={}, i;
  for(i=0;i<PARTS.p.length;i++) counts[PARTS.p[i].c]=(counts[PARTS.p[i].c]||0)+1;
  h+='<div class="chips">';
  h+='<button class="chip'+(PL.cat?'':' on')+'" onclick="PL.cat=\'\';showParts()">'+
     T('hepsi')+'<em>'+PARTS.p.length+'</em></button>';
  for(i=0;i<PARTS.cats.length;i++){
    var c=PARTS.cats[i][0]; if(!counts[c]) continue;
    h+='<button class="chip'+(PL.cat===c?' on':'')+'" onclick="PL.cat=\''+c+'\';showParts()">'+
       T(PARTS.cats[i][1])+'<em>'+counts[c]+'</em></button>';
  }
  h+='</div>';
  var q=(PL.q||'').trim().toLowerCase();
  var list=[];
  for(i=0;i<PARTS.p.length;i++){
    var x=PARTS.p[i];
    if(PL.cat&&x.c!==PL.cat) continue;
    if(q&&x._k.indexOf(q)<0) continue;
    list.push(x);
  }
  h+='<div class="kv"><span class="k">'+T('Eşleşen')+'</span><span class="v">'+list.length+'</span></div>';
  if(!list.length) h+='<div class="empty">'+T('Eşleşen parça yok.')+'</div>';
  for(i=0;i<Math.min(list.length,80);i++){
    var p2=list[i];
    h+='<div class="frag" onclick="showPart('+p2.i+')" style="cursor:pointer">'+
       '<b>'+num(partLen(p2))+' bp</b>'+
       '<span>'+esc(trunc(p2.n,30))+' · '+catName(p2.c)+(p2.aa?' · '+T('protein'):'')+'</span>'+
       (p2.d?'<em>'+esc(trunc(p2.d,70))+'</em>':'')+'</div>';
  }
  if(list.length>80) h+='<div class="note">'+T('İlk 80 gösteriliyor — aramayı daraltın.')+'</div>';
  h+='<div class="note sm">'+T('Kaynak')+': '+PARTS.src.map(function(s){
      return esc(s.n)+(s.l?' ('+esc(s.l)+')':''); }).join(' · ')+'</div>';
  openSheet(h);
}
function showPart(idx){
  navTo('showPart',[idx]);
  var x=PARTS&&PARTS.p[idx]; if(!x){ sheetError(T('Parça bulunamadı.')); return; }
  PL.sel=idx;
  var s=partSeq(x);
  var h='<h2>'+esc(x.n)+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Tür')+'</span><span class="v">'+catName(x.c)+
     ' · '+esc(x.t)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v">'+num(s.length)+' bp'+
     (x.aa?' · '+x.aa.length+' aa':'')+'</span></div>';
  if(x.d) h+='<div class="note">'+esc(x.d)+'</div>';
  if(x.aa){
    h+='<div class="kv"><span class="k">'+T('Aminoasit')+'</span><span class="v m">'+x.aa+'</span></div>';
    h+='<div class="note warn">'+T('Bu parça aminoasit olarak tanımlı. Aşağıdaki DNA, seçili organizmanın')+
       ' ('+esc(CUT[ORG]?CUT[ORG].n:ORG)+') '+T('en sık kodonlarıyla geri çevrildi — istersen Kodon aracıyla farklı optimize edebilirsin.')+'</div>';
  }
  h+='<div class="pcode sm">'+s+'</div>';
  h+='<div class="kv"><span class="k">GC</span><span class="v">'+gcPct(s).toFixed(0)+'%</span></div>';
  /* bu plazmitte zaten var mı */
  if(P&&s.length>=12){
    var at=P.seq.indexOf(s), atr=P.seq.indexOf(rc(s));
    if(at>=0||atr>=0)
      h+='<div class="note">'+T('Bu dizi plazmitte zaten var')+': '+num((at>=0?at:atr)+1)+
         (atr>=0&&at<0?' ('+T('ters iplik')+')':'')+'</div>';
  }
  h+='<button class="btn sec" onclick="copy(\''+s+'\',this,T(\'Kopyalandı ✓\'))">'+T('Diziyi kopyala')+'</button>';
  if(P){
    h+='<h3 class="sub">'+T('Plazmite ekle')+'</h3>';
    if(SEL&&SEL.b>SEL.a)
      h+='<button class="btn" onclick="insertPart('+idx+',\'repl\')">'+
         T('Seçili bölgenin yerine koy')+' ('+num(SEL.b-SEL.a)+' bp)</button>';
    if(CARET!==null&&CARET!==undefined)
      h+='<button class="btn" onclick="insertPart('+idx+',\'caret\')">'+
         T('İmlecin olduğu yere ekle')+' ('+num(CARET)+')</button>';
    if(!(SEL&&SEL.b>SEL.a)&&(CARET===null||CARET===undefined))
      h+='<div class="note">'+T('Dizi sekmesinde bir yere dokunup imleci koyun ya da bir bölge seçin; sonra buraya dönün.')+'</div>';
    h+='<label class="chk"><input type="checkbox" id="plFeat" checked> '+
       T('eklenen parçayı feature olarak işaretle')+'</label>';
  }
  openSheet(h);
}
function insertPart(idx,how){
  var x=PARTS&&PARTS.p[idx]; if(!x||!P) return;
  var s=partSeq(x); if(!s) return;
  var mk=(document.getElementById('plFeat')||{checked:true}).checked;
  var a,b;
  if(how==='repl'&&SEL&&SEL.b>SEL.a){ a=SEL.a; b=SEL.b; }
  else if(how==='caret'&&CARET!==null){ a=CARET; b=CARET; }
  else return;
  editSeq(a,b,s);
  if(P.hist&&P.hist.length) P.hist[P.hist.length-1].d+=' · '+T('parça')+': '+x.n;
  if(mk) addFeature(x.n, x.t==='protein_part'?'misc_feature':x.t, 1, a, a+s.length, 
                    (x.d||'')+(x.aa?' · '+T('aminoasitten geri çevrildi'):''));
  closeSheet(); setTab('seq');
}

/* ===================== Plazmid araçları ===================== */
function showPlasmidTools(){
  navTo('showPlasmidTools',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var h='<h2>'+T('Plazmid araçları')+'</h2>';
  h+='<button class="btn sec" onclick="showORFs()">'+T('ORF bulucu')+'</button>';
  h+='<button class="btn sec" onclick="showStats()">'+T('Dizi istatistikleri')+'</button>';
  h+='<button class="btn sec" onclick="showDigest()">'+T('Sanal kesim ve jel')+'</button>';
  h+='<button class="btn sec" onclick="showMapEnz()">'+T('Haritada enzim göster')+'</button>';
  h+='<button class="btn sec" onclick="showAlign()">'+T('Dizi hizala (Sanger okuması)')+'</button>';
  h+='<label class="fl">'+T('Diziyi dönüştür')+'</label>';
  if(P.circular) h+='<button class="btn sec" onclick="showLinearize()">'+T('Kesim bölgesinden lineerleştir')+'</button>';
  h+='<button class="btn sec" onclick="showRotate()">'+T('Başlangıç noktasını kaydır')+'</button>';
  h+='<button class="btn sec" onclick="flipAll()">'+T('Tüm diziyi ters-tümleyici yap')+'</button>';
  h+='<label class="fl">'+T('Dışa aktar')+'</label>';
  h+='<button class="btn sec" onclick="exportFasta(this)">'+T('FASTA dosyası indir')+'</button>';
  h+='<button class="btn sec" onclick="exportGB(this)">'+T('GenBank dosyası indir')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet();setTab(\'map\');setTimeout(function(){exportMapPNG();},300)">'+
     T('Harita görüntüsünü indir (PNG)')+'</button>';
  openSheet(h);
}
function flipAll(){
  snapshot();
  var L=P.len, fs=[];
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    fs.push({name:f.name,type:f.type,desc:f.desc,
             strand:f.strand===-1?1:-1,
             start:L-f.end+1,end:L-f.start+1});
  }
  P.seq=rc(P.seq); P.features=fs;
  hist(T('Ters tümleyene çevrildi'), num(L)+' bp · '+P.features.length+' feature '+T('yeniden eşlendi'));
  closeSheet(); renderAll(); save();
}
function showRotate(){
  navTo('showRotate',[]);
  var h='<h2>'+T('Başlangıç noktasını kaydır')+'</h2>';
  h+='<div class="note">'+T('Dairesel haritada 1 numaralı bazın nereye düşeceğini seçin. Feature konumları birlikte kayar.')+'</div>';
  h+='<label class="fl">'+T('Yeni başlangıç (bp)')+'</label>'+
     '<input class="inp" id="rotPos" type="number" min="1" max="'+P.len+'" value="'+(SEL?SEL.a+1:1)+'">';
  h+='<button class="btn" onclick="doRotate()">'+T('Kaydır')+'</button>';
  openSheet(h);
}
function doRotate(){
  var p=parseInt(document.getElementById('rotPos').value,10);
  if(!(p>=1&&p<=P.len)){ sheetError(T('Geçersiz konum.')); return; }
  snapshot();
  var L=P.len, off=p-1;
  P.seq=P.seq.slice(off)+P.seq.slice(0,off);
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    f.start=((f.start-1-off+L)%L)+1;
    f.end=((f.end-1-off+L)%L)+1;
  }
  hist(T('Başlangıç noktası kaydırıldı'), T('eski')+' '+num(p)+' → 1');
  closeSheet(); renderAll(); save();
}
function showLinearize(){
  navTo('showLinearize',[]);
  var all=cutSites().filter(function(e){return e.n===1;});
  var h='<h2>'+T('Lineerleştir')+'</h2>';
  if(!all.length){ h+='<div class="empty">'+T('Tek kesen enzim yok.')+'</div>'; openSheet(h); return; }
  h+='<div class="note">'+T('Tek kesen bir enzim seçin; plazmit o noktadan açılır.')+'</div>';
  h+='<div class="enzpick">';
  for(var i=0;i<all.length;i++)
    h+='<button class="chip" onclick="doLinearize(\''+all[i].name+'\')">'+all[i].name+'</button>';
  h+='</div>';
  openSheet(h);
}
function doLinearize(name){
  var ps=cutPositions(name);
  if(!ps.length){ sheetError(T('Kesim bulunamadı.')); return; }
  snapshot();
  var p=ps[0], L=P.len;
  P.seq=P.seq.slice(p)+P.seq.slice(0,p);
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    f.start=((f.start-1-p+L)%L)+1;
    f.end=((f.end-1-p+L)%L)+1;
  }
  P.circular=false;
  P.name=P.name+' · '+name;
  hist(T('Lineerleştirildi'), name+' · '+T('kesim')+' '+num(p)+
       (ps.length>1?' ('+ps.length+' '+T('kesimden ilki')+')':''));
  closeSheet(); renderAll(); save();
}
function exportFasta(btn){
  var w=70,out='>'+(P.name||'sequence').replace(/\s+/g,'_')+' '+P.len+' bp'+
          (P.circular?' circular':'')+'\n';
  for(var i=0;i<P.seq.length;i+=w) out+=P.seq.substr(i,w)+'\n';
  var fn=(P.name||'sequence').replace(/[^\w.-]+/g,'_')+'.fasta';
  try{
    var blob=new Blob([out],{type:'text/plain'}),a=document.createElement('a');
    a.href=URL.createObjectURL(blob); a.download=fn;
    document.body.appendChild(a); a.click();
    setTimeout(function(){URL.revokeObjectURL(a.href);a.remove();},800);
    if(btn) btn.textContent=T('İndirildi ✓');
  }catch(e){ if(btn) btn.textContent=T('İndirilemedi — metni kopyalayın'); }
}

/* ---- harita görüntüsünü PNG olarak indir ---- */
function exportMapPNG(btn){
  var host=document.getElementById('mapstage')||document.getElementById('p-map');
  var svg=host?host.querySelector('svg'):null;
  if(!svg){ sheetError(T('Önce Harita sekmesini açın.')); return; }
  if(btn) btn.textContent=T('Hazırlanıyor…');
  var clone=svg.cloneNode(true);
  clone.setAttribute('xmlns','http://www.w3.org/2000/svg');
  var vb=(clone.getAttribute('viewBox')||'0 0 400 400').split(/\s+/);
  var w=parseFloat(vb[2])||400, h=parseFloat(vb[3])||400, SC=3;
  clone.setAttribute('width',w); clone.setAttribute('height',h);
  /* canvas'a çizilirken sayfa CSS'i uygulanmaz: yazı tipini SVG'ye göm */
  clone.setAttribute('font-family','-apple-system,Helvetica Neue,Helvetica,Arial,sans-serif');
  var mono=clone.querySelectorAll('[font-family]');
  for(var fi=0;fi<mono.length;fi++)
    mono[fi].setAttribute('font-family','ui-monospace,Menlo,Consolas,monospace');
  /* arka planı ekle, şeffaf PNG olmasın */
  var bg=document.createElementNS('http://www.w3.org/2000/svg','rect');
  bg.setAttribute('x',vb[0]); bg.setAttribute('y',vb[1]);
  bg.setAttribute('width',w); bg.setAttribute('height',h);
  bg.setAttribute('fill','#0b0e12');
  clone.insertBefore(bg,clone.firstChild);
  var xml=new XMLSerializer().serializeToString(clone);
  var url='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(xml);
  var img=new Image();
  img.onload=function(){
    try{
      var cv=document.createElement('canvas');
      cv.width=Math.round(w*SC); cv.height=Math.round(h*SC);
      var g=cv.getContext('2d');
      g.fillStyle='#0b0e12'; g.fillRect(0,0,cv.width,cv.height);
      g.drawImage(img,0,0,cv.width,cv.height);
      cv.toBlob(function(blob){
        if(!blob){ if(btn) btn.textContent=T('İndirilemedi'); return; }
        var a=document.createElement('a');
        a.href=URL.createObjectURL(blob);
        a.download=((P&&P.name)||'map').replace(/[^\w.-]+/g,'_')+'_map.png';
        document.body.appendChild(a); a.click();
        setTimeout(function(){ URL.revokeObjectURL(a.href); a.remove(); },900);
        if(btn) btn.textContent=T('İndirildi ✓');
      },'image/png');
    }catch(e){ if(btn) btn.textContent=T('İndirilemedi'); }
  };
  img.onerror=function(){ if(btn) btn.textContent=T('İndirilemedi'); };
  img.src=url;
}

/* ===================== Dizi hizalama ===================== */
function showAlign(){
  navTo('showAlign',[]);
  var h='<h2>'+T('Dizi hizala')+'</h2>';
  h+='<div class="note">'+T('Sanger okuması ya da herhangi bir diziyi yapıştırın; plazmitte nereye oturduğu ve farklar gösterilir.')+'</div>';
  h+='<label class="fl">'+T('Dizi')+'</label>'+
     '<textarea id="alBox" autocapitalize="off" autocorrect="off" spellcheck="false"></textarea>';
  h+='<button class="btn" onclick="doAlign()">'+T('Hizala')+'</button>';
  openSheet(h);
}
function doAlign(){
  var q=(document.getElementById('alBox').value||'').toUpperCase().replace(/[^ACGTN]/g,'');
  if(q.length<20){ sheetError(T('En az 20 baz girin.')); return; }
  var hits=blastSeq(q,P.seq,{circular:P.circular,minLen:20,maxMm:200,max:6,seed:14});
  var h='<h2>'+T('Hizalama')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Okuma')+'</span><span class="v">'+num(q.length)+' nt</span></div>';
  if(!hits.length){ h+='<div class="empty">'+T('Eşleşme bulunamadı.')+'</div>'; openSheet(h); return; }
  var best=hits[0];
  h+='<div class="kv"><span class="k">'+T('En iyi eşleşme')+'</span><span class="v">'+
     (best.strand>0?'→':'←')+' '+num(best.start+1)+'–'+num(best.end+1)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Kapsam / kimlik')+'</span><span class="v"><b class="'+
     (best.ident>0.98?'good':best.ident>0.9?'warn':'bad')+'">'+
     (best.len/q.length*100).toFixed(0)+'% · '+(best.ident*100).toFixed(1)+'%</b></span></div>';
  h+='<div class="kv"><span class="k">'+T('Uyumsuzluk')+'</span><span class="v">'+best.mm+'</span></div>';
  /* fark listesi */
  var qs=best.strand>0?q:revc(q);
  var sub=P.seq, diffs=[];
  for(var i=0;i<best.len;i++){
    var sp=(best.start+i)%P.len;
    var qc=qs[best.qFrom+i], sc=sub[sp];
    if(qc&&sc&&qc!==sc&&qc!=='N') diffs.push({pos:sp+1,ref:sc,read:qc});
  }
  if(diffs.length){
    h+='<h3 class="sub">'+T('Farklar')+'</h3>';
    for(i=0;i<Math.min(diffs.length,30);i++){
      var d=diffs[i], fe=featureAt(d.pos-1);
      h+='<div class="frag" onclick="gotoSel('+d.pos+',1)"><b>'+d.ref+'→'+d.read+'</b>'+
         '<span>'+num(d.pos)+'</span>'+(fe?'<em>'+esc(fe)+'</em>':'')+'</div>';
    }
    if(diffs.length>30) h+='<div class="note">'+T('… ve')+' '+(diffs.length-30)+' '+T('fark daha.')+'</div>';
  } else h+='<div class="note">'+T('Hizalanan bölgede fark yok.')+'</div>';
  if(hits.length>1){
    h+='<h3 class="sub">'+T('Diğer eşleşmeler')+'</h3>';
    for(i=1;i<hits.length;i++)
      h+='<div class="bhit" onclick="gotoSel('+(hits[i].start+1)+','+hits[i].len+')"><b>'+
         (hits[i].strand>0?'→':'←')+' '+num(hits[i].start+1)+'–'+num(hits[i].end+1)+'</b>'+
         '<span>'+hits[i].len+' bp · '+(hits[i].ident*100).toFixed(0)+'%</span></div>';
  }
  h+='<div class="note">'+T('Boşluksuz hizalama: insersiyon/delesyon içeren okumalarda kapsam düşük görünebilir.')+'</div>';
  openSheet(h);
}

/* ===================== Sanal kesim ve jel =====================
   Kesim ofsetleri: NEB tanıma dizisi listesi (üst iplikteki ^ konumu). */

/* Kesim konumları: p = "p numaralı bazdan SONRA kesilir" (1-tabanlı).
   İleri eşleşme (0-tabanlı i): p = i + üst_ofset
   Ters eşleşme:                p = i + L − alt_ofset                        */
function cutPositions(name){
  var site=ENZ[name]; if(!site||!P) return [];
  var L=site.length;
  var top=CUTOFF[name]!==undefined?CUTOFF[name]:Math.floor(L/2);
  var bot=CUTBOT[name]!==undefined?CUTBOT[name]:(L-top);
  var pad=Math.max(12,L+14);
  var hay=P.circular?P.seq+P.seq.slice(0,pad):P.seq;
  var out=[],m,re=new RegExp(iupacRe(site),'g');
  function push(p){
    if(P.circular){ p=((p-1)%P.len+P.len)%P.len+1; out.push(p); }
    else if(p>=1&&p<P.len) out.push(p);
  }
  while((m=re.exec(hay))!==null){
    if(m.index<P.len) push(m.index+top);
    re.lastIndex=m.index+1;
  }
  if(site!==rc(site)){
    var re2=new RegExp(iupacRe(rc(site)),'g'),m2;
    while((m2=re2.exec(hay))!==null){
      if(m2.index<P.len) push(m2.index+L-bot);
      re2.lastIndex=m2.index+1;
    }
  }
  out.sort(function(a,b){return a-b;});
  var u=[]; for(var i=0;i<out.length;i++) if(i===0||out[i]!==out[i-1]) u.push(out[i]);
  return u;
}

/* seçili enzimlerle fragmanlar */
function digest(names){
  var cuts=[],i,j,byEnz={};
  for(i=0;i<names.length;i++){
    var ps=cutPositions(names[i]);
    byEnz[names[i]]=ps;
    for(j=0;j<ps.length;j++) cuts.push({p:ps[j],e:names[i]});
  }
  cuts.sort(function(a,b){return a.p-b.p;});
  var frags=[];
  if(!cuts.length){
    frags.push({start:1,end:P.len,len:P.len,
                left:P.circular?T('kesilmedi'):T('uç'),right:P.circular?T('kesilmedi'):T('uç'),
                uncut:true});
    return {frags:frags,cuts:cuts,byEnz:byEnz};
  }
  if(P.circular){
    for(i=0;i<cuts.length;i++){
      var a=cuts[i], b=cuts[(i+1)%cuts.length];
      var len=(b.p-a.p+P.len)%P.len; if(len===0) len=P.len;
      frags.push({start:a.p+1>P.len?1:a.p+1,end:b.p,len:len,left:a.e,right:b.e});
    }
  } else {
    var prev=0, pe=T('uç');
    for(i=0;i<cuts.length;i++){
      frags.push({start:prev+1,end:cuts[i].p,len:cuts[i].p-prev,left:pe,right:cuts[i].e});
      prev=cuts[i].p; pe=cuts[i].e;
    }
    frags.push({start:prev+1,end:P.len,len:P.len-prev,left:pe,right:T('uç')});
  }
  frags.sort(function(a,b){return b.len-a.len;});
  return {frags:frags,cuts:cuts,byEnz:byEnz};
}

/* 1 kb ladder (NEB benzeri, bp) */
var LADDER=[10000,8000,6000,5000,4000,3000,2000,1500,1000,500];
function gelSVG(frags){
  var W=320,H=300,padT=18,padB=22;
  var FLOOR=100;                       /* bu boyun altı jelde çözünmez */
  var vis=frags.map(function(f){return f.len;}).filter(function(v){return v>=FLOOR;});
  var all=(vis.length?vis:[P.len]).concat(LADDER);
  var hi=Math.max.apply(null,all)*1.15, lo=Math.min(Math.min.apply(null,all),400)*0.8;
  function y(bp){
    var t=(Math.log(hi)-Math.log(bp))/(Math.log(hi)-Math.log(lo));
    return padT+t*(H-padT-padB);
  }
  var s='<svg viewBox="0 0 '+W+' '+H+'" xmlns="http://www.w3.org/2000/svg" class="gel">';
  s+='<rect x="0" y="0" width="'+W+'" height="'+H+'" fill="#0e1216" rx="8"/>';
  var lanes=[{x:40,w:46,items:LADDER,lab:T('merdiven'),lad:true},
             {x:150,w:70,items:vis,lab:T('kesim')}];
  for(var L=0;L<lanes.length;L++){
    var ln=lanes[L];
    s+='<rect x="'+(ln.x-6)+'" y="'+(padT-8)+'" width="'+(ln.w+12)+'" height="'+(H-padT-padB+14)+
       '" fill="#141a20" rx="4"/>';
    /* aynı boyda fragman varsa bandı kalınlaştır */
    var seen={};
    for(var i=0;i<ln.items.length;i++){
      var bp=ln.items[i], k=Math.round(bp/ (bp>2000?50:10) );
      seen[k]=(seen[k]||0)+1;
    }
    var drawn={};
    for(i=0;i<ln.items.length;i++){
      var v=ln.items[i], key=Math.round(v/(v>2000?50:10));
      if(drawn[key]) continue; drawn[key]=1;
      var n=seen[key], yy=y(v), th=ln.lad?2.2:Math.min(6,2.6+n*1.4);
      var op=ln.lad?0.55:Math.min(1,0.65+n*0.15);
      s+='<rect x="'+ln.x+'" y="'+(yy-th/2).toFixed(1)+'" width="'+ln.w+'" height="'+th.toFixed(1)+
         '" fill="#cfe3ff" opacity="'+op+'" rx="1"/>';
      if(ln.lad)
        s+='<text x="'+(ln.x-9)+'" y="'+(yy+3).toFixed(1)+'" font-size="8" fill="#7d8894" text-anchor="end">'+
           (v>=1000?(v/1000)+'k':v)+'</text>';
      else
        s+='<text x="'+(ln.x+ln.w+7)+'" y="'+(yy+3).toFixed(1)+'" font-size="8.5" fill="#9fb3c8">'+
           num(v)+(n>1?' ×'+n:'')+'</text>';
    }
    s+='<text x="'+(ln.x+ln.w/2)+'" y="'+(H-7)+'" font-size="9" fill="#7d8894" text-anchor="middle">'+
       esc(ln.lab)+'</text>';
  }
  var small=frags.length-vis.length;
  if(small) s+='<text x="'+(W-6)+'" y="11" font-size="8" fill="#7d8894" text-anchor="end">'+
    small+' '+esc(T('fragman <100 bp'))+'</text>';
  return s+'</svg>';
}

var DIGEST_SEL=[];
var DIGEST_FILT='few';
function showDigest(){
  navTo('showDigest',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var cs=cutSites();
  var pick={one:function(e){return e.n===1;},
            few:function(e){return e.n>=1&&e.n<=3;},
            all:function(e){return e.n>0;}}[DIGEST_FILT];
  var all=cs.filter(pick);
  var h='<h2>'+T('Sanal kesim')+'</h2>';
  h+='<div class="seg">'+
     ['one','few','all'].map(function(v){
       var lab={one:T('tek kesen'),few:T('1–3 kesim'),all:T('hepsi')}[v];
       return '<button class="'+(DIGEST_FILT===v?'on':'')+'" onclick="DIGEST_FILT=\''+v+'\';showDigest()">'+lab+'</button>';
     }).join('')+'</div>';
  h+='<div class="enzpick scrollbox">';
  for(var i=0;i<all.length;i++){
    var e=all[i], on=DIGEST_SEL.indexOf(e.name)>=0;
    h+='<button class="chip'+(on?' on':'')+'" onclick="toggleDigest(\''+e.name+'\')">'+
       e.name+'<em>'+e.n+'</em></button>';
  }
  for(i=0;i<DIGEST_SEL.length;i++) if(!all.some(function(e){return e.name===DIGEST_SEL[i];}))
    h+='<button class="chip on" onclick="toggleDigest(\''+DIGEST_SEL[i]+'\')">'+DIGEST_SEL[i]+'</button>';
  h+='</div>';
  h+='<div class="note">'+T('En çok üç enzim. Fragman boyları gerçek kesim noktasına göredir.')+'</div>';
  if(DIGEST_SEL.length){
    var d=digest(DIGEST_SEL);
    h+='<div class="gelwrap">'+gelSVG(d.frags)+'</div>';
    h+='<div class="kv"><span class="k">'+T('Fragman')+'</span><span class="v">'+d.frags.length+
       ' · '+T('toplam')+' '+num(P.len)+' bp</span></div>';
    for(i=0;i<d.frags.length;i++){
      var f=d.frags[i];
      h+='<div class="frag" onclick="gotoSel('+f.start+',1)">'+
         '<b>'+num(f.len)+' bp</b>'+
         '<span>'+num(f.start)+'–'+num(f.end)+'</span>'+
         '<em>'+esc(f.left)+' / '+esc(f.right)+'</em>'+
         '<i onclick="event.stopPropagation();openFragment('+i+')">'+T('aç')+'</i></div>';
    }
    window.__DIG=d;
    h+='<button class="btn sec" onclick="DIGEST_SEL=[];showDigest()">'+T('Seçimi temizle')+'</button>';
  } else {
    h+='<div class="empty">'+T('Kesim görmek için enzim seçin.')+'</div>';
  }
  openSheet(h);
}
function toggleDigest(n){
  var i=DIGEST_SEL.indexOf(n);
  if(i>=0) DIGEST_SEL.splice(i,1);
  else { if(DIGEST_SEL.length>=3) DIGEST_SEL.shift(); DIGEST_SEL.push(n); }
  showDigest();
}
/* bir fragmanı yeni dizi olarak aç */
function openFragment(i){
  var d=window.__DIG; if(!d||!d.frags[i])return;
  var f=d.frags[i], seq;
  if(f.start<=f.end) seq=P.seq.slice(f.start-1,f.end);
  else seq=P.seq.slice(f.start-1)+P.seq.slice(0,f.end);
  var feats=[];
  for(var k=0;k<P.features.length;k++){
    var g=P.features[k];
    var s=g.start-f.start+1, e=g.end-f.start+1;
    if(f.start>f.end){ if(g.start<f.start){s+=P.len;e+=P.len;} }
    if(e<1||s>seq.length) continue;
    feats.push({name:g.name,type:g.type,strand:g.strand,
                start:Math.max(1,s),end:Math.min(seq.length,e),desc:g.desc,
                trunc:(s<1||e>seq.length)});
  }
  load({name:P.name+' · '+f.left+'–'+f.right+' '+num(f.len)+' bp',
        seq:seq,circular:false,features:feats,noAuto:true,
        source:T('kesim fragmanı')});
  closeSheet();
}

/* ===================== Enzim tarayıcı, arama ve detay ===================== */
var ENZQ={q:'', filt:'uniq', buf:'rCutSmart'};
function enzMatch(name,q){
  if(!q) return true;
  q=q.toUpperCase().replace(/\s+/g,'');
  if(name.toUpperCase().indexOf(q)>=0) return true;
  var site=ENZ[name]||'';
  /* dizi araması: "BsaI" gibi adlar da geçerli IUPAC harfleri içerdiği için
     yalnızca 4+ harfli düz ACGT (ya da 6+ harfli IUPAC) sorgularda devreye girer */
  var plain=/^[ACGT]{4,}$/.test(q), amb=/^[ACGTRYSWKMBDHVN]{6,}$/.test(q);
  if(!plain&&!amb) return false;
  if(site.indexOf(q)>=0) return true;
  try{
    if(new RegExp(iupacRe(site)).test(q)) return true;    /* site, sorguya uyuyor */
    if(new RegExp('^'+iupacRe(q)+'$').test(site)) return true;
  }catch(e){}
  return false;
}
function ovLabel(n){
  var o=enzOverhang(n);
  if(o.type==='blunt') return T('küt');
  return o.type+'′ '+Math.abs(o.n)+' nt';
}
function searchBox(id,val,ph){
  return '<input class="inp srch" id="'+id+'" value="'+esc(val||'')+'" placeholder="'+
    esc(ph||T('enzim adı ya da tanıma dizisi'))+'" autocapitalize="characters" '+
    'autocorrect="off" spellcheck="false">';
}
function showEnzBrowser(){
  navTo('showEnzBrowser',[]);
  var cs=P?cutSites():Object.keys(ENZ).sort().map(function(n){return {name:n,site:ENZ[n],n:-1,pos:[]};});
  var h='<h2>'+T('Enzimler')+'</h2>';
  h+=searchBox('ebQ',ENZQ.q);
  if(P){
    h+='<div class="seg sm">'+[['uniq',T('tek kesen')],['few','1–3'],['cut',T('kesenler')],
        ['none',T('kesmeyen')],['all',T('hepsi')]].map(function(x){
        return '<button class="'+(ENZQ.filt===x[0]?'on':'')+'" onclick="ENZQ.filt=\''+x[0]+'\';showEnzBrowser()">'+x[1]+'</button>';
      }).join('')+'</div>';
  }
  var f={uniq:function(e){return e.n===1;},few:function(e){return e.n>=1&&e.n<=3;},
         cut:function(e){return e.n>0;},none:function(e){return e.n===0;},
         all:function(){return true;}}[P?ENZQ.filt:'all'];
  var list=cs.filter(f).filter(function(e){return enzMatch(e.name,ENZQ.q);});
  h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+list.length+' / '+
     Object.keys(ENZ).length+'</span></div>';
  h+='<div class="enzlist">';
  for(var i=0;i<Math.min(list.length,120);i++){
    var e=list[i], inf=ENZINFO[e.name]||{};
    h+='<div class="erow" onclick="showEnzSheet(\''+e.name+'\')">'+
       '<div class="en"><b>'+e.name+'</b><code>'+siteMark(e.name)+'</code></div>'+
       '<div class="em">'+ovLabel(e.name)+' · '+(inf.buf||'')+
       (P&&e.n>=0?' · '+(e.n?e.n+' '+T('kesim'):T('kesmiyor')):'')+'</div></div>';
  }
  h+='</div>';
  if(list.length>120) h+='<div class="note">'+T('İlk 120 gösteriliyor — aramayı daraltın.')+'</div>';
  if(!list.length) h+='<div class="empty">'+T('Eşleşen enzim yok.')+'</div>';
  h+='<div class="note">'+T('Veriler NEB NEBuffer performans tablosundan türetilmiştir.')+'</div>';
  openSheet(h);
  var q=document.getElementById('ebQ');
  if(q){ q.addEventListener('input',function(){ ENZQ.q=this.value; showEnzBrowser();
      var e2=document.getElementById('ebQ'); if(e2){e2.focus(); e2.setSelectionRange(e2.value.length,e2.value.length);} }); }
}
/* tanıma dizisini kesim yerine ^ koyarak göster */
function siteMark(n){
  var s=ENZ[n], o=enzOverhang(n);
  if(o.top>=0&&o.top<=s.length) return s.slice(0,o.top)+'▾'+s.slice(o.top);
  return s+'('+o.top+'/'+o.bot+')';
}
/* ---- tek enzim detayı ---- */
function showEnzSheet(nm){
  navTo('showEnzSheet',[nm]);
  var site=ENZ[nm]; if(!site){ sheetError(T('Enzim bulunamadı.')); return; }
  var inf=ENZINFO[nm]||{}, o=enzOverhang(nm);
  var h='<h2>'+nm+'</h2>';
  h+='<div class="pcode">'+siteDouble(nm)+'</div>';
  h+='<div class="kv"><span class="k">'+T('Tanıma dizisi')+'</span><span class="v m">'+site+' ('+site.length+' bp)</span></div>';
  h+='<div class="kv"><span class="k">'+T('Uç')+'</span><span class="v">'+ovLabel(nm)+
     (o.type!=='blunt'?' · <code>'+ovConsensus(nm)+'</code>':'')+'</span></div>';
  if(inf.buf){
    h+='<div class="kv"><span class="k">'+T('Önerilen tampon')+'</span><span class="v"><b>'+esc(inf.buf)+'</b></span></div>';
    h+='<div class="bufbars">';
    for(var i=0;i<4;i++){
      var a=inf.act[i], best=(a===Math.max.apply(null,inf.act));
      h+='<div class="bb"><span>'+NEBUF[i]+'</span>'+
         '<div class="bbar"><i style="width:'+Math.max(3,a)+'%;background:'+
         (a>=100?'#5fcf8a':a>=75?'#8bbf6a':a>=50?'#e0a96d':a>=25?'#d98b5a':'#8a5a5a')+'"></i></div>'+
         '<em>'+(a<=5?'<10':a)+'%</em></div>';
    }
    h+='</div>';
    h+='<div class="kv"><span class="k">'+T('İnkübasyon')+'</span><span class="v">'+inf.temp+' °C</span></div>';
    h+='<div class="kv"><span class="k">'+T('Isıyla inaktivasyon')+'</span><span class="v">'+
       (inf.heat==='No'?T('yok'):inf.heat+' °C, 20 dk')+'</span></div>';
    var mm=['Dam','Dcm','CpG'];
    h+='<div class="kv"><span class="k">'+T('Metilasyon')+'</span><span class="v">'+
       mm.map(function(x,k){ var v=inf.meth[k]; return x+': '+(METH[v]?T(METH[v]):v); }).join('<br>')+'</span></div>';
  }
  /* izoşizomerler ve uyumlu uçlar */
  var iso=[],compat=[];
  for(var n2 in ENZ) if(ENZ.hasOwnProperty(n2)&&n2!==nm){
    if(ENZ[n2]===site) iso.push(n2);
    var o2=enzOverhang(n2);
    if(o2.type===o.type&&o.type!=='blunt'&&Math.abs(o2.n)===Math.abs(o.n)&&
       ovConsensus(n2)===ovConsensus(nm)&&ovConsensus(nm).indexOf('N')<0) compat.push(n2);
  }
  if(iso.length) h+='<div class="kv"><span class="k">'+T('İzoşizomer')+'</span><span class="v">'+iso.join(', ')+'</span></div>';
  if(compat.length) h+='<div class="kv"><span class="k">'+T('Uyumlu uç')+'</span><span class="v">'+compat.slice(0,10).join(', ')+'</span></div>';

  /* açık dizideki kesimler */
  if(P){
    var ps=cutPositions(nm);
    h+='<h3 class="sub">'+T('Bu dizideki kesimler')+'</h3>';
    if(!ps.length) h+='<div class="note">'+T('Kesmiyor.')+'</div>';
    else{
      h+='<div class="kv"><span class="k">'+T('Kesim sayısı')+'</span><span class="v"><b>'+ps.length+'</b></span></div>';
      for(var k=0;k<Math.min(ps.length,20);k++){
        var fe=featureAt(ps[k]-1);
        h+='<div class="bhit" onclick="gotoSel('+ps[k]+',1)"><b>'+num(ps[k])+'</b>'+
           '<span>'+T('kesim bu bazdan sonra')+'</span>'+(fe?'<em>'+esc(fe)+'</em>':'')+'</div>';
      }
      if(ps.length>20) h+='<div class="note">… +'+(ps.length-20)+'</div>';
      var onMap=MAPENZ.indexOf(nm)>=0;
      h+='<button class="btn sec" onclick="toggleMapEnz(\''+nm+'\');showEnzSheet(\''+nm+'\')">'+
         (onMap?T('Haritadan kaldır'):T('Haritada göster'))+'</button>';
      if(ps.length===1&&P.circular)
        h+='<button class="btn sec" onclick="doLinearize(\''+nm+'\')">'+T('Buradan lineerleştir')+'</button>';
      h+='<button class="btn sec" onclick="DIGEST_SEL=[\''+nm+'\'];showDigest()">'+T('Bu enzimle kes')+'</button>';
    }
  }
  openSheet(h);
}
/* çift iplikli kesim gösterimi: üst iplikte ▾, alt iplikte ▴ */
function siteDouble(nm){
  var s=ENZ[nm], o=enzOverhang(nm), L=s.length;
  if(o.top<0||o.top>L||o.bot<0||o.bot>L)
    return "5'-"+s+"(" +o.top+"/"+o.bot+")-3'";
  var topLine=s.slice(0,o.top)+'<b>\u25be</b>'+s.slice(o.top);
  var low=''; for(var i=0;i<L;i++) low+=comp(s[i]);
  var botLine=low.slice(0,o.bot)+'<b>\u25b4</b>'+low.slice(o.bot);
  return "5'-"+topLine+"-3'<br>3'-"+botLine+"-5'";
}
/* çıkıntı dizisi (sabitse göster, IUPAC varsa N ile) */
function ovConsensus(nm){
  var s=ENZ[nm], o=enzOverhang(nm);
  var a=Math.min(o.top,o.bot), b=Math.max(o.top,o.bot);
  if(a<0||b>s.length) return '';
  return s.slice(a,b);
}

function renderEnz(){
  var p=document.getElementById('p-enz');
  if(!P){p.innerHTML=emptyMsg();return;}
  var all=cutSites();
  var sets={unique:all.filter(function(e){return e.n===1;}),
            few:all.filter(function(e){return e.n>=2&&e.n<=3;}),
            none:all.filter(function(e){return e.n===0;})};
  var h='<div style="padding:10px 16px 0">'+
    '<div class="btnrow"><button class="btn" style="margin-top:0" onclick="showDigest()">'+
    T('Sanal kesim ve jel')+'</button>'+
    '<button class="btn sec" style="margin-top:0" onclick="showEnzBrowser()">'+T('Enzim ara')+'</button></div>'+
    '<button class="btn sec" onclick="showMapEnz()">'+T('Haritada enzim göster')+
    (MAPENZ.length?' ('+MAPENZ.length+')':'')+'</button>'+
    searchBox('enzTabQ',enzTabQ,T('enzim adı ya da dizi — ör. GAATTC'))+'</div>';
  h+='<div class="seg" id="enzseg">'+
    '<button data-v="unique" class="'+(enzFilter==='unique'?'on':'')+'">'+T('Tek kesen')+' ('+sets.unique.length+')</button>'+
    '<button data-v="few" class="'+(enzFilter==='few'?'on':'')+'">'+T('2–3 kesen')+'</button>'+
    '<button data-v="none" class="'+(enzFilter==='none'?'on':'')+'">'+T('Kesmeyen')+'</button></div>';
  var L2=sets[enzFilter].filter(function(e){return enzMatch(e.name,enzTabQ);});
  if(!L2.length) h+='<div class="empty">'+(enzTabQ?T('Eşleşen enzim yok.'):T('Bu grupta enzim yok.'))+'</div>';
  else{ h+='<div class="list">';
    for(var i=0;i<Math.min(L2.length,150);i++){ var e=L2[i], inf=ENZINFO[e.name]||{};
      h+='<div class="row" data-enz="'+e.name+'"><div class="swatch" style="background:#5a6673"></div>'+
        '<div class="main"><div class="nm">'+e.name+'</div><div class="meta m">'+siteMark(e.name)+
        ' · '+ovLabel(e.name)+(inf.buf?' · '+esc(inf.buf):'')+'</div></div>'+
        '<div class="rt">'+(e.n?e.pos.slice(0,3).map(num).join(', ')+(e.n>3?'…':''):T('yok'))+'</div></div>';}
    h+='</div>';}
  h+='<div class="note" style="padding:0 16px 20px">'+
     T('Konumlar kesim noktasıdır (o bazdan sonra kesilir).')+' '+
     (P.circular?T('Dairesel dizi olarak, başlangıcı geçen bölgeler de tarandı.'):
      T('Dizi lineer kabul edildi — + menüsünden değiştirebilirsiniz.'))+' '+
     Object.keys(ENZ).length+' '+T('enzim yüklü.')+'</div>';
  p.innerHTML=h;
  var q=document.getElementById('enzTabQ');
  if(q){ q.addEventListener('input',function(){ enzTabQ=this.value; renderEnz();
      var e2=document.getElementById('enzTabQ'); if(e2){e2.focus(); e2.setSelectionRange(e2.value.length,e2.value.length);} }); }
}
var enzTabQ='';

/* ==================================================================
   SHEET
   ================================================================== */
var sheet=document.getElementById('sheet'),scrim=document.getElementById('scrim'),
    sbody=document.getElementById('sheetbody');
/* ---- panel gezinme yığını: her panel kendini açan çağrıyı kaydeder ---- */
var NAV=[], NAV_CUR=null, NAV_SKIP=false;
function navTo(fn,args){
  /* fn: fonksiyon adı (string), args: dizi */
  if(NAV_CUR && NAV_CUR.f===fn){ NAV_CUR={f:fn,a:args||[]}; return; }   /* kendini yeniliyor */
  if(NAV_CUR && !NAV_SKIP) NAV.push(NAV_CUR);
  NAV_CUR={f:fn,a:args||[]};
  NAV_SKIP=false;
  if(NAV.length>24) NAV.shift();
}
function navReplace(fn,args){ NAV_CUR={f:fn,a:args||[]}; }
function navBack(){
  if(!NAV.length){ closeSheet(); return; }
  var p=NAV.pop();
  NAV_CUR=null; NAV_SKIP=true;
  try{ window[p.f].apply(null,p.a); }catch(e){ closeSheet(); return; }
  NAV_CUR=p;
}
function navReset(){ NAV=[]; NAV_CUR=null; NAV_SKIP=false; }
function syncBack(){
  var bb=document.getElementById('sheetback');
  if(bb) bb.style.visibility=NAV.length?'visible':'hidden';
  if(sbody) sbody.classList.toggle('hasback',!!NAV.length);
  if(sheet) sheet.classList.toggle('hasback',!!NAV.length);
}
var _sheetPrev=null;
function openSheet(html){
  /* aynı panel kendini yeniliyorsa kaydırma konumu korunur */
  var same = NAV_CUR && _sheetPrev===NAV_CUR.f;
  var keep = same ? sbody.scrollTop : 0;
  sbody.innerHTML=html;
  _sheetPrev = NAV_CUR?NAV_CUR.f:null;
  sheet.classList.add('on'); scrim.classList.add('on');
  sbody.scrollTop=keep;
  syncBack();
}
function closeSheet(){sheet.classList.remove('on');scrim.classList.remove('on');navReset();}
scrim.addEventListener('click',closeSheet);
document.getElementById('sheetclose').addEventListener('click',closeSheet);
document.getElementById('sheetback').addEventListener('click',navBack);
(function(){
  var grab=document.querySelector('.grabwrap'),y0=null;
  grab.addEventListener('touchstart',function(e){y0=e.touches[0].clientY;sheet.style.transition='none';},{passive:true});
  grab.addEventListener('touchmove',function(e){
    if(y0===null)return;
    sheet.style.transform='translateY('+Math.max(0,e.touches[0].clientY-y0)+'px)';},{passive:true});
  grab.addEventListener('touchend',function(e){
    if(y0===null)return;
    var dy=Math.max(0,e.changedTouches[0].clientY-y0);
    sheet.style.transition='';sheet.style.transform='';
    if(dy>70)closeSheet(); y0=null;});
})();
function sheetError(msg){openSheet('<h2>'+T('Hata')+'</h2><div class="err">'+msg+
  '</div><button class="btn sec" onclick="closeSheet()">'+T('Kapat')+'</button>');}

function showFeature(idx){
  navTo('showFeature',[idx]);
  var f=P.features[idx]; if(!f)return;
  selected=idx; renderMap(); renderFeatures();
  var len=f.end-f.start+1, sub=P.seq.slice(f.start-1,f.end), disp=f.strand===-1?rc(sub):sub;
  var h='<h2 style="border-left:4px solid '+colFor(f)+';padding-left:9px">'+esc(f.name)+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Tip')+'</span><span class="v m">'+esc(f.type)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(f.start)+' – '+num(f.end)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('İplik')+'</span><span class="v">'+T(f.strand===-1?'ters (complement)':'düz')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v">'+num(len)+' bp</span></div>';
  if(isCoding(f)){
    var prot=translate(disp).replace(/\*$/,'');
    h+='<div class="kv"><span class="k">'+T('Protein')+'</span><span class="v">'+prot.length+' aa</span></div>';
    h+='<div class="note">'+T('Protein dizisi')+'</div><div class="seqblock">'+prot+'</div>';}
  var q=f.qual||{};
  for(var k in q){ if(!q.hasOwnProperty(k))continue;
    if(k==='translation'||/^ApEinfo/.test(k))continue;
    h+='<div class="kv"><span class="k">'+esc(k)+'</span><span class="v">'+esc(trunc(q[k],160))+'</span></div>';}
  h+='<div class="note">'+T('Nükleotid dizisi')+(f.strand===-1?T(' (ters tamamlayıcı)'):'')+'</div>'+
     '<div class="seqblock">'+disp+'</div>';
  h+='<button class="btn" onclick="selectFeature('+idx+')">'+T('Dizide seç ve aç')+'</button>';
  h+='<button class="btn sec" onclick="copyFeat(this,'+idx+')">'+T('Diziyi kopyala')+'</button>';
  if(isCoding(f)&&len%3===0)
    h+='<button class="btn sec" onclick="showOptimize('+idx+')">'+T('Kodon optimize et')+'</button>';
  h+='<button class="btn dng" onclick="deleteFeature('+idx+')">'+T('Feature\u2019ı sil')+'</button>';
  openSheet(h);
}
function selectFeature(idx){
  var f=P.features[idx];
  SEL={a:f.start-1,b:f.end};
  closeSheet(); setTab('seq'); setSelBar();
  setTimeout(function(){ renderSeqWindow(true); scrollSeqTo(f.start-1); },80);
}
function copyFeat(btn,idx){
  var f=P.features[idx],sub=P.seq.slice(f.start-1,f.end);
  copy(f.strand===-1?rc(sub):sub,btn,T('Kopyalandı ✓'));
}
function searchFor(txt){
  closeSheet(); showSearch(true);
  document.getElementById('q').value=txt; qMode='auto'; syncMode(); doSearch();
}

/* --- bu bloklar sırayla eklenecek; şimdilik yer tutucu --- */


function showLoader(){
  navTo('showLoader',[]);
  var h='<h2>'+T('Araçlar')+'</h2>';
  /* --- dizi açma --- */
  h+='<label class="fl">'+T('Dizi aç')+'</label>';
  h+='<button class="btn" onclick="pickFiles()">'+T('Dosya seç…')+'</button>';
  h+='<div class="dropzone" id="dz" onclick="pickFiles()">'+
     '<b>'+T('Dosyayı buraya sürükleyin')+'</b>'+
     '<span>'+T('ya da dokunup seçin — birden çok dosya olabilir')+'</span></div>';
  h+='<div class="note">'+T('GenBank (.gb, .gbk), FASTA (.fa, .fasta), SnapGene (.dna) ya da düz dizi metni.')+' '+
     T('Dosyalar, iCloud Drive, Mail eki ve Dropbox\'tan seçebilirsiniz.')+'</div>';
  h+='<textarea id="pastebox" placeholder=">benim_plazmidim&#10;ATGGTGAGCAAGGGC…" '+
     'autocapitalize="off" autocorrect="off" spellcheck="false"></textarea>';
  h+='<div class="btnrow">'+
     '<button class="btn sec" onclick="loadPaste()">'+T('Yapıştırılanı aç')+'</button>'+
     '<button class="btn sec" onclick="load(sampleObj())">'+T('Örnek plazmid')+'</button></div>';
  h+=recentHTML();

  function grp(title,items){
    var o='<label class="fl">'+title+'</label><div class="toolgrid">';
    for(var i=0;i<items.length;i++){
      if(!items[i]) continue;
      o+='<button class="tool" onclick="'+items[i][1]+'"><b>'+items[i][0]+'</b>'+
         (items[i][2]?'<span>'+items[i][2]+'</span>':'')+'</button>';
    }
    return o+'</div>';
  }
  if(P&&UNDO.length){
    h+=grp(T('Geri al'),[
      ['↶  '+T('Son değişikliği geri al'),'undo();closeSheet()',
       UNDO.length+' '+T('adım geri alınabilir')]
    ]);
  }
  if(P){
    h+=grp(T('Klonlama ve düzenleme'),[
      [T('Klonlama'),'showCloning()',T('restriksiyon · Gibson · Golden Gate')],
      [T('sgRNA'),'showCRISPR()',T('CRISPR tasarımı')],
      [T('Base editör'),'showBaseEdit()',T('CBE / ABE')],
      [T('Prime editör'),'showPrimeEdit()','pegRNA'],
      [T('Mutagenez primeri'),'showMutPrimer()',T('seçimden')],
      [T('Parça kütüphanesi'),'showParts()',T('promoter, etiket, linker, polyA…')],
      [T('gRNA klonlama'),'showGRNAClone()',T('oligo tavlama + BsmBI/BbsI')],
      [T('Sentez uygunluk raporu'),'showSynth()',T('Twist/IDT kriterleri + düzeltme')],
      [T('Sessiz restriksiyon sitesi'),'showSilentSite()',T('proteini değiştirmeden')],
      [T('Geçmiş'),'showHistory()',T('bu dosyada yapılan değişiklikler')],
      [T('Tezgâh protokolü'),'showProtocol()',T('klonlama kaydından')],
      [T('Sanal kesim ve jel'),'showDigest()',T('fragman + jel')]
    ]);
    h+=grp(T('Analiz'),[
      [T('ORF bulucu'),'showORFs()',T('iki iplik')],
      [T('Dizi hizala'),'showAlign()',T('Sanger okuması')],
      [T('Plazmitte ara'),'showBlastPrompt()','BLAST'],
      [T('Dizi istatistikleri'),'showStats()',T('GC · MW')],
      [T('Enzimler'),'showEnzBrowser()',T('tampon · detay')],
      [T('Haritada enzim'),'showMapEnz()',(MAPENZ.length?MAPENZ.length+' '+T('seçili'):T('göster'))]
    ]);
    h+=grp(T('Dizi dönüştürme'),[
      P.circular?[T('Lineerleştir'),'showLinearize()',T('kesim bölgesinden')]:null,
      [T('Başlangıcı kaydır'),'showRotate()',T('dairesel')],
      [T('Ters tümleyici'),'flipAll()',T('tüm dizi')],
      [T(P.circular?'Lineer yap':'Dairesel yap'),'toggleCirc()','']
    ]);
  }
  h+=grp(T('Primer ve oligo'),[
    [T('Oligo analizi'),'showOligoPrompt()',T('hairpin · dimer')],
    [T('Tm koşulları'),'showTmOpts()',T('tampon · Mg²⁺')],
    P?[T('Primer tasarla'),'showDesign()',T('seçimden')]:null,
    P?[T('Sekanslama planı'),'showSeqPlan()',T('kapsama')]:null
  ]);
  h+=grp(T('Kodon ve protein'),[
    [T('Kodon tablosu'),'showCodonTable()','110 '+T('tablo')],
    [T('Proteinden DNA'),'showRevTranslate()',T('geri çeviri')],
    [T('Protein özellikleri'),'showProtProps()','MW · pI · ε'],
    [T('Feature kütüphanem'),'showMyLib()',(MYLIB.length?MYLIB.length+'':'')]
  ]);
  h+=grp(T('Genom'),[
    [T('Bölge getir'),'showGenome()',T('gen adı ya da koordinat')],
    [T('Genom geneli kontrol'),'showOffTarget()',T('off-target · in silico PCR')]
  ]);
  h+=grp(T('Tezgâh'),[
    [T('Hesaplayıcılar'),'showCalc()','ng↔pmol · '+T('hücre')+' · g↔rpm'],
    [T('RNA katlama'),'showRNAFold()',T('ikincil yapı')]
  ]);
  if(P){
    h+=grp(T('Dışa aktar'),[
      [T('GenBank'),'exportGB(this)','.gb'],
      ['FASTA','exportFasta(this)','.fasta'],
      [T('Harita görüntüsü'),'closeSheet();setTab(\'map\');setTimeout(function(){exportMapPNG();},300)','PNG'],
      [T('GenBank kopyala'),'copyGB(this)',T('panoya')]
    ]);
  }
  h+='<label class="fl">'+T('Dil')+' / Language</label>';
  h+='<div style="display:flex;gap:8px">'+
     '<button class="btn sec" style="margin-top:0'+(LANG==='tr'?';background:var(--acc);color:#fff;border-color:var(--acc)':'')+
     '" onclick="setLang(\'tr\')">Türkçe</button>'+
     '<button class="btn sec" style="margin-top:0'+(LANG==='en'?';background:var(--acc);color:#fff;border-color:var(--acc)':'')+
     '" onclick="setLang(\'en\')">English</button></div>';
  if(P) h+='<div class="note">'+T('İndirilen GenBank dosyası .gb.txt uzantısıyla gelir; Dosyalar uygulamasında .gb olarak yeniden adlandırınca SnapGene açar.')+'</div>';
  openSheet(h);
}
function showOligoPrompt(){
  navTo('showOligoPrompt',[]);
  var h='<h2>'+T('Oligo analizi')+'</h2>';
  h+='<div class="note">'+T('Bir oligo dizisi yapıştırın: Tm, saç tokası ve dimer ΔG değerleri hesaplanır. Dizi bu plazmite oturuyorsa nereye bağlandığı, 20 nt ve PAM varsa sgRNA skoru ve hangi base editörlerin kullanabileceği de gösterilir.')+'</div>';
  h+='<label class="fl">'+T('Dizi')+" (5'→3')</label>"+
     '<textarea id="olBox" autocapitalize="off" autocorrect="off" spellcheck="false" '+
     'placeholder="ATGGTGAGCAAGGGCGAGGAG"></textarea>';
  h+='<label class="fl">'+T('Eş primer (isteğe bağlı)')+'</label>'+
     '<textarea id="olBox2" autocapitalize="off" autocorrect="off" spellcheck="false"></textarea>';
  h+='<button class="btn" onclick="doOligoPrompt()">'+T('Analiz et')+'</button>';
  openSheet(h);
}
function doOligoPrompt(){
  var a=(document.getElementById('olBox').value||'').toUpperCase().replace(/[^ACGT]/g,'');
  var b=(document.getElementById('olBox2').value||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(a.length<6){ sheetError(T('En az 6 baz girin.')); return; }
  showOligoAnalysis(a,'',b);
}
function showBlastPrompt(){
  navTo('showBlastPrompt',[]);
  var h='<h2>'+T('Plazmitte dizi ara')+'</h2>';
  h+='<div class="note">'+T('Primer ya da herhangi bir kısa diziyi açık plazmidin iki ipliğinde arar.')+'</div>';
  h+='<label class="fl">'+T('Dizi')+'</label>'+
     '<textarea id="blBox" autocapitalize="off" autocorrect="off" spellcheck="false"></textarea>';
  h+='<button class="btn" onclick="doBlastPrompt()">'+T('Ara')+'</button>';
  openSheet(h);
}
function doBlastPrompt(){
  var a=(document.getElementById('blBox').value||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(a.length<10){ sheetError(T('En az 10 baz girin.')); return; }
  showBlast(a);
}
function loadPaste(){
  var t=document.getElementById('pastebox').value;
  if(!t.trim())return;
  try{ var o;
    if(/^LOCUS/m.test(t)){o=parseGenBank(t); if(o.features.length)o.noAuto=true;}
    else if(/^>/m.test(t))o=parseFasta(t);
    else{var s=cleanSeq(t); if(s.length<10)throw new Error('Tanınan dizi yok.');
      o={name:'Yapıştırılan dizi',seq:s,circular:false,features:[],source:'Yapıştırma'};}
    load(o);}catch(e){sheetError(esc(e.message));}
}
function toggleCirc(){P.circular=!P.circular;P._uniq=undefined;renderAll();save();closeSheet();}
function sampleObj(){return {name:SAMPLE_NAME,seq:SAMPLE_SEQ,circular:true,features:[],source:'Örnek (FASTA)'};}

/* GenBank dışa aktarım */
function gbText(){
  var d=new Date(),mon=['JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP','OCT','NOV','DEC'];
  var dt=String(d.getDate()).padStart(2,'0')+'-'+mon[d.getMonth()]+'-'+d.getFullYear();
  var nm=P.name.replace(/[^A-Za-z0-9_.-]/g,'_').slice(0,20)||'plasmid';
  var o='LOCUS       '+nm.padEnd(16)+' '+P.len+' bp ds-DNA     '+(P.circular?'circular':'linear  ')+'     '+dt+'\n';
  o+='DEFINITION  '+P.name+'\n';
  o+='FEATURES             Location/Qualifiers\n';
  o+='     source          1..'+P.len+'\n';
  var fs=P.features.slice().sort(function(a,b){return a.start-b.start;});
  for(var i=0;i<fs.length;i++){
    var f=fs[i],loc=f.start+'..'+f.end;
    if(f.strand===-1)loc='complement('+loc+')';
    o+='     '+f.type.padEnd(16).slice(0,16)+loc+'\n';
    o+='                     /label="'+String(f.name).replace(/"/g,'')+'"\n';
    if(f.qual&&f.qual.note)o+='                     /note="'+String(f.qual.note).replace(/"/g,'')+'"\n';}
  o+='ORIGIN\n';
  for(var p2=0;p2<P.len;p2+=60){
    var line=String(p2+1).padStart(9,' ');
    for(var b=0;b<60;b+=10)line+=' '+P.seq.slice(p2+b,Math.min(p2+b+10,P.len)).toLowerCase();
    o+=line+'\n';}
  return {text:o+'//\n',name:nm};
}
function copyGB(btn){ copy(gbText().text,btn,T('GenBank metnini kopyala')+' ✓'); }
function exportGB(btn){
  var g=gbText(),fn=g.name+'.gb.txt',label=btn.textContent;
  btn.textContent=T('Hazırlanıyor…');
  function fallback(){
    try{ var blob=new Blob([g.text],{type:'text/plain'}),a=document.createElement('a');
      a.href=URL.createObjectURL(blob);a.download=g.name+'.gb';
      document.body.appendChild(a);a.click();
      setTimeout(function(){URL.revokeObjectURL(a.href);a.remove();},800);
      btn.textContent=T('İndirildi ✓');
    }catch(e){btn.textContent=T('İndirilemedi — metni kopyalayın');}}
  if(!(window.claude&&window.claude.use)){fallback();return;}
  window.claude.use('downloads').then(function(dl){
    if(!dl){fallback();return;}
    return dl.save({filename:fn,data:g.text}).then(function(){
      btn.textContent=T('İndirildi ✓ — uzantıyı .gb yapın');});
  }).catch(function(e){
    if(e&&e.code==='declined'){btn.textContent=label;return;}
    fallback();});
}

/* ==================================================================
   OLAYLAR
   ================================================================== */
function setTab(p){
  var bs=document.querySelectorAll('#tabs button'),i;
  for(i=0;i<bs.length;i++)bs[i].classList.toggle('on',bs[i].dataset.p===p);
  var ps=document.querySelectorAll('.pane');
  for(i=0;i<ps.length;i++)ps[i].classList.toggle('on',ps[i].id==='p-'+p);
  if(PANEDIRTY[p]) renderPane(p);
  if(p==='seq'){ setSelBar(); } else document.getElementById('selbar').classList.remove('on');
}
document.getElementById('tabs').addEventListener('click',function(e){
  var b=e.target.closest('button'); if(b)setTab(b.dataset.p);});
document.getElementById('mapseg').addEventListener('click',function(e){
  var b=e.target.closest('button'); if(!b)return;
  mapMode=b.dataset.v;
  var bs=this.querySelectorAll('button');
  for(var i=0;i<bs.length;i++)bs[i].classList.toggle('on',bs[i].dataset.v===mapMode);
  renderMap();});
document.body.addEventListener('click',function(e){
  var z=e.target.closest('[data-z]');
  if(z){ var a=z.dataset.z;
    if(mapMode==='lin'){
      if(a==='in')linView.n=Math.max(30,linView.n/2.2);
      else if(a==='out')linView.n=Math.min(P.len,linView.n*2.2);
      else {linView.n=P.len;linView.c=P.len/2;}
    } else {
      if(a==='tolin'){
        var span=Math.max(40,Math.round(P.len/Math.max(1,cirView.s)/2));
        mapMode='lin'; linView={c:cirView.bp,n:span};
        var bs2=document.querySelectorAll('#mapseg button');
        for(var q2=0;q2<bs2.length;q2++)bs2[q2].classList.toggle('on',bs2[q2].dataset.v==='lin');
      }
      else if(a==='in')cirView.s=Math.min(200,cirView.s*2);
      else if(a==='out')cirView.s=Math.max(1,cirView.s/2);
      else cirView.s=1;}
    renderMap(); return;}
  var seg=e.target.closest('#enzseg button');
  if(seg){enzFilter=seg.dataset.v;renderEnz();return;}
  var pm=e.target.closest('[data-prim]');
  if(pm){ showPrimerSheet(+pm.dataset.prim); return; }
  var r=e.target.closest('[data-enz]');
  if(r){showEnzSheet(r.dataset.enz);return;}
  var t=e.target.closest('[data-i]');
  if(t){showFeature(+t.dataset.i);return;}
});
document.getElementById('btnload').addEventListener('click',showLoader);
document.getElementById('fileinput').addEventListener('change',function(){
  if(this.files&&this.files.length) readFiles(this.files);
  this.value='';});

/* ---------- dosya açma: sürükle-bırak + klasörü hatırlayan seçici ----------
   Tarayıcı, <input type=file> penceresinin hangi klasörde açılacağını sayfaya
   bırakmaz. File System Access API'si ise aynı `id` ile çağrıldığında son
   kullanılan klasörü hatırlar; destekleyen tarayıcıda onu kullanıyoruz.      */
var FILE_EXT=['gb','gbk','genbank','ape','fa','fasta','fna','fsa','seq','dna','txt','xdna'];
function readFiles(list){
  var fs=[].slice.call(list).filter(function(f){
    var e=(f.name||'').split('.').pop().toLowerCase();
    return FILE_EXT.indexOf(e)>=0||f.size<20000000;
  });
  if(!fs.length){ sheetError(T('Tanınan dosya yok.')); return; }
  fs.forEach(function(f,i){ setTimeout(function(){ readFile(f); }, i*90); });
}
function pickFiles(){
  if(window.showOpenFilePicker){
    window.showOpenFilePicker({
      id:'plazmit', multiple:true,
      types:[{description:T('Dizi dosyaları'),
              accept:{'*/*':FILE_EXT.map(function(e){return '.'+e;})}}]
    }).then(function(hs){
      return Promise.all(hs.map(function(h){return h.getFile();}));
    }).then(readFiles).catch(function(e){
      /* kullanıcı iptal ettiyse sessiz; tarayıcı reddettiyse klasik seçiciye düş */
      if(e&&e.name==='AbortError') return;
      document.getElementById('fileinput').click();
    });
    return;
  }
  document.getElementById('fileinput').click();
}
/* PWA olarak kurulduysa işletim sistemi dosyayı buradan geçirir
   (Chrome/Edge masaüstü; manifest'te file_handlers gerekir).               */
if(window.launchQueue&&'files' in LaunchParams.prototype){
  try{
    launchQueue.setConsumer(function(lp){
      if(!lp||!lp.files||!lp.files.length) return;
      Promise.all(lp.files.map(function(h){return h.getFile();})).then(readFiles);
    });
  }catch(e){}
}
(function(){
  var depth=0, ov=null;
  function sheetOv(on){
    if(on&&!ov){
      ov=document.createElement('div'); ov.id='dropov';
      ov.innerHTML='<div><b>'+T('Dosyayı bırakın')+'</b><span>'+
        'GenBank · FASTA · SnapGene (.dna)</span></div>';
      document.body.appendChild(ov);
      requestAnimationFrame(function(){ if(ov) ov.classList.add('on'); });
    } else if(!on&&ov){ ov.remove(); ov=null; }
  }
  function hasFiles(e){
    var dt=e.dataTransfer; if(!dt) return false;
    if(dt.types) for(var i=0;i<dt.types.length;i++) if(dt.types[i]==='Files') return true;
    return false;
  }
  window.addEventListener('dragenter',function(e){
    if(!hasFiles(e)) return;
    e.preventDefault(); depth++; sheetOv(true);
  });
  window.addEventListener('dragover',function(e){
    if(!hasFiles(e)) return;
    e.preventDefault(); e.dataTransfer.dropEffect='copy';
  });
  window.addEventListener('dragleave',function(e){
    if(!hasFiles(e)) return;
    depth=Math.max(0,depth-1); if(!depth) sheetOv(false);
  });
  window.addEventListener('drop',function(e){
    if(!hasFiles(e)) return;
    e.preventDefault(); depth=0; sheetOv(false);
    if(e.dataTransfer.files&&e.dataTransfer.files.length) readFiles(e.dataTransfer.files);
  });
})();

/* arama kutusu */
function showSearch(on){
  var sb=document.getElementById('searchbar'),qm=document.getElementById('qmode');
  var show=(on===undefined)?!sb.classList.contains('on'):on;
  sb.classList.toggle('on',show); qm.classList.toggle('on',show);
  document.getElementById('btnsearch').classList.toggle('on',show);
  if(show) setTimeout(function(){document.getElementById('q').focus();},120);
  else { document.getElementById('q').value=''; hits=[];hitIdx=-1; if(P)renderAll(); }
}
function syncMode(){
  var bs=document.querySelectorAll('#qmode button');
  for(var i=0;i<bs.length;i++)bs[i].classList.toggle('on',bs[i].dataset.m===qMode);
}
document.getElementById('btnsearch').addEventListener('click',function(){showSearch();});
document.getElementById('qmode').addEventListener('click',function(e){
  var b=e.target.closest('button'); if(!b)return;
  qMode=b.dataset.m; syncMode(); doSearch();});
var qt=null;
document.getElementById('q').addEventListener('input',function(){
  clearTimeout(qt); qt=setTimeout(doSearch,280);});
document.getElementById('qnext').addEventListener('click',function(){stepHit(1);});
document.getElementById('qprev').addEventListener('click',function(){stepHit(-1);});

window.addEventListener('resize',function(){ if(P&&curPane()==='seq')renderSeq(); });

/* ---------- açılış ---------- */
applyLang();