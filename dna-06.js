

/* Uzantıya değil, dosyanın kendisine bakar: SnapGene .dna aslında ikili bir
   biçim, ama bazı araçlar (ApE gibi) .dna adıyla düz metin de yazıyor. */
function sniffAndParse(buf,fname){
  var u8=new Uint8Array(buf);
  if(!u8.length) throw new Error(T('Dosya boş.'));
  /* SnapGene ikili başlığı: 0x09, 4 bayt uzunluk, sonra "SnapGene" */
  if(u8[0]===0x09&&u8.length>18){
    var tag='';
    for(var i=5;i<13&&i<u8.length;i++) tag+=String.fromCharCode(u8[i]);
    if(tag==='SnapGene'){
      var o=parseSnapGene(buf);
      if(o.name==='SnapGene') o.name=String(fname||'').replace(/\.dna$/i,'');
      return o;
    }
  }
  /* ikili değilse metin olarak dene */
  var txt='';
  try{ txt=new TextDecoder('utf-8',{fatal:false}).decode(u8); }
  catch(e){ txt=String.fromCharCode.apply(null,u8.subarray(0,200000)); }
  /* ikili çöp mü? */
  var ctrl=0,lim=Math.min(txt.length,4000);
  for(var k=0;k<lim;k++){ var c=txt.charCodeAt(k);
    if(c===0||(c<9)||(c>13&&c<32)) ctrl++; }
  if(lim&&ctrl/lim>0.05){
    if(/\.dna$/i.test(fname||''))
      throw new Error(T('SnapGene dosyası okunamadı — SnapGene\'de File → Export → GenBank (.gb) ile dışa aktarıp deneyin.'));
    throw new Error(T('İkili bir dosya gibi görünüyor.'));
  }
  if(/^LOCUS/m.test(txt)) return parseGenBank(txt);
  if(/^>/m.test(txt)) return parseFasta(txt);
  var seq=cleanSeq(txt);
  if(seq.length<10) throw new Error(T('İçinde tanınan bir dizi yok.'));
  if(!/^[ACGTUNRYSWKMBDHV]+$/.test(seq)) throw new Error(T('İçinde tanınan bir dizi yok.'));
  return {name:fname,seq:seq.replace(/U/g,'T'),circular:false,features:[],source:'Ham dizi'};
}


/* ===================== Geçmiş (history) =====================
   Her belge kendi değişim kaydını taşır: nereden geldiği, dizi ve feature
   düzenlemeleri, klonlama. Kayıt belgeyle birlikte saklanır, sekme değişiminde
   ve yeniden açıldığında korunur.                                            */
function hist(w,d){
  if(!P) return;
  if(!P.hist) P.hist=[];
  P.hist.push({t:Date.now(), w:w, d:d||''});
  if(P.hist.length>300) P.hist.shift();
}
function histAgo(ms){
  var s=Math.round((Date.now()-ms)/1000);
  if(s<60) return T('az önce');
  if(s<3600) return Math.round(s/60)+' '+T('dk önce');
  if(s<86400) return Math.round(s/3600)+' '+T('saat önce');
  var d=Math.round(s/86400);
  return d+' '+T('gün önce');
}
function histStamp(ms){
  var d=new Date(ms), p=function(n){return (n<10?'0':'')+n;};
  return d.getFullYear()+'-'+p(d.getMonth()+1)+'-'+p(d.getDate())+' '+p(d.getHours())+':'+p(d.getMinutes());
}
function showHistory(){
  navTo('showHistory',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var H=(P.hist||[]).slice().reverse();
  var h='<h2>'+T('Geçmiş')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Dosya')+'</span><span class="v">'+esc(trunc(P.name,26))+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Kaynak')+'</span><span class="v">'+esc(P.source||T('bilinmiyor'))+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Şu an')+'</span><span class="v">'+num(P.len)+' bp · '+
     (P.circular?T('dairesel'):T('lineer'))+' · '+P.features.length+' feature</span></div>';
  if(!H.length){
    h+='<div class="empty">'+T('Bu dosyada henüz kayıtlı değişiklik yok. Buradan sonra yaptığınız her düzenleme listelenir.')+'</div>';
    openSheet(h); return;
  }
  h+='<div class="kv"><span class="k">'+T('Kayıt')+'</span><span class="v">'+H.length+' '+T('adım')+'</span></div>';
  var lastDay='';
  for(var i=0;i<H.length;i++){
    var e=H[i], day=histStamp(e.t).slice(0,10);
    if(day!==lastDay){ lastDay=day; h+='<div class="tierhd">'+day+'</div>'; }
    h+='<div class="hisrow"><div class="ht"><b>'+esc(e.w)+'</b>'+
       '<em>'+histStamp(e.t).slice(11)+' · '+histAgo(e.t)+'</em></div>'+
       (e.d?'<span>'+esc(e.d)+'</span>':'')+'</div>';
  }
  h+='<button class="btn sec" onclick="copyHist(this)">'+T('Geçmişi kopyala')+'</button>';
  openSheet(h);
}
function copyHist(btn){
  var t=P.name+'\n'+(P.source||'')+'\n\n';
  (P.hist||[]).forEach(function(e){
    t+=histStamp(e.t)+'\t'+e.w+(e.d?'\t'+e.d:'')+'\n';
  });
  copy(t,btn,T('Kopyalandı ✓'));
}

/* ==================================================================
   DÜZENLEME
   ================================================================== */
function snapshot(){
  UNDO.push({seq:P.seq,features:JSON.parse(JSON.stringify(P.features)),
             circular:P.circular,name:P.name});
  if(UNDO.length>25)UNDO.shift();
  syncUndo();
}
/* geri al düğmesi: yapılacak bir şey yoksa görünmüyor */
function syncUndo(){
  var b=document.getElementById('btnundo'); if(!b) return;
  var n=UNDO.length;
  b.classList.toggle('on',n>0);   /* style.display='' CSS'teki none'a düşüyor */
  b.title=T('Geri al')+(n?' ('+n+')':'');
  var i=document.getElementById('undoN');
  if(i) i.textContent=n>1?String(n):'';
}
function undo(){
  if(!UNDO.length)return false;
  var u=UNDO.pop();
  P.seq=u.seq; P.len=u.seq.length; P.features=u.features; P.circular=u.circular;
  if(u.name) P.name=u.name;
  P._uniq=undefined; SEL=null; hits=[]; hitIdx=-1;
  if(linView.n>P.len)linView.n=P.len;
  hist(T('Geri alındı'), num(P.len)+' bp · '+P.features.length+' feature');
  renderAll(); save(); setSelBar(); syncUndo(); return true;
}
/* [a,b) aralığını repl ile değiştir (0-tabanlı) */
function editSeq(a,b,repl){
  snapshot();
  repl=cleanSeq(repl||'');
  var delta=repl.length-(b-a);
  var oldS=P.seq.slice(a,b);
  hist(repl.length&&(b>a)?T('Dizi değiştirildi'):(repl.length?T('Dizi eklendi'):T('Dizi silindi')),
       (b>a?num(a+1)+'–'+num(b)+' ('+num(b-a)+' bp'+(b-a<=12?': '+oldS:'')+')':num(a+1))+
       (repl.length?' → '+num(repl.length)+' bp'+(repl.length<=12?': '+repl:''):'')+
       ' · '+(delta>0?'+':'')+num(delta)+' bp');
  P.seq=P.seq.slice(0,a)+repl+P.seq.slice(b);
  P.len=P.seq.length;
  var out=[];
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i],s=f.start-1,e=f.end;      /* 0-tabanlı [s,e) */
    if(e<=a){ out.push(f); continue; }            /* tamamen önce */
    if(s>=b){ f.start+=delta; f.end+=delta; f.parts=[[f.start,f.end]]; out.push(f); continue; }
    if(s>=a&&e<=b){ continue; }                   /* silinen bölgenin içinde — düşer */
    /* kısmi örtüşme: düzenleme noktasının dışında kalan parça yaşar */
    var ns=(s<a)?s:a, ne=(e>b)?e+delta:a;
    if(ne<=ns) continue;
    var oldLen=e-s;
    f.start=ns+1; f.end=ne; f.parts=[[f.start,f.end]];
    f.qual=f.qual||{};
    f.qual.note=(f.qual.note?f.qual.note+' ':'')+
      ((ne-ns)<oldLen?'[düzenleme sonrası kırpıldı]':'[düzenlemeyle uzadı]');
    f._codons=null;
    out.push(f);}
  P.features=out; P._uniq=undefined;
  SEL=repl.length?{a:a,b:a+repl.length}:null;
  if(linView.n>P.len)linView.n=P.len;
  if(linView.c>P.len)linView.c=P.len/2;
  hits=[];hitIdx=-1;
  renderAll(); save(); setSelBar();
}
function addFeature(name,type,strand,a,b,note){
  snapshot();
  P.features.push({name:name,type:type,start:a+1,end:b,strand:strand,
    parts:[[a+1,b]],qual:note?{note:note}:{},origin:'user'});
  P.features.sort(function(x,y){return x.start-y.start;});
  P.autoAnnotated=false;
  hist(T('Feature eklendi'), name+' · '+type+' · '+num(a+1)+'–'+num(b)+
       ' ('+num(b-a)+' bp, '+(strand<0?'−':'+')+')');
  renderAll(); save();
}
function deleteFeature(idx){
  snapshot();
  var f=P.features[idx]||{};
  hist(T('Feature silindi'), (f.name||'?')+' · '+(f.type||'')+' · '+num(f.start)+'–'+num(f.end));
  P.features.splice(idx,1); selected=null;
  renderAll(); save(); closeSheet();
}

/* ==================================================================
   ARAMA — DNA / protein / enzim
   ================================================================== */
function detectMode(q){
  if(ENZLOWER[q.toLowerCase()]) return 'enz';
  if(/^[ACGTRYSWKMBDHVNU]+$/i.test(q)) return 'dna';
  if(/^[ACDEFGHIKLMNPQRSTVWY*]+$/i.test(q)&&q.length>=3) return 'prot';
  return 'dna';
}
function dnaHits(pat){
  var out=[],L=P.len;
  var hay=P.circular?P.seq+P.seq.slice(0,Math.min(pat.length-1,L)):P.seq;
  function scan(p,st){
    if(!p)return;
    var re=new RegExp(iupacRe(p),'g'),m;
    while((m=re.exec(hay))!==null){ if(m.index<L)out.push({s:m.index,e:m.index+p.length,st:st});
      re.lastIndex=m.index+1;}}
  scan(pat,1);
  var r=rc(pat); if(r!==pat) scan(r,-1);
  return out;
}
function protHits(pep){
  var out=[],L=P.len;
  var dbl=P.circular?P.seq+P.seq.slice(0,Math.min(3*pep.length,L)):P.seq;
  for(var strand=0;strand<2;strand++){
    var s=strand===0?dbl:rc(dbl);
    for(var f=0;f<3;f++){
      var prot=translate(s.slice(f)),i=prot.indexOf(pep);
      while(i!==-1){
        var st0=f+i*3,en0=st0+pep.length*3,a,b;
        if(strand===0){a=st0;b=en0;}else{a=s.length-en0;b=s.length-st0;}
        if(a<L&&a>=0)out.push({s:a,e:b,st:strand===0?1:-1});
        i=prot.indexOf(pep,i+1);}}}
  out.sort(function(x,y){return x.s-y.s;});
  return out;
}
function doSearch(){
  var raw=document.getElementById('q').value.trim();
  hits=[];hitIdx=-1;
  var info=document.getElementById('qinfo');
  if(!raw||!P){ info.textContent=''; renderAll(); return; }
  var mode=qMode==='auto'?detectMode(raw):qMode,desc='';
  try{
    if(mode==='enz'){
      var nm=ENZLOWER[raw.toLowerCase()];
      if(!nm){ info.textContent='"'+raw+'" tanınan bir enzim değil'; renderAll(); return; }
      hits=dnaHits(ENZ[nm]); desc=nm+' · '+ENZ[nm];
    } else if(mode==='prot'){
      var pep=raw.toUpperCase().replace(/[^A-Z*]/g,'');
      hits=protHits(pep); desc='protein · '+pep.length+' aa';
    } else {
      var pat=raw.toUpperCase().replace(/[^ACGTRYSWKMBDHVNU]/g,'').replace(/U/g,'T');
      if(pat.length<3){ info.textContent='en az 3 baz'; renderAll(); return; }
      hits=dnaHits(pat); desc='DNA · '+pat.length+' bp · iki iplik';
    }
  }catch(e){ info.textContent='arama hatası'; }
  hits.sort(function(x,y){return x.s-y.s;});
  info.textContent=desc+' → '+hits.length+' eşleşme';
  if(hits.length)hitIdx=0;
  renderAll();
  if(hitIdx>=0) gotoPos(hits[0].s);
}
function stepHit(d){
  if(!hits.length)return;
  hitIdx=(hitIdx+d+hits.length)%hits.length;
  document.getElementById('qinfo').textContent=
    (hitIdx+1)+' / '+hits.length+' · '+num(hits[hitIdx].s+1)+'–'+num(hits[hitIdx].e);
  gotoPos(hits[hitIdx].s); renderAll();
}
function gotoPos(p0){
  if(curPane()==='seq') scrollSeqTo(p0);
  else if(curPane()==='map'){
    if(mapMode==='lin') linView.c=p0+1; else cirView.bp=p0+1;
    renderMap();
  } else { setTab('seq'); setTimeout(function(){scrollSeqTo(p0);},80); }
}

/* ==================================================================
   DİZİ GÖRÜNÜMÜ  (çift iplik + feature + aminoasit)
   ================================================================== */
var BPL=40, CHW=7.8, NUMW=42;
var STRAND_H=17, AA_H=23, FTR_H=15, ROW_PAD=10;
var rowsMeta=null, seqTotal=0;

function measureChar(){
  var d=document.createElement('div');
  d.className='strands'; d.style.position='absolute'; d.style.visibility='hidden';
  d.textContent='ACGT'.repeat(25);
  document.body.appendChild(d);
  var w=d.getBoundingClientRect().width/100;
  d.remove();
  if(w>2) CHW=w;
  var cw=document.getElementById('p-seq').clientWidth||window.innerWidth||393;
  var avail=cw-NUMW-20;
  var n=Math.floor(avail/CHW);
  if(!isFinite(n)||n<10) n=40;
  BPL=Math.max(10,Math.floor(n/10)*10);
}

/* bir feature'ın kodon listesi: [{a,b,aa,i}] 1-tabanlı, a..b (3 baz) */
function codonsOf(f){
  if(f._codons&&f._cseq===P.seq) return f._codons;
  var out=[],s=f.start,e=f.end,n=Math.floor((e-s+1)/3),i;
  var sub=P.seq.slice(s-1,e), prot=translate(f.strand===-1?rc(sub):sub);
  for(i=0;i<n;i++){
    var a,b;
    if(f.strand===1){ a=s+3*i; b=a+2; } else { b=e-3*i; a=b-2; }
    out.push({a:a,b:b,aa:prot[i]||'X',i:i});
  }
  f._codons=out; f._cseq=P.seq;
  return out;
}
function isCoding(f){ return f.type==='CDS'||f.type==='ORF'||f.type==='gene'; }

function buildRows(){
  measureChar();
  var L=P.len, rows=[], top=0;
  var coding=[], other=[];
  for(var i=0;i<P.features.length;i++)
    (isCoding(P.features[i])?coding:other).push(P.features[i]);
  for(var st=0;st<L;st+=BPL){
    var en=Math.min(st+BPL,L);                       /* 0-tabanlı [st,en) */
    var aas=[], fts=[];
    for(var c=0;c<coding.length;c++){
      var f=coding[c];
      if(f.start-1<en&&f.end>st) aas.push(f);
    }
    for(var o=0;o<other.length;o++){
      var g=other[o];
      if(g.start-1<en&&g.end>st) fts.push(g);
    }
    /* kodlayanlar da feature şeridinde görünsün */
    var bars=aas.concat(fts);
    var lanes=[];
    for(var b=0;b<bars.length;b++){
      var bb=bars[b], placed=false;
      for(var l=0;l<lanes.length;l++){
        var ok=true;
        for(var z=0;z<lanes[l].length;z++){
          var o2=lanes[l][z];
          if(bb.start-1<o2.end&&bb.end>o2.start-1){ok=false;break;}}
        if(ok){lanes[l].push(bb);placed=true;break;}}
      if(!placed)lanes.push([bb]);}
    var h=STRAND_H*2+aas.length*AA_H+lanes.length*FTR_H+ROW_PAD;
    rows.push({s:st,e:en,top:top,h:h,aas:aas,lanes:lanes});
    top+=h;}
  rowsMeta=rows; seqTotal=top;
  return rows;
}

function rowHTML(r){
  var L=P.len, w=(r.e-r.s);
  var top=P.seq.slice(r.s,r.e);
  var bot='',i;
  for(i=0;i<top.length;i++) bot+=comp(top[i]);
  var h='<div class="srow" style="top:'+r.top+'px;height:'+r.h+'px">';
  h+='<div class="snum">'+num(r.s+1)+'</div><div class="cols">';
  /* arka plan: feature renkleri + seçim + arama */
  h+='<div class="bg" style="width:'+(w*CHW)+'px">';
  var all=r.aas.concat([]);
  for(i=0;i<r.lanes.length;i++) for(var j=0;j<r.lanes[i].length;j++){
    var f=r.lanes[i][j];
    if(all.indexOf(f)===-1) all.push(f);}
  for(i=0;i<all.length;i++){
    var f2=all[i];
    var a=Math.max(r.s,f2.start-1), b=Math.min(r.e,f2.end);
    if(b<=a)continue;
    h+='<div class="bgf" style="left:'+((a-r.s)*CHW)+'px;width:'+((b-a)*CHW)+'px;background:'+
       hexA(colFor(f2),.17)+'"></div>';}
  for(i=0;i<hits.length;i++){
    var ha=Math.max(r.s,hits[i].s), hb=Math.min(r.e,hits[i].e);
    if(hb>ha) h+='<div class="bgh'+(i===hitIdx?' cur':'')+'" style="left:'+((ha-r.s)*CHW)+
      'px;width:'+((hb-ha)*CHW)+'px"></div>';}
  h+='</div>';
  h+='<div class="strands"><div class="top">'+top+'</div><div class="bot">'+bot+'</div></div>';
  /* aminoasit şeritleri */
  for(i=0;i<r.aas.length;i++){
    var cf=r.aas[i], cods=codonsOf(cf), s2='';
    for(var k=0;k<cods.length;k++){
      var cd=cods[k];
      if(cd.b-1<r.s||cd.a-1>=r.e)continue;
      var left=(cd.a-1-r.s)*CHW;
      var cls=cd.aa==='M'?' class="met"':(cd.aa==='*'?' class="stp"':'');
      s2+='<span'+cls+' data-cod="'+(cd.a-1)+'-'+cd.b+'" style="left:'+left+'px;width:'+
          (3*CHW)+'px">'+cd.aa+'</span>';
      /* her 10. kalıntı ve ilk kalıntı numaralansın */
      if(k===0||(cd.i+1)%10===0)
        s2+='<span class="aan" style="left:'+(left-6)+'px;width:'+(3*CHW+12)+'px">'+(cd.i+1)+'</span>';}
    h+='<div class="aat" title="'+esc(cf.name)+'">'+s2+'</div>';}
  /* feature çubukları */
  for(i=0;i<r.lanes.length;i++){
    var s3='';
    for(var m=0;m<r.lanes[i].length;m++){
      var g=r.lanes[i][m];
      var ga=Math.max(r.s,g.start-1), gb=Math.min(r.e,g.end);
      if(gb<=ga)continue;
      var px=(gb-ga)*CHW, lbl='';
      if(px>34){
        var arrow=g.strand===-1?'◂ ':'';
        var arrow2=g.strand===-1?'':' ▸';
        lbl=esc(trunc(arrow+g.name+arrow2,Math.floor(px/5.6)));}
      var pcls=(g.type==='primer_bind')?(g.strand===-1?' pf r':' pf'):'';
      s3+='<b class="'+pcls.trim()+'" data-i="'+P.features.indexOf(g)+'" style="left:'+((ga-r.s)*CHW)+
          'px;width:'+px+'px;background:'+colFor(g)+'">'+lbl+'</b>';}
    h+='<div class="ftr">'+s3+'</div>';}
  return h+'</div></div>';
}

var seqWinA=-1, seqWinB=-1;
var rowNodes={};          /* satır indeksi -> DOM düğümü */
var pinRow=-1;            /* sürükleme süresince silinmeyecek satır */
var rowTpl=document.createElement('div');

/* Satırları artan/azalan biçimde günceller: var olan düğümlere dokunmaz.
   Jestin başladığı satır (pinRow) pencere dışına çıksa da silinmez — yoksa
   iOS'ta dokunma olayları kopar ve kaydırma engellenemez. */
function renderSeqWindow(force){
  if(!P||!rowsMeta)return;
  var pane=document.getElementById('p-seq'), host=document.getElementById('seqrows');
  if(!host)return;
  var top=pane.scrollTop-240, bot=pane.scrollTop+pane.clientHeight+340;
  var lo=0,hi=rowsMeta.length-1,mid;
  while(lo<hi){ mid=(lo+hi)>>1; if(rowsMeta[mid].top+rowsMeta[mid].h<top)lo=mid+1; else hi=mid; }
  var a=lo;
  hi=rowsMeta.length-1;
  while(hi>a&&rowsMeta[hi].top>bot) hi--;
  var b=Math.min(rowsMeta.length-1,hi+1);
  if(force){ host.innerHTML=''; rowNodes={}; }
  else if(a===seqWinA&&b===seqWinB&&Object.keys(rowNodes).length){ drawSelOverlay(); return; }
  seqWinA=a; seqWinB=b;
  var k,i;
  for(k in rowNodes){
    i=+k;
    if((i<a||i>b)&&i!==pinRow){ if(rowNodes[k].parentNode)rowNodes[k].parentNode.removeChild(rowNodes[k]);
      delete rowNodes[k]; }
  }
  for(i=a;i<=b;i++){
    if(rowNodes[i])continue;
    rowTpl.innerHTML=rowHTML(rowsMeta[i]);
    var node=rowTpl.firstChild;
    host.appendChild(node);
    rowNodes[i]=node;
  }
  drawSelOverlay();
}

/* Seçim/imleç katmanı. Dikdörtgenler yenilenir; tutamaçlar kalıcı düğümdür,
   sadece konumları güncellenir — böylece sürüklerken parmağın altındaki düğüm ölmez. */
function drawSelOverlay(){
  var box=document.getElementById('selrects');
  var gA=document.getElementById('gripA'), gB=document.getElementById('gripB');
  if(!box||!rowsMeta)return;
  var h='',i,k;
  var a0=Math.max(0,seqWinA-1), b0=Math.min(rowsMeta.length-1,seqWinB+1);
  if(SEL&&SEL.b>SEL.a){
    for(i=a0;i<=b0;i++){
      var r=rowsMeta[i];
      var sa=Math.max(r.s,SEL.a), sb=Math.min(r.e,SEL.b);
      if(sb<=sa)continue;
      h+='<div class="osel" style="top:'+r.top+'px;left:'+(NUMW+(sa-r.s)*CHW)+'px;width:'+
         ((sb-sa)*CHW)+'px"></div>';
      /* seçimin içinde tam kalan kodonlar aminoasit şeridinde de vurgulansın */
      for(k=0;k<r.aas.length;k++){
        var cods=codonsOf(r.aas[k]), run=null;
        var ty=r.top+2*STRAND_H+k*AA_H;
        for(var q=0;q<cods.length;q++){
          var cd=cods[q];
          var inSel=(cd.a-1>=SEL.a&&cd.b<=SEL.b);
          var inRow=(cd.b-1>=r.s&&cd.a-1<r.e);
          if(inSel&&inRow){
            var x1=Math.max(r.s,cd.a-1), x2=Math.min(r.e,cd.b);
            if(run&&Math.abs(run.x2-x1)<0.001) run.x2=x2;
            else { if(run) h+=aaRect(run,r,ty); run={x1:x1,x2:x2}; }
          } else if(run){ h+=aaRect(run,r,ty); run=null; }
        }
        if(run) h+=aaRect(run,r,ty);
      }
    }
  } else if(CARET!==null&&CARET!==undefined){
    var ri=Math.min(rowsMeta.length-1,Math.floor(Math.max(0,CARET-(CARET>0?1:0))/BPL));
    var rc2=rowsMeta[ri];
    if(rc2) h+='<div class="ocar" style="top:'+rc2.top+'px;left:'+
      (NUMW+(CARET-rc2.s)*CHW-1)+'px"></div>';
  }
  box.innerHTML=h;
  placeGrip(gA, SEL?SEL.a:null);
  placeGrip(gB, SEL?SEL.b-1:null, 1);
}
function aaRect(run,r,ty){
  return '<div class="oaa" style="top:'+ty+'px;height:'+(AA_H-1)+'px;left:'+
    (NUMW+(run.x1-r.s)*CHW)+'px;width:'+((run.x2-run.x1)*CHW)+'px"></div>';
}
function placeGrip(g,base,atEnd){
  if(!g)return;
  if(base===null||base===undefined||!rowsMeta||!rowsMeta.length){ g.classList.remove('on'); return; }
  var r=rowsMeta[Math.min(rowsMeta.length-1,Math.floor(base/BPL))];
  if(!r){ g.classList.remove('on'); return; }
  g.style.top=r.top+'px';
  g.style.left=(NUMW+((atEnd?base+1:base)-r.s)*CHW)+'px';
  g.classList.add('on');
}

function renderSeq(){
  var pane=document.getElementById('p-seq');
  if(!P){ pane.innerHTML='<div class="empty">Henüz dosya açılmadı.</div>'; return; }
  var gc=0,i;
  for(i=0;i<P.seq.length;i++){var c=P.seq[i]; if(c==='G'||c==='C')gc++;}
  document.getElementById('seqstat').textContent=
    num(P.len)+' bp · '+gcL(((gc/P.len)*100).toFixed(1))+' · '+BPL+T(' bp/satır');
  document.getElementById('seqpos').textContent=
    hits.length?(hitIdx+1)+'/'+hits.length+T(' eşleşme'):T('dokun & sürükle = seç');
  buildRows();
  document.getElementById('seqscroll').style.height=seqTotal+'px';
  seqWinA=-1; renderSeqWindow(true);
}
function scrollSeqTo(p0){
  if(!rowsMeta)return;
  var r=rowsMeta[Math.min(rowsMeta.length-1,Math.floor(p0/BPL))];
  var pane=document.getElementById('p-seq');
  pane.scrollTop=Math.max(0,r.top-pane.clientHeight/2+40);
  renderSeqWindow(true);
}
function hexA(hex,a){
  hex=String(hex).replace('#','');
  if(hex.length===3)hex=hex[0]+hex[0]+hex[1]+hex[1]+hex[2]+hex[2];
  if(hex.length<6)return 'rgba(140,150,160,'+a+')';
  return 'rgba('+parseInt(hex.substr(0,2),16)+','+parseInt(hex.substr(2,2),16)+','+
         parseInt(hex.substr(4,2),16)+','+a+')';
}

/* ---- dizide seçim ---- */
/* Koordinatı doğrudan #seqscroll'a göre hesapla: elementFromPoint'e ve
   kardeş sırasına bağlı değil, kaydırma sırasında da doğru kalır. */
function baseAtXY(px,py,clamp){
  if(!rowsMeta||!rowsMeta.length)return null;
  var sc=document.getElementById('seqscroll'); if(!sc)return null;
  var sr=sc.getBoundingClientRect();
  var y=py-sr.top;
  if(y<0){ if(!clamp)return null; y=0; }
  if(y>seqTotal){ if(!clamp)return null; y=seqTotal-1; }
  var lo=0,hi=rowsMeta.length-1,mid;
  while(lo<hi){ mid=(lo+hi+1)>>1; if(rowsMeta[mid].top<=y)lo=mid; else hi=mid-1; }
  var r=rowsMeta[lo];
  var off=Math.floor((px-sr.left-NUMW)/CHW);
  if(clamp){
    /* satır sonunu aşan sürükleme sonraki satıra devam etsin */
    var bb=r.s+off;
    return Math.max(0,Math.min(P.len-1,bb));
  }
  if(off<0)off=0;
  return Math.max(r.s,Math.min(r.e-1,r.s+off));
}
/* bir bazın içinde bulunduğu kodon (varsa) */
function codonAt(base){
  if(!rowsMeta)return null;
  var r=rowsMeta[Math.min(rowsMeta.length-1,Math.floor(base/BPL))];
  if(!r)return null;
  for(var i=0;i<r.aas.length;i++){
    var cods=codonsOf(r.aas[i]);
    for(var k=0;k<cods.length;k++)
      if(base>=cods[k].a-1&&base<cods[k].b) return {a:cods[k].a-1,b:cods[k].b};
  }
  return null;
}
/* iki baz arasındaki sınır (imleç için) */
function boundaryAtXY(px,py){
  var b=baseAtXY(px,py,true); if(b===null)return null;
  var sc=document.getElementById('seqscroll'); var sr=sc.getBoundingClientRect();
  var frac=((px-sr.left-NUMW)/CHW)-Math.floor((px-sr.left-NUMW)/CHW);
  return Math.max(0,Math.min(P.len, b+(frac>0.5?1:0)));
}
/* hafif güncelleme: satır DOM'una dokunmaz */
function setSelLive(a,b){
  SEL=(b>a)?{a:a,b:b}:null; CARET=null;
  drawSelOverlay(); selInfoOnly();
}
function setSel(a,b){ setSelLive(a,b); setSelBar(); }
function setCaret(i){
  CARET=i; SEL=null;
  drawSelOverlay(); setSelBar();
}
function clearSel(){ SEL=null; CARET=null; drawSelOverlay(); setSelBar(); }

(function(){
  var body=document.getElementById('seqbody'), pane=document.getElementById('p-seq');
  var G={id:null,anchor:null,mode:null,lp:null,sx:0,sy:0,moved:false,tgt:null,x:0,y:0};
  var edge=null;
  var hasPtr=!!window.PointerEvent;

  function up(el,cls){ while(el&&el!==body){ if(el.classList&&el.classList.contains(cls))return el;
                       el=el.parentElement; } return null; }
  function featOf(el){ while(el&&el!==body){ if(el.dataset&&el.dataset.i!==undefined)return el;
                       el=el.parentElement; } return null; }
  function vib(){ if(navigator.vibrate){try{navigator.vibrate(11);}catch(_){}} }

  function engage(){
    G.mode='sel'; pane.classList.add('selecting');
    if(G.anchor!==null&&rowsMeta) pinRow=Math.min(rowsMeta.length-1,Math.floor(G.anchor/BPL));
    /* Pointer capture: olaylar bundan sonra #seqbody'ye gider. Satırlar yeniden
       çizilse de (kenar kaydırması) jest kopmaz — asıl sorun buydu. */
    if(hasPtr&&G.id!==null){ try{ body.setPointerCapture(G.id); }catch(e){} }
  }
  function release(){
    stopEdge(); pinRow=-1;
    if(hasPtr&&G.id!==null){ try{ body.releasePointerCapture(G.id); }catch(e){} }
    G.mode=null; G.anchor=null; G.id=null;
    pane.classList.remove('selecting');
    if(SEL) setSelBar();
  }
  function applyTo(x,y){
    if(G.anchor===null)return;
    var b=baseAtXY(x,y,true);
    if(b===null)return;
    setSelLive(Math.min(G.anchor,b),Math.max(G.anchor,b)+1);
  }
  /* kenarda parmak dursa bile kaydırma sürsün */
  function stopEdge(){ if(edge){clearInterval(edge);edge=null;} }
  function tickEdge(){
    var pr=pane.getBoundingClientRect(), d=0;
    if(G.y<pr.top+86) d=-Math.max(6,Math.round((pr.top+86-G.y)/3));
    else if(G.y>pr.bottom-86) d=Math.max(6,Math.round((G.y-(pr.bottom-86))/3));
    if(!d||G.mode!=='sel'){ stopEdge(); return; }
    var before=pane.scrollTop;
    pane.scrollTop=Math.max(0,Math.min(pane.scrollHeight,pane.scrollTop+d));
    if(pane.scrollTop===before){ return; }
    renderSeqWindow(false);
    applyTo(G.x,G.y);
  }
  function maybeEdge(){
    var pr=pane.getBoundingClientRect();
    if(G.y<pr.top+86||G.y>pr.bottom-86){ if(!edge) edge=setInterval(tickEdge,24); }
    else stopEdge();
  }

  function onDown(x,y,tgt,pid,isMouse){
    clearTimeout(G.lp); stopEdge();
    G.id=(pid===undefined?null:pid); G.sx=x; G.sy=y; G.x=x; G.y=y;
    G.moved=false; G.tgt=tgt;
    var g=up(tgt,'grip');
    if(g&&SEL){ G.anchor=(g.dataset.g==='a')?SEL.b-1:SEL.a; engage(); return true; }
    G.anchor=baseAtXY(x,y,false);
    if(isMouse){ return false; }          /* fare: basılı tutmaya gerek yok, hareketle başlar */
    G.lp=setTimeout(function(){
      if(G.moved||G.anchor===null)return;
      var fb=featOf(G.tgt);
      if(fb){ var f=P.features[+fb.dataset.i];
        if(f){ G.anchor=f.start-1; engage(); setSelLive(f.start-1,f.end); vib(); return; } }
      engage(); setSelLive(G.anchor,G.anchor+1); vib();
    },300);
    return false;
  }
  function onMove(x,y,isMouse,buttons){
    G.x=x; G.y=y;
    if(!G.moved&&(Math.abs(x-G.sx)>8||Math.abs(y-G.sy)>8)){ G.moved=true; clearTimeout(G.lp); }
    if(isMouse&&G.mode!=='sel'&&G.moved&&buttons&&G.anchor!==null) engage();
    if(G.mode!=='sel')return;
    applyTo(x,y); maybeEdge();
  }
  function onUp(x,y,tgt){
    clearTimeout(G.lp);
    if(G.mode==='sel'){ release(); return; }
    if(!G.moved&&G.anchor!==null){
      var cod=tgt&&tgt.dataset?tgt.dataset.cod:null;
      if(cod){ var ab=cod.split('-'); setSel(+ab[0],+ab[1]); }
      else if(!featOf(tgt)) setCaret(boundaryAtXY(x,y));
    }
    release();
  }

  if(hasPtr){
    body.addEventListener('pointerdown',function(e){
      if(e.pointerType==='mouse'&&e.button!==0)return;
      if(onDown(e.clientX,e.clientY,e.target,e.pointerId,e.pointerType==='mouse')) e.preventDefault();
    });
    body.addEventListener('pointermove',function(e){
      onMove(e.clientX,e.clientY,e.pointerType==='mouse',e.buttons);
    });
    body.addEventListener('pointerup',function(e){ onUp(e.clientX,e.clientY,e.target); });
    body.addEventListener('pointercancel',function(){ clearTimeout(G.lp); release(); });
  } else {
    body.addEventListener('touchstart',function(e){
      if(e.touches.length>1){release();return;}
      var t=e.touches[0];
      if(onDown(t.clientX,t.clientY,e.target)) e.preventDefault();
    },{passive:false});
    body.addEventListener('touchmove',function(e){
      if(!e.touches.length)return;
      var t=e.touches[0]; onMove(t.clientX,t.clientY,false,1);
    },{passive:false});
    body.addEventListener('touchend',function(e){
      var t=e.changedTouches[0]; onUp(t.clientX,t.clientY,e.target);});
    body.addEventListener('touchcancel',function(){clearTimeout(G.lp);release();});
  }
  /* Kaydırmayı yalnızca seçim kipinde engelle (pointermove iptal edilemez,
     bunun için dokunma olayı şart). */
  body.addEventListener('touchmove',function(e){
    if(G.mode==='sel') e.preventDefault();
  },{passive:false});

  pane.addEventListener('scroll',function(){renderSeqWindow(false);});
})();

/* ---- seçim çubuğu ---- */
function selSeq(){ return SEL?P.seq.slice(SEL.a,SEL.b):''; }
function tmOf(s){
  if(!s||s.length<2)return null;
  var gc=0,i; for(i=0;i<s.length;i++)if(s[i]==='G'||s[i]==='C')gc++;
  if(s.length<14) return 2*(s.length-gc)+4*gc;
  return Math.round(64.9+41*(gc-16.4)/s.length);
}
function selInfoOnly(){
  var el=document.getElementById('selinfo');
  if(!SEL||SEL.b<=SEL.a){ el.textContent=''; return; }
  var n=SEL.b-SEL.a, s2=P.seq.slice(SEL.a,SEL.b), gc=0, i;
  for(i=0;i<s2.length;i++) if(s2[i]==='G'||s2[i]==='C')gc++;
  var tm=tmOf(s2);
  el.textContent=num(SEL.a+1)+'–'+num(SEL.b)+' · '+num(n)+' bp · '+gcL(((gc/n)*100).toFixed(0))+
    (tm?' · Tm ~'+tm+'°C':'')+(n%3===0?' · '+(n/3)+T(' kodon'):'');
}
function setSelBar(){
  var bar=document.getElementById('selbar'), acts=document.getElementById('selacts');
  if(!SEL&&CARET!==null&&CARET!==undefined){
    document.getElementById('selinfo').textContent=
      T('İmleç · ')+num(CARET)+T(' ile ')+num(CARET+1)+T('. baz');
    acts.innerHTML=
      '<button class="pri" data-a="insert">'+T('Buraya dizi ekle')+'</button>'+
      '<button data-a="primeins">'+T('Prime editörle ekle')+'</button>'+
      '<button data-a="range">'+T('Aralık seç…')+'</button>'+
      '<button data-a="clear">'+T('Temizle')+'</button>';
    bar.classList.add('on'); return;
  }
  if(!SEL||SEL.b<=SEL.a){ bar.classList.remove('on'); return; }
  selInfoOnly();
  var n=SEL.b-SEL.a;
  acts.innerHTML=
    '<button class="pri" data-a="copy">'+T('Kopyala')+'</button>'+
    '<button data-a="copyrc">'+T('Ters tamamlayıcı')+'</button>'+
    (n>=3?'<button data-a="copyprot">'+T('Aminoasit kopyala')+'</button>':'')+
    (n===3?'<button data-a="mutate">'+T('Aminoasit değiştir')+'</button>':'')+
    '<button data-a="feat">'+T('Feature ekle')+'</button>'+
    (n>=20&&n<=8000?'<button data-a="sgrna">sgRNA</button>':'')+
    (n<=8000?'<button data-a="base">'+T('Base editör')+'</button>':'')+
    (n<=40?'<button data-a="prime">'+T('Prime editör')+'</button>':'')+
    '<button data-a="sdm">'+T(n<=3?'SDM / nokta mutasyon':'Mutagenez primeri')+'</button>'+
    (n%3===0&&n>=30?'<button data-a="codon">'+T('Kodon optimize')+'</button>':'')+
    '<button data-a="primdes">'+T('Primer tasarla')+'</button>'+
    '<button data-a="primadd">'+T('Primer ekle')+'</button>'+
    (n>=12?'<button data-a="blast">'+T('Plazmitte ara')+'</button>':'')+
    (n>=12?'<button data-a="lib">'+T('Kütüphaneye ekle')+'</button>':'')+
    '<button data-a="prot">'+T('Çeviriler')+'</button>'+
    '<button data-a="edit">'+T('Diziyi düzenle')+'</button>'+
    '<button data-a="range">'+T('Aralık…')+'</button>'+
    '<button data-a="clear">'+T('Temizle')+'</button>';
  bar.classList.add('on');
}

document.getElementById('selacts').addEventListener('click',function(e){
  var b=e.target.closest('button'); if(!b)return;
  if(!SEL&&b.dataset.a!=='insert'&&b.dataset.a!=='clear'&&b.dataset.a!=='range')return;
  var a=b.dataset.a, s=selSeq();
  if(a==='copy') copy(s,b,T('Kopyalandı ✓'));
  else if(a==='copyrc') copy(rc(s),b,T('Ters tamamlayıcı ✓'));
  else if(a==='copyprot') copy(selProt(),b,T('Aminoasit kopyalandı ✓'));
  else if(a==='prot') showProt(s);
  else if(a==='range') showRange();
  else if(a==='feat') showAddFeature();
  else if(a==='edit') showEdit();
  else if(a==='primadd') showAddPrimer();
  else if(a==='primdes') showDesign(SEL.a,SEL.b);
  else if(a==='mutate') showMutate();
  else if(a==='insert') showInsert();
  else if(a==='sgrna'){ navReset(); CR.region=[SEL.a+1,SEL.b]; showCRISPR(); }
  else if(a==='base'){ navReset();
    if(SEL.b-SEL.a<=10) showBaseSuggest(SEL.a+1,SEL.b);
    else { BE.region=[SEL.a+1,SEL.b]; showBaseEdit(); } }
  else if(a==='prime'){ navReset(); PE.newSeq=null; PE.res=null; showPrimeEdit(); }
  else if(a==='primeins'){ navReset(); PE.newSeq=null; PE.res=null;
    SEL={a:Math.max(0,CARET-1),b:Math.max(1,CARET)}; PE.insert=true; setSelBar(); showPrimeEdit(); }
  else if(a==='sdm'){ navReset(); MUT_NEW=null; MUT_RES=null;
    if(SEL.b-SEL.a<=3) showSdmSuggest(); else showMutPrimer(); }
  else if(a==='codon'){ navReset(); showOptimize(-1); }
  else if(a==='blast'){ navReset(); showBlast(s); }
  else if(a==='lib'){ navReset(); showMyLib(); }
  else if(a==='clear') clearSel();
});
function copy(txt,btn,okmsg){
  var old=btn.textContent;
  if(navigator.clipboard) navigator.clipboard.writeText(txt).then(
    function(){btn.textContent=okmsg; setTimeout(function(){btn.textContent=old;},1400);},
    function(){btn.textContent=T('Kopyalanamadı');});
}
function selProt(){
  var s=selSeq(); if(!s)return '';
  var r=rowsMeta?rowsMeta[Math.min(rowsMeta.length-1,Math.floor(SEL.a/BPL))]:null;
  if(r) for(var i=0;i<r.aas.length;i++){
    var g=r.aas[i];
    if(SEL.a>=g.start-1&&SEL.a<g.end&&g.strand===-1) return translate(rc(s));}
  return translate(s);
}
function showInsert(){
  navTo('showInsert',[]);
  var h='<h2>'+T('Dizi ekle')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(CARET)+' | '+num(CARET+1)+'</span></div>';
  h+='<label class="fl">'+T('Eklenecek dizi')+'</label><textarea id="insbox" autocapitalize="characters" '+
     'autocorrect="off" spellcheck="false"></textarea>';
  h+='<button class="btn" onclick="doInsertAt()">'+T('Ekle')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
}
function doInsertAt(){
  var v=cleanSeq(document.getElementById('insbox').value);
  if(!v){closeSheet();return;}
  editSeq(CARET,CARET,v); closeSheet();
}
function showProt(s){
  navTo('showProt',[s]);
  var h='<h2>'+T('Seçimin çevirisi')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v">'+num(s.length)+' bp</span></div>';
  for(var f=0;f<3;f++){
    h+='<div class="note">'+T('Çerçeve ')+'+'+(f+1)+'</div><div class="seqblock">'+translate(s.slice(f))+'</div>';}
  var r=rc(s);
  for(var g=0;g<3;g++){
    h+='<div class="note">'+T('Çerçeve ')+'−'+(g+1)+'</div><div class="seqblock">'+translate(r.slice(g))+'</div>';}
  openSheet(h);
}
function showRange(){
  navTo('showRange',[]);
  var h='<h2>'+T('Aralık seç')+'</h2>';
  h+='<div class="note">İki ucu da yazın (1 tabanlı, her iki uç dahil). '+
     'Dizide uzun basıp sürükleyerek ya da seçimin uçlarındaki mavi tutamaçları çekerek de seçebilirsiniz.</div>';
  var dA=SEL?SEL.a+1:((CARET!==null&&CARET!==undefined)?CARET+1:1);
  var dB=SEL?SEL.b:((CARET!==null&&CARET!==undefined)?Math.min(P.len,CARET+30):1);
  h+='<label class="fl">'+T('Başlangıç')+'</label><input class="inp" id="rgA" inputmode="numeric" value="'+dA+'">';
  h+='<label class="fl">'+T('Bitiş')+'</label><input class="inp" id="rgB" inputmode="numeric" value="'+dB+'">';
  h+='<button class="btn" onclick="doRange()">'+T('Seç')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
}
function doRange(){
  var a=parseInt(document.getElementById('rgA').value,10),
      b=parseInt(document.getElementById('rgB').value,10);
  if(!isFinite(a)||!isFinite(b))return;
  if(b<a){var t=a;a=b;b=t;}
  a=Math.max(1,Math.min(P.len,a)); b=Math.max(1,Math.min(P.len,b));
  setSel(a-1,b); closeSheet(); setTab('seq');
  setTimeout(function(){scrollSeqTo(a-1);},60);
}
function showAddFeature(){
  navTo('showAddFeature',[]);
  var h='<h2>'+T('Feature ekle')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
      ' ('+num(SEL.b-SEL.a)+' bp)</span></div>';
  h+='<label class="fl">'+T('Ad')+'</label><input class="inp" id="nfname" placeholder="örn. my_promoter">';
  h+='<label class="fl">'+T('Tip')+'</label><select class="inp" id="nftype">';
  for(var i=0;i<FTYPES.length;i++) h+='<option value="'+FTYPES[i]+'">'+FTYPES[i]+'</option>';
  h+='</select>';
  h+='<label class="fl">'+T('İplik')+'</label><select class="inp" id="nfstrand">'+
     '<option value="1">'+T('düz (→)')+'</option><option value="-1">'+T('ters (←)')+'</option></select>';
  h+='<label class="fl">'+T('Not (isteğe bağlı)')+'</label><input class="inp" id="nfnote">';
  h+='<button class="btn" onclick="doAddFeature()">'+T('Ekle')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
  setTimeout(function(){var el=document.getElementById('nfname'); if(el)el.focus();},250);
}
function doAddFeature(){
  var nm=(document.getElementById('nfname').value||'').trim()||'yeni feature';
  addFeature(nm, document.getElementById('nftype').value,
    +document.getElementById('nfstrand').value, SEL.a, SEL.b,
    (document.getElementById('nfnote').value||'').trim());
  closeSheet();
}
function showEdit(){
  navTo('showEdit',[]);
  var s=selSeq();
  var h='<h2>'+T('Diziyi düzenle')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Seçim')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
      ' · '+num(s.length)+' bp</span></div>';
  h+='<div class="note">Aşağıdaki dizi seçilen bölgenin yerine yazılır. Kutuyu boşaltıp '+
     '<b>Uygula</b> derseniz bölge silinir. Tüm feature koordinatları otomatik kayar.</div>';
  h+='<label class="fl">'+T('Yeni dizi')+'</label><textarea id="editbox" autocapitalize="characters" '+
     'autocorrect="off" spellcheck="false">'+esc(s)+'</textarea>';
  h+='<button class="btn" onclick="doEdit()">'+T('Uygula')+'</button>';
  h+='<button class="btn sec" onclick="doInsert()">'+T('Seçimin başına ekle')+'</button>';
  h+='<button class="btn dng" onclick="doDelete()">'+T('Seçilen bölgeyi sil')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
}
function doEdit(){ var v=document.getElementById('editbox').value; editSeq(SEL.a,SEL.b,v); closeSheet(); }
function doInsert(){ var v=cleanSeq(document.getElementById('editbox').value);
  if(!v){closeSheet();return;} editSeq(SEL.a,SEL.a,v); closeSheet(); }
function doDelete(){ editSeq(SEL.a,SEL.b,''); closeSheet(); }

/* ==================================================================
   HARİTA — ortak
   ================================================================== */
function lanesOf(feats,L){
  var sorted=feats.slice().sort(function(a,b){return (b.end-b.start)-(a.end-a.start);});
  var lanes=[];
  for(var i=0;i<sorted.length;i++){
    var f=sorted[i],placed=false;
    for(var l=0;l<lanes.length;l++){
      var ok=true;
      for(var j=0;j<lanes[l].length;j++){
        var g=lanes[l][j];
        if(f.start<=g.end+Math.max(60,L*0.012)&&f.end>=g.start-Math.max(60,L*0.012)){ok=false;break;}}
      if(ok){lanes[l].push(f);f.lane=l;placed=true;break;}}
    if(!placed){lanes.push([f]);f.lane=lanes.length-1;}}
  return Math.min(lanes.length,5);
}
function niceStep(L){
  var target=L/8,pows=[1,2,5];
  for(var e=0;e<9;e++)for(var i=0;i<3;i++){var v=pows[i]*Math.pow(10,e); if(v>=target)return v;}
  return 1000;
}
function pol(cx,cy,r,a){return [cx+r*Math.sin(a),cy-r*Math.cos(a)];}

/* ---------- DAİRESEL ---------- */
function ribbon(cx,cy,rO,rI,a0,a1,dir){
  var span=a1-a0, head=Math.min(Math.abs(span)*0.35,0.10);
  if(span<0.004){a1=a0+0.004;span=0.004;head=0;}
  var rM=(rO+rI)/2,d;
  if(dir===1&&head>0){
    var ab=a1-head,p1=pol(cx,cy,rO,a0),p2=pol(cx,cy,rO,ab),p3=pol(cx,cy,rM,a1),
        p4=pol(cx,cy,rI,ab),p5=pol(cx,cy,rI,a0),la=(ab-a0)>Math.PI?1:0;
    d='M'+p1[0].toFixed(2)+','+p1[1].toFixed(2)+'A'+rO+','+rO+' 0 '+la+' 1 '+p2[0].toFixed(2)+','+p2[1].toFixed(2)+
      'L'+p3[0].toFixed(2)+','+p3[1].toFixed(2)+'L'+p4[0].toFixed(2)+','+p4[1].toFixed(2)+
      'A'+rI+','+rI+' 0 '+la+' 0 '+p5[0].toFixed(2)+','+p5[1].toFixed(2)+'Z';
  } else if(dir===-1&&head>0){
    var aa=a0+head,q1=pol(cx,cy,rO,a1),q2=pol(cx,cy,rO,aa),q3=pol(cx,cy,rM,a0),
        q4=pol(cx,cy,rI,aa),q5=pol(cx,cy,rI,a1),lb=(a1-aa)>Math.PI?1:0;
    d='M'+q1[0].toFixed(2)+','+q1[1].toFixed(2)+'A'+rO+','+rO+' 0 '+lb+' 0 '+q2[0].toFixed(2)+','+q2[1].toFixed(2)+
      'L'+q3[0].toFixed(2)+','+q3[1].toFixed(2)+'L'+q4[0].toFixed(2)+','+q4[1].toFixed(2)+
      'A'+rI+','+rI+' 0 '+lb+' 1 '+q5[0].toFixed(2)+','+q5[1].toFixed(2)+'Z';
  } else {
    var r1=pol(cx,cy,rO,a0),r2=pol(cx,cy,rO,a1),r3=pol(cx,cy,rI,a1),r4=pol(cx,cy,rI,a0),
        lc=span>Math.PI?1:0;
    d='M'+r1[0].toFixed(2)+','+r1[1].toFixed(2)+'A'+rO+','+rO+' 0 '+lc+' 1 '+r2[0].toFixed(2)+','+r2[1].toFixed(2)+
      'L'+r3[0].toFixed(2)+','+r3[1].toFixed(2)+'A'+rI+','+rI+' 0 '+lc+' 0 '+r4[0].toFixed(2)+','+r4[1].toFixed(2)+'Z';
  }
  return d;
}

/* ---- haritada gösterilecek enzimler ---- */
var MAPENZ=[];
try{ var _me=JSON.parse(localStorage.getItem('plazmit:mapenz')||'[]'); if(_me&&_me.length) MAPENZ=_me; }catch(e){}
function saveMapEnz(){ try{ localStorage.setItem('plazmit:mapenz',JSON.stringify(MAPENZ)); }catch(e){} }
function toggleMapEnz(n){
  var i=MAPENZ.indexOf(n);
  if(i>=0) MAPENZ.splice(i,1); else { if(MAPENZ.length>=12) MAPENZ.shift(); MAPENZ.push(n); }
  saveMapEnz(); renderMap();
  if(sheet&&sheet.classList.contains('on')) showMapEnz();
}
/* harita için kesim noktaları: [{name,pos}] */
function mapCuts(){
  var out=[];
  for(var i=0;i<MAPENZ.length;i++){
    var ps=cutPositions(MAPENZ[i]);
    for(var j=0;j<ps.length;j++) out.push({name:MAPENZ[i],pos:ps[j]});
  }
  out.sort(function(a,b){return a.pos-b.pos;});
  return out;
}
function showMapEnz(){
  navTo('showMapEnz',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var cs=cutSites().filter(function(e){return e.n>0&&e.n<=6;});
  var h='<h2>'+T('Haritada enzim göster')+'</h2>';
  h+='<div class="note">'+T('En çok 12 enzim. Kesim noktaları dairesel ve lineer haritada işaretlenir.')+'</div>';
  h+='<div class="enzpick scrollbox">';
  for(var i=0;i<cs.length;i++){
    var e=cs[i], on=MAPENZ.indexOf(e.name)>=0;
    h+='<button class="chip'+(on?' on':'')+'" onclick="toggleMapEnz(\''+e.name+'\')">'+
       e.name+'<em>'+e.n+'</em></button>';
  }
  h+='</div>';
  if(MAPENZ.length) h+='<button class="btn sec" onclick="MAPENZ=[];saveMapEnz();renderMap();showMapEnz()">'+
     T('Hepsini kaldır')+'</button>';
  h+='<button class="btn sec" onclick="MAPENZ=cutSites().filter(function(e){return e.n===1;}).slice(0,12).map(function(e){return e.name;});saveMapEnz();renderMap();showMapEnz()">'+
     T('Tek kesenleri göster')+'</button>';
  openSheet(h);
}
/* Şerit renginin üstünde okunur mürekkep rengi (WCAG göreli parlaklık) */
function labelInk(hex){
  var h=String(hex||'').replace('#','');
  if(h.length===3) h=h[0]+h[0]+h[1]+h[1]+h[2]+h[2];
  if(h.length<6) return '#101820';
  function ch(v){ v/=255; return v<=0.03928? v/12.92 : Math.pow((v+0.055)/1.055,2.4); }
  var r=parseInt(h.slice(0,2),16), g=parseInt(h.slice(2,4),16), b=parseInt(h.slice(4,6),16);
  var lum=0.2126*ch(r)+0.7152*ch(g)+0.0722*ch(b);
  return lum>0.45?'#101820':'#ffffff';
}
function drawCircular(){
  var L=P.len,W=400,H=400,cx=200,cy=203,R=112,Z=cirView.s;
  var nl=lanesOf(P.features,L), th=Math.max(7,13-nl);
  /* Z>1 iken odak baz görüntünün ortasına gelsin */
  var tx=0,ty=0;
  if(Z>1.02){
    var fa=(((cirView.bp-1)%L+L)%L/L)*2*Math.PI, fp=pol(cx,cy,R,fa);
    tx=-Z*(fp[0]-cx); ty=-Z*(fp[1]-cy);
  }
  var s=[];
  s.push('<svg viewBox="0 0 '+W+' '+H+'" xmlns="http://www.w3.org/2000/svg">');
  s.push('<g transform="translate('+tx.toFixed(1)+','+ty.toFixed(1)+') '+
         'translate('+cx+','+cy+') scale('+Z.toFixed(3)+') translate('+(-cx)+','+(-cy)+')">');
  s.push('<circle cx="'+cx+'" cy="'+cy+'" r="'+R+'" fill="none" stroke="#39434e" stroke-width="'+(2.5/Z)+'"/>');

  var step=niceStep(L), laneDepth=nl*(th+2.5), tickR=Math.max(52,R-laneDepth-12);
  for(var t=0;t<L;t+=step){
    var a=(t/L)*2*Math.PI,p1=pol(cx,cy,R-4/Z,a),p2=pol(cx,cy,R+4/Z,a);
    s.push('<line x1="'+p1[0].toFixed(1)+'" y1="'+p1[1].toFixed(1)+'" x2="'+p2[0].toFixed(1)+'" y2="'+
      p2[1].toFixed(1)+'" stroke="#4a5663" stroke-width="'+(1/Z)+'"/>');
    if(t>0&&Z<3){ var pt=pol(cx,cy,tickR,a);
      s.push('<text x="'+pt[0].toFixed(1)+'" y="'+(pt[1]+3).toFixed(1)+'" fill="#5f6d7a" font-size="8" '+
        'text-anchor="middle">'+(t>=1000?(t/1000)+'k':t)+'</text>');}}
  var o1=pol(cx,cy,R-9/Z,0),o2=pol(cx,cy,R+9/Z,0);
  s.push('<line x1="'+o1[0]+'" y1="'+o1[1].toFixed(1)+'" x2="'+o2[0]+'" y2="'+o2[1].toFixed(1)+
    '" stroke="#8d9aa7" stroke-width="'+(1.6/Z)+'"/>');
  if(Z<3){
    s.push('<text x="'+cx+'" y="'+(cy-R-13)+'" fill="#8d9aa7" font-size="9" text-anchor="middle">1</text>');
    s.push('<text x="'+cx+'" y="'+(cy+2)+'" fill="#e8edf2" font-size="15" font-weight="600" text-anchor="middle">'+
      num(L)+' bp</text>');
    s.push('<text x="'+cx+'" y="'+(cy+17)+'" fill="#5f6d7a" font-size="9.5" text-anchor="middle">'+
      T(P.circular?'dairesel':'lineer')+'</text>');}

  /* yeterince yakınlaşınca baz harfleri — feature'lardan sonra basılır */
  var arcPerBase=(2*Math.PI*R*Z)/L, letterLayer='';
  if(arcPerBase>4.5){
    var centerBp=cirView.bp, half=Math.min(400,Math.ceil((W/arcPerBase)*0.75));
    var lo=centerBp-half, hi=centerBp+half;
    for(var q=lo;q<=hi;q++){
      var idx=((q-1)%L+L)%L, base=P.seq[idx];
      var ang=(idx/L)*2*Math.PI;
      var deg=(ang*180/Math.PI), fsz=(Math.min(10,arcPerBase*1.25)/Z).toFixed(4);
      var pp=pol(cx,cy,R+6/Z,ang);
      var pq=pol(cx,cy,R-6/Z,ang);
      letterLayer+='<text x="'+pp[0].toFixed(2)+'" y="'+pp[1].toFixed(2)+'" fill="#e8edf2" font-size="'+fsz+
        '" text-anchor="middle" font-family="ui-monospace,Menlo,monospace" '+
        'transform="rotate('+deg.toFixed(1)+','+pp[0].toFixed(2)+','+pp[1].toFixed(2)+')">'+base+'</text>';
      letterLayer+='<text x="'+pq[0].toFixed(2)+'" y="'+pq[1].toFixed(2)+'" fill="#7b8894" font-size="'+fsz+
        '" text-anchor="middle" font-family="ui-monospace,Menlo,monospace" '+
        'transform="rotate('+deg.toFixed(1)+','+pq[0].toFixed(2)+','+pq[1].toFixed(2)+')">'+comp(base)+'</text>';}}

  var labels=[],fs=P.features.slice().sort(function(a,b){return (b.end-b.start)-(a.end-a.start);});
  for(var i=0;i<fs.length;i++){
    var f=fs[i],lane=(Z>4?0:Math.min(f.lane||0,4));
    var rO=R-lane*(th+2.5)+th/2,rI=rO-th;
    if(Z>4){ rO=R+20/Z; rI=R+13/Z; }   /* harflerin dışında, ekranda sabit kalınlıkta */
    var a0=((f.start-1)/L)*2*Math.PI,a1=(f.end/L)*2*Math.PI;
    if(a1<=a0)a1=a0+0.01;
    var col=colFor(f),idx2=P.features.indexOf(f);
    s.push('<path class="farc" data-i="'+idx2+'" d="'+ribbon(cx,cy,rO,rI,a0,a1,f.strand)+'" fill="'+col+
      '" fill-opacity="'+(selected===idx2?1:.86)+'" stroke="'+(selected===idx2?'#fff':'none')+
      '" stroke-width="'+(1.4/Z)+'"/>');
    if((f.end-f.start)>L*0.012||Z>1.5)
      labels.push({i:idx2,a:(a0+a1)/2,txt:trunc(f.name,16),col:col,r:rO,
                   a0:a0,a1:a1,rm:(rO+rI)/2,th:(rO-rI)});}

  /* enzim kesim işaretleri */
  var mcs=mapCuts();
  for(var mi=0;mi<mcs.length;mi++){
    var ea=((mcs[mi].pos%L)/L)*2*Math.PI;
    var e1=pol(cx,cy,R+2/Z,ea), e2=pol(cx,cy,R+14/Z,ea);
    s.push('<line x1="'+e1[0].toFixed(1)+'" y1="'+e1[1].toFixed(1)+'" x2="'+e2[0].toFixed(1)+'" y2="'+
      e2[1].toFixed(1)+'" stroke="#9fb3c8" stroke-width="'+(1.3/Z)+'"/>');
    labels.push({i:-1,a:ea,txt:mcs[mi].name+'  '+num(mcs[mi].pos),col:'#6b7885',r:R+16,enz:true});
  }

  if(letterLayer) s.push(letterLayer);
  /* arama işaretleri */
  for(var hh=0;hh<hits.length;hh++){
    var ha=(hits[hh].s/L)*2*Math.PI;
    var m1=pol(cx,cy,R+3/Z,ha),m2=pol(cx,cy,R+11/Z,ha);
    s.push('<line x1="'+m1[0].toFixed(1)+'" y1="'+m1[1].toFixed(1)+'" x2="'+m2[0].toFixed(1)+'" y2="'+
      m2[1].toFixed(1)+'" stroke="'+(hh===hitIdx?'#ff7043':'#ffd54f')+'" stroke-width="'+(2/Z)+'"/>');}
  s.push('</g>');

  if(labels.length){
    /* etiket çıpalarını da aynı dönüşümden geçir ki zoom'da içerikle birlikte kaysınlar */
    function tp(pt){ return [tx+cx+Z*(pt[0]-cx), ty+cy+Z*(pt[1]-cy)]; }
    /* Yakınlaşınca etiketi kenara atmak yerine feature'ın EKRANDA GÖRÜNEN
       kısmının ortasına, şeridin üstüne oturt. Yay örneklenip en uzun görünür
       dizi bulunur; metin oraya, teğet açısıyla döndürülerek yazılır.          */
    function arcMid(lb){
      var N=56, pts=[], i, p;
      for(i=0;i<=N;i++){
        p=tp(pol(cx,cy,lb.rm,lb.a0+(lb.a1-lb.a0)*(i/N)));
        pts.push({p:p, in:(p[0]>10&&p[0]<W-10&&p[1]>10&&p[1]<H-10)});
      }
      var bs=-1,bl=0,cs=-1,cl=0;
      for(i=0;i<=N;i++){
        if(pts[i].in){ if(cs<0){cs=i;cl=0;} cl++; if(cl>bl){bl=cl;bs=cs;} }
        else cs=-1;
      }
      if(bs<0||bl<3) return null;
      var len=0;
      for(i=bs;i<bs+bl-1;i++){
        var dx=pts[i+1].p[0]-pts[i].p[0], dy=pts[i+1].p[1]-pts[i].p[1];
        len+=Math.sqrt(dx*dx+dy*dy);
      }
      var mid=bs+Math.floor(bl/2);
      var i0=Math.max(bs,mid-1), i1=Math.min(bs+bl-1,mid+1);
      var ang=Math.atan2(pts[i1].p[1]-pts[i0].p[1],pts[i1].p[0]-pts[i0].p[0])*180/Math.PI;
      if(ang>90) ang-=180; else if(ang<-90) ang+=180;
      return {x:pts[mid].p[0], y:pts[mid].p[1], len:len, ang:ang, th:lb.th*Z};
    }
    var inline={}, rest=[];
    if(Z>=1.8){
      for(var iq=0;iq<labels.length;iq++){
        var li=labels[iq];
        if(li.enz||li.a0===undefined) continue;
        var v=arcMid(li);
        if(!v) continue;
        var fsz=Math.min(12,Math.max(10,v.th*0.6));
        /* Telefonda dik yazı okunmaz: yalnızca teğet yataya yakınsa döndür,
           değilse etiketi yatay bırak ve koyu konturla okunur kıl. */
        var rot=(Math.abs(v.ang)<=32)?v.ang:0;
        var need=li.txt.length*fsz*0.56;
        if(v.len<need*0.75+8) continue;              /* sığmıyorsa çizgili etikete düş */
        inline[iq]=1;
        var onBand=(rot!==0&&v.th>=fsz*1.35);        /* yalnız dönük ve kalın şeritte içine yaz */
        var ty2=v.y+fsz*0.35;
        var g=(rot?'<g transform="rotate('+rot.toFixed(1)+','+v.x.toFixed(1)+','+v.y.toFixed(1)+')">':'<g>');
        g+='<text class="farc" data-i="'+li.i+'" x="'+v.x.toFixed(1)+'" y="'+ty2.toFixed(1)+
           '" font-size="'+fsz.toFixed(1)+'" text-anchor="middle" fill="'+
           (onBand?labelInk(li.col):'#e8eef5')+'" font-weight="600"'+
           (onBand?'':' stroke="#0d1117" stroke-width="2.6" stroke-linejoin="round" paint-order="stroke"')+
           '>'+esc(li.txt)+'</text></g>';
        s.push(g);
      }
      for(var jq=0;jq<labels.length;jq++) if(!inline[jq]) rest.push(labels[jq]);
      labels=rest;
    }
    var vis2=[];
    for(var vq=0;vq<labels.length;vq++){
      var lv=labels[vq];
      lv.anc=tp(pol(cx,cy,lv.r-5,lv.a));
      if(lv.anc[0]>-30&&lv.anc[0]<W+30&&lv.anc[1]>-20&&lv.anc[1]<H+20) vis2.push(lv);}
    labels=vis2;
    labels.sort(function(x,y){return x.anc[1]-y.anc[1];});
    if(labels.length>20)labels=labels.slice(0,20);
    var left=[],right=[];
    for(var q2=0;q2<labels.length;q2++){
      var lb=labels[q2];
      lb.y=lb.anc[1];
      lb.side=(lb.anc[0]>=cx)?1:-1;
      (lb.side===1?right:left).push(lb);}
    function spread(arr){
      arr.sort(function(a,b){return a.y-b.y;});
      var min=13,k;
      for(k=1;k<arr.length;k++) if(arr[k].y-arr[k-1].y<min)arr[k].y=arr[k-1].y+min;
      for(k=arr.length-2;k>=0;k--) if(arr[k+1].y-arr[k].y<min)arr[k].y=arr[k+1].y-min;}
    spread(left);spread(right);
    for(var w2=0;w2<labels.length;w2++){
      var l2=labels[w2],anchor=l2.anc;
      var tx=l2.side===1?cx+R+26:cx-R-26, ta=l2.side===1?'start':'end';
      var elbowX=l2.side===1?tx-7:tx+7;
      s.push('<polyline points="'+anchor[0].toFixed(1)+','+anchor[1].toFixed(1)+' '+elbowX.toFixed(1)+','+
        l2.y.toFixed(1)+' '+tx.toFixed(1)+','+l2.y.toFixed(1)+'" fill="none" stroke="'+l2.col+
        '" stroke-width="0.9" opacity=".65"/>');
      if(l2.enz)
        s.push('<text x="'+tx.toFixed(1)+'" y="'+(l2.y+3.2).toFixed(1)+
          '" fill="#8e9ba8" font-size="8.5" text-anchor="'+ta+
          '" font-family="ui-monospace,Menlo,monospace">'+esc(l2.txt)+'</text>');
      else
        s.push('<text class="farc" data-i="'+l2.i+'" x="'+tx.toFixed(1)+'" y="'+(l2.y+3.4).toFixed(1)+
          '" fill="#cfd8e0" font-size="9.5" text-anchor="'+ta+'">'+esc(l2.txt)+'</text>');}}
  s.push('</svg>');
  return '<div id="mapstage">'+s.join('')+'</div>'+
    '<div class="ctrls"><button data-z="out">−</button><button data-z="in">+</button>'+
    '<button data-z="reset">'+T('Tümü')+'</button>'+
    (Z>6?'<button data-z="tolin">'+T('Bu bölgeyi lineer aç')+'</button>':'')+
    '<span>'+(Z<10?Z.toFixed(1):Math.round(Z))+'×'+
    (Z>1.02?' · '+num(cirView.bp)+T('. baz'):'')+
    (arcPerBase>4.5?T(' · dizi seviyesi'):'')+
    T(' · iki parmakla yakınlaştır, sürükleyerek gez')+'</span></div>';
}