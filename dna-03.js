
var CUTX_DONE=false;
function expandCUT(){
  if(CUTX_DONE) return;
  CUTX_DONE=true;
  var idx={},i;
  for(i=0;i<64;i++) idx[CUTX_A[i]]=i;
  var srcT="Kaynak: TissueCoCoPUTs (HIVE-CUTs, FDA), Eyl\u00fcl 2021 \u2014 GTEx doku transkriptomu a\u011f\u0131rl\u0131kl\u0131.";
  var srcC="Kaynak: CancerCoCoPUTs (HIVE-CUTs, FDA), Eyl\u00fcl 2021 \u2014 TCGA t\u00fcm\u00f6r transkriptomu a\u011f\u0131rl\u0131kl\u0131.";
  function add(blob,pre,cat,src){
    var rows=blob.split(';');
    for(var r=0;r<rows.length;r++){
      var p=rows[r].split('|');
      if(p.length<2) continue;
      var nm=p[0], pk=p[1], t={};
      for(var k=0;k<64;k++) t[CUTX_ORD[k]]=(idx[pk[2*k]]*64+idx[pk[2*k+1]])/1000;
      CUT[pre+nm]={n:nm.replace(/_/g,' '), c:cat, tax:0, t:t, src:src, grp:cat};
    }
  }
  add(CUTX_T,'tis:','doku',srcT);
  add(CUTX_C,'can:','kanser',srcC);
}
function orgList(){ var a=[],k; for(k in CUT) if(CUT.hasOwnProperty(k))a.push(k);
  a.sort(function(x,y){ return (CUT[x].n>CUT[y].n)?1:-1; }); return a; }
function cutIsX(o){ return !!(CUT[o]&&CUT[o].grp); }
function cutT(org){ if(org&&/^(tis|can):/.test(org)) expandCUT(); return (CUT[org||ORG]||CUT.h_sapiens).t; }
function setOrg(o){ ORG=o; try{localStorage.setItem('plazmit:org',o);}catch(e){} }
function saveCustomTables(){
  var ex={},k;
  for(k in CUT) if(CUT.hasOwnProperty(k)&&CUT[k].custom) ex[k]=CUT[k];
  try{ localStorage.setItem('plazmit:cut',JSON.stringify(ex)); }catch(e){}
}
/* bir aminoasidi kodlayan kodonlar, sıklığa göre azalan */
function synCodons(aa,org){
  var t=cutT(org), out=[],c;
  for(c in CODON) if(CODON.hasOwnProperty(c)&&CODON[c]===aa) out.push({c:c,f:t[c]!==undefined?t[c]:0});
  out.sort(function(x,y){return y.f-x.f;});
  return out;
}
function bestCodon(aa,org){ var s=synCodons(aa,org); return s.length?s[0].c:null; }
/* CAI ağırlığı: kodonun sıklığı / o aminoasidin en sık kodonunun sıklığı */
function caiW(cod,org){
  var aa=CODON[cod]; if(!aa||aa==='*')return null;
  var s=synCodons(aa,org); if(!s.length||!s[0].f)return null;
  var f=cutT(org)[cod]||0;
  return f>0? f/s[0].f : 0.005;        /* sıfır sıklıkta alt sınır */
}
function caiOf(seq,org){
  var n=0,sum=0;
  for(var i=0;i+2<seq.length;i+=3){
    var w=caiW(seq.substr(i,3),org);
    if(w===null)continue;
    sum+=Math.log(Math.max(w,0.005)); n++;
  }
  return n? Math.exp(sum/n) : 0;
}
function gcOf(s){ var g=0,i; for(i=0;i<s.length;i++){var c=s[i]; if(c==='G'||c==='C')g++;}
  return s.length? g/s.length : 0; }

/* ---------- tablo içe aktarma ---------- */
/* Kazusa, HIVE-CUTs TSV, basit CSV — hepsinden (kodon, sayı) çiftlerini toplar */
function parseCUT(txt){
  var up=txt.toUpperCase().replace(/U/g,'T');
  var re=/\b([ACGT]{3})\b[^0-9A-Z\n]{0,12}(\d+(?:\.\d+)?)/g, m, got={};
  while((m=re.exec(up))!==null){
    var cod=m[1], v=parseFloat(m[2]);
    if(CODON[cod]===undefined)continue;
    if(got[cod]===undefined) got[cod]=v;
  }
  var keys=Object.keys(got);
  if(keys.length<40) throw new Error(T('Tabloda 64 kodon bulunamadı')+' ('+keys.length+')');
  /* aminoasit içinde normalize et */
  var grp={},c;
  for(c in got){ var aa=CODON[c]; (grp[aa]=grp[aa]||[]).push(c); }
  var t={};
  for(var aa in grp){
    var tot=0,i;
    for(i=0;i<grp[aa].length;i++) tot+=got[grp[aa][i]];
    for(i=0;i<grp[aa].length;i++) t[grp[aa][i]] = tot>0 ? Math.round(got[grp[aa][i]]/tot*1000)/1000 : 0;
  }
  for(c in CODON) if(t[c]===undefined) t[c]=0;
  return t;
}
/* açık dizideki CDS'lerden tablo türet */
function deriveCUT(){
  var cnt={},c,n=0;
  for(c in CODON) cnt[c]=0;
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    if(!isCoding(f))continue;
    var sub=P.seq.slice(f.start-1,f.end);
    if(f.strand===-1)sub=rc(sub);
    for(var j=0;j+2<sub.length;j+=3){
      var cod=sub.substr(j,3);
      if(cnt[cod]!==undefined){cnt[cod]++;n++;}
    }
  }
  if(n<30) throw new Error(T('Bu dizide tablo türetmeye yetecek kodlayan bölge yok.'));
  var grp={};
  for(c in cnt){ var aa=CODON[c]; (grp[aa]=grp[aa]||[]).push(c); }
  var t={};
  for(var aa in grp){
    var tot=0,k;
    for(k=0;k<grp[aa].length;k++) tot+=cnt[grp[aa][k]];
    for(k=0;k<grp[aa].length;k++) t[grp[aa][k]] = tot>0?Math.round(cnt[grp[aa][k]]/tot*1000)/1000:0;
  }
  return {t:t,n:n};
}

/* ==================================================================
   OPTİMİZASYON
   ================================================================== */
var SPLICE_DONOR=[/GGTAAG/g,/GGTGAG/g,/AGGTAAGT/g,/AGGTGAGT/g];
var POLYA=[/AATAAA/g,/ATTAAA/g];

function pickWeighted(syn,rnd,minF){
  var pool=[],tot=0,i;
  for(i=0;i<syn.length;i++) if(syn[i].f>=minF){ pool.push(syn[i]); tot+=syn[i].f; }
  if(!pool.length){ return syn[0].c; }
  var r=rnd()*tot,acc=0;
  for(i=0;i<pool.length;i++){ acc+=pool[i].f; if(r<=acc) return pool[i].c; }
  return pool[pool.length-1].c;
}
/* yinelenebilir rastgelelik: aynı girdiyle aynı sonuç */
function mulberry(seed){
  return function(){ seed|=0; seed=seed+0x6D2B79F5|0;
    var t=Math.imul(seed^seed>>>15,1|seed);
    t=t+Math.imul(t^t>>>7,61|t)^t;
    return ((t^t>>>14)>>>0)/4294967296; };
}
function longestRun(s){
  var best=1,cur=1,i;
  for(i=1;i<s.length;i++){ if(s[i]===s[i-1]){cur++; if(cur>best)best=cur;} else cur=1; }
  return best;
}
function hasRepeat(s,k){
  var seen={},i;
  for(i=0;i+k<=s.length;i++){ var w=s.substr(i,k); if(seen[w])return true; seen[w]=1; }
  return false;
}
function countMotifs(s,list){
  var n=0,i;
  for(i=0;i<list.length;i++){ list[i].lastIndex=0; var m; while((m=list[i].exec(s))!==null){n++; list[i].lastIndex=m.index+1;} }
  return n;
}
/* bir kodon dizisini puanlar — küçük puan daha iyi */
function penalty(codons,start,end,opts){
  var s=codons.slice(Math.max(0,start),Math.min(codons.length,end)).join('');
  var p=0;
  var gc=gcOf(s);
  if(gc<opts.gcLo) p+=(opts.gcLo-gc)*100;
  if(gc>opts.gcHi) p+=(gc-opts.gcHi)*100;
  var run=longestRun(s);
  if(run>opts.maxRun) p+=(run-opts.maxRun)*8;
  if(opts.avoidSplice) p+=countMotifs(s,SPLICE_DONOR)*12;
  if(opts.avoidPolyA) p+=countMotifs(s,POLYA)*6;
  if(opts.sites&&opts.sites.length){
    for(var i=0;i<opts.sites.length;i++){
      var site=opts.sites[i], re=new RegExp(iupacRe(site),'g'), m;
      while((m=re.exec(s))!==null){ p+=15; re.lastIndex=m.index+1; }
      var r2=rc(site);
      if(r2!==site){ var re2=new RegExp(iupacRe(r2),'g');
        while((m=re2.exec(s))!==null){ p+=15; re2.lastIndex=m.index+1; } }
    }
  }
  if(hasRepeat(s,opts.repeatK)) p+=10;
  return p;
}

/* seq: kodlayan iplikteki dizi (ATG…), 3'ün katı */
function optimizeCDS(seq,org,mode,opts){
  opts=opts||{};
  var o={ gcLo: opts.gcLo!==undefined?opts.gcLo:0.40,
          gcHi: opts.gcHi!==undefined?opts.gcHi:0.62,
          maxRun: opts.maxRun||5,
          repeatK: opts.repeatK||12,
          avoidSplice: opts.avoidSplice!==false,
          avoidPolyA: opts.avoidPolyA!==false,
          ramp: opts.ramp!==false,
          rampLen: opts.rampLen||12,
          minF: opts.minF!==undefined?opts.minF:0.10,
          sites: opts.sites||[] };
  var prot=translate(seq);
  var rnd=mulberry(seq.length*7919+prot.length*104729);
  var n=prot.length, codons=new Array(n), i;

  for(i=0;i<n;i++){
    var aa=prot[i], syn=synCodons(aa,org);
    if(!syn.length){ codons[i]=seq.substr(i*3,3); continue; }
    if(aa==='*'||aa==='M'||aa==='W'){ codons[i]=syn[0].c; continue; }
    if(mode==='max') codons[i]=syn[0].c;
    else if(mode==='natural') codons[i]=pickWeighted(syn,rnd,0);
    else {                                   /* auto */
      if(o.ramp&&i<o.rampLen){
        /* 5' rampa: başta bilinçli olarak daha yavaş (daha az sık) kodonlar */
        var mid=syn.filter(function(x){return x.f>=0.08;});
        codons[i]= mid.length? mid[mid.length-1].c : syn[syn.length-1].c;
      } else codons[i]=pickWeighted(syn,rnd,o.minF);
    }
  }
  /* başlangıç ATG ve stop korunsun */
  if(prot[0]==='M') codons[0]='ATG';

  var swaps=0;
  if(mode==='auto'){
    /* onarım turu: pencere pencere ceza düşürmeye çalış */
    for(var pass=0;pass<3;pass++){
      var improved=false;
      for(i=0;i<n;i++){
        var aa2=prot[i];
        if(aa2==='M'||aa2==='W'||aa2==='*')continue;
        if(o.ramp&&i<o.rampLen)continue;      /* rampa kodonları onarımda ezilmesin */
        var syn2=synCodons(aa2,org).filter(function(x){return x.f>=o.minF;});
        if(syn2.length<2)continue;
        var lo=Math.max(0,i-8), hi=Math.min(n,i+9);
        var cur=penalty(codons,lo,hi,o), bestC=codons[i], bestP=cur;
        for(var k=0;k<syn2.length;k++){
          if(syn2[k].c===codons[i])continue;
          var keep=codons[i]; codons[i]=syn2[k].c;
          var pn=penalty(codons,lo,hi,o);
          /* eşitlikte daha sık kodonu tercih et */
          if(pn<bestP-0.001||(Math.abs(pn-bestP)<0.001&&syn2[k].f>(cutT(org)[bestC]||0))){
            bestP=pn; bestC=syn2[k].c;
          }
          codons[i]=keep;
        }
        if(bestC!==codons[i]){ codons[i]=bestC; swaps++; improved=true; }
      }
      if(!improved)break;
    }
    if(prot[0]==='M') codons[0]='ATG';
  }
  var out=codons.join('');
  return {seq:out, swaps:swaps, prot:prot};
}

function optStats(before,after,org){
  var ident=0,i,n=Math.min(before.length,after.length);
  for(i=0;i<n;i++) if(before[i]===after[i])ident++;
  var rareB=0,rareA=0;
  for(i=0;i+2<before.length;i+=3){ var w=caiW(before.substr(i,3),org); if(w!==null&&w<0.2)rareB++; }
  for(i=0;i+2<after.length;i+=3){ var w2=caiW(after.substr(i,3),org); if(w2!==null&&w2<0.2)rareA++; }
  return {
    ident: n? ident/n : 0,
    gcB: gcOf(before), gcA: gcOf(after),
    caiB: caiOf(before,org), caiA: caiOf(after,org),
    rareB: rareB, rareA: rareA,
    runB: longestRun(before), runA: longestRun(after),
    spliceB: countMotifs(before,SPLICE_DONOR), spliceA: countMotifs(after,SPLICE_DONOR)
  };
}

/* ==================================================================
   KODON ARAYÜZLERİ
   ================================================================== */
function orgSelect(id,cur){
  expandCUT();
  var l=orgList(),h='<select class="inp" id="'+id+'">',i;
  var grps=[['',T('Türler')],['doku',T('İnsan dokuları (GTEx)')],['kanser',T('Tümör tipleri (TCGA)')]];
  for(var g=0;g<grps.length;g++){
    var any=false,body='';
    for(i=0;i<l.length;i++){
      var o=CUT[l[i]];
      if((o.grp||'')!==grps[g][0]) continue;
      any=true;
      body+='<option value="'+l[i]+'"'+(l[i]===(cur||ORG)?' selected':'')+'>'+
            esc(o.n)+(o.c&&!o.grp?' · '+esc(T(o.c)):'')+(o.custom?' *':'')+'</option>';
    }
    if(any) h+='<optgroup label="'+grps[g][1]+'">'+body+'</optgroup>';
  }
  return h+'</select>';
}

/* ---------- kodon kullanım tablosu ---------- */
function showCodonTable(org){
  navTo('showCodonTable',[org]);
  org=org||ORG;
  var t=cutT(org),h='<h2>'+T('Kodon kullanımı')+'</h2>';
  h+='<label class="fl">'+T('Organizma')+'</label>'+orgSelect('ctOrg',org);
  h+='<div class="ctgrid">';
  for(var a=0;a<AAORDER.length;a++){
    var aa=AAORDER[a], syn=synCodons(aa,org);
    h+='<div class="ctaa"><div class="ctl"><b>'+aa+'</b><span>'+AANAME[aa]+'</span></div><div class="ctc">';
    for(var i=0;i<syn.length;i++){
      var f=syn[i].f, pct=Math.round(f*100);
      var pm=(CUT[org].p&&CUT[org].p[syn[i].c]!==undefined)?CUT[org].p[syn[i].c]:null;
      h+='<div class="ctrow'+(i===0&&syn.length>1?' top':'')+'">'+
         '<code>'+syn[i].c+'</code>'+
         '<div class="ctbar"><i style="width:'+Math.max(2,pct)+'%"></i></div>'+
         '<span>'+pct+'%'+(pm!==null?'<em>'+pm.toFixed(1)+'\u2030</em>':'')+'</span></div>';
    }
    h+='</div></div>';
  }
  h+='</div>';
  h+='<div class="note">'+T('Oranlar her aminoasit içinde kendi sinonim kodonlarına göredir (toplamı %100).')+'</div>';
  h+='<div class="note">'+esc(CUT[org].src||T('Kaynak: Kazusa CUTG (Nakamura 2000) türevi.'))+
       (CUT[org].cds?' '+CUT[org].cds.toLocaleString()+' '+T('kodon sayıldı.'):'')+'</div>';
  h+='<button class="btn sec" onclick="showImportCUT()">'+T('Tablo içe aktar')+'</button>';
  h+='<button class="btn sec" onclick="showDeriveCUT()">'+T('Açık diziden tablo türet')+'</button>';
  if(CUT[org].custom)
    h+='<button class="btn dng" onclick="delCUT(\''+org+'\')">'+T('Bu tabloyu sil')+'</button>';
  openSheet(h);
  var sel=document.getElementById('ctOrg');
  sel.addEventListener('change',function(){ setOrg(this.value); showCodonTable(this.value); });
}
function delCUT(org){
  if(!CUT[org]||!CUT[org].custom)return;
  delete CUT[org]; saveCustomTables();
  if(ORG===org) setOrg('h_sapiens');
  showCodonTable(ORG);
}
function showImportCUT(){
  navTo('showImportCUT',[]);
  var h='<h2>'+T('Tablo içe aktar')+'</h2>';
  h+='<div class="note">'+T('Kazusa, HIVE-CUTs/CoCoPUTs ya da basit CSV metnini yapıştırın. 64 kodon ve yanlarındaki sayılar (adet ya da ‰) tanınır; oranlar her aminoasit içinde yeniden normalize edilir.')+'</div>';
  h+='<label class="fl">'+T('Ad')+'</label><input class="inp" id="cuName" placeholder="Cricetulus griseus (CHO)">';
  h+='<label class="fl">'+T('Tablo metni')+'</label>'+
     '<textarea id="cuBox" autocapitalize="off" autocorrect="off" spellcheck="false"></textarea>';
  h+='<button class="btn" onclick="doImportCUT()">'+T('İçe aktar')+'</button>';
  h+='<button class="btn sec" onclick="showCodonTable()">'+T('Vazgeç')+'</button>';
  openSheet(h);
}
function doImportCUT(){
  var nm=(document.getElementById('cuName').value||'').trim();
  var txt=document.getElementById('cuBox').value||'';
  if(!nm){ nm=T('Özel tablo'); }
  try{
    var t=parseCUT(txt);
    var key='user_'+nm.toLowerCase().replace(/[^a-z0-9]+/g,'_').slice(0,24)+'_'+Date.now().toString(36).slice(-4);
    CUT[key]={n:nm,c:'',tax:0,t:t,custom:true,src:T('Kullanıcı tarafından içe aktarıldı.')};
    saveCustomTables(); setOrg(key); showCodonTable(key);
  }catch(e){ sheetError(esc(e.message)); }
}
function showDeriveCUT(){
  navTo('showDeriveCUT',[]);
  try{
    var d=deriveCUT();
    var nm=(P.name||'sequence')+' — CDS';
    var key='user_derived_'+Date.now().toString(36).slice(-5);
    CUT[key]={n:nm,c:'',tax:0,t:d.t,custom:true,
      src:T('Bu dizideki kodlayan bölgelerden türetildi')+' ('+num(d.n)+' '+T('kodon')+').'};
    saveCustomTables(); setOrg(key); showCodonTable(key);
  }catch(e){ sheetError(esc(e.message)); }
}

/* ---------- aminoasit değiştirme ---------- */
/* seçim tam bir kodonsa (veya 3 bp ise) çalışır */
function selCodonInfo(){
  if(!SEL||(SEL.b-SEL.a)!==3) return null;
  var strand=1, feat=null;
  var r=rowsMeta?rowsMeta[Math.min(rowsMeta.length-1,Math.floor(SEL.a/BPL))]:null;
  if(r) for(var i=0;i<r.aas.length;i++){
    var g=r.aas[i];
    if(SEL.a>=g.start-1&&SEL.b<=g.end){
      var off=(f0(g)===1)?(SEL.a-(g.start-1)):(g.end-SEL.b);
      if(off%3===0){ feat=g; strand=g.strand; break; }
    }
  }
  var dna=P.seq.slice(SEL.a,SEL.b);
  var cod=strand===-1?rc(dna):dna;
  return {cod:cod,aa:CODON[cod]||'X',strand:strand,feat:feat};
}
function f0(g){ return g.strand===-1?-1:1; }

function showMutate(){
  navTo('showMutate',[]);
  var info=selCodonInfo();
  if(!info){ sheetError(T('Önce tam bir kodon seçin (3 bp).')); return; }
  var h='<h2>'+T('Aminoasit değiştir')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Şu an')+'</span><span class="v m">'+info.cod+
     ' · '+info.aa+' ('+AANAME[info.aa]+')</span></div>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
     (info.strand===-1?' · '+T('ters iplik'):'')+'</span></div>';
  if(info.feat) h+='<div class="kv"><span class="k">'+T('Feature')+'</span><span class="v">'+esc(info.feat.name)+'</span></div>';
  h+='<label class="fl">'+T('Organizma')+'</label>'+orgSelect('muOrg');
  h+='<label class="fl">'+T('Hedef aminoasit')+'</label><div class="aagrid" id="aagrid">';
  for(var a=0;a<AAORDER.length;a++){
    var aa=AAORDER[a];
    h+='<button class="aab'+(aa===info.aa?' cur':'')+'" data-aa="'+aa+'">'+aa+
       '<span>'+AANAME[aa]+'</span></button>';
  }
  h+='</div><div id="muCods"></div>';
  openSheet(h);
  document.getElementById('muOrg').addEventListener('change',function(){
    setOrg(this.value);
    var cu=document.querySelector('#aagrid .sel'); if(cu)showMuCodons(cu.dataset.aa,info);
  });
  document.getElementById('aagrid').addEventListener('click',function(e){
    var b=e.target.closest('.aab'); if(!b)return;
    var all=this.querySelectorAll('.aab');
    for(var i=0;i<all.length;i++)all[i].classList.remove('sel');
    b.classList.add('sel');
    showMuCodons(b.dataset.aa,info);
  });
  showMuCodons(info.aa,info);
  var cur=document.querySelector('#aagrid .aab[data-aa="'+info.aa+'"]');
  if(cur)cur.classList.add('sel');
}
function showMuCodons(aa,info){
  navTo('showMuCodons',[aa,info]);
  var org=document.getElementById('muOrg').value;
  var syn=synCodons(aa,org), h='';
  h+='<div class="note">'+T('Kodona dokununca dizi değişir. Oranlar')+' '+esc(CUT[org].n)+'.</div>';
  for(var i=0;i<syn.length;i++){
    var c=syn[i].c, pct=Math.round(syn[i].f*100);
    var nt=info.strand===-1?rc(c):c;
    var diff=0,k;
    for(k=0;k<3;k++) if(c[k]!==info.cod[k])diff++;
    h+='<button class="codbtn'+(c===info.cod?' cur':'')+'" onclick="applyMutate(\''+nt+'\')">'+
       '<code>'+c+'</code>'+
       '<div class="ctbar"><i style="width:'+Math.max(2,pct)+'%"></i></div>'+
       '<span>'+pct+'%</span>'+
       '<em>'+(c===info.cod?T('mevcut'):(diff+' '+T('baz')))+'</em></button>';
  }
  document.getElementById('muCods').innerHTML=h;
}
function applyMutate(nt){
  if(!SEL)return;
  editSeq(SEL.a,SEL.b,nt);
  closeSheet();
}

/* ---------- kodon optimizasyonu ---------- */
var OPT=null;
function showOptimize(idx){
  navTo('showOptimize',[idx]);
  var f;
  if(idx===-1){
    if(!SEL||SEL.b<=SEL.a){ sheetError(T('Önce bir bölge seçin.')); return; }
    f={name:T('seçili bölge'),start:SEL.a+1,end:SEL.b,strand:1,_sel:true};
  } else f=P.features[idx];
  if(!f){ return; }
  var len=f.end-f.start+1;
  if(len%3!==0){ sheetError(T('Bu feature 3\'ün katı değil, kodon olarak okunamıyor.')); return; }
  var h='<h2>'+T('Kodon optimizasyonu')+'</h2>';
  h+='<div class="kv"><span class="k">Feature</span><span class="v">'+esc(f.name)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v">'+num(len)+' bp · '+(len/3)+' '+T('kodon')+'</span></div>';
  h+='<label class="fl">'+T('Hedef organizma')+'</label>'+orgSelect('opOrg');
  h+='<label class="fl">'+T('Mod')+'</label><select class="inp" id="opMode">'+
     '<option value="max">'+T('En çok tercih edilen kodon')+'</option>'+
     '<option value="natural">'+T('Doğal dağılım')+'</option>'+
     '<option value="auto" selected>'+T('Oto (çok parametreli)')+'</option></select>';
  h+='<div id="opOpts"></div>';
  h+='<button class="btn" onclick="runOptimize('+idx+')">'+T('Önizle')+'</button>';
  h+='<button class="btn sec" onclick="'+(idx===-1?'closeSheet()':'showFeature('+idx+')')+'">'+T('Vazgeç')+'</button>';
  h+='<div id="opOut"></div>';
  openSheet(h);
  var ms=document.getElementById('opMode');
  ms.addEventListener('change',function(){ optOptsUI(this.value); });
  optOptsUI('auto');
}
function optOptsUI(mode){
  var box=document.getElementById('opOpts');
  if(!box)return;
  if(mode!=='auto'){ box.innerHTML=
    '<div class="note">'+(mode==='max'
      ? T('Her aminoasit için organizmanın en sık kodonu kullanılır. En yüksek CAI\'yi verir; tekrar ve GC dengesi gözetilmez.')
      : T('Kodonlar organizmanın doğal oranlarıyla rastgele seçilir; nadir kodonlar da doğal payları kadar yer alır.'))+'</div>';
    return; }
  box.innerHTML=
   '<div class="note">'+T('Nadir kodonlar elenir, GC penceresi hedeflenir, uzun tekrar ve homopolimerler kırılır, kriptik splice ve poliA sinyalleri kaçınılır, 5\' uçta doğal yavaşlama rampası bırakılır.')+'</div>'+
   '<label class="fl">'+T('GC hedefi (%)')+'</label>'+
   '<div style="display:flex;gap:8px"><input class="inp" id="opGcLo" inputmode="numeric" value="40">'+
   '<input class="inp" id="opGcHi" inputmode="numeric" value="62"></div>'+
   '<label class="fl">'+T('En düşük kodon payı (%)')+'</label><input class="inp" id="opMinF" inputmode="numeric" value="10">'+
   '<label class="fl"><input type="checkbox" id="opRamp" checked> '+T('5\' rampa (ilk 12 kodon yavaş)')+'</label>'+
   '<label class="fl"><input type="checkbox" id="opSpl" checked> '+T('Kriptik splice donör motiflerinden kaçın')+'</label>'+
   '<label class="fl"><input type="checkbox" id="opPa" checked> '+T('Erken poliA sinyallerinden kaçın')+'</label>'+
   '<label class="fl">'+T('Kaçınılacak enzim bölgeleri (virgülle)')+'</label>'+
   '<input class="inp" id="opSites" placeholder="EcoRI, BamHI, XhoI">';
}
function runOptimize(idx){
  var f=(idx===-1?{name:T('seçili bölge'),start:SEL.a+1,end:SEL.b,strand:1,_sel:true}:P.features[idx]);
  var org=document.getElementById('opOrg').value;
  var mode=document.getElementById('opMode').value;
  setOrg(org);
  var sub=P.seq.slice(f.start-1,f.end);
  var coding=f.strand===-1?rc(sub):sub;
  var opts={};
  if(mode==='auto'){
    var lo=parseFloat(document.getElementById('opGcLo').value)/100;
    var hi=parseFloat(document.getElementById('opGcHi').value)/100;
    opts.gcLo=isFinite(lo)?lo:0.40; opts.gcHi=isFinite(hi)?hi:0.62;
    var mf=parseFloat(document.getElementById('opMinF').value)/100;
    opts.minF=isFinite(mf)?mf:0.10;
    opts.ramp=document.getElementById('opRamp').checked;
    opts.avoidSplice=document.getElementById('opSpl').checked;
    opts.avoidPolyA=document.getElementById('opPa').checked;
    var sv=(document.getElementById('opSites').value||'').split(/[,\s]+/);
    opts.sites=[];
    for(var i=0;i<sv.length;i++){
      var nm=ENZLOWER[(sv[i]||'').toLowerCase()];
      if(nm)opts.sites.push(ENZ[nm]);
      else if(/^[ACGTRYSWKMBDHVN]{4,}$/i.test(sv[i]))opts.sites.push(sv[i].toUpperCase());
    }
  }
  var t0=Date.now();
  var r=optimizeCDS(coding,org,mode,opts);
  var ms=Date.now()-t0;
  var st=optStats(coding,r.seq,org);
  /* protein değişmemiş olmalı */
  var ok=translate(coding)===translate(r.seq);
  OPT={idx:idx,newCoding:r.seq,strand:f.strand,start:f.start,end:f.end};
  var h='<div class="sechead">'+T('Önizleme')+'</div>';
  h+='<table class="opt"><tr><th></th><th>'+T('Önce')+'</th><th>'+T('Sonra')+'</th></tr>';
  function row(k,a,b){ h+='<tr><td>'+k+'</td><td>'+a+'</td><td>'+b+'</td></tr>'; }
  row('CAI',st.caiB.toFixed(3),'<b>'+st.caiA.toFixed(3)+'</b>');
  row('GC',(st.gcB*100).toFixed(1)+'%','<b>'+(st.gcA*100).toFixed(1)+'%</b>');
  row(T('Nadir kodon')+' (<20%)',st.rareB,'<b>'+st.rareA+'</b>');
  row(T('En uzun homopolimer'),st.runB,'<b>'+st.runA+'</b>');
  row(T('Splice donör motifi'),st.spliceB,'<b>'+st.spliceA+'</b>');
  row(T('Nükleotid benzerliği'),'—','<b>'+(st.ident*100).toFixed(1)+'%</b>');
  h+='</table>';
  h+='<div class="note">'+(ok?'✓ '+T('Protein dizisi birebir korundu.')
       :'<span style="color:#ff8a80">'+T('UYARI: protein dizisi değişti, uygulamayın.')+'</span>')+
     ' · '+ms+' ms</div>';
  h+='<div class="note">'+T('Yeni dizi (kodlayan iplik)')+'</div><div class="seqblock">'+r.seq+'</div>';
  if(ok){
    h+='<button class="btn" onclick="applyOptimize()">'+T('Diziye uygula')+'</button>';
    h+='<button class="btn sec" onclick="copyOpt(this)">'+T('Yeni diziyi kopyala')+'</button>';
  }
  document.getElementById('opOut').innerHTML=h;
  document.getElementById('opOut').scrollIntoView({block:'nearest'});
}
function copyOpt(btn){ if(OPT) copy(OPT.newCoding,btn,T('Kopyalandı ✓')); }
function applyOptimize(){
  if(!OPT)return;
  var nt=OPT.strand===-1?rc(OPT.newCoding):OPT.newCoding;
  editSeq(OPT.start-1,OPT.end,nt);
  OPT=null; closeSheet();
}

/* ==================================================================
   PRIMER: erime sıcaklığı (nearest-neighbour) ve tasarım
   NN parametreleri: SantaLucia & Hicks 2004 birleşik seti
   (Biopython MeltingTemp.DNA_NN3'ten alındı), tuz düzeltmesi
   SantaLucia 1998 (entropi düzeltmesi).
   ================================================================== */
var NN={
 'AA':[-7.9,-22.2],'TT':[-7.9,-22.2],
 'AT':[-7.2,-20.4],'TA':[-7.2,-21.3],
 'CA':[-8.5,-22.7],'TG':[-8.5,-22.7],
 'GT':[-8.4,-22.4],'AC':[-8.4,-22.4],
 'CT':[-7.8,-21.0],'AG':[-7.8,-21.0],
 'GA':[-8.2,-22.2],'TC':[-8.2,-22.2],
 'CG':[-10.6,-27.2],
 'GC':[-9.8,-24.4],
 'GG':[-8.0,-19.9],'CC':[-8.0,-19.9]
};
var NN_INIT_AT=[2.3,4.1], NN_INIT_GC=[0.1,-2.8], NN_SYM=[0,-1.4];

var PRIMER_DEF={
  buffer:'none',    /* tampon preseti (varsayılan: düz 50 mM Na⁺) */
  na:50,            /* mM monovalent (buffer yoksa) */
  conc:250,         /* nM primer */
  lenMin:18, lenMax:30,
  tmMin:57, tmOpt:60, tmMax:65,
  gcMin:40, gcMax:60,
  maxRun:4,         /* en fazla 4 aynı baz art arda */
  gcClamp:true
};

function isSelfComp(s){ return s===rc(s); }

/* Biopython Tm_NN ile aynı: nn_table=DNA_NN3, saltcorr=5 */
/* ---- Buffer presetleri (NEB'in yayımlanmış bileşimleri) ---- */
var BUFFERS = {
  'none':   {n:'Düz tuz (Na⁺)',           na:50,  k:0,  tris:0,  mg:0,   dntp:0,   note:'Sadece tek değerlikli tuz. SantaLucia 1998 düzeltmesi.'},
  'taq':    {n:'NEB Standard Taq',        na:0,   k:50, tris:10, mg:1.5, dntp:0.8, note:'1×: 10 mM Tris-HCl, 50 mM KCl, 1.5 mM MgCl₂.'},
  'thermo': {n:'NEB ThermoPol',           na:0,   k:30, tris:20, mg:2.0, dntp:0.8, note:'1×: 20 mM Tris-HCl, 10 mM (NH₄)₂SO₄, 10 mM KCl, 2 mM MgSO₄. NH₄⁺ tek değerlikli sayıldı.'},
  'q5':     {n:'NEB Q5',                  na:0,   k:50, tris:10, mg:2.0, dntp:0.8, note:'1× Q5 tamponu 2,0 mM Mg²⁺ verir. Tek değerlikli bileşim NEB tarafından yayımlanmadı; Taq benzeri varsayıldı.'},
  'phusion':{n:'NEB Phusion HF',          na:0,   k:50, tris:10, mg:1.5, dntp:0.8, note:'1× HF tamponu 1,5 mM MgCl₂ ve her dNTP için 200 µM verir. Tek değerlikli bileşim yayımlanmadı.'},
  'onetaq': {n:'NEB OneTaq',              na:0,   k:50, tris:10, mg:1.8, dntp:0.8, note:'OneTaq için 1,5–2,0 mM Mg²⁺ önerilir; 1,8 mM alındı.'},
  'epimark':{n:'NEB EpiMark Hot Start',   na:22,  k:22, tris:20, mg:1.8, dntp:0.8, note:'1×: 20 mM Tris-HCl, 22 mM KCl, 22 mM NH₄Cl, 1,8 mM MgCl₂.'},
  'q5gc':   {n:'Q5 + High GC Enhancer',   na:0,   k:50, tris:10, mg:2.0, dntp:0.8, note:'Enhancer katkısı termodinamik modele girmiyor; Tm Q5 ile aynı hesaplanır.'}
};

/* ---- Owczarzy ve ark. 2008 (Biochemistry 47:5336) Mg²⁺/monovalan düzeltmesi ----
   1/Tm(yeni) = 1/Tm(eski) + corr   (Kelvin)                                   */
function saltCorr7(seq, ions){
  var Mon = (ions.na||0) + (ions.k||0) + (ions.tris||0)/2;   /* mM */
  var mg = (ions.mg||0)*1e-3;                                 /* M */
  var dNTPs = ions.dntp||0;                                   /* mM */
  var mon = Mon*1e-3;
  var gc = gcFrac(seq), N = seq.length;
  var a=3.92,b=-0.911,c=6.26,d=1.42,e=-48.2,f=52.5,g=8.31;
  if(dNTPs>0){
    var dntps=dNTPs*1e-3, ka=3e4;
    mg = (-(ka*dntps-ka*mg+1.0) + Math.sqrt(Math.pow(ka*dntps-ka*mg+1.0,2)+4.0*ka*mg))/(2.0*ka);
  }
  if(mg<=0) return null;                 /* Mg yoksa 7 uygulanmaz */
  if(Mon>0){
    var R=Math.sqrt(mg)/mon;
    if(R<0.22)
      return (4.29*gc-3.95)*1e-5*Math.log(mon) + 9.40e-6*Math.pow(Math.log(mon),2);
    if(R<6.0){
      a = 3.92*(0.843-0.352*Math.sqrt(mon)*Math.log(mon));
      d = 1.42*(1.279-4.03e-3*Math.log(mon)-8.03e-3*Math.pow(Math.log(mon),2));
      g = 8.31*(0.486-0.258*Math.log(mon)+5.25e-3*Math.pow(Math.log(mon),3));
    }
  }
  return (a + b*Math.log(mg) + gc*(c + d*Math.log(mg))
          + (1/(2.0*(N-1)))*(e + f*Math.log(mg) + g*Math.pow(Math.log(mg),2)))*1e-5;
}
function gcFrac(s){ var g=0,i; for(i=0;i<s.length;i++){var c=s[i]; if(c==='G'||c==='C')g++;} return s.length?g/s.length:0; }

/* ---- ΔH / ΔS (kcal/mol, cal/mol·K) ---- */
function nnThermo(s){
  if(s.length<2) return null;
  var dh=0, ds=0, i;
  var fst=s[0], lst=s[s.length-1];
  var e1=(fst==='A'||fst==='T')?NN_INIT_AT:NN_INIT_GC;
  var e2=(lst==='A'||lst==='T')?NN_INIT_AT:NN_INIT_GC;
  dh+=e1[0]+e2[0]; ds+=e1[1]+e2[1];
  for(i=0;i<s.length-1;i++){
    var p=NN[s.substr(i,2)];
    if(!p) return null;
    dh+=p[0]; ds+=p[1];
  }
  if(isSelfComp(s)){ dh+=NN_SYM[0]; ds+=NN_SYM[1]; }
  return {dh:dh, ds:ds};
}

function tmNN(seq,opts){
  opts=opts||{};
  var conc=opts.conc!==undefined?opts.conc:PRIMER_DEF.conc;
  var s=String(seq).toUpperCase().replace(/[^ACGT]/g,'');
  var th=nnThermo(s);
  if(!th) return null;
  var dh=th.dh, ds=th.ds;

  /* iyon profili: ya buffer preset, ya açık alanlar, ya da eski na: */
  var ions=primerIons(opts);
  var useMg = (ions.mg||0)>0;

  if(!useMg){
    var mon = (ions.na||0)+(ions.k||0)+(ions.tris||0)/2;
    if(mon>0) ds += 0.368*(s.length-1)*Math.log(mon/1000);   /* SantaLucia 1998 */
  }
  var conc2=opts.conc2!==undefined?opts.conc2:0;
  var k=(conc-conc2/2)*1e-9, R=1.987;
  var tmK=(1000*dh)/(ds + R*Math.log(k));
  if(useMg){
    var corr=saltCorr7(s,ions);
    if(corr!==null) tmK = 1/(1/tmK + corr);
  }
  return tmK-273.15;
}

/* opts -> {na,k,tris,mg,dntp}; buffer adı verilmişse presetten, yoksa alanlardan */
function primerIons(opts){
  opts=opts||{};
  var b = opts.buffer!==undefined ? opts.buffer : PRIMER_DEF.buffer;
  var base = (b && BUFFERS[b]) ? BUFFERS[b] : null;
  var o = {
    na:   opts.na!==undefined ? opts.na   : (base?base.na   : PRIMER_DEF.na),
    k:    opts.k !==undefined ? opts.k    : (base?base.k    : 0),
    tris: opts.tris!==undefined?opts.tris : (base?base.tris : 0),
    mg:   opts.mg!==undefined ? opts.mg   : (base?base.mg   : 0),
    dntp: opts.dntp!==undefined?opts.dntp : (base?base.dntp : 0)
  };
  return o;
}
function gcPct(s){ var g=0,i; for(i=0;i<s.length;i++){var c=s[i]; if(c==='G'||c==='C')g++;}
  return s.length? g/s.length*100 : 0; }

/* 3' ucun kendi kendine eşleşmesi (dimer) — kaç baz eşleşiyor */
/* ===================== Oligo analizi (IDT OligoAnalyzer tarzı) =====================
   ΔG37 = ΔH − 310,15·ΔS/1000.  Yığın parametreleri SantaLucia & Hicks 2004.
   Hairpin loop başlangıç cezaları SantaLucia & Hicks 2004 Tablo 4.
   Bu IDT'nin kendi algoritması değil; yaklaşık bir en-yakın-komşu modelidir.     */
var T37=310.15;
var HLOOP={3:3.5,4:3.5,5:3.3,6:4.0,7:4.2,8:4.3,9:4.5,10:4.6,12:5.0,14:5.1,
           16:5.3,18:5.5,20:5.7,25:6.1,30:6.3};
function hLoopG(n){
  if(HLOOP[n]!==undefined) return HLOOP[n];
  var ks=[3,4,5,6,7,8,9,10,12,14,16,18,20,25,30],i;
  if(n<3) return 99;
  if(n>30) return 6.3 + 1.75*0.0019872*T37*Math.log(n/30);
  for(i=0;i<ks.length-1;i++) if(n>ks[i]&&n<ks[i+1]){
    var a=ks[i],b=ks[i+1];
    return HLOOP[a]+(HLOOP[b]-HLOOP[a])*(n-a)/(b-a);
  }
  return 5.0;
}
/* bitişik eşleşen baz çiftlerinden oluşan bir sap için ΔG (uç başlangıç terimleri dahil) */
function stackG(top){           /* top: 5'→3' iplik, tamamı eşleşmiş */
  if(top.length<2) return 0;
  var dh=0,ds=0,i;
  for(i=0;i<top.length-1;i++){
    var p=NN[top.substr(i,2)];
    if(!p) return 0;
    dh+=p[0]; ds+=p[1];
  }
  return dh - T37*ds/1000;
}
function initG(b){ var e=(b==='A'||b==='T')?NN_INIT_AT:NN_INIT_GC; return e[0]-T37*e[1]/1000; }
function cmpl(a,b){ return (a==='A'&&b==='T')||(a==='T'&&b==='A')||(a==='G'&&b==='C')||(a==='C'&&b==='G'); }

/* ---- Zuker tarzı katlama (DNA, SantaLucia & Hicks 2004 parametreleri) ----
   Bulge ve iç ilmekleri de bulur; bitişik-sap taramasının kaçırdığı yapıları yakalar. */
var BULGE={1:4.0,2:2.9,3:3.1,4:3.2,5:3.3,6:3.5,7:3.7,8:3.9,9:4.1,10:4.3,
           12:4.5,14:4.8,16:5.0,18:5.2,20:5.3,25:5.6,30:5.9};
var ILOOP={3:1.5,4:1.7,5:1.8,6:2.0,7:2.2,8:2.3,9:2.4,10:2.5,12:2.8,14:3.1,
           16:3.3,18:3.5,20:3.7,25:4.1,30:4.4};
/* 1x1 iç ilmek (tek uyumsuzluk): tipe bağlı, DNA katlama referansına karşı ölçüldü */
var MM11={'GG':-1.1,'GT':-0.6,'TG':0.0,'AG':-0.5,'GA':-0.3,'AA':0.1,'AC':0.4,
          'CA':0.8,'TT':0.4,'TC':0.6,'CT':1.0,'CC':0.8};
function tblG(tbl,n,big){
  if(tbl[n]!==undefined) return tbl[n];
  var ks=Object.keys(tbl).map(Number).sort(function(a,b){return a-b;});
  if(n<ks[0]) return 99;
  var last=ks[ks.length-1];
  if(n>last) return tbl[last]+1.75*0.0019872*T37*Math.log(n/last);
  for(var i=0;i<ks.length-1;i++) if(n>ks[i]&&n<ks[i+1])
    return tbl[ks[i]]+(tbl[ks[i+1]]-tbl[ks[i]])*(n-ks[i])/(ks[i+1]-ks[i]);
  return big||4.0;
}
function stG(a,b){ var p=NN[a+b]; return p?(p[0]-T37*p[1]/1000):0; }

/* s'nin en düşük serbest enerjili ikincil yapısı; {dg, pairs:[[i,j],...]} */
function foldDNA(s,maxLoop){
  s=String(s).toUpperCase().replace(/[^ACGT]/g,'');
  var n=s.length, ML=maxLoop||30, INF=1e9;
  if(n<5) return {dg:0,pairs:[],seq:s};
  var V=[],W=[],VT=[],WT=[],i,j;
  for(i=0;i<n;i++){ V.push(new Float64Array(n).fill(INF)); W.push(new Float64Array(n).fill(0));
                    VT.push(new Array(n)); WT.push(new Array(n)); }
  var d,p,q;
  for(d=4;d<n;d++) for(i=0;i+d<n;i++){
    j=i+d;
    /* --- V: i ile j eşleşirse --- */
    if(cmpl(s[i],s[j])){
      var bestV=INF, tV=null;
      var loop=j-i-1;
      if(loop>=3){
        /* ilmeği kapatan çiftin terminal uyumsuzluk kazancı: DNA katlama
           referansına (seqfold, SantaLucia 2004) karşı ölçülmüş sabit */
        var tmm=(s[i]==='G'||s[i]==='C')?-2.0:-1.3;
        var hv=hLoopG(loop)+initG(s[i])+tmm;
        if(hv<bestV){bestV=hv;tV={t:'h'};}
      }
      /* yığın */
      if(cmpl(s[i+1],s[j-1]) && V[i+1][j-1]<INF){
        var sv=V[i+1][j-1]+stG(s[i],s[i+1]);
        if(sv<bestV){bestV=sv;tV={t:'s',p:i+1,q:j-1};}
      }
      /* bulge / iç ilmek */
      for(p=i+1;p<j-4;p++){
        var n1=p-i-1; if(n1>ML) break;
        for(q=j-1;q>p+3;q--){
          var n2=j-q-1; if(n1+n2>ML) break;
          if(n1===0&&n2===0) continue;
          if(V[p][q]>=INF) continue;
          var pen;
          if(n1===0||n2===0){
            var bn=n1+n2;
            pen=tblG(BULGE,bn,4.5);
            if(bn===1) pen+=stG(s[i],s[p]);      /* tek bazlık bulge yığını korur */
            else pen+=initG(s[i])+initG(s[p]);
          } else if(n1===1&&n2===1){
            var mm=MM11[s[i+1]+s[j-1]];
            if(mm===undefined) mm=MM11[s[j-1]+s[i+1]];
            pen=(mm===undefined?0.3:mm);
          } else {
            pen=tblG(ILOOP,n1+n2,3.0)+0.3*Math.abs(n1-n2);
            pen+=initG(s[i])+initG(s[p]);
          }
          var vv=V[p][q]+pen;
          if(vv<bestV){bestV=vv;tV={t:'i',p:p,q:q};}
        }
      }
      V[i][j]=bestV; VT[i][j]=tV;
    }
    /* --- W: i..j aralığının en iyisi --- */
    var bestW=0, tW=null;
    if(W[i+1][j]<bestW){bestW=W[i+1][j];tW={t:'l'};}
    if(W[i][j-1]<bestW){bestW=W[i][j-1];tW={t:'r'};}
    if(V[i][j]<bestW){bestW=V[i][j];tW={t:'v'};}
    for(var k=i+1;k<j;k++){
      var mv=W[i][k]+W[k+1][j];
      if(mv<bestW){bestW=mv;tW={t:'m',k:k};}
    }
    W[i][j]=bestW; WT[i][j]=tW;
  }
  /* geri izleme */
  var pairs=[];
  (function tw(i,j){
    if(i>=j) return;
    var t=WT[i][j]; if(!t) return;
    if(t.t==='l') return tw(i+1,j);
    if(t.t==='r') return tw(i,j-1);
    if(t.t==='m'){ tw(i,t.k); return tw(t.k+1,j); }
    return tv(i,j);
  })(0,n-1);
  function tv(i,j){
    pairs.push([i,j]);
    var t=VT[i][j]; if(!t||t.t==='h') return;
    return tv(t.p,t.q);
  }
  pairs.sort(function(a,b){return a[0]-b[0];});
  return {dg:Math.min(0,W[0][n-1]), pairs:pairs, seq:s};
}
/* nokta-parantez gösterimi */
function foldDots(r){
  var a=new Array(r.seq.length).fill('.');
  for(var i=0;i<r.pairs.length;i++){ a[r.pairs[i][0]]='('; a[r.pairs[i][1]]=')'; }
  return a.join('');
}

/* ---- Hairpin: DP katlamasından ---- */
function hairpinScan(seq,opt){
  var s=String(seq).toUpperCase().replace(/[^ACGT]/g,'');
  var f=foldDNA(s);
  if(!f.pairs.length) return {best:null, fold:f, seq:s};
  /* en içteki çift ilmeği kapatır */
  var inner=f.pairs[f.pairs.length-1], k;
  for(k=0;k<f.pairs.length;k++){
    var p=f.pairs[k];
    if(p[1]-p[0] < inner[1]-inner[0]) inner=p;
  }
  var stem=0;
  for(k=0;k<f.pairs.length;k++){
    var q=f.pairs[k];
    if(q[0]<=inner[0]&&q[1]>=inner[1]) stem++;
  }
  return {best:{i:f.pairs[0][0], j:f.pairs[0][1], stem:stem,
                loop:inner[1]-inner[0]-1, dg:f.dg, dots:foldDots(f)},
          fold:f, seq:s};
}

/* ===================== Plazmid içi BLAST (seed-and-extend) =====================
   Primer ya da herhangi bir kısa diziyi açık dizinin iki ipliğinde arar.
   Tam BLAST değil: ungapped seed-and-extend + 3' uç ağırlıklı skorlama.      */
function revc(s){ var m={A:'T',T:'A',G:'C',C:'G',N:'N'},o='',i;
  for(i=s.length-1;i>=0;i--) o+=(m[s[i]]||'N'); return o; }

function blastSeq(query, subject, opt){
  opt=opt||{};
  var W=opt.seed||11, MM=opt.maxMm!==undefined?opt.maxMm:4;
  var circ=!!opt.circular, minLen=opt.minLen||14;
  var q=String(query).toUpperCase().replace(/[^ACGT]/g,'');
  var sub=String(subject).toUpperCase().replace(/[^ACGTN]/g,'');
  if(q.length<W) { W=Math.max(8,q.length-2); }
  var L=sub.length;
  var work = circ ? sub+sub.substr(0,Math.min(q.length+40,L)) : sub;
  var hits=[], i, strand;

  /* seed indeksi: subject'in W-mer'leri */
  var idx={};
  for(i=0;i+W<=work.length;i++){
    var kmer=work.substr(i,W);
    if(kmer.indexOf('N')>=0) continue;
    (idx[kmer]||(idx[kmer]=[])).push(i);
  }
  var queries=[{s:q,st:1},{s:revc(q),st:-1}];
  var seen={};
  for(var Q=0;Q<queries.length;Q++){
    var qs=queries[Q].s; strand=queries[Q].st;
    for(var qp=0; qp+W<=qs.length; qp++){
      var list=idx[qs.substr(qp,W)];
      if(!list) continue;
      for(var z=0;z<list.length;z++){
        var sp=list[z];
        /* sola uzat */
        var a=qp, b=sp, mm=0;
        while(a>0&&b>0){
          if(qs[a-1]!==work[b-1]){ if(mm>=MM) break; mm++; }
          a--; b--;
        }
        /* sağa uzat */
        var a2=qp+W, b2=sp+W, mm2=mm;
        while(a2<qs.length&&b2<work.length){
          if(qs[a2]!==work[b2]){ if(mm2>=MM) break; mm2++; }
          a2++; b2++;
        }
        var alen=a2-a;
        if(alen<minLen) continue;
        var start=b%L;
        var key=strand+':'+start+':'+alen;
        if(seen[key]) continue; seen[key]=1;
        /* 3' uç eşleşmesi: primer uzaması için kritik olan son 8 baz */
        var qEnd=qs.length, tail=0;
        if(a2===qEnd){
          var t=0;
          while(t<8 && a2-1-t>=a && qs[a2-1-t]===work[b2-1-t]) t++;
          tail=t;
        }
        var ident=(alen-mm2)/alen;
        hits.push({strand:strand, start:start, end:(start+alen-1)%L,
                   len:alen, mm:mm2, ident:ident, tail3:tail,
                   full:(alen===qs.length&&mm2===0),
                   qFrom:(strand===1?a:qs.length-a2), qTo:(strand===1?a2-1:qs.length-a-1),
                   seq:work.substr(b,alen)});
      }
    }
  }
  /* skor: uzunluk + kimlik + 3' uç ağırlığı */
  hits.forEach(function(h){ h.score=h.len*h.ident + h.tail3*2 + (h.full?10:0); });
  hits.sort(function(x,y){return y.score-x.score;});
  /* kapsanan tekrarları ele */
  var out=[];
  for(i=0;i<hits.length;i++){
    var h=hits[i], dup=false;
    for(var k=0;k<out.length;k++){
      var o=out[k];
      if(o.strand===h.strand && Math.abs(o.start-h.start)<6 && Math.abs(o.len-h.len)<8){dup=true;break;}
    }
    if(!dup) out.push(h);
    if(out.length>=(opt.max||20)) break;
  }
  return out;
}
/* primer özgüllüğü: tam eşleşme kaç yerde, uzayabilir yan bağlanma kaç yerde */
function primerSpecificity(primer, subject, circular){
  var hits=blastSeq(primer,subject,{circular:circular,minLen:12,maxMm:4,max:30});
  var perfect=hits.filter(function(h){return h.full;});
  /* 3' ucu en az 7 baz tam oturan kısmi eşleşmeler gerçek yanlış priming riski */
  var risky=hits.filter(function(h){return !h.full && h.tail3>=7 && h.len>=14;});
  return {hits:hits, perfect:perfect, risky:risky,
          verdict: perfect.length===1 && risky.length===0 ? 'ok'
                 : perfect.length>1 ? 'multi' : (risky.length?'risk':'none')};
}

/* ---- Dimer: a (5'→3') ile b (5'→3'); b ters çevrilip hizalanır ---- */
function dimerScan(a,b,opt){
  opt=opt||{};
  var A=String(a).toUpperCase().replace(/[^ACGT]/g,'');
  var B=String(b).toUpperCase().replace(/[^ACGT]/g,'');
  var Br=B.split('').reverse().join('');       /* 3'→5' okunur */
  var best=null, res=[];
  for(var off=-(Br.length-1); off<A.length; off++){
    var pairs=[],p;
    for(p=0;p<Br.length;p++){
      var ai=off+p;
      if(ai<0||ai>=A.length) continue;
      pairs.push({ai:ai,bi:p,ok:cmpl(A[ai],Br[p])});
    }
    if(!pairs.length) continue;
    /* bitişik eşleşme koşuları */
    var dg=0, runs=[], cur=null, nmatch=0, end3=false, k;
    for(k=0;k<pairs.length;k++){
      if(pairs[k].ok){
        nmatch++;
        if(!cur) cur={s:k,e:k}; else cur.e=k;
        if(pairs[k].ai===A.length-1) end3=true;     /* A'nın 3' ucu eşleşiyor */
        if(pairs[k].bi===0) end3=true;              /* B'nin 3' ucu eşleşiyor */
      } else if(cur){ runs.push(cur); cur=null; }
    }
    if(cur) runs.push(cur);
    if(!nmatch) continue;
    for(k=0;k<runs.length;k++){
      var r=runs[k], len=r.e-r.s+1;
      if(len<2) continue;
      var top=''; for(var q=r.s;q<=r.e;q++) top+=A[pairs[q].ai];
      dg += stackG(top);
    }
    if(dg===0) continue;
    dg += initG(A[pairs[runs[0].s].ai]);
    var rec={off:off, dg:dg, n:nmatch, end3:end3, A:A, Br:Br, pairs:pairs};
    res.push(rec);
    if(!best||dg<best.dg) best=rec;
  }
  res.sort(function(x,y){return x.dg-y.dg;});
  /* 3' uçta en kararlı olan ayrıca raporlanır */
  var best3=null;
  for(var z=0;z<res.length;z++) if(res[z].end3){ best3=res[z]; break; }
  return {best:best, best3:best3, all:res.slice(0,6)};
}
/* hizalamayı metin olarak göster */
function dimerArt(rec){
  if(!rec) return '';
  var A=rec.A, Br=rec.Br, off=rec.off;
  var pad=off<0?(-off):0, padB=off>0?off:0;
  var l1="5'-"+' '.repeat(pad)+A+"-3'";
  var mid='   '+' '.repeat(Math.max(pad,padB));
  var l2="3'-"+' '.repeat(padB)+Br+"-5'";
  var m='';
  var start=Math.max(0,off), i;
  for(i=0;i<Math.max(A.length+pad,Br.length+padB);i++){
    var ai=i-pad, bi=i-padB;
    m += (ai>=0&&ai<A.length&&bi>=0&&bi<Br.length&&cmpl(A[ai],Br[bi]))?'|':' ';
  }
  return l1+'\n   '+m+'\n'+l2;
}

function selfDimer3(s){
  var r=rc(s), best=0, k;
  for(k=3;k<=Math.min(s.length,10);k++){
    var tail=s.slice(-k);
    if(r.indexOf(tail)!==-1) best=k;
  }
  return best;
}
/* saç tokası: ilmek ≥3, sap ≥4 */
function hairpin(s){
  var best=0,i,j;
  for(i=0;i<s.length-7;i++){
    for(j=i+Math.max(4,3);j<s.length;j++){
      var k=0;
      while(i+k<j-k-3 && j+k<s.length && s[i+k]===comp(s[j-k])) k++;
      if(k>best) best=k;
    }
  }
  return best;
}
function maxRunOf(s){
  var best=1,cur=1,i;
  for(i=1;i<s.length;i++){ if(s[i]===s[i-1]){cur++; if(cur>best)best=cur;} else cur=1; }
  return best;
}
function gcClampOk(s){
  var e=s.slice(-1), last5=s.slice(-5), gc=0,i;
  for(i=0;i<last5.length;i++) if(last5[i]==='G'||last5[i]==='C')gc++;
  return (e==='G'||e==='C') && gc<=3;    /* 3' G/C ama son 5'te en çok 3 G/C */
}

function scorePrimer(s,o){
  var tm=tmNN(s,o), gc=gcPct(s);
  if(tm===null) return null;
  var p=0, warn=[];
  p += Math.abs(tm-o.tmOpt)*2.2;
  if(tm<o.tmMin||tm>o.tmMax){ p+=12; warn.push('Tm'); }
  if(gc<o.gcMin){ p+=6+(o.gcMin-gc)*1.6; warn.push('GC'); }
  else if(gc>o.gcMax){ p+=6+(gc-o.gcMax)*1.6; warn.push('GC'); }
  var run=maxRunOf(s);
  if(run>o.maxRun){ p+=(run-o.maxRun)*6; warn.push(run+'× tekrar'); }
  /* kelepçe açıkça istendiyse neredeyse zorunlu olsun, ama hiç aday kalmazsa
     yine de gösterilebilsin diye ağır ceza (dışlama değil) */
  if(o.gcClamp&&!gcClampOk(s)){ p+=40; warn.push("3' ucu"); }
  var d=selfDimer3(s); if(d>=5){ p+=(d-4)*5; warn.push('dimer'); }
  var h=hairpin(s); if(h>=5){ p+=(h-4)*4; warn.push('saç tokası'); }
  /* termodinamik ikincil yapı cezaları (ΔG 37 °C) */
  var hpg=0, sdg=0;
  try{
    var hr=hairpinScan(s); hpg=(hr.best&&hr.best.dg<0)?hr.best.dg:0;
    var dr=dimerScan(s,s);  sdg=(dr.best&&dr.best.dg<0)?dr.best.dg:0;
  }catch(e){}
  if(hpg<-2){ p+=(-hpg-2)*7; if(hpg<-3.5&&warn.indexOf('saç tokası')<0) warn.push('saç tokası ΔG'); }
  if(sdg<-6){ p+=(-sdg-6)*5; if(sdg<-9&&warn.indexOf('dimer')<0) warn.push('dimer ΔG'); }
  return {seq:s, tm:tm, gc:gc, len:s.length, score:p, run:run, dimer:d, hairpin:h,
          dgHp:hpg, dgSd:sdg, warn:warn};
}

/* a,b: 0-tabanlı [a,b) hedef bölge.
   İleri primer bölgenin başında, geri primer sonunda (ters tamamlayıcı). */
function designPrimers(seq,a,b,opts){
  var o={},k;
  for(k in PRIMER_DEF) o[k]=PRIMER_DEF[k];
  if(opts) for(k in opts) if(opts[k]!==undefined&&opts[k]!=='') o[k]=opts[k];
  var fwd=[], rev=[], slide=o.slide!==undefined?o.slide:6;
  var off,len;
  for(off=0;off<=slide;off++){
    for(len=o.lenMin;len<=o.lenMax;len++){
      var fs=a+off, fe=fs+len;
      if(fe<=seq.length&&fe<=b){
        var c=scorePrimer(seq.slice(fs,fe),o);
        if(c){ c.start=fs; c.end=fe; c.strand=1; fwd.push(c); }
      }
      var re=b-off, rs=re-len;
      if(rs>=0&&rs>=a){
        var c2=scorePrimer(rc(seq.slice(rs,re)),o);
        if(c2){ c2.start=rs; c2.end=re; c2.strand=-1; rev.push(c2); }
      }
    }
  }
  fwd.sort(function(x,y){return x.score-y.score;});
  rev.sort(function(x,y){return x.score-y.score;});
  /* en iyi çiftler: Tm farkı küçük olacak şekilde */
  var pairs=[],i,j;
  for(i=0;i<Math.min(fwd.length,14);i++)
    for(j=0;j<Math.min(rev.length,14);j++){
      var dtm=Math.abs(fwd[i].tm-rev[j].tm);
      var cross=crossDimer(fwd[i].seq,rev[j].seq);
      var sc=fwd[i].score+rev[j].score+dtm*4+(cross>=5?(cross-4)*5:0);
      pairs.push({f:fwd[i],r:rev[j],dtm:dtm,cross:cross,score:sc,
                  product:rev[j].end-fwd[i].start});
    }
  pairs.sort(function(x,y){return x.score-y.score;});
  return {fwd:fwd.slice(0,10), rev:rev.slice(0,10), pairs:pairs.slice(0,6), opts:o};
}
function crossDimer(x,y){
  var ry=rc(y), best=0, k;
  for(k=4;k<=Math.min(x.length,12);k++){
    var tail=x.slice(-k);
    if(ry.indexOf(tail)!==-1) best=k;
  }
  return best;
}

/* ==================================================================
   PRIMER ARAYÜZÜ
   ================================================================== */
function isPrimer(f){ return f.type==='primer_bind'; }
function primers(){
  var o=[],i;
  for(i=0;i<P.features.length;i++) if(isPrimer(P.features[i])) o.push(P.features[i]);
  o.sort(function(a,b){return a.start-b.start;});
  return o;
}
function primerSeq(f){
  var sub=P.seq.slice(f.start-1,f.end);
  return f.strand===-1?rc(sub):sub;
}
function primerInfo(f){
  var s=primerSeq(f);
  return {seq:s, tm:tmNN(s,{na:PRIMER_DEF.na,conc:PRIMER_DEF.conc}), gc:gcPct(s),
          len:s.length, dimer:selfDimer3(s), hairpin:hairpin(s), run:maxRunOf(s)};
}

/* ---- Tampon / Tm ayarları ---- */
function bufSelect(id,cur){
  var h='<select class="inp" id="'+id+'">',k;
  for(k in BUFFERS) if(BUFFERS.hasOwnProperty(k))
    h+='<option value="'+k+'"'+(k===cur?' selected':'')+'>'+esc(BUFFERS[k].n)+'</option>';
  return h+'</select>';
}
function showTmOpts(){
  navTo('showTmOpts',[]);
  var b=PRIMER_DEF.buffer, io=primerIons({});
  var h='<h2>'+T('Tm koşulları')+'</h2>';
  h+='<label class="fl">'+T('Tampon / polimeraz')+'</label>'+bufSelect('tmBuf',b);
  h+='<div class="note" id="tmBufNote">'+esc(BUFFERS[b]?BUFFERS[b].note:'')+'</div>';
  h+='<div class="row2">';
  h+='<div><label class="fl">Mg²⁺ (mM)</label><input class="inp" id="tmMg" type="number" step="0.1" value="'+io.mg+'"></div>';
  h+='<div><label class="fl">'+T('dNTP toplam (mM)')+'</label><input class="inp" id="tmDn" type="number" step="0.1" value="'+io.dntp+'"></div>';
  h+='</div><div class="row2">';
  h+='<div><label class="fl">K⁺ + Na⁺ (mM)</label><input class="inp" id="tmMon" type="number" step="1" value="'+(io.na+io.k)+'"></div>';
  h+='<div><label class="fl">Tris (mM)</label><input class="inp" id="tmTris" type="number" step="1" value="'+io.tris+'"></div>';
  h+='</div>';
  h+='<label class="fl">'+T('Primer derişimi (nM)')+'</label><input class="inp" id="tmConc" type="number" step="10" value="'+PRIMER_DEF.conc+'">';
  h+='<div class="note">'+T('Mg²⁺ içeren bir tampon seçmek Tm\'yi tipik olarak 5–7 °C yükseltir; dizayn penceresini (varsayılan 57–65 °C) buna göre kaydırmayı unutmayın.')+'</div>';
  h+='<div class="note">'+T('Mg²⁺ > 0 iken Owczarzy ve ark. 2008 düzeltmesi, aksi hâlde SantaLucia 1998 kullanılır. Bu NEB\'in kendi modeli değildir; NEB Tm Calculator farklı sonuç verebilir.')+'</div>';
  h+='<button class="btn" onclick="applyTmOpts()">'+T('Uygula')+'</button>';
  h+='<button class="btn sec" onclick="closeSheet()">'+T('Vazgeç')+'</button>';
  openSheet(h);
  var sel=document.getElementById('tmBuf');
  sel.addEventListener('change',function(){
    var p=BUFFERS[this.value]; if(!p)return;
    document.getElementById('tmMg').value=p.mg;
    document.getElementById('tmDn').value=p.dntp;
    document.getElementById('tmMon').value=p.na+p.k;
    document.getElementById('tmTris').value=p.tris;
    document.getElementById('tmBufNote').textContent=p.note;
  });
}
function applyTmOpts(){
  var g=function(id){ return parseFloat(document.getElementById(id).value)||0; };
  PRIMER_DEF.buffer=document.getElementById('tmBuf').value;
  PRIMER_DEF.mg=g('tmMg'); PRIMER_DEF.dntp=g('tmDn');
  PRIMER_DEF.na=g('tmMon'); PRIMER_DEF.k=0; PRIMER_DEF.tris=g('tmTris');
  PRIMER_DEF.conc=g('tmConc')||250;
  try{ localStorage.setItem('dnav_tm',JSON.stringify({buffer:PRIMER_DEF.buffer,mg:PRIMER_DEF.mg,
      dntp:PRIMER_DEF.dntp,na:PRIMER_DEF.na,tris:PRIMER_DEF.tris,conc:PRIMER_DEF.conc})); }catch(e){}
  closeSheet(); renderPrimers();
}
(function(){ try{ var j=JSON.parse(localStorage.getItem('dnav_tm')||'null');
  if(j) for(var k in j) if(j.hasOwnProperty(k)) PRIMER_DEF[k]=j[k];
}catch(e){} })();

/* ---- Oligo analizi kartı ---- */
function dgCls(dg,warn,bad){ return dg<=bad?'bad':(dg<=warn?'warn':'good'); }
/* ---- Girilen bir oligonun plazmitteki karşılığı ---- */
function oligoInPlasmid(s){
  if(!P||s.length<12) return '';
  var h='', F=annealSite(P.seq,P.circular,s,1), R=annealSite(P.seq,P.circular,s,-1);
  var best=null,dir=0;
  if(F&&(!R||F.n>=R.n)){ best=F; dir=1; }
  if(R&&(!F||R.n>F.n)){ best=R; dir=-1; }
  h+='<h3 class="sub">'+T('Bu plazmitte')+'</h3>';
  if(!best){ return h+'<div class="note">'+T('Bu dizide 12 nt veya üzeri eşleşme bulunamadı.')+'</div>'; }
  var full=(best.n===s.length);
  h+='<div class="kv"><span class="k">'+T('Bağlanma')+'</span><span class="v">'+
     (dir>0?'→ '+T('artı iplik'):'← '+T('eksi iplik'))+' · '+num(best.at+1)+'–'+num(best.at+best.n)+
     '</span></div>';
  h+='<div class="kv"><span class="k">'+T('Eşleşen')+'</span><span class="v">'+
     (full?'<b class="good">'+T('tamamı')+' ('+best.n+' nt)</b>':
      '<b class="warn">'+T('3′ uçtan')+' '+best.n+'/'+s.length+' nt</b> · '+
      num(s.length-best.n)+' nt '+T('kuyruk'))+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Bağlanma yeri')+'</span><span class="v">'+
     (best.hits===1?'<b class="good">'+T('tek')+'</b>':'<b class="bad">'+best.hits+' '+T('yer')+'</b>')+
     '</span></div>';
  /* feature örtüşmesi */
  var ov=(P.features||[]).filter(function(f){
    return f.end>=best.at+1&&f.start<=best.at+best.n;
  }).slice(0,4);
  if(ov.length) h+='<div class="kv"><span class="k">'+T('Üzerinde')+'</span><span class="v">'+
     ov.map(function(f){return esc(f.name);}).join(', ')+'</span></div>';
  /* spacer olarak değerlendir */
  if(s.length>=17&&s.length<=24&&best.hits>=1&&full) h+=spacerEval(s,best.at,dir);
  return h;
}
function spacerEval(s,at,dir){
  var h='', found=[];
  for(var k in PAMS){
    if(!PAMS.hasOwnProperty(k)) continue;
    var E=PAMS[k];
    if(E.len!==s.length) continue;
    var pam;
    if(dir>0){ pam=''; for(var j=0;j<E.pam.length;j++) pam+=P.seq[((at+s.length+j)%P.len+P.len)%P.len]; }
    else { var raw=''; for(j=0;j<E.pam.length;j++) raw+=P.seq[((at-E.pam.length+j)%P.len+P.len)%P.len]; pam=rc(raw); }
    if(!new RegExp('^'+iupacRe(E.pam)+'$').test(pam)) continue;
    found.push({k:k,E:E,pam:pam});
  }
  if(!found.length) return '<div class="note">'+T('3′ ucunda tanınan bir PAM yok — bu dizi sgRNA spacer\'ı olarak kullanılamaz.')+'</div>';
  h+='<h3 class="sub">'+T('sgRNA olarak')+'</h3>';
  var g={start:at+1,strand:dir,proto:(dir>0?s:s),pam:found[0].pam};
  scoreGuide(g,{pam:found[0].E.pam,len:s.length,side:3,cut:17});
  h+='<div class="kv"><span class="k">'+T('PAM')+'</span><span class="v m">'+found[0].pam+' · '+
     found.map(function(x){return x.k;}).join(', ')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Skor')+'</span><span class="v"><b class="'+
     (g.score>=80?'good':g.score>=60?'warn':'bad')+'">'+g.score+'/100</b></span></div>';
  (g.parts||[]).forEach(function(pt){
    var frac=pt.m?pt.v/pt.m:0;
    h+='<div class="bb"><span>'+esc(pt.k)+'</span>'+
       '<div class="bbar"><i style="width:'+Math.max(3,frac*100).toFixed(0)+'%;background:'+
       (frac>=.9?'#5fcf8a':frac>=.6?'#8bbf6a':frac>=.3?'#e0a96d':'#ef7a68')+'"></i></div>'+
       '<em>'+pt.v+'/'+pt.m+'</em></div>';
  });
  /* base editör penceresinde ne var */
  var be=[];
  for(var bk in BEDITORS){
    if(!BEDITORS.hasOwnProperty(bk)) continue;
    var BE2=BEDITORS[bk];
    if(BE2.len!==s.length) continue;
    if(!new RegExp('^'+iupacRe(BE2.pam)+'$').test(found[0].pam)) continue;
    var tg=[];
    for(var q=BE2.w[0];q<=BE2.w[1];q++) if(s[q-1]===BE2.k) tg.push(q);
    if(tg.length) be.push({k:bk,E:BE2,tg:tg});
  }
  if(be.length){
    h+='<h3 class="sub">'+T('Base editör olarak')+'</h3>';
    be.sort(function(a,b){return (a.E.tier||1)-(b.E.tier||1)||a.tg.length-b.tg.length;});
    be.slice(0,6).forEach(function(o){
      h+='<div class="frag"><b>'+(o.tg.length===1?'✓':'+'+(o.tg.length-1))+'</b>'+
         '<span>'+esc(o.E.n)+'</span>'+
         '<em>'+T('pencerede')+' '+o.E.k+': '+o.tg.join(', ')+'. '+T('konum')+' · '+
         (o.tg.length===1?T('tek hedef'):(o.tg.length-1)+' '+T('bystander'))+'</em></div>';
    });
  }
  return h;
}