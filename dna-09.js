
function showPrimeEdit(){
  navTo('showPrimeEdit',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var h='<h2>'+T('Prime editör')+'</h2>';
  if(!SEL||SEL.b<=SEL.a){
    h+='<div class="note">'+T('Dizide değiştirilecek bölgeyi seçin (tek baz da olabilir — bir bazı seçip yerine başka bir baz yazın).')+'</div>';
    openSheet(h); return;
  }
  var oldS=P.seq.slice(SEL.a,SEL.b);
  h+='<div class="kv"><span class="k">'+T('Hedef')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
     ' · '+num(oldS.length)+' bp</span></div>';
  h+='<div class="pcode sm">'+trunc(oldS,48)+'</div>';
  h+='<label class="fl">'+T('Yerine gelecek dizi')+'</label>'+
     '<input class="inp m" id="peNew" value="'+esc(PE.newSeq!==null?PE.newSeq:oldS)+
     '" autocapitalize="characters" autocorrect="off" spellcheck="false">';
  h+='<div class="note">'+T('Boş = delesyon, daha uzun = insersiyon. Prime editör 1–40 bp arası değişimlerde iyi çalışır.')+'</div>';
  h+='<label class="fl">'+T('PAM / Cas varyantı')+'</label><div class="seg sm">'+
     PEPAMS.map(function(x){
       return '<button class="'+(PE.pam===x[0]?'on':'')+
         '" onclick="PE.pam=\''+x[0]+'\';PE.res=null;showPrimeEdit()">'+x[1]+'</button>';
     }).join('')+'</div>';
  var ptier=({'NGG':1,'NGN':2,'NRN':3,'NYN':4})[PE.pam]||1;
  if(PAMNOTE[ptier]) h+='<div class="note sm">'+esc(PAMNOTE[ptier])+'</div>';
  h+='<button class="btn" onclick="runPeg()">'+T('pegRNA tasarla')+'</button>';
  if(PE.res&&PE.res.pegs.length){
    var R=PE.res;
    h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+R.pegs.length+' pegRNA</span></div>';
    for(var i=0;i<Math.min(R.pegs.length,12);i++){
      var pg=R.pegs[i];
      h+='<div class="guide" onclick="showPeg('+i+')">'+
         '<code>'+pg.spacer+'<i>'+pg.g.pam+'</i></code>'+
         '<div class="gmeta"><b class="'+(pg.dist<=10?'good':pg.dist<=18?'warn':'bad')+'">+'+pg.dist+'</b>'+
         '<span>'+(pg.strand>0?'→':'←')+' '+T('nick')+' '+num(pg.nick)+
         ' · PBS '+pg.pbs.map(function(x){return x.len;}).join('/')+
         ' · RTT '+pg.rtt.map(function(x){return x.len;}).join('/')+'</span></div></div>';
    }
    h+='<div class="note">'+T('Soldaki sayı, düzenlemenin nick\'ten kaç nt sonra başladığıdır (+1 en yakın). Küçük olması iyidir.')+'</div>';
  } else if(PE.res){
    h+='<div class="err">'+T('Bu bölge için uygun nick bulunamadı — yakınında')+' '+PE.pam+' '+T('PAM yok.')+'</div>';
    /* bir sonraki PAM sınıfını dene ve kaç peg çıkacağını söyle */
    var nxt=PEPAMS[PEPAMS.map(function(x){return x[0];}).indexOf(PE.pam)+1];
    if(nxt){
      var tryR=pegDesign(P.seq,P.circular,SEL.a+1,SEL.b,PE.newSeq||'',{pam:nxt[0]});
      if(tryR.pegs.length)
        h+='<button class="btn" onclick="PE.pam=\''+nxt[0]+'\';PE.res=null;runPeg()">'+
           nxt[1]+' '+T('ile dene')+' — '+tryR.pegs.length+' pegRNA</button>';
      else h+='<div class="note">'+nxt[1]+' '+T('ile de bulunamadı.')+'</div>';
    }
  }
  openSheet(h);
}
var PEPAMS=[['NGG','SpCas9 · NGG'],['NGN','SpG · NGN'],['NRN','SpRY · NRN'],['NYN','SpRY · NYN']];
function runPeg(){
  var el=document.getElementById('peNew');
  var nv=(el?el.value:(PE.newSeq||'')).toUpperCase().replace(/[^ACGT]/g,'');
  PE.newSeq=nv;
  PE.res=pegDesign(P.seq,P.circular,SEL.a+1,SEL.b,nv,{pam:PE.pam||'NGG'});
  showPrimeEdit();
}
function showPeg(i){
  navTo('showPeg',[i]);
  var pg=PE.res.pegs[i]; if(!pg) return;
  var h='<h2>pegRNA</h2>';
  h+='<div class="kv"><span class="k">'+T('Spacer')+'</span><span class="v m">'+pg.spacer+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Nick / iplik')+'</span><span class="v m">'+num(pg.nick)+' · '+
     (pg.strand>0?'+':'−')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Edit uzaklığı')+'</span><span class="v">+'+pg.dist+' nt</span></div>';
  h+='<h3 class="sub">PBS</h3>';
  for(var p=0;p<pg.pbs.length;p++){
    var x=pg.pbs[p];
    h+='<div class="frag"><b>'+x.len+' nt</b><span>Tm '+(x.tm?x.tm.toFixed(1):'—')+' °C · GC '+
       x.gc.toFixed(0)+'%</span><em class="m">'+x.seq+'</em></div>';
  }
  h+='<div class="note">'+T('PBS–hedef Tm\'inin 37 °C civarı olması önerilir; GC zenginse kısa (8–11 nt) deneyin.')+'</div>';
  h+='<h3 class="sub">'+T('RT şablonu')+'</h3>';
  for(var r=0;r<pg.rtt.length;r++){
    var y=pg.rtt[r];
    h+='<div class="frag"><b>'+y.len+' nt</b><span>'+T('3′ homoloji')+' '+y.hom+' nt'+
       (y.badG?' · <b class="warn">'+T('5′ ucu C')+'</b>':'')+'</span><em class="m">'+y.seq+'</em></div>';
  }
  h+='<div class="note">'+T('RTT\'nin 5′ ucu C olursa son sentezlenen baz G olur ve verim düşer; mümkünse bir nt uzatıp kaçının.')+'</div>';
  h+='<h3 class="sub">'+T('Tam pegRNA')+'</h3>';
  var pb=pg.pbs[Math.min(1,pg.pbs.length-1)], rt=pg.rtt[Math.min(1,pg.rtt.length-1)];
  var full=pg.spacer+PEG_SCAF+rt.seq+pb.seq;
  h+='<div class="pcode sm">'+pg.spacer+'<span style="color:#7d8894">'+PEG_SCAF+'</span>'+
     '<span style="color:#5fcf8a">'+rt.seq+'</span><span style="color:#e0a96d">'+pb.seq+'</span></div>';
  h+='<div class="note">'+T('spacer')+' + <span style="color:#7d8894">'+T('iskele')+'</span> + '+
     '<span style="color:#5fcf8a">RTT '+rt.len+'</span> + <span style="color:#e0a96d">PBS '+pb.len+
     '</span> · '+T('toplam')+' '+full.length+' nt</div>';
  h+='<button class="btn sec" onclick="copy(\''+full+'\',this,T(\'Kopyalandı ✓\'))">'+T('pegRNA\'yı kopyala')+'</button>';
  h+=oligoRow('F','CACCG'+(pg.spacer[0]==='G'?pg.spacer.slice(1):pg.spacer),T('spacer oligosu'));
  h+=oligoRow('R','AAAC'+rc(pg.spacer[0]==='G'?pg.spacer.slice(1):pg.spacer)+'C',T('yapışkan uç'));
  h+='<div class="note">'+T('Bu iki oligo yalnızca spacer\'ı klonlar; RTT+PBS uzantısı ayrıca sentezlenmeli (ya da tam pegRNA bir gBlock/oligo olarak sipariş edilmeli).')+'</div>';

  h+='<h3 class="sub">PE3 '+T('nicking rehberi')+'</h3>';
  var pe3=pe3Guides(P.seq,P.circular,pg.nick,pg.strand,PE.res.edited,SEL.a+1,SEL.b,PE.newSeq.length,PE.pam);
  var pe3b=pe3bGuides(PE.res.edited,pg.nick,pg.strand,P.seq,PE.pam);
  var all=pe3b.concat(pe3).slice(0,6);
  if(!all.length) h+='<div class="note">'+T('40–90 nt uzaklıkta karşı iplikte PAM bulunamadı.')+'</div>';
  for(var k=0;k<all.length;k++){
    var n=all[k];
    h+='<div class="frag"><b>'+(n.pe3b?'PE3b':'PE3')+'</b>'+
       '<span>'+T('nick')+' '+num(n.nick)+' · '+n.dist+' nt '+T('uzakta')+'</span>'+
       '<em class="m">'+n.g.proto+'</em></div>';
  }
  h+='<div class="note">'+T('PE3\'te ikinci nick 40–90 nt uzakta önerilir. PE3b, spacer\'ı yalnızca düzenlenmiş allelde eşleşen rehberdir: ilk iplik düzeltilene kadar kesmediği için nick\'e yakın olması sorun değildir ve indel oranı daha düşüktür.')+'</div>';
  openSheet(h);
}

/* ===================== Protein özellikleri (ProtParam benzeri) ===================== */
var AAMW={G:57.0519,A:71.0788,S:87.0782,P:97.1167,V:99.1326,T:101.1051,C:103.1388,
  L:113.1594,I:113.1594,N:114.1038,D:115.0886,Q:128.1307,K:128.1741,E:129.1155,
  M:131.1926,H:137.1411,F:147.1766,R:156.1875,Y:163.1760,W:186.2132};
var KD={A:1.8,R:-4.5,N:-3.5,D:-3.5,C:2.5,Q:-3.5,E:-3.5,G:-0.4,H:-3.2,I:4.5,
  L:3.8,K:-3.9,M:1.9,F:2.8,P:-1.6,S:-0.8,T:-0.7,W:-0.9,Y:-1.3,V:4.2};
/* EMBOSS iep pK seti */
var PKN=8.6, PKC=3.6, PKS={C:8.5,D:3.9,E:4.1,H:6.5,K:10.8,R:12.5,Y:10.1};
function aaCount(p){ var c={},i; for(i=0;i<p.length;i++){var a=p[i]; if(AAMW[a])c[a]=(c[a]||0)+1;} return c; }
function protMW(p){ var c=aaCount(p),m=18.01524,k; for(k in c)m+=AAMW[k]*c[k]; return m; }
function netCharge(c,n,ph){
  var q=1/(1+Math.pow(10,ph-PKN)) - 1/(1+Math.pow(10,PKC-ph)), k;
  for(k in PKS){ var cnt=c[k]||0; if(!cnt) continue;
    if(k==='K'||k==='R'||k==='H') q+=cnt/(1+Math.pow(10,ph-PKS[k]));
    else q-=cnt/(1+Math.pow(10,PKS[k]-ph)); }
  return q;
}
function protPI(p){
  var c=aaCount(p), lo=0, hi=14, mid, i;
  for(i=0;i<80;i++){ mid=(lo+hi)/2; if(netCharge(c,p.length,mid)>0) lo=mid; else hi=mid; }
  return mid;
}
function protProps(p){
  p=String(p).toUpperCase().replace(/\*.*$/,'').replace(/[^A-Z]/g,'');
  var c=aaCount(p), n=p.length;
  var mw=protMW(p), pi=protPI(p);
  var nW=c.W||0, nY=c.Y||0, nC=c.C||0;
  var eOx=nW*5500+nY*1490+Math.floor(nC/2)*125, eRed=nW*5500+nY*1490;
  var g=0,k; for(k in c) g+=KD[k]*c[k];
  var mol=function(a){return 100*(c[a]||0)/n;};
  var ai=mol('A')+2.9*mol('V')+3.9*(mol('I')+mol('L'));
  return {seq:p,n:n,mw:mw,pi:pi,eOx:eOx,eRed:eRed,
          a280Ox:mw?eOx/mw:0, a280Red:mw?eRed/mw:0,
          q7:netCharge(c,n,7), gravy:n?g/n:0, ai:ai, comp:c, nW:nW,nY:nY,nC:nC};
}
function orfProtein(){
  /* seçim varsa ondan, yoksa en uzun CDS'ten */
  if(SEL&&SEL.b-SEL.a>=30){
    var s=P.seq.slice(SEL.a,SEL.b);
    return {name:T('seçili bölge'),prot:translate(s).replace(/\*.*$/,''),nt:s.length};
  }
  var best=null;
  (P.features||[]).forEach(function(f){
    if(f.type!=='CDS'&&f.type!=='gene') return;
    var L=(f.end-f.start+1);
    if(!best||L>best.nt){
      var sq=P.seq.slice(f.start-1,f.end);
      if(f.strand===-1) sq=rc(sq);
      best={name:f.name,prot:translate(sq).replace(/\*.*$/,''),nt:L};
    }
  });
  return best;
}
function showProtProps(){
  navTo('showProtProps',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var src=orfProtein();
  if(!src||src.prot.length<5){ sheetError(T('CDS bulunamadı — bir CDS seçin ya da dizide bir bölge işaretleyin.')); return; }
  var x=protProps(src.prot);
  var h='<h2>'+T('Protein özellikleri')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Kaynak')+'</span><span class="v">'+esc(src.name)+
     ' · '+num(x.n)+' aa</span></div>';
  h+='<div class="kv"><span class="k">'+T('Moleküler ağırlık')+'</span><span class="v">'+
     (x.mw/1000).toFixed(2)+' kDa</span></div>';
  h+='<div class="kv"><span class="k">'+T('Teorik pI')+'</span><span class="v">'+x.pi.toFixed(2)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('pH 7\'de net yük')+'</span><span class="v">'+
     (x.q7>0?'+':'')+x.q7.toFixed(1)+'</span></div>';
  h+='<h3 class="sub">'+T('Ekstinksiyon katsayısı (280 nm)')+'</h3>';
  h+='<div class="frag"><b>'+num(x.eOx)+'</b><span>M⁻¹cm⁻¹ · '+T('tüm Cys sistin ise')+
     '</span><em>A<sub>280</sub> 0,1 % (1 mg/mL) = '+x.a280Ox.toFixed(3)+'</em></div>';
  h+='<div class="frag"><b>'+num(x.eRed)+'</b><span>M⁻¹cm⁻¹ · '+T('tüm Cys indirgenmiş')+
     '</span><em>A<sub>280</sub> 0,1 % (1 mg/mL) = '+x.a280Red.toFixed(3)+'</em></div>';
  h+='<div class="note">'+T('Pace ve ark. 1995: ε = Trp×5500 + Tyr×1490 + sistin×125.')+' '+
     (x.nW?'':'<b class="warn">'+T('Trp yok — 280 nm tahmini daha az güvenilir.')+'</b>')+'</div>';
  h+='<h3 class="sub">'+T('Hidrofobisite')+'</h3>';
  h+='<div class="kv"><span class="k">GRAVY</span><span class="v">'+x.gravy.toFixed(3)+
     ' <span style="color:var(--fg3)">('+(x.gravy<0?T('hidrofilik'):T('hidrofobik'))+')</span></span></div>';
  h+='<div class="kv"><span class="k">'+T('Alifatik indeks')+'</span><span class="v">'+x.ai.toFixed(1)+'</span></div>';
  h+='<h3 class="sub">'+T('Aminoasit bileşimi')+'</h3><div class="aagrid">';
  Object.keys(AAMW).sort().forEach(function(a){
    var k=x.comp[a]||0, pc=100*k/x.n;
    h+='<div class="aab" style="cursor:default">'+a+'<span>'+k+' · '+pc.toFixed(1)+'%</span></div>';
  });
  h+='</div>';
  h+='<div class="kv"><span class="k">Cys / Trp / Tyr</span><span class="v">'+x.nC+' / '+x.nW+' / '+x.nY+'</span></div>';
  h+='<button class="btn sec" onclick="copy(\''+x.seq+'\',this,T(\'Kopyalandı ✓\'))">'+T('Protein dizisini kopyala')+'</button>';
  h+='<div class="note">'+T('pI, EMBOSS pK setiyle Henderson–Hasselbalch\'tan hesaplanır; SnapGene Grimsley 2009 setini kullandığı için 0,1–0,3 birim fark görebilirsiniz.')+'</div>';
  openSheet(h);
}

/* ===================== Sessiz mutasyonla restriksiyon sitesi ===================== */
function iupacPick(ch,want){
  var S={A:'A',C:'C',G:'G',T:'T',R:'AG',Y:'CT',S:'GC',W:'AT',K:'GT',M:'AC',
         B:'CGT',D:'AGT',H:'ACT',V:'ACG',N:'ACGT'}[ch]||'';
  if(S.indexOf(want)>=0) return want;     /* değişiklik gerekmiyor */
  return S[0]||ch;
}
function silentSites(seq,circular,cdsStart,cdsEnd,strand,region,opts){
  opts=opts||{};
  var prot0, cds=seq.slice(cdsStart-1,cdsEnd);
  prot0=translate(strand===-1?rc(cds):cds);
  /* mevcut site sayıları */
  var have={}, names=Object.keys(ENZ);
  var hay=circular?seq+seq.slice(0,12):seq;
  names.forEach(function(nm){
    var st=ENZ[nm], n=0;
    var re=new RegExp(iupacRe(st),'g'),m;
    while((m=re.exec(hay))!==null){ if(m.index<seq.length)n++; re.lastIndex=m.index+1; }
    if(st!==rc(st)){ var r2=new RegExp(iupacRe(rc(st)),'g'),m2;
      while((m2=r2.exec(hay))!==null){ if(m2.index<seq.length)n++; r2.lastIndex=m2.index+1; } }
    have[nm]=n;
  });
  var lo=region?Math.max(cdsStart,region[0]):cdsStart;
  var hi=region?Math.min(cdsEnd,region[1]):cdsEnd;
  var out=[];
  names.forEach(function(nm){
    if(have[nm]>0 && !opts.allowExisting) return;      /* yalnızca yeni ve benzersiz siteler */
    var site=ENZ[nm], k=site.length;
    if(k<4||k>8) return;
    for(var p=lo;p+k-1<=hi;p++){
      /* iki yönde de dene */
      [site,rc(site)].forEach(function(S,dirIdx){
        if(dirIdx===1&&site===rc(site)) return;
        var orig=seq.slice(p-1,p-1+k), nw='', nmut=0, j;
        for(j=0;j<k;j++){ var b=iupacPick(S[j],orig[j]); nw+=b; if(b!==orig[j])nmut++; }
        if(nmut===0||nmut>3) return;
        var cand=seq.slice(0,p-1)+nw+seq.slice(p-1+k);
        var c2=cand.slice(cdsStart-1,cdsEnd);
        if(translate(strand===-1?rc(c2):c2)!==prot0) return;
        out.push({enz:nm,site:site,pos:p,nmut:nmut,from:orig,to:nw,
                  strandSite:dirIdx?'−':'+',cand:cand});
      });
    }
  });
  /* benzersizliği doğrula, en az mutasyonlu olanı tut */
  var byEnz={};
  out.forEach(function(o){
    var cur=byEnz[o.enz];
    if(!cur||o.nmut<cur.nmut) byEnz[o.enz]=o;
  });
  var res=[];
  Object.keys(byEnz).forEach(function(nm){
    var o=byEnz[nm], st=ENZ[nm], n=0;
    var h2=circular?o.cand+o.cand.slice(0,12):o.cand;
    var re=new RegExp(iupacRe(st),'g'),m;
    while((m=re.exec(h2))!==null){ if(m.index<o.cand.length)n++; re.lastIndex=m.index+1; }
    if(st!==rc(st)){ var r2=new RegExp(iupacRe(rc(st)),'g'),m2;
      while((m2=r2.exec(h2))!==null){ if(m2.index<o.cand.length)n++; r2.lastIndex=m2.index+1; } }
    if(n===1){ o.total=n; delete o.cand; res.push(o); }
  });
  res.sort(function(a,b){ return a.nmut-b.nmut || a.pos-b.pos; });
  return res;
}
var SS={res:null,feat:-1};
function showSilentSite(){
  navTo('showSilentSite',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var cds=(P.features||[]).map(function(f,i){return {f:f,i:i};})
         .filter(function(o){return o.f.type==='CDS'||o.f.type==='gene';});
  var h='<h2>'+T('Sessiz restriksiyon sitesi')+'</h2>';
  h+='<div class="note">'+T('Proteini değiştirmeden yeni ve benzersiz bir kesim sitesi oluşturur — klonlama ve tarama için işaret olarak kullanılır.')+'</div>';
  if(!cds.length){ h+='<div class="err">'+T('Dizide CDS yok.')+'</div>'; openSheet(h); return; }
  h+='<label class="fl">'+T('Okuma çerçevesi')+'</label><div class="chips">';
  cds.forEach(function(o){
    h+='<button class="chip'+(SS.feat===o.i?' on':'')+'" onclick="SS.feat='+o.i+';SS.res=null;showSilentSite()">'+
       esc(o.f.name)+'</button>';
  });
  h+='</div>';
  if(SS.feat<0) SS.feat=cds[0].i;
  var f=P.features[SS.feat];
  var reg=(SEL&&SEL.b-SEL.a>=6)?[SEL.a+1,SEL.b]:null;
  h+='<div class="kv"><span class="k">'+T('Aranan bölge')+'</span><span class="v m">'+
     (reg?num(reg[0])+'–'+num(reg[1])+' ('+T('seçim')+')':num(f.start)+'–'+num(f.end))+'</span></div>';
  h+='<button class="btn" onclick="runSilent()">'+T('Siteleri ara')+'</button>';
  if(SS.res){
    if(!SS.res.length) h+='<div class="err">'+T('Sessiz mutasyonla oluşturulabilen benzersiz site bulunamadı.')+'</div>';
    else h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+SS.res.length+'</span></div>';
    SS.res.slice(0,40).forEach(function(o){
      h+='<div class="frag"><b>'+o.enz+'</b><span>'+o.site+' · '+T('konum')+' '+num(o.pos)+
         ' · '+o.nmut+' '+T('baz değişimi')+'</span>'+
         '<em class="m">'+o.from+' → '+o.to+'</em></div>';
    });
  }
  openSheet(h);
}
function runSilent(){
  var f=P.features[SS.feat];
  var reg=(SEL&&SEL.b-SEL.a>=6)?[SEL.a+1,SEL.b]:null;
  SS.res=silentSites(P.seq,P.circular,f.start,f.end,f.strand,reg,{});
  showSilentSite();
}

/* ===================== Sekanslama planı ===================== */
function uniqueBind(seq,circular,pr){
  var tail=pr.slice(-16), hay=circular?seq+seq.slice(0,20):seq, n=0,i=0;
  while((i=hay.indexOf(tail,i))>=0){ if(i<seq.length)n++; i++; }
  var rt=rc(tail); i=0;
  while((i=hay.indexOf(rt,i))>=0){ if(i<seq.length)n++; i++; }
  return n;
}
function pickSeqPrimer(seq,circular,target,strand){
  /* hedefin ~50 nt öncesinde biten primer ara */
  var L=seq.length, best=null;
  for(var off=-30;off<=30;off++){
    for(var len=18;len<=26;len++){
      var endPos, s;
      if(strand===1){ endPos=target+off; if(endPos-len<0||endPos>L) continue; s=seq.slice(endPos-len,endPos); }
      else { var st=target+off; if(st<0||st+len>L) continue; s=rc(seq.slice(st,st+len)); }
      if(!/^[ACGT]+$/.test(s)) continue;
      var tm=tmNN(s,{}); if(tm===null) continue;
      var gc=gcPct(s);
      if(tm<54||tm>64||gc<35||gc>65) continue;
      if(maxRunOf(s)>4) continue;
      if(hairpin(s)>5||selfDimer3(s)>5) continue;
      if(uniqueBind(seq,circular,s)!==1) continue;
      var sc=Math.abs(tm-58)*2+Math.abs(gc-50)*0.2+Math.abs(off)*0.05+
             (gcClampOk(s)?0:2)+hairpin(s)*0.8+selfDimer3(s)*0.8;
      if(!best||sc<best.sc) best={seq:s,tm:tm,gc:gc,sc:sc,strand:strand,
        pos:(strand===1?endPos-len+1:target+off+1),len:len,end3:(strand===1?endPos:target+off+len)};
    }
  }
  return best;
}
var SQ={read:800,both:false,res:null,reg:null};
function showSeqPlan(){
  navTo('showSeqPlan',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var reg=SQ.reg||((SEL&&SEL.b-SEL.a>=200)?[SEL.a+1,SEL.b]:[1,P.len]);
  var h='<h2>'+T('Sekanslama planı')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Kapsanacak')+'</span><span class="v m">'+
     num(reg[0])+'–'+num(reg[1])+' · '+num(reg[1]-reg[0]+1)+' bp</span></div>';
  h+='<label class="fl">'+T('Kullanılabilir okuma uzunluğu (nt)')+'</label>'+
     '<input class="inp" id="sqRead" type="number" value="'+SQ.read+'" min="200" max="1200">';
  h+='<label class="chk"><input type="checkbox" id="sqBoth"'+(SQ.both?' checked':'')+'> '+
     T('iki iplikten de oku (doğrulama kalitesi)')+'</label>';
  h+='<button class="btn" onclick="runSeqPlan()">'+T('Plan oluştur')+'</button>';
  if(SQ.res){
    var R=SQ.res;
    h+='<div class="kv"><span class="k">'+T('Primer sayısı')+'</span><span class="v">'+R.primers.length+'</span></div>';
    h+='<div class="kv"><span class="k">'+T('Kapsama')+'</span><span class="v">'+
       (R.cov*100).toFixed(0)+'%'+(R.gaps.length?' · '+R.gaps.length+' '+T('boşluk'):'')+'</span></div>';
    h+='<div class="covbar">';
    R.bar.forEach(function(v){ h+='<i class="'+(v>1?'c2':v?'c1':'c0')+'"></i>'; });
    h+='</div>';
    R.primers.forEach(function(p,i){
      h+='<div class="frag"><b>'+p.name.slice(3)+'</b>'+
         '<span>'+num(p.pos)+' · '+p.len+' nt · Tm '+p.tm.toFixed(1)+' °C · GC '+p.gc.toFixed(0)+'%</span>'+
         '<em class="m">'+p.seq+'</em></div>';
    });
    if(R.gaps.length){
      h+='<div class="note warn">'+T('Kapsanamayan aralıklar')+': '+
         R.gaps.map(function(g){return num(g[0])+'–'+num(g[1]);}).join(', ')+'</div>';
    }
    h+='<button class="btn sec" onclick="copySeqPlan(this)">'+T('Primerleri kopyala (TSV)')+'</button>';
    h+='<button class="btn sec" onclick="savePlanPrimers()">'+T('Primer sekmesine ekle')+'</button>';
  }
  h+='<div class="note">'+T('Her primer plazmitte tek yere bağlanacak şekilde seçilir (son 16 nt benzersiz). Okuma, primerin 3′ ucundan ~30 nt sonra başlar kabul edilir.')+'</div>';
  openSheet(h);
}
function runSeqPlan(){
  SQ.read=Math.max(200,Math.min(1200,+document.getElementById('sqRead').value||800));
  SQ.both=document.getElementById('sqBoth').checked;
  var reg=(SEL&&SEL.b-SEL.a>=200)?[SEL.a+1,SEL.b]:[1,P.len];
  SQ.reg=reg;
  var L=P.len, step=SQ.read-80, prim=[], pos=reg[0]-40;
  var guard=0;
  while(pos<reg[1]&&guard++<60){
    var p=pickSeqPrimer(P.seq,P.circular,Math.max(1,Math.min(L,pos)),1);
    if(p){ prim.push(p); pos=p.end3+step; }
    else pos+=60;
  }
  if(SQ.both){
    var rp=reg[1]+40, g2=0;
    while(rp>reg[0]&&g2++<60){
      var q=pickSeqPrimer(P.seq,P.circular,Math.max(1,Math.min(L,rp)),-1);
      if(q){ prim.push(q); rp=q.pos-step; }
      else rp-=60;
    }
  }
  /* kapsama */
  var span=reg[1]-reg[0]+1, cov=new Uint8Array(span);
  prim.forEach(function(p){
    var a,b;
    if(p.strand>0){ a=p.end3+30; b=p.end3+SQ.read; }
    else { a=p.pos-SQ.read; b=p.pos-30; }
    for(var i=Math.max(a,reg[0]);i<=Math.min(b,reg[1]);i++) cov[i-reg[0]]=Math.min(2,cov[i-reg[0]]+1);
  });
  var covered=0,gaps=[],gs=-1;
  for(var i=0;i<span;i++){
    if(cov[i]) covered++;
    if(!cov[i]&&gs<0) gs=i;
    if(cov[i]&&gs>=0){ gaps.push([gs+reg[0],i-1+reg[0]]); gs=-1; }
  }
  if(gs>=0) gaps.push([gs+reg[0],reg[1]]);
  var NB=60, bar=[];
  for(var b2=0;b2<NB;b2++){
    var a1=Math.floor(b2*span/NB), a2=Math.floor((b2+1)*span/NB), mx=0;
    for(var j=a1;j<a2;j++) if(cov[j]>mx)mx=cov[j];
    bar.push(mx);
  }
  prim.sort(function(a,b){return a.pos-b.pos;});
  var nf=0,nr=0;
  prim.forEach(function(p){ p.name=(p.strand>0?'seqF'+(++nf):'seqR'+(++nr)); });
  SQ.res={primers:prim, cov:covered/span, gaps:gaps, bar:bar};
  showSeqPlan();
}
function copySeqPlan(btn){
  var t='name\tsequence\tlength\tTm\tGC%\tstart\tstrand\n';
  SQ.res.primers.forEach(function(p,i){
    t+=p.name+'\t'+p.seq+'\t'+p.len+'\t'+p.tm.toFixed(1)+'\t'+
       p.gc.toFixed(0)+'\t'+p.pos+'\t'+(p.strand>0?'+':'-')+'\n';
  });
  copy(t,btn,T('Kopyalandı ✓'));
}
function savePlanPrimers(){
  SQ.res.primers.forEach(function(p,i){
    addFeature(p.name,'primer_bind',p.strand,
               p.pos-1,p.pos-1+p.len,T('sekanslama planı'));
  });
  closeSheet(); setTab('prim');
}

/* ===================== RNA ikincil yapısı (Turner 2004) =====================
   Watson–Crick yığın değerleri ve AU/GU uç cezası Turner 2004'ten (Xia ve ark. 1998);
   saç tokası ilmek başlangıçları Mathews ve ark. 2004 Tablo 6'dan.
   GU yığınları, terminal uyumsuzluklar ve uzun ilmekler YAKLAŞIKTIR — tam Turner
   GU ve uyumsuzluk tabloları kullanılmaz. Arayüzde bu açıkça belirtilir.          */
var RSTACK={};
(function(){
  var base={AAUU:-0.93,AUAU:-1.10,UAUA:-1.33,CUAG:-2.08,CAUG:-2.11,
            GUAC:-2.24,GAUC:-2.35,CGCG:-2.36,GGCC:-3.26,GCGC:-3.42};
  for(var k in base){
    RSTACK[k]=base[k];
    var sym=k[2]+k[3]+k[0]+k[1];       /* aynı yığın, diğer yönden okunur */
    if(RSTACK[sym]===undefined) RSTACK[sym]=base[k];
  }
})();
var RHLOOP={3:5.7,4:5.6,5:5.6,6:5.4,7:5.9};
var RBULGE={1:3.8,2:2.8,3:3.2,4:3.6,5:4.0,6:4.4,7:4.6,8:4.7,10:5.0,12:5.2,
            14:5.4,16:5.6,18:5.7,20:5.8,25:6.1,30:6.3};
var RILOOP={4:1.7,5:1.8,6:2.0,7:2.2,8:2.3,9:2.4,10:2.5,12:2.8,14:3.1,
            16:3.3,18:3.5,20:3.7,25:4.1,30:4.4};
var RGU_PEN=1.3;      /* GU içeren yığınlar için yaklaşık zayıflatma (kcal/mol) */
var RTERMMM=-0.8;     /* ilmeği kapatan terminal uyumsuzluk — yaklaşık sabit */
function rPair(a,b){
  return (a==='A'&&b==='U')||(a==='U'&&b==='A')||(a==='G'&&b==='C')||
         (a==='C'&&b==='G')||(a==='G'&&b==='U')||(a==='U'&&b==='G');
}
function isGU(a,b){ return (a==='G'&&b==='U')||(a==='U'&&b==='G'); }
function rEndPen(a,b){ return (a==='G'&&b==='C')||(a==='C'&&b==='G') ? 0 : 0.45; }
function rStack(a,b,c,d){           /* (a·d) çifti, (b·c) çifti üzerine yığılır */
  var k=a+b+c+d, v=RSTACK[k];
  if(v!==undefined) return v;
  if(a==='G'&&b==='G'&&c==='U'&&d==='U') return 0.5;   /* Turner 2004: 5'GG/3'UU */
  /* GU içeriyor: en yakın WC karşılığını zayıflat (yaklaşık) */
  var A=a==='G'&&d==='U'?'G':a, D=d==='U'&&a==='G'?'C':d;
  var sub=RSTACK[(isGU(a,d)?(a==='G'?'G':'A'):a)+(isGU(b,c)?(b==='G'?'G':'A'):b)+
                 (isGU(b,c)?(b==='G'?'C':'U'):c)+(isGU(a,d)?(a==='G'?'C':'U'):d)];
  if(sub===undefined) return 0.3;
  return Math.min(0, sub+RGU_PEN*((isGU(a,d)?1:0)+(isGU(b,c)?1:0))/1);
}
function rTbl(t,n){
  if(t[n]!==undefined) return t[n];
  var ks=Object.keys(t).map(Number).sort(function(x,y){return x-y;});
  if(n<ks[0]) return 99;
  var last=ks[ks.length-1];
  if(n>last) return t[last]+1.75*0.0019872*310.15*Math.log(n/last);
  for(var i=0;i<ks.length-1;i++) if(n>ks[i]&&n<ks[i+1])
    return t[ks[i]]+(t[ks[i+1]]-t[ks[i]])*(n-ks[i])/(ks[i+1]-ks[i]);
  return 4.0;
}
function rHairpin(n){
  if(RHLOOP[n]!==undefined) return RHLOOP[n];
  if(n<3) return 99;
  return RHLOOP[6]+1.75*0.0019872*310.15*Math.log(n/6);
}
function foldRNA(s,maxLoop){
  s=String(s).toUpperCase().replace(/T/g,'U').replace(/[^ACGU]/g,'');
  var n=s.length, ML=maxLoop||20, INF=1e9;
  if(n<5) return {dg:0,pairs:[],seq:s};
  var V=[],W=[],VT=[],WT=[],i,j,p,q,d;
  for(i=0;i<n;i++){ V.push(new Float64Array(n).fill(INF)); W.push(new Float64Array(n).fill(0));
                    VT.push(new Array(n)); WT.push(new Array(n)); }
  for(d=4;d<n;d++) for(i=0;i+d<n;i++){
    j=i+d;
    if(rPair(s[i],s[j])){
      var bestV=INF,tV=null,loop=j-i-1;
      if(loop>=3){
        var hv=rHairpin(loop)+rEndPen(s[i],s[j])+(loop>3?RTERMMM:0);
        if(hv<bestV){bestV=hv;tV={t:'h'};}
      }
      if(rPair(s[i+1],s[j-1])&&V[i+1][j-1]<INF){
        var sv=V[i+1][j-1]+rStack(s[i],s[i+1],s[j-1],s[j]);
        if(sv<bestV){bestV=sv;tV={t:'s',p:i+1,q:j-1};}
      }
      for(p=i+1;p<j-4;p++){
        var n1=p-i-1; if(n1>ML) break;
        for(q=j-1;q>p+3;q--){
          var n2=j-q-1; if(n1+n2>ML) break;
          if(n1===0&&n2===0) continue;
          if(V[p][q]>=INF) continue;
          var pen;
          if(n1===0||n2===0){
            var bn=n1+n2;
            pen=rTbl(RBULGE,bn);
            if(bn===1) pen+=rStack(s[i],s[p],s[q],s[j]);
            else pen+=rEndPen(s[i],s[j])+rEndPen(s[p],s[q]);
          } else if(n1===1&&n2===1){
            pen=1.0;                       /* 1×1 iç ilmek — yaklaşık */
          } else {
            pen=rTbl(RILOOP,n1+n2)+0.6*Math.abs(n1-n2);
            pen+=rEndPen(s[i],s[j])+rEndPen(s[p],s[q]);
          }
          var vv=V[p][q]+pen;
          if(vv<bestV){bestV=vv;tV={t:'i',p:p,q:q};}
        }
      }
      V[i][j]=bestV; VT[i][j]=tV;
    }
    var bestW=0,tW=null;
    if(W[i+1][j]<bestW){bestW=W[i+1][j];tW={t:'l'};}
    if(W[i][j-1]<bestW){bestW=W[i][j-1];tW={t:'r'};}
    if(V[i][j]<bestW){bestW=V[i][j];tW={t:'v'};}
    for(var k=i+1;k<j;k++){
      var mv=W[i][k]+W[k+1][j];
      if(mv<bestW){bestW=mv;tW={t:'m',k:k};}
    }
    W[i][j]=bestW; WT[i][j]=tW;
  }
  var pairs=[];
  (function tw(a,b){
    if(a>=b) return;
    var t=WT[a][b]; if(!t) return;
    if(t.t==='l') return tw(a+1,b);
    if(t.t==='r') return tw(a,b-1);
    if(t.t==='m'){ tw(a,t.k); return tw(t.k+1,b); }
    return tv(a,b);
  })(0,n-1);
  function tv(a,b){
    pairs.push([a,b]);
    var t=VT[a][b]; if(!t||t.t==='h') return;
    return tv(t.p,t.q);
  }
  pairs.sort(function(a,b){return a[0]-b[0];});
  return {dg:Math.min(0,W[0][n-1]), pairs:pairs, seq:s};
}
/* yapıyı saç tokası/sap/ilmek olarak çözümle */
function foldParts(r){
  var m={}, out=[];
  r.pairs.forEach(function(p){ m[p[0]]=p[1]; });
  var seen={};
  r.pairs.forEach(function(p){
    if(seen[p[0]]) return;
    /* bu çiftin dışarıdan gelen bir yığını var mı */
    if(m[p[0]-1]===p[1]+1) return;
    var a=p[0],b=p[1],len=0;
    while(m[a]===b){ seen[a]=1; len++; a++; b--; }
    out.push({start:p[0]+1,end:p[1]+1,stem:len,loop:b-a+1});
  });
  return out;
}
var RF={seq:'',res:null};
function showRNAFold(){
  navTo('showRNAFold',[]);
  var src=RF.seq;
  if(!src&&P&&SEL&&SEL.b>SEL.a) src=P.seq.slice(SEL.a,SEL.b);
  var h='<h2>'+T('RNA ikincil yapısı')+'</h2>';
  h+='<label class="fl">'+T('RNA veya DNA dizisi (T→U çevrilir)')+'</label>'+
     '<textarea class="inp m" id="rfSeq" rows="4" autocapitalize="characters" autocorrect="off" '+
     'spellcheck="false">'+esc(src||'')+'</textarea>';
  h+='<div class="note">'+T('En fazla 400 nt — 300 nt üzeri telefonda birkaç saniye sürebilir. Dizide bir bölge seçtiyseniz otomatik gelir.')+'</div>';
  h+='<button class="btn" onclick="runFoldRNA()">'+T('Katla')+'</button>';
  if(RF.res){
    var r=RF.res, parts=foldParts(r);
    h+='<div class="kv"><span class="k">ΔG°37</span><span class="v">'+r.dg.toFixed(1)+' kcal/mol · '+
       r.seq.length+' nt</span></div>';
    h+='<div class="kv"><span class="k">'+T('Baz çifti')+'</span><span class="v">'+r.pairs.length+
       ' · '+parts.length+' '+T('saç tokası')+'</span></div>';
    h+='<pre class="aln">'+wrapPair(r)+'</pre>';
    if(parts.length){
      h+='<h3 class="sub">'+T('Saç tokaları')+'</h3>';
      parts.sort(function(a,b){return b.stem-a.stem;}).slice(0,10).forEach(function(x){
        h+='<div class="frag"><b>'+x.stem+' bp</b><span>'+num(x.start)+'–'+num(x.end)+
           ' · '+T('ilmek')+' '+x.loop+' nt</span>'+
           '<em class="m">'+r.seq.slice(x.start-1,x.end)+'</em></div>';
      });
    }
    h+='<button class="btn sec" onclick="copy(\''+foldDots(r)+'\',this,T(\'Kopyalandı ✓\'))">'+
       T('Nokta-parantez kopyala')+'</button>';
  }
  h+='<div class="note">'+T('Watson–Crick yığın enerjileri ve AU/GU uç cezası Turner 2004\'tendir. GU yığınları, terminal uyumsuzluklar ve uzun ilmekler yaklaşık değerlerle hesaplanır, bu yüzden ΔG RNAfold/mfold\'dan birkaç kcal/mol sapabilir; yapının kendisi (sap ve ilmek konumları) genellikle aynı çıkar.')+'</div>';
  openSheet(h);
}
function wrapPair(r){
  var dots=foldDots(r), s=r.seq, W=42, o='';
  for(var i=0;i<s.length;i+=W){
    o+=String(i+1).padStart(5,' ')+' '+s.substr(i,W)+'\n      '+dots.substr(i,W)+'\n';
  }
  return esc(o);
}
function runFoldRNA(){
  var v=(document.getElementById('rfSeq').value||'').toUpperCase().replace(/[^ACGTU]/g,'');
  if(v.length<10){ RF.res=null; RF.seq=v; showRNAFold(); return; }
  RF.seq=v.slice(0,400);
  RF.res=foldRNA(RF.seq);
  showRNAFold();
}

/* ===================== Konuma göre düzenleme önerileri =====================
   Bir baz seçildiğinde: o bazı hangi base editör değiştirebilir, prime editörle
   ne yapılabilir, SDM ile hangi aminoasit değişimleri mümkün.                  */
var BEWANT={C:{k:'C',to:'T',strand: 1,plus:'C→T'},
            G:{k:'C',to:'T',strand:-1,plus:'G→A'},
            A:{k:'A',to:'G',strand: 1,plus:'A→G'},
            T:{k:'A',to:'G',strand:-1,plus:'T→C'}};
function goBePos(){
  var v=+(document.getElementById('bePos')||{}).value||0;
  if(v<1||v>P.len){ return; }
  BE.pos=v; navReset(); showBaseSuggest(v,v);
}
function beSuggestAt(pos){
  var b=P.seq[(pos-1+P.len)%P.len], want=BEWANT[b];
  if(!want) return null;
  var L=P.len, out=[];
  function at(i){ return P.seq[((i-1)%L+L)%L]; }     /* 1-tabanlı, dairesel */
  for(var key in BEDITORS){
    if(!BEDITORS.hasOwnProperty(key)) continue;
    var E=BEDITORS[key];
    if(E.k!==want.k) continue;
    var pamRx=new RegExp('^'+iupacRe(E.pam)+'$'), cand=[];
    var cfg={pam:E.pam,len:E.len,side:3,cut:17};   /* skorlama findGuides ile aynı yoldan */
    /* hedef bazı pencereye alan protospacer başlangıçları doğrudan hesaplanır:
       artı iplikte start = pos-q+1, eksi iplikte start = pos-len+q  (q = pencere konumu) */
    for(var q=E.w[0];q<=E.w[1];q++){
      var st=(want.strand===1)? pos-q+1 : pos-E.len+q;
      if(!P.circular&&(st<1||st+E.len-1+E.pam.length>L)) continue;
      var proto='',pam='',j;
      if(want.strand===1){
        for(j=0;j<E.len;j++) proto+=at(st+j);
        for(j=0;j<E.pam.length;j++) pam+=at(st+E.len+j);
      } else {
        var raw='';
        for(j=0;j<E.len;j++) raw+=at(st+j);
        proto=rc(raw);
        var praw='';
        for(j=0;j<E.pam.length;j++) praw+=at(st-E.pam.length+j);
        pam=rc(praw);
      }
      if(!/^[ACGT]+$/.test(proto)||!/^[ACGT]+$/.test(pam)) continue;
      if(!pamRx.test(pam)) continue;
      if(proto[q-1]!==E.k) continue;                  /* olamaz ama güvenlik için */
      var g={start:((st-1)%L+L)%L+1, strand:want.strand, proto:proto, pam:pam};
      /* penceredeki tüm hedef bazlar + kenar */
      var hits=[], bys=[];
      for(var r=1;r<=proto.length;r++){
        if(proto[r-1]!==E.k) continue;
        var gp=protoPos(g,r,E.len); gp=((gp-1)%L+L)%L+1;
        var rec={pos:r, gpos:gp, ctx:(r>1?proto[r-2]:'-'), peak:(r>=5&&r<=7)};
        if(r>=E.w[0]&&r<=E.w[1]) hits.push(rec);
        else if(r<=E.w[1]+2&&r>=E.w[0]-1) bys.push(rec);
      }
      if(!hits.length) continue;
      scoreGuide(g,cfg);
      g.edits=hits; g.near=bys; g.ed=E; g.editor=key;
      g.target=hits.filter(function(x){return x.gpos===pos;})[0];
      if(!g.target) continue;
      g.bystand=hits.length-1;
      cand.push(g);
    }
    if(!cand.length) continue;
    var mid=(E.w[0]+E.w[1])/2;
    cand.sort(function(x,y){
      if(x.bystand!==y.bystand) return x.bystand-y.bystand;
      var px=x.target.peak?0:1, py=y.target.peak?0:1;
      if(px!==py) return px-py;
      if(y.score!==x.score) return y.score-x.score;
      var dx=Math.abs(x.target.pos-mid), dy=Math.abs(y.target.pos-mid);
      if(dx!==dy) return dx-dy;                    /* pencere merkezine yakın olan */
      return x.start-y.start;
    });
    out.push({key:key,E:E,best:cand[0],n:cand.length});
  }
  out.sort(function(x,y){
    var tx=x.E.tier||1, ty=y.E.tier||1;
    if(tx!==ty) return tx-ty;                       /* önce standart PAM'ler */
    if(x.best.bystand!==y.best.bystand) return x.best.bystand-y.best.bystand;
    var px=x.best.target.peak?0:1, py=y.best.target.peak?0:1;
    if(px!==py) return px-py;
    return y.best.score-x.best.score;
  });
  return {pos:pos, base:b, want:want, editors:out,
          best:(out.length?(out[0].E.tier||1):0)};
}
function showBaseSuggest(a,b){
  navTo('showBaseSuggest',[a,b]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  a=a||((SEL?SEL.a:0)+1); b=b||(SEL?SEL.b:a);
  if(b-a+1>10) b=a+9;
  var h='<h2>'+T('Base editör önerisi')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+
     num(a)+(b>a?'–'+num(b):'')+' · '+P.seq.slice(a-1,b)+'</span></div>';
  var flat=[], any=0;
  for(var p=a;p<=b;p++){
    var S=beSuggestAt(p);
    if(!S) continue;
    var cons=null;
    if(S.editors.length) cons=editConsequence(p,S.editors[0].best.strand,S.want.k,S.want.to);
    h+='<h3 class="sub">'+num(p)+' · '+S.base+' → '+S.want.plus.split('→')[1]+
       ' <span style="font-weight:400;color:var(--fg3)">('+(S.want.k==='C'?'CBE':'ABE')+
       (S.want.strand<0?', '+T('ters iplik'):'')+')</span></h3>';
    if(cons&&cons.aa) h+='<div class="note">'+esc(cons.feat)+': '+cons.codon+'→'+cons.ncodon+
       ' · <b class="'+(cons.stop?'bad':cons.silent?'good':'warn')+'">'+cons.aa+'</b>'+
       (cons.stop?' · '+T('durdurma kodonu'):cons.silent?' · '+T('sessiz'):'')+'</div>';
    if(!S.editors.length){
      h+='<div class="note warn">'+T('SpRY dahil hiçbir PAM bu bazı düzenleme penceresine almıyor — prime editör gerekir.')+'</div>';
      continue;
    }
    any++;
    var lastTier=0;
    S.editors.forEach(function(o){
      var tr=o.E.tier||1;
      if(tr!==lastTier){
        lastTier=tr;
        h+='<div class="tierhd t'+tr+'">'+
           [,T('standart PAM (NGG) — yabanıl tip SpCas9'),
             T('genişletilmiş PAM — SpG / SpCas9-NG / SaCas9-KKH'),
             T('SpRY · NRN — tercih edilen PAM sınıfı'),
             T('SpRY · NYN — ~%50 aktivite, son çare')][tr]+'</div>';
        if(PAMNOTE[tr]) h+='<div class="note sm">'+esc(PAMNOTE[tr])+'</div>';
      }
      var idx=flat.length; flat.push(o.best);
      h+='<div class="guide" onclick="showBaseGuide('+idx+')">'+
         '<code>'+winMark(o.best,o.E)+'<i>'+o.best.pam+'</i></code>'+
         '<div class="gmeta"><b class="'+(o.best.bystand===0?'good':o.best.bystand===1?'warn':'bad')+'">'+
         (o.best.bystand?'+'+o.best.bystand:'✓')+'</b>'+
         '<span>'+esc(o.E.n)+'</span>'+
         '<em>'+T('pencere konumu')+' '+o.best.target.pos+
         (o.best.target.peak?' · '+T('tepe bölge'):'')+' · '+
         (o.best.bystand?o.best.bystand+' '+T('bystander'):T('bystander yok'))+' · '+
         T('skor')+' '+o.best.score+'</em></div></div>';
    });
  }
  window.__BEG=flat;
  if(!any){
    h+='<div class="empty">'+T('SpRY dahil hiçbir PAM bu baz(lar)ı düzenleme penceresine almıyor — base editör burada çalışmaz.')+'</div>';
    h+='<button class="btn" onclick="navReset();SEL={a:'+(a-1)+',b:'+b+'};setSelBar();'+
       'PE.newSeq=null;PE.res=null;showPrimeEdit()">'+T('Prime editörle dene')+'</button>';
  } else
  h+='<div class="note">'+T('Yeşil ✓ = pencerede başka hedef baz yok (saf ürün). Sarı/kırmızı sayı, aynı pencereye düşen bystander sayısıdır.')+'</div>';
  h+='<button class="btn sec" onclick="navReset();BE.region=['+Math.max(1,a-40)+','+
     Math.min(P.len,b+40)+'];showBaseEdit()">'+T('Bu bölgenin tüm rehberleri')+'</button>';
  openSheet(h);
}

/* ---- SDM önerisi: seçili baz ya da kodon ---- */
function sdmBaseOptions(pos){
  var cur=P.seq[pos-1], out=[];
  ['A','C','G','T'].forEach(function(nb){
    if(nb===cur) return;
    var c=codonChangeAt(pos,nb);
    out.push({to:nb, cons:c});
  });
  return out;
}
function codonChangeAt(gpos,newBase){
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    if(f.type!=='CDS') continue;
    var L=f.end-f.start+1; if(L%3!==0) continue;
    if(gpos<f.start||gpos>f.end) continue;
    var off=(f.strand===1)?(gpos-f.start):(f.end-gpos);
    var ci=Math.floor(off/3), ri=off%3;
    var cds=P.seq.slice(f.start-1,f.end); if(f.strand===-1) cds=rc(cds);
    var cod=cds.substr(ci*3,3); if(cod.length<3) continue;
    var nb=(f.strand===1)?newBase:comp(newBase);
    var ncod=cod.substr(0,ri)+nb+cod.substr(ri+1);
    return {feat:f.name, codon:cod, ncodon:ncod, i:ci+1,
            aa:(CODON[cod]||'?')+(ci+1)+(CODON[ncod]||'?'),
            silent:CODON[cod]===CODON[ncod], stop:CODON[ncod]==='*'};
  }
  return null;
}
function showSdmSuggest(){
  navTo('showSdmSuggest',[]);
  if(!P||!SEL){ sheetError(T('Önce dizide bir baz ya da kodon seçin.')); return; }
  var n=SEL.b-SEL.a;
  if(n===3&&selCodonInfo()){ navReset(); showMutate(); return; }
  if(n!==1){ navReset(); showMutPrimer(); return; }
  var pos=SEL.a+1, cur=P.seq[pos-1];
  var h='<h2>'+T('Nokta mutasyon önerisi')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Konum')+'</span><span class="v m">'+num(pos)+' · '+cur+'</span></div>';
  var opts=sdmBaseOptions(pos);
  var bs=beSuggestAt(pos);
  h+='<h3 class="sub">'+T('Olası değişimler')+'</h3>';
  opts.forEach(function(o){
    var beOk=(bs&&bs.editors.length&&bs.want.plus.split('→')[1]===o.to);
    h+='<div class="frag" onclick="MUT_NEW=\''+o.to+'\';MUT_RES=null;navReset();showMutPrimer()" style="cursor:pointer">'+
       '<b>'+cur+'→'+o.to+'</b>'+
       '<span>'+(o.cons?esc(o.cons.feat)+' · '+o.cons.codon+'→'+o.cons.ncodon:T('kodlamayan bölge'))+'</span>'+
       '<em>'+(o.cons?('<b class="'+(o.cons.stop?'bad':o.cons.silent?'good':'warn')+'">'+o.cons.aa+'</b>'+
          (o.cons.stop?' · '+T('durdurma kodonu'):o.cons.silent?' · '+T('sessiz'):' · '+T('yanlış anlamlı'))):'')+
       (beOk?' · <b class="good">'+T('base editörle de yapılabilir')+'</b>':'')+'</em></div>';
  });
  h+='<div class="note">'+T('Bir satıra dokununca o değişim için mutagenez primeri tasarlanır.')+'</div>';
  h+='<h3 class="sub">'+T('Diğer yollar')+'</h3>';
  if(bs&&bs.editors.length)
    h+='<button class="btn sec" onclick="navReset();showBaseSuggest('+pos+','+pos+')">'+
       T('Base editör')+' · '+bs.editors.length+' '+T('uygun editör')+'</button>';
  h+='<button class="btn sec" onclick="navReset();PE.newSeq=null;PE.res=null;showPrimeEdit()">'+
     T('Prime editör')+' · '+T('her değişim mümkün')+'</button>';
  openSheet(h);
}

var CR={enz:'SpCas9', region:null, min:0};
var BE={enz:'BE4max', kind:'CBE', region:null};
function showCRISPR(){
  navTo('showCRISPR',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var reg=CR.region||(SEL&&SEL.b>SEL.a?[SEL.a+1,SEL.b]:null);
  if(CR.region) { /* seçimden geldi */ }
  var h='<h2>'+T('sgRNA tasarımı')+'</h2>';
  h+='<div class="seg sm">'+Object.keys(PAMS).map(function(k){
      return '<button class="'+(CR.enz===k?'on':'')+'" onclick="CR.enz=\''+k+'\';showCRISPR()">'+k+'</button>';
    }).join('')+'</div>';
  h+='<div class="note">'+esc(PAMS[CR.enz].n)+' · '+PAMS[CR.enz].len+' nt protospacer</div>';
  h+='<button class="btn sec" onclick="showOligoPrompt()">'+T('Kendi spacer\'ımı değerlendir')+'</button>';
  if(PAMNOTE[PAMS[CR.enz].tier||1])
    h+='<div class="note warn">'+esc(PAMNOTE[PAMS[CR.enz].tier])+'</div>';
  h+='<div class="kv"><span class="k">'+T('Bölge')+'</span><span class="v m">'+
     (reg?num(reg[0])+'–'+num(reg[1])+' ('+num(reg[1]-reg[0]+1)+' bp)':T('tüm dizi'))+'</span></div>';
  if(!reg) h+='<div class="note">'+T('Dizi sekmesinde bir bölge seçerseniz yalnızca orada arar. Tüm plazmit çok fazla sonuç verir.')+'</div>';
  else h+='<button class="btn sec" style="margin-top:4px" onclick="CR.region=null;showCRISPR()">'+T('Tüm diziye genişlet')+'</button>';
  var span=reg?(reg[1]-reg[0]+1):P.len;
  if(span>8000){ h+='<div class="err">'+T('Bölge çok büyük — en fazla 8 kb seçin.')+'</div>'; openSheet(h); return; }
  var R=findGuides(P.seq,P.circular,CR.enz,reg);
  var list=R.guides.filter(function(g){return g.score>=CR.min;});
  h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+R.guides.length+
     ' · '+T('skor ≥')+' '+CR.min+': '+list.length+'</span></div>';
  h+='<div class="seg sm">'+[0,60,75,85].map(function(v){
      return '<button class="'+(CR.min===v?'on':'')+'" onclick="CR.min='+v+';showCRISPR()">'+(v?'≥'+v:T('hepsi'))+'</button>';
    }).join('')+'</div>';
  window.__GUIDES=list; window.__GCFG=R.cfg;
  for(var i=0;i<Math.min(list.length,25);i++){
    var g=list[i];
    var cls=g.score>=80?'good':(g.score>=65?'warn':'bad');
    h+='<div class="guide" onclick="showGuide('+i+')">'+
       '<code>'+g.proto+'<i>'+g.pam+'</i></code>'+
       '<div class="gmeta"><b class="'+cls+'">'+g.score+'</b>'+
       '<span>'+(g.strand>0?'→':'←')+' '+num(g.start)+' · '+T('kesim')+' '+num(g.cut)+
       ' · GC '+g.gc.toFixed(0)+'%</span>'+
       (g.warn.length?'<em>'+esc(g.warn.join(', '))+'</em>':'')+'</div></div>';
  }
  if(!list.length) h+='<div class="empty">'+T('Bu eşikte rehber yok.')+'</div>';
  h+='<div class="note">'+T('Skor altı ölçütün ağırlıklı toplamıdır: GC (25), poli-T (20), ikincil yapı (20), tekrar (15), çekirdek GC (10), PAM komşusu nükleotid (10). Rehbere dokununca dökümü görünür. Bu yayımlanmış bir on-target modeli (Doench Rule Set 2, CRISPRscan) değildir — onlar eğitilmiş modellerdir; nihai seçim için CRISPOR/CHOPCHOP kullanın.')+'</div>';
  openSheet(h);
}
/* sgRNA klonlama oligosu satırı */
function oligoRow(tag,seq,note){
  return '<div class="pline"><span class="tag'+(tag==='R'?' r':'')+'">'+tag+'</span>'+
    '<code>'+seq+'</code>'+
    '<div class="pmeta">'+seq.length+' nt'+(note?' · '+esc(note):'')+'</div></div>';
}
function showGuide(i){
  navTo('showGuide',[i]);
  var g=window.__GUIDES[i], E=window.__GCFG;
  if(!g) return;
  var sp=guideSpecificity(g,P.seq,P.circular,E);
  var h='<h2>'+T('sgRNA')+'</h2>';
  h+='<div class="pcode">'+g.proto+'<span style="color:#e0a96d">'+g.pam+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Tasarım skoru')+'</span><span class="v"><b class="'+
     (g.score>=80?'good':g.score>=65?'warn':'bad')+'">'+g.score+'/100</b></span></div>';
  /* skorun dökümü */
  h+='<div class="bufbars">';
  for(var q=0;q<g.parts.length;q++){
    var pt=g.parts[q], frac=pt.m?pt.v/pt.m:0;
    h+='<div class="bb"><span>'+esc(pt.k)+'</span>'+
       '<div class="bbar"><i style="width:'+Math.max(3,frac*100).toFixed(0)+'%;background:'+
       (frac>=.9?'#5fcf8a':frac>=.6?'#8bbf6a':frac>=.3?'#e0a96d':'#ef7a68')+'"></i></div>'+
       '<em>'+pt.v+'/'+pt.m+'</em></div>';
  }
  h+='</div>';
  h+='<div class="note">'+g.parts.map(function(x){return esc(x.k)+' '+esc(x.n);}).join(' · ')+'</div>';

  h+='<div class="kv"><span class="k">'+T('Konum / iplik')+'</span><span class="v m">'+num(g.start)+'–'+
     num(g.start+g.proto.length-1)+' · '+(g.strand>0?'+':'−')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Kesim noktası')+'</span><span class="v m">'+num(g.cut)+'</span></div>';
  var fe=featureAt(g.cut-1);
  if(fe) h+='<div class="kv"><span class="k">Feature</span><span class="v">'+esc(fe)+'</span></div>';
  if(g.warn.length) h+='<div class="note">'+T('Uyarılar')+': '+esc(g.warn.join(', '))+'</div>';

  h+='<h3 class="sub">'+T('Klonlama oligoları')+'</h3>';
  h+='<div class="note">'+T('lentiCRISPRv2 / pX330 tipi BsmBI–BbsI vektörler için yapışkan uçlu çift.')+'</div>';
  var p=g.proto, core=(p[0]==='G'?p.slice(1):p);
  h+=oligoRow('F','CACCG'+core, (p[0]==='G'?T('5′ G protospacer\'in kendisi'):T('5′ G U6 için eklendi')));
  h+=oligoRow('R','AAAC'+rc(core)+'C', T('yapışkan uç'));

  h+='<h3 class="sub">'+T('Plazmit içi özgüllük')+'</h3>';
  h+='<div class="kv"><span class="k">'+T('Özgüllük')+'</span><span class="v"><b class="'+
     (sp.spec>=80?'good':sp.spec>=50?'warn':'bad')+'">'+sp.spec+'/100</b> · '+
     sp.off.length+' '+T('ek eşleşme')+'</span></div>';
  if(!sp.off.length) h+='<div class="note">'+T('Bu plazmitte başka eşleşme yok.')+'</div>';
  for(var k=0;k<Math.min(sp.off.length,8);k++){
    var o=sp.off[k];
    h+='<div class="bhit" onclick="gotoSel('+(o.start+1)+','+o.len+')"><b>'+
       (o.strand>0?'→':'←')+' '+num(o.start+1)+'–'+num(o.end+1)+'</b>'+
       '<span>'+o.len+' bp · '+o.mm+' '+T('uyumsuzluk')+" · 3′ "+o.tail3+'/8 · '+
       T('risk')+' '+o.risk+'</span></div>';
  }
  h+='<div class="note">'+T('Yalnızca açık plazmit tarandı. Genom geneli için aşağıdaki araçlardan birini kullanın — skor da onların eğitilmiş modellerinden gelir.')+'</div>';
  h+='<div class="btnrow">'+
     '<button class="btn sec" onclick="toCrispor(this,'+i+')">CRISPOR</button>'+
     '<button class="btn sec" onclick="toChopchop(this,'+i+')">CHOPCHOP</button></div>';
  h+='<button class="btn sec" onclick="guideToFeature('+i+')">'+T('Feature olarak ekle')+'</button>';
  h+='<button class="btn sec" onclick="gotoSel('+g.start+','+g.proto.length+')">'+T('Dizide göster')+'</button>';
  openSheet(h);
}
/* genom-geneli araçlara aktarım: hedef bölgeyi panoya kopyala, siteyi aç */
function crisporSeq(i){
  var g=window.__GUIDES[i];
  var reg=CR.region;
  if(reg){
    var a=Math.max(1,reg[0]-20), b=Math.min(P.len,reg[1]+20);
    if(b-a+1<=2000) return P.seq.slice(a-1,b);
  }
  /* bölge yoksa ya da çok büyükse rehberin çevresinden 300 bp */
  var c=g.start, lo=Math.max(1,c-140), hi=Math.min(P.len,c+160);
  return P.seq.slice(lo-1,hi);
}
function toCrispor(btn,i){
  copy(crisporSeq(i),btn,T('Kopyalandı — yapıştırın'));
  setTimeout(function(){ window.open('https://crispor.gi.ucsc.edu/','_blank'); },350);
}
function toChopchop(btn,i){
  copy(crisporSeq(i),btn,T('Kopyalandı — yapıştırın'));
  setTimeout(function(){ window.open('https://chopchop.cbu.uib.no/','_blank'); },350);
}
function guideToFeature(i){
  var g=window.__GUIDES[i]; if(!g)return;
  addFeature('sgRNA '+num(g.start),'misc_feature',g.strand,g.start,g.start+g.proto.length-1,
             'PAM '+g.pam+' · '+T('kesim')+' '+num(g.cut));
  closeSheet(); setTab('feat');
}

/* ===================== Klonlama =====================
   Uç uyumu kuralı: bir kesimin üst-iplik çıkıntı dizisi X = seq[min(top,bot)+1 .. max(top,bot)].
   İki uç, X dizileri aynı VE çıkıntı yönü (5′/3′/küt) aynı ise bağlanır.      */
function enzOverhang(name){
  var site=ENZ[name], L=site.length;
  var top=CUTOFF[name]!==undefined?CUTOFF[name]:Math.floor(L/2);
  var bot=CUTBOT[name]!==undefined?CUTBOT[name]:(L-top);
  return {top:top,bot:bot,n:bot-top,
          type:bot>top?'5':(bot<top?'3':'blunt')};
}
/* bir dizide bir enzimin kesimleri: üst ve alt iplik konumları (1-tabanlı, "sonrasından") */
function cutsOn(seq,circular,name){
  var site=ENZ[name]; if(!site) return [];
  var L=seq.length, o=enzOverhang(name), SL=site.length;
  var pad=Math.max(16,SL+16);
  var hay=circular?seq+seq.slice(0,pad):seq;
  var out=[],m,re=new RegExp(iupacRe(site),'g');
  function add(t,b,st){
    if(t<1&&!circular) return;
    if(!circular&&(t>=L||b>=L||t<1||b<1)) return;
    var tt=circular?((t-1)%L+L)%L+1:t, bb=circular?((b-1)%L+L)%L+1:b;
    /* ovn: işaretli çıkıntı uzunluğu — normalize edilmemiş farktan, sarmadan etkilenmesin */
    out.push({enz:name,top:tt,bot:bb,type:o.type,strand:st,ovn:b-t});
  }
  while((m=re.exec(hay))!==null){
    if(m.index<L) add(m.index+o.top,m.index+o.bot,1);
    re.lastIndex=m.index+1;
  }
  if(site!==rc(site)){
    var re2=new RegExp(iupacRe(rc(site)),'g'),m2;
    while((m2=re2.exec(hay))!==null){
      /* ters iplikte: üst-iplik kesimi SL−bot, alt-iplik kesimi SL−top kadar içeride */
      if(m2.index<L) add(m2.index+SL-o.bot, m2.index+SL-o.top, -1);
      re2.lastIndex=m2.index+1;
    }
  }
  out.sort(function(a,b){return a.top-b.top;});
  var u=[]; for(var i=0;i<out.length;i++) if(i===0||out[i].top!==out[i-1].top) u.push(out[i]);
  return u;
}
/* çıkıntı dizisi (üst iplik, 5'→3') */
function ovSeq(seq,cut){
  var L=seq.length, n=cut.ovn;
  if(n===undefined) n=cut.bot-cut.top;
  if(!n) return '';
  /* 5′ çıkıntıda üst kesimden, 3′ çıkıntıda alt kesimden |n| baz ileri (sarmalı) */
  var start=(n>0?cut.top:cut.bot), k=Math.abs(n), s='';
  for(var i=0;i<k;i++) s+=seq[(start+i)%L];
  return s;
}
/* parçalara ayır: her parçanın sol ve sağ ucu {enz,ov,type} */
function cutFragments(seq,circular,names){
  var L=seq.length, cuts=[],i;
  for(i=0;i<names.length;i++) cuts=cuts.concat(cutsOn(seq,circular,names[i]));
  cuts.sort(function(a,b){return a.top-b.top;});
  var uq=[]; for(i=0;i<cuts.length;i++) if(i===0||cuts[i].top!==cuts[i-1].top) uq.push(cuts[i]);
  cuts=uq;
  if(!cuts.length) return {frags:[],cuts:[]};
  var frags=[];
  function mk(c1,c2){
    /* c1'den sonraki üst-iplik tabanından c2'nin üst-iplik tabanına kadar */
    var a=c1.top, b=c2.top, body='';
    var n=(b-a+L)%L; if(n===0) n=L;
    for(var k=0;k<n;k++) body+=seq[(a+k)%L];
    return {seq:body, start:(a%L)+1, end:((b-1)%L)+1, len:n,
            left:{enz:c1.enz, ov:ovSeq(seq,c1), type:c1.type},
            right:{enz:c2.enz, ov:ovSeq(seq,c2), type:c2.type}};
  }
  if(circular){
    for(i=0;i<cuts.length;i++) frags.push(mk(cuts[i],cuts[(i+1)%cuts.length]));
  } else {
    var head={seq:seq.slice(0,cuts[0].top), start:1, end:cuts[0].top, len:cuts[0].top,
              left:{enz:null,ov:'',type:'blunt',raw:true},
              right:{enz:cuts[0].enz, ov:ovSeq(seq,cuts[0]), type:cuts[0].type}};
    if(head.len>0) frags.push(head);
    for(i=0;i<cuts.length-1;i++) frags.push(mk(cuts[i],cuts[i+1]));
    var last=cuts[cuts.length-1];
    var tail={seq:seq.slice(last.top), start:last.top+1, end:L, len:L-last.top,
              left:{enz:last.enz, ov:ovSeq(seq,last), type:last.type},
              right:{enz:null,ov:'',type:'blunt',raw:true}};
    if(tail.len>0) frags.push(tail);
  }
  return {frags:frags, cuts:cuts};
}
/* iki uç bağlanır mı? A'nın sağ ucu, B'nin sol ucu */
function endsFit(right,left){
  if(!right||!left) return false;
  if(right.raw||left.raw) return false;
  if(right.type==='blunt'&&left.type==='blunt') return true;
  return right.type===left.type && right.ov===left.ov && right.ov.length>0;
}
/* parçaları birleştir: sıralı liste -> dairesel ya da lineer ürün */
function ligate(parts,circular){
  /* parts: [{seq,left,right,name}] sırayla */
  var i, out='', warn=[];
  for(i=0;i<parts.length;i++){
    out+=parts[i].seq;
    var nxt=parts[(i+1)%parts.length];
    if(i<parts.length-1||circular){
      if(!endsFit(parts[i].right,nxt.left))
        warn.push((parts[i].name||('#'+(i+1)))+' → '+(nxt.name||('#'+(i+2))));
    }
  }
  return {seq:out, len:out.length, circular:!!circular, bad:warn};
}
/* bir parçayı ters çevir (uçlar da yer değiştirir) */
function flipFrag(f){
  function fl(e){
    if(!e) return e;
    return {enz:e.enz, type:e.type, raw:e.raw,
            ov:e.ov?rc(e.ov):''};
  }
  return {seq:rc(f.seq), len:f.len, name:f.name,
          left:fl(f.right), right:fl(f.left), flipped:!f.flipped,
          start:f.start, end:f.end, src:f.src};
}

/* ---- Gibson / HiFi: uçlardaki örtüşmelerden birleştir ---- */
function gibson(frags,minOv,circular){
  minOv=minOv||15;
  var n=frags.length, used=[], order=[], ovs=[];
  function overlap(a,b){            /* a'nın 3' ucu ile b'nin 5' ucu */
    var max=Math.min(80,a.length-1,b.length-1);
    for(var k=max;k>=minOv;k--)
      if(a.slice(a.length-k)===b.slice(0,k)) return k;
    return 0;
  }
  /* tüm yönlerde eşleşme ara: her parça düz ya da ters olabilir */
  var cand=[];
  for(var i=0;i<n;i++){ cand.push({i:i,rev:false,s:frags[i]}); cand.push({i:i,rev:true,s:rc(frags[i])}); }
  /* açgözlü zincir: en uzun örtüşmeyi izle */
  var startIdx=0;
  var chain=[cand[0]], usedI={0:1};
  while(chain.length<n){
    var last=chain[chain.length-1], best=null,bk=0;
    for(var c=0;c<cand.length;c++){
      if(usedI[cand[c].i]) continue;
      var k=overlap(last.s,cand[c].s);
      if(k>bk){ bk=k; best=cand[c]; }
    }
    if(!best) break;
    chain.push(best); usedI[best.i]=1; ovs.push(bk);
  }
  if(chain.length<n) return {ok:false, reason:'overlap', placed:chain.length, total:n};
  var closeK=circular?overlap(chain[chain.length-1].s,chain[0].s):0;
  if(circular&&!closeK) return {ok:false, reason:'circle', placed:n, total:n};
  /* birleştir: örtüşmeleri bir kez yaz */
  var out=chain[0].s;
  for(var q=1;q<chain.length;q++) out+=chain[q].s.slice(ovs[q-1]);
  if(circular&&closeK) out=out.slice(0,out.length-closeK);
  return {ok:true, seq:out, len:out.length, circular:!!circular,
          order:chain.map(function(c){return {i:c.i,rev:c.rev};}),
          seqs:chain.map(function(c){return c.s;}),
          overlaps:ovs.concat(circular?[closeK]:[])};
}