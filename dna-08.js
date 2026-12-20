
function genBuild(seq,a,b,chr,str,name,sp){
  var feats=[], g=GEN.gene;
  if(g&&g.seq_region_name===chr){
    var gs=gLocal(g.start,a,b,str), ge=gLocal(g.end,a,b,str);
    if(str<0){ var t=gs; gs=ge; ge=t; }
    if(ge>=1&&gs<=seq.length)
      feats.push({name:g.display_name||g.id, type:'gene', strand:(g.strand===str?1:-1),
                  start:Math.max(1,gs), end:Math.min(seq.length,ge),
                  qual:{note:'Ensembl '+g.id}});
    var txs=g.Transcript||[], cur=txs[0];
    for(var i=0;i<txs.length;i++) if(txs[i].id===GEN.tx) cur=txs[i];
    if(cur&&cur.Exon){
      var ex=cur.Exon.slice().sort(function(x,y){return x.start-y.start;});
      if(str<0) ex.reverse();
      for(var k=0;k<ex.length;k++){
        var es=gLocal(ex[k].start,a,b,str), ee=gLocal(ex[k].end,a,b,str);
        if(str<0){ var t2=es; es=ee; ee=t2; }
        if(ee<1||es>seq.length) continue;
        feats.push({name:T('ekzon')+' '+(k+1), type:'exon', strand:1,
                    start:Math.max(1,es), end:Math.min(seq.length,ee),
                    qual:{note:ex[k].id}});
      }
    }
  }
  var nm=(name||('chr'+chr+':'+a+'-'+b));
  load({name:nm, seq:seq, circular:false, features:feats, noAuto:feats.length>0,
        source:'Ensembl '+sp[2]+' · chr'+chr+':'+num(a)+'-'+num(b)+(str<0?' ('+T('eksi iplik')+')':''),
        genome:{sp:sp[0], ens:sp[4], asm:sp[2], ucsc:sp[3], chr:chr, start:a, end:b, strand:str}});
}

/* ===================== Tezgâh hesaplayıcıları =====================
   Nükleik asit kütleleri IDT'nin kullandığı baz kütleleriyle; dizi verilirse
   tam bileşimden, verilmezse ortalamadan hesaplanır.                         */
var CALC={tab:'conc', kind:'ds', vessel:'6', rotor:8.4};
var CALCTABS=[['conc','ng ↔ pmol'],['lig','ligasyon'],['dil','seyreltme'],
              ['mol','molarite'],['cells','hücre'],['spin','g ↔ rpm'],['abx','antibiyotik']];
var VESSELS=[['96','96 kuyu',0.32],['48','48 kuyu',0.95],['24','24 kuyu',1.9],
             ['12','12 kuyu',3.8],['6','6 kuyu',9.6],['p35','35 mm',8.0],
             ['p60','60 mm',21],['p100','100 mm',56.7],['p150','150 mm',152],
             ['t25','T25',25],['t75','T75',75],['t175','T175',175]];
/* ad, stok mg/mL, çözücü, bakteri µg/mL, memeli µg/mL (seçim) */
var ABX=[['Ampisilin',100,'su',100,0],['Karbenisilin',50,'su',50,0],
         ['Kanamisin',50,'su',50,0],['Kloramfenikol',25,'etanol',25,0],
         ['Tetrasiklin',10,'70% etanol',10,0],['Spektinomisin',50,'su',50,0],
         ['Gentamisin',10,'su',10,0],['Streptomisin',50,'su',50,0],
         ['Puromisin',10,'su',0,2],['Blastisidin',10,'su',0,8],
         ['Higromisin B',50,'su',0,200],['G418 (neomisin)',50,'su',0,600],
         ['Zeosin',100,'su',0,200]];
function dsMW(bp){ return bp*617.96+36.04; }
function ssMW(s){
  if(!s) return 0;
  var w={A:313.21,T:304.2,C:289.18,G:329.21}, t=0;
  for(var i=0;i<s.length;i++) t+=w[s[i]]||308.9;
  return t-61.96;
}
function rnaMW(s){
  if(!s) return 0;
  var w={A:329.21,U:306.17,T:306.17,C:305.18,G:345.21}, t=0;
  for(var i=0;i<s.length;i++) t+=w[s[i]]||321.5;
  return t-61.96;
}
/* seçili bölge ya da açık plazmit, hangisi varsa */
function calcSeed(){
  if(SEL&&P&&SEL.b>SEL.a) return {len:SEL.b-SEL.a, seq:P.seq.slice(SEL.a,SEL.b), src:T('seçili bölge')};
  if(P) return {len:P.len, seq:null, src:P.name};
  return {len:1000, seq:null, src:null};
}
/* son klonlamadan insert uzunluğu */
function lastInsertLen(){
  if(CL&&CL.insSeq) return CL.insSeq.replace(/[^ACGTacgt]/g,'').length;
  return 0;
}
function showCalc(t){
  navTo('showCalc',[t]);
  if(t) CALC.tab=t;
  var h='<h2>'+T('Hesaplayıcılar')+'</h2>';
  h+='<div class="chips scrollx">'+CALCTABS.map(function(x){
      return '<button class="chip'+(CALC.tab===x[0]?' on':'')+
        '" onclick="showCalc(\''+x[0]+'\')">'+T(x[1])+'</button>';}).join('')+'</div>';
  var sd=calcSeed();
  if(CALC.tab==='conc'){
    h+='<div class="seg sm">'+[['ds',T('çift iplik')],['ss',T('oligo (ssDNA)')],['rna','RNA']]
       .map(function(x){return '<button class="'+(CALC.kind===x[0]?'on':'')+
         '" onclick="CALC.kind=\''+x[0]+'\';showCalc()">'+x[1]+'</button>';}).join('')+'</div>';
    if(CALC.kind==='ds'){
      h+='<div class="note">'+T('Ortalama 617,96 Da/bp (serbest asit), uçlar için +36 Da. NEB gibi hesaplayıcılar sodyum tuzu için 650 Da/bp alır; sonuçlar ~%5 ayrışır.')+'</div>';
      h+='<label class="fl">'+T('Uzunluk (bp)')+(sd.src?' · '+esc(trunc(sd.src,22)):'')+'</label>'+
         '<input class="inp" id="cbp" type="number" value="'+sd.len+'" oninput="calcConc()">';
    } else {
      h+='<div class="note">'+T('Diziyi yapıştırırsanız tam bileşimden hesaplanır; boş bırakırsanız ortalama baz kütlesi kullanılır.')+'</div>';
      h+='<label class="fl">'+T('Dizi (isteğe bağlı)')+'</label>'+
         '<input class="inp m" id="cseq" value="'+esc(sd.seq&&sd.len<=120?sd.seq:'')+
         '" autocapitalize="characters" autocorrect="off" spellcheck="false" oninput="calcConc()">';
      h+='<label class="fl">'+T('Uzunluk (nt)')+'</label><input class="inp" id="cbp" type="number" value="'+
         (sd.seq&&sd.len<=120?sd.len:20)+'" oninput="calcConc()">';
    }
    h+='<div class="row2"><div><label class="fl">'+T('Kütle (ng)')+'</label>'+
       '<input class="inp" id="cng" type="number" value="100" oninput="calcConc()"></div>'+
       '<div><label class="fl">'+T('Hacim (µL)')+'</label>'+
       '<input class="inp" id="cul" type="number" value="20" oninput="calcConc()"></div></div>';
    h+='<div id="cout" class="calcout"></div>';
  } else if(CALC.tab==='lig'){
    var il=lastInsertLen();
    h+='<div class="note">'+T('Vektör:insert molar oranından gereken insert kütlesi.')+
       (il?' <b>'+T('İnsert uzunluğu son klonlamadan alındı.')+'</b>':'')+'</div>';
    h+='<div class="row2"><div><label class="fl">'+T('Vektör (bp)')+'</label>'+
       '<input class="inp" id="lvb" type="number" value="'+(P?P.len:5000)+'" oninput="calcLig()"></div>'+
       '<div><label class="fl">'+T('Vektör (ng)')+'</label><input class="inp" id="lvn" type="number" value="50" oninput="calcLig()"></div></div>';
    h+='<div class="row2"><div><label class="fl">'+T('İnsert (bp)')+'</label>'+
       '<input class="inp" id="lib" type="number" value="'+(il||1000)+'" oninput="calcLig()"></div>'+
       '<div><label class="fl">'+T('Oran (insert:vektör)')+'</label>'+
       '<input class="inp" id="lr" type="number" step="0.5" value="3" oninput="calcLig()"></div></div>';
    h+='<div class="chips">'+[1,2,3,5,7].map(function(r){
        return '<button class="chip" onclick="document.getElementById(\'lr\').value='+r+';calcLig()">'+
               r+':1</button>';}).join('')+'</div>';
    h+='<div id="lout" class="calcout"></div>';
  } else if(CALC.tab==='dil'){
    h+='<div class="note">C₁V₁ = C₂V₂ — '+T('birimler kendi aralarında tutarlı olsun.')+'</div>';
    h+='<div class="row2"><div><label class="fl">C₁ ('+T('stok')+')</label><input class="inp" id="d1" type="number" value="100" oninput="calcDil()"></div>'+
       '<div><label class="fl">C₂ ('+T('hedef')+')</label><input class="inp" id="d2" type="number" value="10" oninput="calcDil()"></div></div>';
    h+='<div class="row2"><div><label class="fl">V₂ ('+T('son hacim')+')</label><input class="inp" id="d3" type="number" value="50" oninput="calcDil()"></div>'+
       '<div><label class="fl">'+T('Seri adım sayısı')+'</label><input class="inp" id="d4" type="number" value="0" oninput="calcDil()"></div></div>';
    h+='<div id="dout" class="calcout"></div>';
  } else if(CALC.tab==='mol'){
    h+='<div class="note">'+T('Herhangi bir reaktif için molarite ↔ kütle. MA = molekül ağırlığı (g/mol).')+'</div>';
    h+='<div class="row2"><div><label class="fl">'+T('MA (g/mol)')+'</label>'+
       '<input class="inp" id="mw" type="number" value="58.44" oninput="calcMol()"></div>'+
       '<div><label class="fl">'+T('Hacim (mL)')+'</label><input class="inp" id="mv" type="number" value="100" oninput="calcMol()"></div></div>';
    h+='<div class="row2"><div><label class="fl">'+T('Derişim')+'</label>'+
       '<input class="inp" id="mc" type="number" value="1" oninput="calcMol()"></div>'+
       '<div><label class="fl">'+T('Birim')+'</label><select class="inp" id="mu" onchange="calcMol()">'+
       '<option value="1">M</option><option value="0.001">mM</option>'+
       '<option value="0.000001">µM</option></select></div></div>';
    h+='<div class="chips">'+[['NaCl',58.44],['Tris',121.14],['EDTA·2Na·2H₂O',372.24],
        ['HEPES',238.3],['MgCl₂·6H₂O',203.3],['KCl',74.55],['Glisin',75.07],
        ['DTT',154.25],['SDS',288.37],['Sükroz',342.3]].map(function(x){
        return '<button class="chip" onclick="document.getElementById(\'mw\').value='+x[1]+
               ';calcMol()">'+x[0]+'</button>';}).join('')+'</div>';
    h+='<div id="mout" class="calcout"></div>';
  } else if(CALC.tab==='cells'){
    h+='<h3 class="sub">'+T('Memeli hücre ekimi')+'</h3>';
    h+='<label class="fl">'+T('Kap')+'</label><select class="inp" id="vsl" onchange="calcCells()">'+
       VESSELS.map(function(v){return '<option value="'+v[2]+'"'+(CALC.vessel===v[0]?' selected':'')+
         '>'+T(v[1])+' — '+v[2]+' cm²</option>';}).join('')+'</select>';
    h+='<div class="row2"><div><label class="fl">'+T('Kuyu sayısı')+'</label>'+
       '<input class="inp" id="vn" type="number" value="6" oninput="calcCells()"></div>'+
       '<div><label class="fl">'+T('Yoğunluk (hücre/cm²)')+'</label>'+
       '<input class="inp" id="vd" type="number" value="25000" oninput="calcCells()"></div></div>';
    h+='<label class="fl">'+T('Süspansiyon (hücre/mL — hemositometreden)')+'</label>'+
       '<input class="inp" id="vs" type="number" value="500000" oninput="calcCells()">';
    h+='<div id="vout" class="calcout"></div>';
    h+='<h3 class="sub">'+T('Bakteri kültürü')+'</h3>';
    h+='<div class="row2"><div><label class="fl">OD₆₀₀</label>'+
       '<input class="inp" id="od" type="number" step="0.05" value="0.5" oninput="calcCells()"></div>'+
       '<div><label class="fl">'+T('Hacim (mL)')+'</label>'+
       '<input class="inp" id="odv" type="number" value="5" oninput="calcCells()"></div></div>';
    h+='<div id="odout" class="calcout"></div>';
  } else if(CALC.tab==='spin'){
    h+='<div class="note">RCF = 1,118 × 10⁻⁵ × r(cm) × rpm²</div>';
    h+='<label class="fl">'+T('Rotor yarıçapı (cm)')+'</label>'+
       '<input class="inp" id="rr" type="number" step="0.1" value="'+CALC.rotor+'" oninput="calcSpin()">';
    h+='<div class="chips">'+[['Eppendorf 5424 (FA-45-24-11)',8.4],['Eppendorf 5418',8.0],
        ['5810R · A-4-81 (plaka)',18.7],['5810R · F-34-6-38',15.3],[''+T('mikrosantrifüj, tipik'),8.5]]
        .map(function(x){return '<button class="chip" onclick="document.getElementById(\'rr\').value='+
        x[1]+';calcSpin()">'+esc(x[0])+'</button>';}).join('')+'</div>';
    h+='<div class="row2"><div><label class="fl">rpm</label>'+
       '<input class="inp" id="srpm" type="number" value="13000" oninput="calcSpin(1)"></div>'+
       '<div><label class="fl">× g (RCF)</label>'+
       '<input class="inp" id="srcf" type="number" value="" oninput="calcSpin(2)"></div></div>';
    h+='<div id="sout" class="calcout"></div>';
    h+='<div class="note sm">'+T('Cihaz etiketlerindeki yarıçap genelde r-max; r-av kullanırsanız sonuç daha düşük çıkar. Hangisi olduğunu rotorun el kitabından doğrulayın.')+'</div>';
  } else if(CALC.tab==='abx'){
    h+='<div class="note">'+T('Besiyerine eklenecek stok hacmi. Stok derişimleri yaygın kullanılan değerlerdir, kendi stoğunuzu girin.')+'</div>';
    h+='<label class="fl">'+T('Besiyeri hacmi (mL)')+'</label>'+
       '<input class="inp" id="amv" type="number" value="50" oninput="calcAbx()">';
    h+='<div id="aout" class="calcout"></div>';
  }
  openSheet(h);
  if(CALC.tab==='conc') calcConc(); else if(CALC.tab==='lig') calcLig();
  else if(CALC.tab==='dil') calcDil(); else if(CALC.tab==='mol') calcMol();
  else if(CALC.tab==='cells') calcCells(); else if(CALC.tab==='spin') calcSpin(1);
  else if(CALC.tab==='abx') calcAbx();
}
function gv(id){ var e=document.getElementById(id); return e?parseFloat(e.value)||0:0; }
function kvr(k,v,b){ return '<div class="kv"><span class="k">'+k+'</span><span class="v">'+
  (b?'<b>'+v+'</b>':v)+'</span></div>'; }
function calcConc(){
  var o=document.getElementById('cout'); if(!o)return;
  var ng=gv('cng'), ul=gv('cul'), mw=0, n=gv('cbp'), lbl='bp';
  if(CALC.kind==='ds'){ mw=dsMW(n); }
  else {
    lbl='nt';
    var e=document.getElementById('cseq');
    var s=e?String(e.value).toUpperCase().replace(/[^ACGTU]/g,''):'';
    if(s){ n=s.length; var ib=document.getElementById('cbp'); if(ib&&+ib.value!==n) ib.value=n; }
    mw=s?(CALC.kind==='rna'?rnaMW(s):ssMW(s))
        :(CALC.kind==='rna'?n*321.5-61.96:n*308.9-61.96);
  }
  if(!n||!ng||!mw){ o.innerHTML=''; return; }
  var pmol=(ng*1e-9)/mw*1e12;
  var h=kvr(T('Madde miktarı'),pmol.toFixed(3)+' pmol',1);
  h+=kvr(T('Molekül ağırlığı'),(mw>1e5?(mw/1e6).toFixed(3)+' MDa':Math.round(mw)+' Da')+
       ' · '+num(n)+' '+lbl);
  h+=kvr(T('Kopya sayısı'),(pmol*6.022e11).toExponential(2));
  if(ul){
    h+=kvr(T('Derişim'),(pmol/ul*1000).toFixed(1)+' nM · '+(ng/ul).toFixed(1)+' ng/µL',1);
    h+=kvr(T('1 µM için'),(mw*ul*1e-3).toFixed(0)+' ng '+T('gerekir'));
  }
  o.innerHTML=h;
}
function calcLig(){
  var vb=gv('lvb'), vn=gv('lvn'), ib=gv('lib'), r=gv('lr');
  var o=document.getElementById('lout'); if(!o)return;
  if(!vb||!vn||!ib){ o.innerHTML=''; return; }
  var need=vn*(ib/vb)*r;
  var vpmol=(vn*1e-9)/dsMW(vb)*1e12, ipmol=vpmol*r;
  o.innerHTML=kvr(T('Gereken insert'),need.toFixed(1)+' ng',1)+
    kvr(T('Molar miktar'),vpmol.toFixed(3)+' pmol '+T('vektör')+' · '+ipmol.toFixed(3)+' pmol '+T('insert'))+
    '<div class="note">'+T('20 µL reaksiyonda tipik olarak 50–100 ng vektör kullanılır; 3:1 oran yapışkan uçlar için iyi bir başlangıçtır.')+'</div>';
}
function calcDil(){
  var c1=gv('d1'), c2=gv('d2'), v2=gv('d3'), ns=Math.round(gv('d4'));
  var o=document.getElementById('dout'); if(!o)return;
  if(!c1||!c2||!v2||c2>c1){ o.innerHTML='<div class="note">'+T('C₂, C₁\'den küçük olmalı.')+'</div>'; return; }
  var v1=c2*v2/c1;
  var h=kvr(T('Stoktan al'),v1.toFixed(2),1)+kvr(T('Üzerine ekle'),(v2-v1).toFixed(2))+
        kvr(T('Seyreltme katı'),'1:'+(c1/c2).toFixed(1));
  if(ns>0){
    var f=c1/c2, step=v2/f;
    h+='<div class="note">'+T('Her adımda')+' <b>'+step.toFixed(2)+'</b> '+T('önceki tüpten')+
       ', <b>'+(v2-step).toFixed(2)+'</b> '+T('seyreltici')+' — '+T('her tüp 1:')+f.toFixed(1)+'</div>';
    var rows='', c=c1;
    for(var i=0;i<=ns&&i<12;i++){ rows+=kvr(T('Tüp')+' '+i,(i?c.toPrecision(3):c1.toPrecision(3))); c=c/f; }
    h+=rows;
  }
  o.innerHTML=h;
}
function calcMol(){
  var mw=gv('mw'), v=gv('mv'), c=gv('mc');
  var ue=document.getElementById('mu'), u=ue?parseFloat(ue.value):1;
  var o=document.getElementById('mout'); if(!o)return;
  if(!mw||!v||!c){ o.innerHTML=''; return; }
  var g=mw*c*u*(v/1000);
  var gs=g<0.1?(g*1000).toFixed(1)+' mg'
               :String(+g.toFixed(4)).replace('.',LANG==='en'?'.':',')+' g';
  o.innerHTML=kvr(T('Tartılacak'),gs,1)+
    kvr('% w/v',(g/(v/1000)/10).toFixed(3)+' %')+
    kvr(T('Toplam madde'),(c*u*v/1000*1000).toPrecision(4)+' mmol');
}
function calcCells(){
  var a=gv('vsl'), n=gv('vn'), d=gv('vd'), s=gv('vs');
  var o=document.getElementById('vout');
  if(o&&a&&n&&d){
    var per=a*d, tot=per*n*1.1;
    var h=kvr(T('Kuyu başına'),num(Math.round(per))+' '+T('hücre'),1)+
          kvr(T('Toplam (%10 fazlasıyla)'),num(Math.round(tot))+' '+T('hücre'));
    if(s) h+=kvr(T('Süspansiyondan al'),(tot/s*1000).toFixed(0)+' µL',1);
    o.innerHTML=h;
  } else if(o) o.innerHTML='';
  var od=gv('od'), odv=gv('odv'), o2=document.getElementById('odout');
  if(o2&&od){
    var cm=od*8e8;
    o2.innerHTML=kvr(T('Yaklaşık yoğunluk'),cm.toExponential(2)+' '+T('hücre/mL'),1)+
      (odv?kvr(T('Kültürdeki toplam'),(cm*odv).toExponential(2)+' '+T('hücre')):'')+
      '<div class="note sm">'+T('OD₆₀₀ 1,0 ≈ 8×10⁸ E. coli/mL kabulüyle. Suş, cihaz ve küvet yoluna göre değişir ve ancak OD 0,6–0,8\'e kadar doğrusaldır — kendi cihazınızla bir kere kalibre edin.')+'</div>';
  } else if(o2) o2.innerHTML='';
}
function calcSpin(from){
  var r=gv('rr'), o=document.getElementById('sout');
  var er=document.getElementById('srpm'), ec=document.getElementById('srcf');
  if(!r||!o||!er||!ec) return;
  CALC.rotor=r;
  var k=1.118e-5*r;
  if(from===2){ var rcf=parseFloat(ec.value)||0; if(rcf) er.value=Math.round(Math.sqrt(rcf/k)); }
  else { var rpm=parseFloat(er.value)||0; ec.value=Math.round(k*rpm*rpm); }
  var rpm2=parseFloat(er.value)||0;
  o.innerHTML=kvr(T('Bu rotorda'),num(Math.round(rpm2))+' rpm = '+num(Math.round(k*rpm2*rpm2))+' × g',1);
}
function calcAbx(){
  var v=gv('amv'), o=document.getElementById('aout'); if(!o)return;
  var h='';
  for(var i=0;i<ABX.length;i++){
    var a=ABX[i], w=a[3]||a[4], host=a[3]?T('bakteri'):T('memeli');
    var ul=(w/1000)*v/a[1]*1000;
    h+='<div class="frag"><b>'+(ul<1000?ul.toFixed(1)+' µL':(ul/1000).toFixed(2)+' mL')+'</b>'+
       '<span>'+T(a[0])+' · '+w+' µg/mL · '+host+'</span>'+
       '<em>'+T('stok')+' '+a[1]+' mg/mL · '+T(a[2])+'</em></div>';
  }
  o.innerHTML=h+'<div class="note sm">'+
    T('Memeli seçim derişimleri hücre hattına göre çok değişir — her yeni hat için öldürme eğrisi çıkarın.')+'</div>';
}

/* ===================== Proteinden geri çeviri ===================== */
function showRevTranslate(){
  navTo('showRevTranslate',[]);
  var h='<h2>'+T('Proteinden DNA')+'</h2>';
  h+='<div class="note">'+T('Aminoasit dizisini yapıştırın; seçtiğiniz organizma/doku tablosuna göre kodon dizisi üretilir.')+'</div>';
  h+='<label class="fl">'+T('Protein (tek harf)')+'</label>'+
     '<textarea id="rtBox" autocapitalize="off" autocorrect="off" spellcheck="false" '+
     'placeholder="MVSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSKLSKDPNEKRDHMVLLEFVTAAGITLGMDELYK"></textarea>';
  h+='<label class="fl">'+T('Organizma / doku')+'</label>'+orgSelect('rtOrg',ORG);
  h+='<label class="fl">'+T('Yöntem')+'</label><div class="seg sm">'+
     [['max',T('en sık kodon')],['natural',T('doğal dağılım')],['auto',T('çok parametreli')]]
     .map(function(x){return '<button class="'+(RT_MODE===x[0]?'on':'')+
       '" onclick="RT_MODE=\''+x[0]+'\';showRevTranslate()">'+x[1]+'</button>';}).join('')+'</div>';
  h+='<label class="fl">'+T('Ekler')+'</label>';
  h+='<label class="chk"><input type="checkbox" id="rtStart"'+(RT_START?' checked':'')+'> '+T('başa ATG ekle')+'</label>';
  h+='<label class="chk"><input type="checkbox" id="rtStop"'+(RT_STOP?' checked':'')+'> '+T('sona durdurma kodonu ekle')+'</label>';
  h+='<button class="btn" onclick="runRevTranslate()">'+T('Diziyi üret')+'</button>';
  if(RT_OUT){
    h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v"><b>'+num(RT_OUT.length)+' bp</b> · '+
       num(RT_OUT.length/3)+' '+T('kodon')+'</span></div>';
    h+='<div class="kv"><span class="k">GC / CAI</span><span class="v">'+gcPct(RT_OUT).toFixed(1)+'% · '+
       caiOf(RT_OUT,RT_ORG).toFixed(3)+'</span></div>';
    h+='<div class="pcode sm">'+RT_OUT+'</div>';
    h+='<button class="btn sec" onclick="copy(RT_OUT,this,T(\'Kopyalandı ✓\'))">'+T('Diziyi kopyala')+'</button>';
    h+='<button class="btn sec" onclick="loadRevTranslate()">'+T('Yeni dizi olarak aç')+'</button>';
  }
  openSheet(h);
  var sel=document.getElementById('rtOrg');
  if(sel) sel.addEventListener('change',function(){ RT_ORG=this.value; });
}
var RT_MODE='auto', RT_OUT=null, RT_ORG=null, RT_START=false, RT_STOP=true;
function runRevTranslate(){
  var aa=(document.getElementById('rtBox').value||'').toUpperCase().replace(/[^A-Z*]/g,'');
  if(aa.length<3){ sheetError(T('En az 3 aminoasit girin.')); return; }
  RT_ORG=document.getElementById('rtOrg').value;
  RT_START=document.getElementById('rtStart').checked;
  RT_STOP=document.getElementById('rtStop').checked;
  aa=aa.replace(/\*+$/,'');
  if(RT_START&&aa[0]!=='M') aa='M'+aa;
  /* her aminoasit için kodon seç, sonra optimizasyon motorundan geçir */
  var dna='';
  for(var i=0;i<aa.length;i++){
    var c=bestCodon(aa[i],RT_ORG);
    if(!c){ sheetError(T('Tanınmayan aminoasit')+': '+aa[i]); return; }
    dna+=c;
  }
  if(RT_MODE!=='max'){
    try{ dna=optimizeCDS(dna,RT_ORG,RT_MODE,{}).seq; }catch(e){}
  }
  if(RT_STOP) dna+='TGA';
  RT_OUT=dna;
  showRevTranslate();
}
function loadRevTranslate(){
  if(!RT_OUT) return;
  load({name:T('geri çevrilmiş CDS'),seq:RT_OUT,circular:false,
        features:[{name:'CDS',type:'CDS',strand:1,start:1,end:RT_OUT.length}],
        noAuto:true,source:T('geri çeviri')+' · '+(CUT[RT_ORG]?CUT[RT_ORG].n:'')});
  closeSheet();
}


/* ===================== gRNA sekmesi =====================
   Tasarlanan rehberler P.features içinde saklanır; böylece dizide ve
   haritada da görünürler. Oligo üretimi uygulamanın kendi GVEC
   omurga tablosunu ve gSpacerFix denetimlerini kullanır.                  */
function isGuide(f){ return !!(f&&f.grna); }
function guidesOf(){
  var o=[],i;
  if(!P) return o;
  for(i=0;i<P.features.length;i++) if(isGuide(P.features[i])) o.push(P.features[i]);
  o.sort(function(a,b){return a.start-b.start;});
  return o;
}
var GORD={vec:'pX330/pX459', gfix:'prepend', f5:'', r5:'', raw:0};
/* nihai spacer: 5′ G kuralına göre */
function gUse(sp){
  var fx=gSpacerFix(sp);
  if(GORD.gfix==='none'||fx.g!=='addG') return {use:fx.sp, changed:'', fx:fx};
  if(GORD.gfix==='replace') return {use:fx.altSwap, changed:'replace', fx:fx};
  return {use:fx.alt, changed:'prepend', fx:fx};
}
/* bir rehberin sipariş oligoları */
function guideOligos(f){
  var u=gUse(f.grna.proto);
  if(GORD.raw) return {F:u.use, R:rc(u.use), use:u.use, changed:u.changed, fx:u.fx, vn:T('uçsuz')};
  var V=GVEC[GORD.vec]||GVEC['pX330/pX459'];
  var fo=GORD.f5||V.fo, ro=GORD.r5||V.ro;
  var head=/G$/.test(fo)?fo.slice(0,-1):fo;      /* CACCG → CACC + spacer */
  return {F:head+u.use, R:ro+rc(u.use), use:u.use, changed:u.changed, fx:u.fx,
          vn:V.n, enz:V.enz, note:V.note};
}
function renderGuides(){
  var p=document.getElementById('p-grna');
  if(!p) return;
  if(!P){ p.innerHTML=emptyMsg(); return; }
  var gs=guidesOf();
  var h='<div class="sechead">'+gs.length+' gRNA</div>';
  if(!gs.length){
    h+='<div class="empty">'+T('Bu dizide kayıtlı gRNA yok.')+'<br><br>'+
       T('Dizide bir bölge seçip aşağıdan tarayın; beğendiğiniz rehberi listeye ekleyin.')+'</div>';
  } else {
    h+='<div class="list">';
    gs.forEach(function(f){
      var o=guideOligos(f), idx=P.features.indexOf(f);
      h+='<div class="row"><div class="swatch" style="background:'+colFor(f)+'"></div>'+
         '<div class="main"><div class="nm">'+esc(f.name)+
         (o.changed?' <i class="tag">5′G '+T(o.changed==='prepend'?'eklendi':'değiştirildi')+'</i>':'')+
         '</div>'+
         '<div class="meta m">'+esc(f.grna.proto)+' <i style="color:var(--fg3)">'+esc(f.grna.pam)+'</i></div>'+
         '<div class="meta">'+num(f.start)+'–'+num(f.end)+' · '+T(f.strand===-1?'ters':'düz')+
         (f.grna.enzName?' · '+esc(f.grna.enzName):'')+'</div>'+
         '<div class="meta m">F '+esc(o.F)+'</div><div class="meta m">R '+esc(o.R)+'</div>'+
         (function(){
           var w=o.fx.warn.filter(function(x){ return !/G ile başlamıyor|does not begin with G/.test(x); });
           return w.length?'<div class="meta" style="color:var(--warn)">'+esc(w[0])+'</div>':'';
         })()+
         '<div class="btnrow"><button class="chip" onclick="gRename('+idx+')">'+T('ad')+'</button>'+
         '<button class="chip" onclick="copy('+JSON.stringify(o.F+'\n'+o.R).replace(/"/g,'&quot;')+
         ',this,\''+T('kopyalandı')+'\')">'+T('kopyala')+'</button>'+
         '<button class="chip" onclick="gDel('+idx+')">'+T('sil')+'</button></div></div>'+
         '<div class="rt">'+(f.grna.score!=null?'<b>'+f.grna.score+'</b><br>'+T('skor'):'')+
         (function(){
           var o2=f.grna.off;
           if(o2==null) return '';
           if(typeof o2==='number') return '<br>'+T('özgüllük')+' '+o2;
           if(o2.perfect) return '<br><i class="tag bad">'+o2.perfect+' '+T('tam eşleşme')+'</i>';
           if(o2.n) return '<br><i class="tag warn">'+o2.n+' '+T('riskli')+'</i>';
           return '<br><i class="tag ok">'+T('plazmitte temiz')+'</i>';
         })()+'</div></div>';
    });
    h+='</div>';
    h+=gOrderBox();
  }
  h+='<div style="padding:0 14px 20px">';
  h+='<button class="btn" onclick="showGuideScan()">'+T('gRNA tara')+'</button>';
  if(gs.length) h+='<button class="btn sec" onclick="gExport()">'+T('Siparişe aktar')+'</button>';
  h+='</div>';
  p.innerHTML=h;
}
function gOrderBox(){
  var h='<div style="padding:0 14px"><div class="tailbox"><div class="th">'+T('Sipariş uçları')+'</div>';
  h+='<select class="inp sm" onchange="gSetVec(this.value)">';
  for(var k in GVEC) if(GVEC.hasOwnProperty(k))
    h+='<option value="'+esc(k)+'"'+(!GORD.raw&&GORD.vec===k?' selected':'')+'>'+esc(GVEC[k].n)+'</option>';
  h+='<option value="__raw"'+(GORD.raw?' selected':'')+'>'+T('uçsuz (yalnız spacer)')+'</option></select>';
  if(!GORD.raw){
    var V=GVEC[GORD.vec]||GVEC['pX330/pX459'];
    h+='<div class="note sm">'+esc(V.note)+'</div>';
    h+='<div class="row2"><div><label class="fl">'+T('İleri 5′')+'</label>'+
       '<input class="inp sm" value="'+esc(GORD.f5||V.fo)+'" oninput="GORD.f5=this.value.toUpperCase();renderGuides()"></div>'+
       '<div><label class="fl">'+T('Geri 5′')+'</label>'+
       '<input class="inp sm" value="'+esc(GORD.r5||V.ro)+'" oninput="GORD.r5=this.value.toUpperCase();renderGuides()"></div></div>';
  }
  h+='<label class="fl">'+T('5′ G (U6 başlangıcı)')+'</label>'+
     '<div class="seg sm">'+[['prepend',T('ekle (21 nt)')],['replace',T('ilk bazı değiştir')],
       ['none',T('dokunma')]].map(function(x){
       return '<button class="'+(GORD.gfix===x[0]?'on':'')+'" onclick="GORD.gfix=\''+x[0]+
         '\';renderGuides()">'+x[1]+'</button>'; }).join('')+'</div>';
  h+='<div class="note sm">'+T('U6 promotörü transkripsiyona G ile başlar. Spacer G ile başlamıyorsa eklenen G hedefle eşleşmez; 21 nt spacer çoğu bağlamda tolere edilir, ilk bazı değiştirmek ise bir uyumsuzluk yaratır.')+'</div>';
  return h+'</div></div>';
}
function gSetVec(k){
  if(k==='__raw'){ GORD.raw=1; }
  else { GORD.raw=0; GORD.vec=k; GORD.f5=''; GORD.r5=''; }
  renderGuides();
}
function gName(g,i){ return 'sg'+(i+1)+'_'+num(g.start); }
function addGuide(g,E,name){
  if(!P) return null;
  var L=E.len||g.proto.length;
  var a=g.start, b=g.start+L-1;
  if(b>P.len&&P.circular) b=((b-1)%P.len)+1;
  snapshot();
  var f={name:name||gName(g,guidesOf().length), type:'misc_RNA',
         start:a, end:b, strand:g.strand, parts:[[a,Math.max(a,b)]],
         color:'#c678dd', origin:'grna',
         grna:{proto:g.proto, pam:g.pam, enz:E.key||'', enzName:E.n||'',
               score:(g.score!=null?Math.round(g.score):null),
               off:(g.off?{spec:g.off.spec,
                           n:g.off.risky.length,
                           perfect:g.off.off.filter(function(h){return h.mm===0;}).length}:null)},
         desc:(E.n||'')+' · '+g.pam};
  P.features.push(f);
  hist(T('gRNA eklendi'), f.name+' · '+f.grna.proto);
  renderAll(); save();
  return f;
}
function gDel(idx){
  var f=P.features[idx]; if(!isGuide(f)) return;
  snapshot(); P.features.splice(idx,1);
  renderAll(); save(); renderGuides();
}
function gRename(idx){
  var f=P.features[idx]; if(!isGuide(f)) return;
  var v=prompt(T('gRNA adı'),f.name);
  if(v==null) return;
  snapshot(); f.name=String(v).slice(0,40)||f.name;
  renderAll(); save(); renderGuides();
}
function gExport(){
  var gs=guidesOf();
  if(!gs.length) return;
  var L=[],V=GORD.raw?null:(GVEC[GORD.vec]||GVEC['pX330/pX459']);
  L.push(T('Omurga')+': '+(V?V.n+' ('+V.enz+')':T('uçsuz')));
  L.push(T('5′ G')+': '+T({prepend:'ekle (21 nt)',replace:'ilk bazı değiştir',none:'dokunma'}[GORD.gfix]));
  L.push('');
  L.push('Name,Sequence,Scale,Purification');
  gs.forEach(function(f){
    var o=guideOligos(f);
    L.push(f.name+'_F,'+o.F+',25nm,STD');
    L.push(f.name+'_R,'+o.R+',25nm,STD');
  });
  L.push('');
  L.push(T("Tavlama: her oligodan 1 µL (100 µM) + 1 µL 10× T4 ligasyon tamponu + 6,5 µL su + 0,5 µL T4 PNK; 37 °C 30 dk, 95 °C 5 dk, 5 °C/dk ile 25 °C'ye."));
  dlText(L.join('\n'),(P.name||'guides').replace(/[^\w .-]/g,'_')+'_gRNA.csv');
  hist(T('gRNA siparişi'), gs.length+' '+T('rehber'));
}

/* --- gRNA tarayıcı: bölgedeki rehberleri listele, seçileni kaydet --- */
var GSCAN={enz:'SpCas9'};
function showGuideScan(){
  navTo('showGuideScan',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var reg=(SEL&&SEL.b>SEL.a)?[SEL.a+1,SEL.b]:null;
  var h='<h2>'+T('gRNA tara')+'</h2>';
  h+='<label class="fl">'+T('Nükleaz')+'</label><select class="inp" onchange="GSCAN.enz=this.value;showGuideScan()">';
  for(var k in PAMS) if(PAMS.hasOwnProperty(k))
    h+='<option value="'+k+'"'+(GSCAN.enz===k?' selected':'')+'>'+esc(PAMS[k].n)+'</option>';
  h+='</select>';
  var E=PAMS[GSCAN.enz]||PAMS.SpCas9;
  if(PAMNOTE[E.tier]) h+='<div class="note warn">'+esc(PAMNOTE[E.tier])+'</div>';
  h+='<div class="kv"><span class="k">'+T('Bölge')+'</span><span class="v m">'+
     (reg?num(reg[0])+'–'+num(reg[1]):T('tüm dizi'))+'</span></div>';
  if(!reg) h+='<div class="note">'+T('Dizide bir bölge seçerseniz yalnız oraya düşen rehberler listelenir.')+'</div>';
  var span=reg?(reg[1]-reg[0]+1):P.len;
  if(span>6000){ h+='<div class="err">'+T('Bölge çok büyük — en fazla 6 kb.')+'</div>'; openSheet(h); return; }
  var R=findGuides(P.seq,P.circular,GSCAN.enz,reg);
  for(var i=0;i<R.guides.length;i++){
    var gg=R.guides[i];
    gg.off=guideSpecificity(gg,P.seq,P.circular,R.cfg);
  }
  R.guides.sort(function(a,b){ return b.score-a.score; });
  window.__GSC={g:R.guides,E:R.cfg,key:GSCAN.enz};
  h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+R.guides.length+' '+T('rehber')+'</span></div>';
  if(!R.guides.length) h+='<div class="note">'+T('Bu bölgede bu PAM için rehber yok.')+'</div>';
  var have={};
  guidesOf().forEach(function(f){ have[f.grna.proto]=1; });
  for(i=0;i<Math.min(R.guides.length,30);i++){
    var g=R.guides[i];
    h+='<div class="guide"><code>'+esc(g.proto)+'<i>'+esc(g.pam)+'</i></code>'+
       '<div class="gmeta"><b class="'+(g.score>=80?'good':g.score>=60?'warn':'bad')+'">'+
       g.score+'/100</b> <span>'+num(g.start)+' · '+T(g.strand===-1?'ters':'düz')+
       (g.off?' · '+T('özgüllük')+' '+g.off.spec+(g.off.risky.length?' · '+g.off.risky.length+' '+T('riskli')+'':''):'')+'</span>'+
       (have[g.proto]?'<em class="tag">'+T('eklendi')+'</em>':
        '<button class="chip" onclick="gAddFromScan('+i+')">+ '+T('listeye ekle')+'</button>')+
       '</div></div>';
  }
  openSheet(h);
}
function gAddFromScan(i){
  var S=window.__GSC; if(!S||!S.g[i]) return;
  var E=S.E; E.key=S.key;
  addGuide(S.g[i],E);
  showGuideScan();
}

/* ===================== CRISPR sgRNA tasarımı =====================
   PAM tarama + basit kalite skoru + plazmid içi off-target.
   Skor, yayımlanmış bir on-target modeli (Doench/Rule Set 2) DEĞİLDİR;
   yaygın tasarım kurallarının (GC, poliT, kendi kendine tamamlayıcılık,
   uç nükleotidler) bir özetidir.                                            */
var PAMS={
  'SpCas9':{pam:'NGG', len:20, side:3, cut:17, tier:1, n:'SpCas9 · NGG'},
  'SpG':{pam:'NGN', len:20, side:3, cut:17, tier:2, n:'SpG / SpCas9-NG · NGN'},
  'SpRY':{pam:'NRN', len:20, side:3, cut:17, tier:3, n:'SpRY · NRN (tercih edilen)'},
  'SpRY-NYN':{pam:'NYN', len:20, side:3, cut:17, tier:4, n:'SpRY · NYN (NRN\'in ~yarısı kadar aktif)'},
  'SaCas9':{pam:'NNGRRT', len:21, side:3, cut:18, tier:2, n:'SaCas9 · NNGRRT'},
  'SaCas9-KKH':{pam:'NNNRRT', len:21, side:3, cut:18, tier:2, n:'SaCas9-KKH · NNNRRT'},
  'Cas12a':{pam:'TTTV', len:23, side:5, cut:18, tier:2, n:'Cas12a/Cpf1 · TTTV'}
};
/* PAM sınıfına göre uyarı metni */
var PAMNOTE={
  1:'',
  2:T('Genişletilmiş PAM — yabanıl tip SpCas9 ile çalışmaz, SpG/SpCas9-NG ya da ilgili ortolog gerekir.'),
  3:T('SpRY gerektirir. NRN, SpRY\'ın tercih ettiği sınıftır. Genişletilmiş PAM tanıması nedeniyle off-target riski için literatür bölünmüş: Walton 2020 yabanıl tipe benzer düzeyler bildiriyor, sonraki çalışmalar artış görüp HF1 sürümünü öneriyor.'),
  4:T('SpRY gerektirir ve NYN, NRN\'e kıyasla ortalama ~%50 aktiviteyle çalışır — yalnızca başka seçenek yoksa.')
};
function pamRe(p){ return new RegExp(iupacRe(p),'g'); }

function findGuides(seq,circular,enzKey,region){
  var E=PAMS[enzKey]||PAMS.SpCas9, L=seq.length;
  var pad=Math.max(40,E.len+10);
  var hay=circular?seq+seq.slice(0,pad):seq;
  var out=[];
  function add(start,strand,prot,pam){
    if(!/^[ACGT]+$/.test(prot)||!/^[ACGT]+$/.test(pam)) return;
    var s1=((start%L)+L)%L;
    out.push({start:s1+1,strand:strand,proto:prot,pam:pam});
  }
  var re=pamRe(E.pam),m;
  while((m=re.exec(hay))!==null){
    var pi=m.index;
    if(pi<L){
      if(E.side===3){                      /* PAM protospacer'ın 3' ucunda */
        var ps=pi-E.len;
        if(ps>=0) add(ps, 1, hay.substr(ps,E.len), m[0]);
      } else {                             /* Cas12a: PAM 5' ucunda */
        var ps2=pi+m[0].length;
        if(ps2+E.len<=hay.length) add(ps2, 1, hay.substr(ps2,E.len), m[0]);
      }
    }
    re.lastIndex=pi+1;
  }
  var rev=rc(hay), RL=rev.length;
  var re2=pamRe(E.pam),m2;
  while((m2=re2.exec(rev))!==null){
    var qi=m2.index;
    var top;
    if(E.side===3){
      var qs=qi-E.len;
      if(qs>=0){
        top=RL-(qs+E.len);                 /* rev koordinatı → üst iplik başlangıcı */
        if(top<L) add(top, -1, rev.substr(qs,E.len), m2[0]);
      }
    } else {
      var qs2=qi+m2[0].length;
      if(qs2+E.len<=RL){
        top=RL-(qs2+E.len);
        if(top<L) add(top, -1, rev.substr(qs2,E.len), m2[0]);
      }
    }
    re2.lastIndex=qi+1;
  }
  if(region){
    out=out.filter(function(g){
      var a=g.start, b=g.start+E.len-1;
      return a>=region[0]&&b<=region[1];
    });
  }
  /* skorla */
  for(var i=0;i<out.length;i++) scoreGuide(out[i],E);
  out.sort(function(a,b){return b.score-a.score;});
  return {guides:out, cfg:E};
}
/* ---- sgRNA skorlaması ----
   Bu yayımlanmış bir on-target modeli (Doench Rule Set 2 / CRISPRscan vb.) DEĞİLDİR;
   bunlar eğitilmiş modellerdir ve burada yeniden üretilemez. Aşağıdaki skor,
   tasarım kılavuzlarında yaygın kabul gören altı ölçütün ağırlıklı toplamıdır ve
   her bileşeni arayüzde ayrı ayrı gösterilir.                                    */
function scoreGuide(g,E){
  var p=g.proto, n=p.length, parts=[], warn=[];
  function add(key,got,max,note){ parts.push({k:key,v:Math.round(got),m:max,n:note}); }

  /* 1. GC içeriği — 50% tepe, 25%/80% sınırlarında sıfır (25 puan) */
  var gc=gcPct(p), gcp;
  if(gc<25||gc>80) gcp=0;
  else gcp=25*(1-Math.abs(gc-50)/30);
  gcp=Math.max(0,gcp);
  add('GC',gcp,25,gc.toFixed(0)+'%');
  if(gc<30||gc>75) warn.push(gc<30?T('GC düşük'):T('GC yüksek'));

  /* 2. Pol III terminatörü (20 puan) */
  var tp=20, tn=T('yok');
  if(/TTTTT/.test(p)){ tp=0; tn='TTTTT'; warn.push('poli-T (TTTTT)'); }
  else if(/TTTT/.test(p)){ tp=4; tn='TTTT'; warn.push('poli-T'); }
  else if(/TTT/.test(p)){ tp=14; tn='TTT'; }
  add('poli-T',tp,20,tn);

  /* 3. Homopolimer / tekrar (15 puan) */
  var run=maxRunOf(p), rp=run<=3?15:(run===4?9:(run===5?4:0));
  add(T('tekrar'),rp,15,run+'×');
  if(run>=5) warn.push(run+'× '+T('tekrar'));

  /* 4. Kendi ikincil yapısı (20 puan) */
  var dg=0;
  try{ var f=foldDNA(p); dg=f.dg; }catch(e){}
  var sp=dg>=-2?20:Math.max(0,20*(1-(-dg-2)/6));
  add('ΔG',sp,20,dg.toFixed(1)+' kcal/mol');
  if(dg<-4) warn.push(T('saç tokası'));

  /* 5. Çekirdek (PAM'e komşu 8 nt) GC dengesi (10 puan) */
  var seed=E.side===3?p.slice(-8):p.slice(0,8);
  var sgc=gcPct(seed);
  var sgp=(sgc>=25&&sgc<=75)?10:Math.max(0,10-Math.abs(sgc-50)/5);
  add(T('çekirdek GC'),sgp,10,sgc.toFixed(0)+'%');

  /* 6. PAM'e komşu son nükleotid: G tercih edilir (10 puan) */
  var last=E.side===3?p[n-1]:p[0];
  var lp=last==='G'?10:(last==='C'?4:6);
  add(T('PAM komşusu'),lp,10,last);

  var total=0,maxT=0;
  for(var i=0;i<parts.length;i++){ total+=parts[i].v; maxT+=parts[i].m; }
  g.gc=gc; g.warn=warn; g.dg=dg; g.parts=parts; g.seedGC=sgc;
  g.score=Math.max(0,Math.min(100,Math.round(total*100/maxT)));

  /* kesim noktası (üst iplik koordinatı) */
  if(E.side===3)
    g.cut = g.strand===1 ? g.start+E.cut-1 : g.start+(E.len-E.cut)+1;
  else
    g.cut = g.strand===1 ? g.start+E.cut-1 : g.start+(E.len-E.cut)+1;
  return g;
}

/* ---- plazmit içi özgüllük ----
   Hsu ve ark. 2013: Cas9 uyumsuzluklara konuma bağlı tolerans gösterir; PAM'e
   yakın (çekirdek) uyumsuzluklar kesimi çok daha güçlü engeller. Aşağıdaki
   ağırlıklandırma bu niteliksel bulguya dayanır, MIT skorunun kendisi değildir. */
function offRisk(g,hit,E){
  /* hit.mm: uyumsuzluk sayısı; konumları bilmiyorsak sayıya göre kabaca değerlendir */
  if(hit.full) return 100;
  var r=100;
  r-= hit.mm*22;
  if(hit.tail3>=8) r+=15;            /* PAM'e komşu 8 nt tam oturuyorsa risk artar */
  else if(hit.tail3>=6) r+=6;
  else r-=20;
  if(hit.len<16) r-=25;
  return Math.max(0,Math.min(100,Math.round(r)));
}
function guideSpecificity(g,seq,circular,E){
  var o=guideOffTargets(g,seq,circular,E);
  var worst=0, risky=[];
  for(var i=0;i<o.off.length;i++){
    var r=offRisk(g,o.off[i],E);
    o.off[i].risk=r;
    if(r>worst) worst=r;
    if(r>=35) risky.push(o.off[i]);
  }
  o.off.sort(function(a,b){return b.risk-a.risk;});
  return {off:o.off, risky:risky, spec:Math.max(0,100-worst), seed:o.seed};
}

/* plazmid içi off-target: seed bölgesi (PAM'e komşu 12 nt) eşleşmeleri */
function guideOffTargets(g,seq,circular,E){
  var seed = E.side===3 ? g.proto.slice(-12) : g.proto.slice(0,12);
  var hits=blastSeq(g.proto,seq,{circular:circular,minLen:12,maxMm:5,max:12,seed:10});
  var off=[], onPos=g.start-1;
  for(var i=0;i<hits.length;i++){
    var h=hits[i];
    /* hedefin kendisi: aynı konum ve aynı iplik */
    if(h.strand===g.strand && Math.abs(h.start-onPos)<3) continue;
    if(h.len>=15&&h.mm<=4) off.push(h);
  }
  return {seed:seed, off:off};
}

/* ===================== Base editör gRNA tasarımı =====================
   Konumlandırma: protospacer'ın 5′ ucu (PAM'den uzak) = 1, PAM = 21–23.
   Pencereler yayımlanmış ölçümlerden: BE4/BE4max C→T 4–8 (Koblan 2018),
   ABE7.10 A→G 4–7, ABE8e ~4–8, dar varyantlar (YE1) 5–6 (Komor/Gaudelli dizisi).
   Bağlam: rAPOBEC1 TC'yi tercih eder, GC'yi hoş görmez — verim notu olarak gösterilir. */
var BEDITORS={
  'BE4max'      :{k:'C',to:'T',w:[4,8], pam:'NGG',   len:20,tier:1,n:'BE4max · CBE · C→T'},
  'YE1-BE4'     :{k:'C',to:'T',w:[5,6], pam:'NGG',   len:20,tier:1,n:'YE1-BE4 · dar pencere'},
  'evoAPOBEC'   :{k:'C',to:'T',w:[4,9], pam:'NGG',   len:20,tier:1,n:'evoAPOBEC1-BE4 · geniş'},
  'ABE7.10'     :{k:'A',to:'G',w:[4,7], pam:'NGG',   len:20,tier:1,n:'ABE7.10 · ABE · A→G'},
  'ABE8e'       :{k:'A',to:'G',w:[4,8], pam:'NGG',   len:20,tier:1,n:'ABE8e · daha etkin, daha çok bystander'},
  'BE4-NG'      :{k:'C',to:'T',w:[4,8], pam:'NGN',   len:20,tier:2,n:'BE4 + SpG / SpCas9-NG · NGN'},
  'ABE8e-NG'    :{k:'A',to:'G',w:[4,8], pam:'NGN',   len:20,tier:2,n:'ABE8e + SpG / SpCas9-NG · NGN'},
  'BE4-SaKKH'   :{k:'C',to:'T',w:[3,12],pam:'NNNRRT',len:21,tier:2,n:'BE4 + SaCas9-KKH · NNNRRT'},
  'BE4-SpRY'    :{k:'C',to:'T',w:[4,8], pam:'NRN',   len:20,tier:3,n:'BE4 + SpRY · NRN'},
  'ABE8e-SpRY'  :{k:'A',to:'G',w:[4,8], pam:'NRN',   len:20,tier:3,n:'ABE8e + SpRY · NRN'},
  'BE4-SpRY-Y'  :{k:'C',to:'T',w:[4,8], pam:'NYN',   len:20,tier:4,n:'BE4 + SpRY · NYN (düşük aktivite)'},
  'ABE8e-SpRY-Y':{k:'A',to:'G',w:[4,8], pam:'NYN',   len:20,tier:4,n:'ABE8e + SpRY · NYN (düşük aktivite)'}
};
/* protospacer konumu p (1..len) → plazmit koordinatı (1-tabanlı) */
function protoPos(g,p,len){
  return g.strand===1 ? g.start+p-1 : g.start+len-p;
}
function baseEditScan(seq,circular,key,region){
  var E=BEDITORS[key]||BEDITORS.BE4max;
  var cfg={pam:E.pam,len:E.len,side:3,cut:17};
  PAMS.__be=cfg;
  var R=findGuides(seq,circular,'__be',region);
  delete PAMS.__be;
  var out=[];
  for(var i=0;i<R.guides.length;i++){
    var g=R.guides[i], p=g.proto, hits=[], bys=[];
    for(var q=1;q<=p.length;q++){
      if(p[q-1]!==E.k) continue;
      var inw=(q>=E.w[0]&&q<=E.w[1]);
      var rec={pos:q, gpos:protoPos(g,q,E.len), ctx:(q>1?p[q-2]:'-'),
               peak:(q>=5&&q<=7)};
      if(inw) hits.push(rec); else if(q<=E.w[1]+2&&q>=E.w[0]-1) bys.push(rec);
    }
    if(!hits.length) continue;
    g.edits=hits; g.near=bys; g.ed=E; g.editor=key;
    out.push(g);
  }
  return {guides:out, cfg:E};
}
/* bir düzenlemenin protein sonucu */
function editConsequence(gpos,strand,from,to){
  /* plazmit üzerindeki gpos bazı; guide ters iplikteyse değişim artı iplikte tümleyicidir */
  var plusFrom=strand===1?from:comp(from), plusTo=strand===1?to:comp(to);
  var cur=P.seq[(gpos-1+P.len)%P.len];
  if(cur!==plusFrom) return null;
  var out={pos:gpos, from:plusFrom, to:plusTo, feat:null, aa:null};
  for(var i=0;i<P.features.length;i++){
    var f=P.features[i];
    if(f.type!=='CDS') continue;
    var L=f.end-f.start+1;
    if(L%3!==0) continue;
    var off;
    if(f.strand===1){ if(gpos<f.start||gpos>f.end) continue; off=gpos-f.start; }
    else { if(gpos<f.start||gpos>f.end) continue; off=f.end-gpos; }
    var ci=Math.floor(off/3), ri=off%3;
    var cdsSeq=P.seq.slice(f.start-1,f.end);
    if(f.strand===-1) cdsSeq=rc(cdsSeq);
    var cod=cdsSeq.substr(ci*3,3);
    if(cod.length<3) continue;
    var nb=(f.strand===1)?plusTo:comp(plusTo);
    var ncod=cod.substr(0,ri)+nb+cod.substr(ri+1);
    out.feat=f.name; out.codon=cod; out.ncodon=ncod;
    out.aa=(CODON[cod]||'?')+(ci+1)+(CODON[ncod]||'?');
    out.silent=(CODON[cod]===CODON[ncod]);
    out.stop=(CODON[ncod]==='*');
    break;
  }
  return out;
}
function showBaseEdit(){
  navTo('showBaseEdit',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var reg=BE.region||(SEL&&SEL.b>SEL.a?[SEL.a+1,SEL.b]:null);
  var h='<h2>'+T('Base editör')+'</h2>';
  h+='<label class="fl">'+T('Düzenlenecek nükleotid konumu')+'</label>'+
     '<div class="inrow"><input class="inp" id="bePos" type="number" min="1" max="'+P.len+
     '" placeholder="'+T('ör.')+' '+num(Math.min(P.len,1800))+'" value="'+(BE.pos||'')+'">'+
     '<button class="btn" style="margin:0" onclick="goBePos()">'+T('Öner')+'</button></div>';
  h+='<div class="note">'+T('Konum girip Öner\'e basınca o bazı değiştirebilen editörler ve rehberleri listelenir. Aşağısı bölge taramasıdır.')+'</div>';
  h+='<button class="btn sec" onclick="showOligoPrompt()">'+T('Kendi rehberimi değerlendir')+'</button>';
  h+='<label class="fl">'+T('Editör')+'</label><select class="inp" id="beSel">';
  for(var k in BEDITORS) if(BEDITORS.hasOwnProperty(k))
    h+='<option value="'+k+'"'+(BE.enz===k?' selected':'')+'>'+esc(BEDITORS[k].n)+'</option>';
  h+='</select>';
  var E=BEDITORS[BE.enz]||BEDITORS.BE4max;
  h+='<div class="note">'+E.k+'→'+E.to+' · '+T('pencere')+' '+E.w[0]+'–'+E.w[1]+
     ' · PAM '+E.pam+' · '+T('konum 1 = protospacer 5′ ucu, PAM 21–23')+'</div>';
  h+='<div class="kv"><span class="k">'+T('Bölge')+'</span><span class="v m">'+
     (reg?num(reg[0])+'–'+num(reg[1]):T('tüm dizi'))+'</span></div>';
  if(!reg) h+='<div class="note">'+T('Dizide bir bölge seçin — tüm plazmit çok fazla sonuç verir.')+'</div>';
  var span=reg?(reg[1]-reg[0]+1):P.len;
  if(span>4000){ h+='<div class="err">'+T('Bölge çok büyük — en fazla 4 kb.')+'</div>'; openSheet(h); return; }
  var R=baseEditScan(P.seq,P.circular,BE.enz||'BE4max',reg);
  /* sırala: tek hedef + tepe konumu önde */
  R.guides.sort(function(a,b){
    var sa=(a.edits.length===1?2:0)+(a.edits.some(function(x){return x.peak;})?1:0);
    var sb=(b.edits.length===1?2:0)+(b.edits.some(function(x){return x.peak;})?1:0);
    if(sb!==sa) return sb-sa;
    return b.score-a.score;
  });
  h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+R.guides.length+' '+T('rehber')+'</span></div>';
  window.__BEG=R.guides;
  for(var i=0;i<Math.min(R.guides.length,25);i++){
    var g=R.guides[i];
    h+='<div class="guide" onclick="showBaseGuide('+i+')">'+
       '<code>'+winMark(g,E)+'<i>'+g.pam+'</i></code>'+
       '<div class="gmeta"><b class="'+(g.edits.length===1?'good':g.edits.length===2?'warn':'bad')+'">'+
       g.edits.length+'</b><span>'+(g.strand>0?'→':'←')+' '+num(g.start)+
       ' · '+T('pencerede')+' '+g.edits.map(function(x){return E.k+x.pos;}).join(',')+
       ' · '+T('skor')+' '+g.score+'</span>';
    var cons=g.edits.map(function(x){ var c=editConsequence(x.gpos,g.strand,E.k,E.to); 
      return c&&c.aa?c.aa:null; }).filter(Boolean);
    if(cons.length) h+='<em>'+esc(cons.join(', '))+'</em>';
    h+='</div></div>';
  }
  if(!R.guides.length) h+='<div class="empty">'+T('Pencerede düzenlenebilir baz bulunamadı.')+'</div>';
  h+='<div class="note">'+T('Soldaki sayı pencereye düşen hedef baz sayısıdır — 1 ise saf ürün beklenir, fazlası bystander demektir. Pencere köşeli parantezle gösterilir.')+'</div>';
  openSheet(h);
  var sel=document.getElementById('beSel');
  if(sel) sel.addEventListener('change',function(){ BE.enz=this.value; showBaseEdit(); });
}
/* protospacer'ı pencere işaretli göster */
function winMark(g,E){
  var p=g.proto, o='';
  for(var i=0;i<p.length;i++){
    var q=i+1, inw=(q>=E.w[0]&&q<=E.w[1]);
    if(q===E.w[0]) o+='[';
    o+=(inw&&p[i]===E.k)?'<b class="hit">'+p[i]+'</b>':p[i];
    if(q===E.w[1]) o+=']';
  }
  return o;
}
function gAddFromBE(i){
  var g=window.__BEG&&window.__BEG[i]; if(!g) return;
  var E=g.ed||{};
  addGuide(g,{len:(E.len||g.proto.length), n:E.n||'', key:E.key||''});
  setTab('grna'); closeSheet();
}
function showBaseGuide(i){
  navTo('showBaseGuide',[i]);
  var g=window.__BEG[i]; if(!g) return;
  var E=g.ed;
  var h='<h2>'+T('Base editör rehberi')+'</h2>';
  h+='<button class="btn" onclick="gAddFromBE('+i+')">+ '+T('gRNA listesine ekle')+'</button>';
  h+='<div class="pcode">'+winMark(g,E)+'<span style="color:#e0a96d">'+g.pam+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Editör')+'</span><span class="v">'+esc(E.n)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Konum / iplik')+'</span><span class="v m">'+num(g.start)+'–'+
     num(g.start+E.len-1)+' · '+(g.strand>0?'+':'−')+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Tasarım skoru')+'</span><span class="v">'+g.score+'/100</span></div>';
  h+='<h3 class="sub">'+T('Beklenen düzenlemeler')+'</h3>';
  for(var k=0;k<g.edits.length;k++){
    var e=g.edits[k], c=editConsequence(e.gpos,g.strand,E.k,E.to);
    var ctxNote='';
    if(E.k==='C'){
      if(e.ctx==='T') ctxNote=T('TC — APOBEC1 için en iyi bağlam');
      else if(e.ctx==='G') ctxNote=T('GC — APOBEC1 için zayıf bağlam');
      else ctxNote=e.ctx+'C';
    }
    h+='<div class="frag"><b>'+E.k+e.pos+' → '+E.to+'</b>'+
       '<span>'+T('plazmit')+' '+num(e.gpos)+(e.peak?' · '+T('tepe bölge'):'')+'</span>'+
       '<em>'+(c&&c.aa?
          (esc(c.feat)+': '+c.codon+'→'+c.ncodon+' · <b class="'+(c.stop?'bad':c.silent?'good':'warn')+'">'+c.aa+'</b>'+
           (c.stop?' · '+T('durdurma kodonu'):c.silent?' · '+T('sessiz'):''))
          :T('kodlamayan bölge'))+
       (ctxNote?'<br>'+esc(ctxNote):'')+'</em></div>';
  }
  if(g.near.length){
    h+='<h3 class="sub">'+T('Pencere kenarı (düşük olasılıklı)')+'</h3>';
    for(k=0;k<g.near.length;k++)
      h+='<div class="note">'+E.k+g.near[k].pos+' · '+T('plazmit')+' '+num(g.near[k].gpos)+'</div>';
  }
  h+='<h3 class="sub">'+T('Klonlama oligoları')+'</h3>';
  var p=g.proto, core=(p[0]==='G'?p.slice(1):p);
  h+=oligoRow('F','CACCG'+core,(p[0]==='G'?T('5′ G protospacer\'in kendisi'):T('5′ G U6 için eklendi')));
  h+=oligoRow('R','AAAC'+rc(core)+'C',T('yapışkan uç'));
  h+='<div class="note">'+T('Base editörlerde kesim olmaz; nikaz ve deaminasyon penceresi esastır. Pencere sınırları yayımlanmış ortalamalardır, diziye göre kayabilir.')+'</div>';
  h+='<button class="btn sec" onclick="gotoSel('+g.start+','+E.len+')">'+T('Dizide göster')+'</button>';
  openSheet(h);
}

/* ===================== Prime editör (pegRNA) =====================
   Anzalone ve ark. tasarım akışı:
   • Nick, protospacer'ın 17/18. konumları arasında, PAM taşıyan iplikte.
   • PBS  = başlangıç allelinde, nick'in 5′ yanındaki p nükleotidin ters tümleyeni.
   • RTT  = istenen allelde, nick'in 3′ yanındaki r nükleotidin ters tümleyeni.
   • pegRNA 5′→3′: spacer – iskele – RTT – PBS.
   • RTT'nin 5′ ucu C olmamalı (son sentezlenen baz G olmasın).
   • PE3: karşı iplikte, peg nick'inden 40–90 nt uzakta ikinci bir nick.          */
var PEG_SCAF='GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC';

function pbsTm(s){ var t=tmNN(s,{na:50,conc:1000}); return t; }

function pegDesign(plus,circular,editA,editB,newSeq,opts){
  opts=opts||{};
  var L=plus.length, maxDist=opts.maxDist||26;
  var delta=newSeq.length-(editB-editA+1);
  var EP=plus.slice(0,editA-1)+newSeq+plus.slice(editB);     /* düzenlenmiş allel */
  /* nick adaylarını edit çevresinde ara */
  var lo=Math.max(1,editA-60), hi=Math.min(L,editB+60);
  PAMS.__pe={pam:(opts.pam||'NGG'),len:20,side:3,cut:17};
  var R=findGuides(plus,circular,'__pe',[lo,hi]);
  delete PAMS.__pe;
  var out=[];
  for(var i=0;i<R.guides.length;i++){
    var g=R.guides[i], rec=null;
    if(g.strand===1){
      var nick=g.start+16;                     /* bu bazdan sonra nick */
      if(nick>=editA) continue;                /* edit nick'in 3′ yanında olmalı */
      var dist=editA-nick;                     /* +1 = hemen nick'ten sonra */
      if(dist>maxDist) continue;
      rec={g:g,nick:nick,dist:dist,
           pbsOf:function(p){ return rc(plus.slice(nick-p,nick)); },
           rttOf:function(r){ return rc(EP.slice(nick,nick+r)); },
           homOf:function(r){ return r-(dist-1)-newSeq.length; }};
    } else {
      var nk=g.start+2;                        /* eksi iplikte nick: plus koord. start+3 ile start+2 arası;
                                                  nk, nick'in 3′ yanındaki ilk baz */
      if(editB>nk) continue;                   /* edit nick'in 3′ yanında (solda) olmalı */
      var d2=nk-editB+1;                       /* +1 = hemen nick'ten sonra */
      if(d2>maxDist) continue;
      var nkE=nk+delta;
      rec={g:g,nick:nk,dist:d2,
           pbsOf:function(p){ return plus.slice(nk,nk+p); },
           rttOf:function(r){ return EP.slice(nkE-r,nkE); },
           homOf:function(r){ return r-(d2-1)-newSeq.length; }};
    }
    if(!rec) continue;
    /* PBS: Tm ~37 °C hedefiyle 3 uzunluk */
    var pbsList=[];
    for(var p=8;p<=17;p++){
      var s=rec.pbsOf(p); if(!s||s.length<p) continue;
      pbsList.push({len:p,seq:s,tm:pbsTm(s),gc:gcPct(s)});
    }
    if(!pbsList.length) continue;
    pbsList.sort(function(a,b){return Math.abs(a.tm-37)-Math.abs(b.tm-37);});
    var pbsBest=pbsList.slice(0,3).sort(function(a,b){return a.len-b.len;});
    /* RTT: edit + en az 10 nt 3′ homoloji; kısa/orta/uzun */
    var need=rec.dist-1+newSeq.length;
    var rttList=[];
    for(var r=need+8;r<=Math.min(need+28,60);r++){
      var t=rec.rttOf(r); if(!t||t.length<r) continue;
      rttList.push({len:r,seq:t,hom:rec.homOf(r),badG:(t[0]==='C')});
    }
    if(!rttList.length) continue;
    var pick=[];
    [10,16,22].forEach(function(hw){
      var c=rttList.filter(function(x){return x.hom>=hw&&!x.badG;})[0]||
            rttList.filter(function(x){return x.hom>=hw;})[0];
      if(c&&pick.indexOf(c)<0) pick.push(c);
    });
    if(!pick.length) pick=[rttList[0]];
    out.push({g:g, nick:rec.nick, dist:rec.dist, pbs:pbsBest, rtt:pick,
              spacer:g.proto, strand:g.strand, score:g.score});
  }
  /* sırala: nick edite yakın + iyi skor */
  out.sort(function(a,b){
    if(a.dist!==b.dist) return a.dist-b.dist;
    return b.score-a.score;
  });
  return {pegs:out, edited:EP, delta:delta};
}
/* PE3 / PE3b nicking rehberleri */
function pe3Guides(plus,circular,pegNick,pegStrand,EP,editA,editB,newLen,pam){
  PAMS.__pe3={pam:pam||'NGG',len:20,side:3,cut:17};
  var L=plus.length;
  var lo=Math.max(1,pegNick-120), hi=Math.min(L,pegNick+120);
  var R=findGuides(plus,circular,'__pe3',[lo,hi]);
  var Re=findGuides(EP,false,'__pe3',null);
  delete PAMS.__pe3;
  var out=[];
  for(var i=0;i<R.guides.length;i++){
    var g=R.guides[i];
    if(g.strand===pegStrand) continue;                 /* karşı iplikte olmalı */
    var n2=(g.strand===1)?g.start+16:g.start+2;
    var d=Math.abs(n2-pegNick);
    if(d<35||d>95) continue;
    /* PE3b: spacer yalnızca düzenlenmiş allelde eşleşiyorsa */
    var pe3b=false;
    if(g.start>=editA-25&&g.start<=editB+25){
      var inOrig=plus.indexOf(g.proto)>=0||plus.indexOf(rc(g.proto))>=0;
      var inEdit=EP.indexOf(g.proto)>=0||EP.indexOf(rc(g.proto))>=0;
      pe3b=(!inOrig&&inEdit);
    }
    out.push({g:g,nick:n2,dist:d,pe3b:pe3b});
  }
  /* PE3b önce, sonra mesafesi 40–90'a en yakın olan */
  out.sort(function(a,b){
    if(a.pe3b!==b.pe3b) return a.pe3b?-1:1;
    return Math.abs(a.dist-65)-Math.abs(b.dist-65);
  });
  return out.slice(0,6);
}
/* PE3b için düzenlenmiş allelde rehber ara */
function pe3bGuides(EP,pegNickEdited,pegStrand,plus,pam){
  PAMS.__pe3b={pam:pam||'NGG',len:20,side:3,cut:17};
  var R=findGuides(EP,false,'__pe3b',null);
  delete PAMS.__pe3b;
  var out=[];
  for(var i=0;i<R.guides.length;i++){
    var g=R.guides[i];
    if(g.strand===pegStrand) continue;
    if(plus.indexOf(g.proto)>=0||plus.indexOf(rc(g.proto))>=0) continue;  /* orijinalde de varsa PE3b değil */
    var n2=(g.strand===1)?g.start+16:g.start+2;
    var d=Math.abs(n2-pegNickEdited);
    if(d>95) continue;
    out.push({g:g,nick:n2,dist:d,pe3b:true});
  }
  out.sort(function(a,b){return a.dist-b.dist;});
  return out.slice(0,4);
}

var PE={newSeq:null, res:null, idx:0, pam:'NGG'};