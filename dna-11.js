
/* k: durum anahtarı · isVec: vektör mü · döner {h, part|null, note} */
function prepPart(k,isVec){
  var st=prepState(k), col=isVec?'#5fcf8a':'#6fc3e8';
  var h=srcPicker(k+'Src',st.from,
        {ph:isVec?T('— vektörü seçin —'):T('— insert kaynağını seçin —'),
         onchange:'prepSet(\''+k+'\',\'from\',this.value)'});
  if(st.from==='paste'){
    h+='<textarea id="'+k+'Box" placeholder="'+T('dizi yapıştırın (FASTA, GenBank ya da düz dizi)')+
       '" autocapitalize="off" autocorrect="off" spellcheck="false">'+
       esc(st.pasted?st.pasted.seq:'')+'</textarea>';
    h+='<button class="btn sec" onclick="prepPaste(\''+k+'\',\''+k+'Box\')">'+T('Diziyi oku')+'</button>';
  }
  var d=prepDoc(k);
  if(!d) return {h:h, part:null};
  h+='<div class="kv"><span class="k">'+T('Kaynak')+'</span><span class="v">'+
     esc(trunc(d.name,20))+' · '+num(d.seq.length)+' bp · '+
     (d.circular?T('dairesel'):T('lineer'))+
     ((d.features||[]).length?' · '+d.features.length+' feature':'')+'</span></div>';

  var modes=isVec?[['cut',T('enzimle kes')],['pcr',T('PCR ile çoğalt')],['asis',T('olduğu gibi')]]
                 :[['pcr',T('PCR ile çoğalt')],['asis',T('olduğu gibi')]];
  var mode=st.mode||modes[0][0];
  if(!modes.some(function(m){return m[0]===mode;})) mode=modes[0][0];
  h+='<div class="seg sm">'+modes.map(function(x){
      return '<button class="'+(mode===x[0]?'on':'')+
        '" onclick="prepSet(\''+k+'\',\'mode\',\''+x[0]+'\')">'+x[1]+'</button>';
    }).join('')+'</div>';

  var part=null;

  if(mode==='asis'){
    if(d.circular){
      h+='<div class="err">'+T('Dairesel dizi olduğu gibi kullanılamaz — Gibson lineer parça ister. Kesin ya da PCR ile çoğaltın.')+'</div>';
    } else {
      part={name:d.name,seq:d.seq,features:(d.features||[]).slice(),
            start:1,end:d.seq.length,how:'asis',off:0,clen:d.seq.length};
      h+=cutPreview({len:d.seq.length,circular:false,label:trunc(d.name,22),
                     cuts:[],span:[1,d.seq.length],col:col});
      h+='<div class="note sm">'+T('Dizinin tamamı kullanılacak.')+'</div>';
    }
  }

  else if(mode==='cut'){
    h+='<div class="note sm">'+T('Vektörü açacak enzimleri seçin (bir ya da iki).')+'</div>';
    h+=enzChips(st.enz,'prepEnz',4,'q'+k,k+'|',d);
    if(!st.enz.length) h+='<div class="empty">'+T('Enzim seçin.')+'</div>';
    else {
      var CF=cutFragments(d.seq,d.circular,st.enz);
      if(!CF.frags.length) h+='<div class="empty">'+T('Bu enzimler diziyi kesmiyor.')+'</div>';
      else {
        var fl=CF.frags.slice().sort(function(a,b){return b.len-a.len;});
        h+='<label class="fl">'+T('Omurga parçası')+'</label><div class="fraglist">';
        for(var i=0;i<Math.min(fl.length,6);i++){
          var f=fl[i], on=(st.frag===undefined?i===0:st.frag===i);
          h+='<div class="frag'+(on?' on':'')+'" onclick="prepSet(\''+k+'\',\'frag\','+i+')">'+
             '<b>'+num(f.len)+' bp</b><span>'+num(f.start)+'–'+num(f.end)+'</span>'+
             '<em>'+endLabel(f.left)+' ··· '+endLabel(f.right)+'</em>'+
             (on?'<u>'+T('omurga')+'</u>':'')+'</div>';
        }
        h+='</div>';
        var pick=fl[st.frag===undefined?0:Math.min(st.frag,fl.length-1)];
        part={name:d.name,seq:pick.seq,features:(d.features||[]).slice(),
              start:pick.start,end:pick.end,how:'cut',enz:st.enz.slice(),
              off:0,clen:pick.seq.length};
        h+=cutPreview({len:d.seq.length,circular:d.circular,label:trunc(d.name,22),
                       cuts:cutsForPreview(d.seq,d.circular,st.enz),
                       span:[pick.start,pick.end],col:col});
        h+='<div class="note sm">'+(isVec?T('Yeşil: kullanılacak omurga'):T('Mavi: kullanılacak parça'))+'</div>';
        h+='<div class="note sm">'+T('Gibson yapışkan uçları yok sayar; kesim yalnız halkayı açmak için.')+'</div>';
      }
    }
  }

  else { /* pcr */
    var pms=[['range',T('primersiz')],['prim',T('kendi primerlerim')]];
    if(k==='gbi'||k==='gbv') pms.push(['des',T('primer tasarla')]);
    h+='<div class="seg sm">'+pms.map(function(x){
         return '<button class="'+((st.pm||'range')===x[0]?'on':'')+
           '" onclick="prepSet(\''+k+'\',\'pm\',\''+x[0]+'\')">'+x[1]+'</button>';
       }).join('')+'</div>';
    if((st.pm||'range')==='des'){
      h+=gibDesignUI(k,st,d,col);
      var A2=st.a||1, B2=st.b||d.seq.length, L2=d.seq.length;
      A2=Math.max(1,Math.min(L2,A2)); B2=Math.max(1,Math.min(L2,B2));
      var sq2=(B2>=A2)?d.seq.slice(A2-1,B2):(d.circular?d.seq.slice(A2-1)+d.seq.slice(0,B2):'');
      if(sq2&&sq2.length>=30)
        part={name:d.name,seq:sq2,features:(d.features||[]).slice(),
              start:A2,end:B2,how:'pcr',off:0,clen:sq2.length,
              pF:st.desF||'',pR:st.desR||''};
    }
    else if((st.pm||'range')==='prim'){
      var pf=primerFeats(d);
      if(pf.length){
        h+='<label class="fl">'+T('Plazmitteki primerler')+'</label>';
        ['pF','pR'].forEach(function(fld){
          h+='<select class="inp" onchange="prepSet(\''+k+'\',\''+fld+'\',this.value)">'+
             '<option value="">'+(fld==='pF'?T('— ileri primer —'):T('— geri primer —'))+'</option>'+
             pf.map(function(q){ return '<option value="'+q.seq+'"'+
               (st[fld]===q.seq?' selected':'')+'>'+esc(trunc(q.name,22))+' · '+q.seq.length+' nt · '+
               (q.strand<0?'←':'→')+'</option>'; }).join('')+'</select>';
        });
      }
      h+='<label class="fl">'+T('İleri primer (5′→3′)')+'</label>'+
         '<textarea class="inp m" rows="2" placeholder="ATG..." autocapitalize="characters" '+
         'autocorrect="off" spellcheck="false" oninput="prepNumS(\''+k+'\',\'pF\',this.value)">'+
         esc(st.pF||'')+'</textarea>';
      h+='<label class="fl">'+T('Geri primer (5′→3′)')+'</label>'+
         '<textarea class="inp m" rows="2" placeholder="TTA..." autocapitalize="characters" '+
         'autocorrect="off" spellcheck="false" oninput="prepNumS(\''+k+'\',\'pR\',this.value)">'+
         esc(st.pR||'')+'</textarea>';
      h+='<button class="btn sec" onclick="showCloning()">'+T('Ürünü hesapla')+'</button>';
      var up=pcrFromPrimers(d.seq,!!d.circular,st.pF||'',st.pR||'');
      h+=pcrSummary(up);
      if(!up.err){
        part={name:d.name,seq:up.amp,features:(d.features||[]).slice(),
              start:up.coreStart,end:up.coreEnd,how:'pcr',
              off:up.coreOffset,clen:up.core.length,fwd:up.fwd,rev:up.rev};
        h+=cutPreview({len:d.seq.length,circular:!!d.circular,label:trunc(d.name,22),
                       cuts:[{pos:up.coreStart,enz:'F'},{pos:up.coreEnd,enz:'R'}],
                       span:[up.coreStart,up.coreEnd],col:col});
        h+='<div class="note sm">'+T('Primerlerin çoğalttığı bölge')+'</div>';
      }
    } else {
      if((d.features||[]).length){
        h+='<label class="fl">'+T('Feature seç')+'</label><div class="fraglist">';
        var ft=d.features.slice().sort(function(x,y){return (y.end-y.start)-(x.end-x.start);});
        for(var j=0;j<Math.min(ft.length,8);j++){
          var ff=ft[j], onf=(st.a===ff.start&&st.b===ff.end);
          h+='<div class="frag'+(onf?' on':'')+'" onclick="prepSet(\''+k+'\',\'ab\',['+
             ff.start+','+ff.end+'])">'+
             '<b>'+esc(trunc(ff.name,16))+'</b><span>'+num(ff.start)+'–'+num(ff.end)+'</span>'+
             '<em>'+esc(ff.type||'')+' · '+num(ff.end-ff.start+1)+' bp</em>'+
             (onf?'<u>'+T('seçili')+'</u>':'')+'</div>';
        }
        h+='</div>';
      }
      var L=d.seq.length;
      var A=st.a||1, B=st.b||L;
      A=Math.max(1,Math.min(L,A)); B=Math.max(1,Math.min(L,B));
      h+='<label class="fl">'+T('Çoğaltılacak aralık (1-tabanlı)')+'</label>';
      h+='<div class="row2"><div><input class="inp" type="number" value="'+A+
         '" oninput="prepNum(\''+k+'\',\'a\',this.value)"></div>'+
         '<div><input class="inp" type="number" value="'+B+
         '" oninput="prepNum(\''+k+'\',\'b\',this.value)"></div></div>';
      h+='<button class="btn sec" onclick="showCloning()">'+T('Aralığı uygula')+'</button>';
      if(d.circular&&B<A)
        h+='<div class="note sm">'+T('B < A: ürün başlangıç noktasının üzerinden geçer.')+'</div>';
      var seq;
      if(B>=A) seq=d.seq.slice(A-1,B);
      else if(d.circular) seq=d.seq.slice(A-1)+d.seq.slice(0,B);
      else seq='';
      if(!seq) h+='<div class="err">'+T('Lineer dizide B, A\'dan küçük olamaz.')+'</div>';
      else if(seq.length<30) h+='<div class="err">'+T('En az 30 bp gerekir.')+'</div>';
      else {
        part={name:d.name,seq:seq,features:(d.features||[]).slice(),
              start:A,end:B,how:'pcr',off:0,clen:seq.length,
              pF:st.desF||'',pR:st.desR||''};
        h+=cutPreview({len:L,circular:!!d.circular,label:trunc(d.name,22),
                       cuts:[{pos:A,enz:'F'},{pos:B,enz:'R'}],span:[A,B],col:col});
        h+='<div class="note sm">'+T('PCR ile çoğaltılacak bölge')+'</div>';
      }
    }
  }
  if(part){ part.doc=d; part.srcLen=d.seq.length; part.circular=!!d.circular; }
  return {h:h, part:part};
}

/* ---------- Gibson primer tasarımı (enzim bölgesi YOK, örtüşme kuyruğu VAR) ----------
   Enzimle kesme yolu buraya hiç girmez: Gibson birleşmesi örtüşen uçlarla olur,
   bu yüzden primerin 5' kuyruğu komşu parçanın ucundan alınır.                */
function gibDesignUI(k,st,d,col){
  var L=d.seq.length;
  var A=st.a||1, B=st.b||L;
  A=Math.max(1,Math.min(L,A)); B=Math.max(1,Math.min(L,B));
  var h='';
  if((d.features||[]).length){
    h+='<label class="fl">'+T('Feature seç')+'</label><div class="fraglist">';
    var ft=d.features.slice().sort(function(x,y){return (y.end-y.start)-(x.end-x.start);});
    for(var j=0;j<Math.min(ft.length,6);j++){
      var ff=ft[j], onf=(st.a===ff.start&&st.b===ff.end);
      h+='<div class="frag'+(onf?' on':'')+'" onclick="prepSet(\''+k+'\',\'ab\','+
         '['+ff.start+','+ff.end+'])">'+
         '<b>'+esc(trunc(ff.name,16))+'</b><span>'+num(ff.start)+'–'+num(ff.end)+'</span>'+
         '<em>'+esc(ff.type||'')+' · '+num(ff.end-ff.start+1)+' bp</em>'+
         (onf?'<u>'+T('seçili')+'</u>':'')+'</div>';
    }
    h+='</div>';
  }
  h+='<label class="fl">'+T('Çoğaltılacak aralık (1-tabanlı)')+'</label>';
  h+='<div class="row2"><div><input class="inp" type="number" value="'+A+
     '" oninput="prepNum(\''+k+'\',\'a\',this.value)"></div>'+
     '<div><input class="inp" type="number" value="'+B+
     '" oninput="prepNum(\''+k+'\',\'b\',this.value)"></div></div>';
  var sq=(B>=A)?d.seq.slice(A-1,B):(d.circular?d.seq.slice(A-1)+d.seq.slice(0,B):'');
  if(!sq||sq.length<40)
    return h+'<div class="err">'+T('Tasarım için en az 40 bp gerekir.')+'</div>';
  h+=cutPreview({len:L,circular:!!d.circular,label:trunc(d.name,22),
                 cuts:[{pos:A,enz:'F'},{pos:B,enz:'R'}],span:[A,B],col:col});

  var TL=CL.gbTailLen||25;
  var nb=(k==='gbi')?gibNeighbours():{prev:null,next:null};
  var loTail=nb.prev?nb.prev.seq.slice(-TL):'';
  var hiTail=nb.next?nb.next.seq.slice(0,TL):'';
  h+='<div class="kv"><span class="k">'+T('5′ kuyruk')+'</span><span class="v">'+
     (loTail?esc(trunc(nb.prev.name,14))+' '+T('ucundan')+' '+TL+' nt':T('yok'))+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('3′ kuyruk')+'</span><span class="v">'+
     (hiTail?esc(trunc(nb.next.name,14))+' '+T('başından')+' '+TL+' nt':T('yok'))+'</span></div>';
  h+='<div class="note sm">'+T('Kuyruklar komşu parçayla örtüşmeyi kurar — enzim bölgesi eklenmez.')+'</div>';
  h+='<button class="btn sec" onclick="gibDesign(\''+k+'\')">'+T('Primer tasarla')+'</button>';
  h+='<div id="gd'+k+'">'+gibDesignOut(k,st,loTail,hiTail)+'</div>';
  return h;
}
function gibDesignOut(k,st,loTail,hiTail){
  if(!st.des) return '';
  if(!st.des.pairs||!st.des.pairs.length)
    return '<div class="err">'+T('Bu ölçütlerle aday bulunamadı. Aralığı biraz genişletin.')+'</div>';
  var h='<div class="sechead">'+T('En iyi çiftler')+'</div>';
  for(var i=0;i<Math.min(st.des.pairs.length,3);i++){
    var pr=st.des.pairs[i];
    var fF=loTail+pr.f.seq, fR=rc(hiTail)+pr.r.seq;
    var on=(st.desF===pr.f.seq&&st.desR===pr.r.seq);
    h+='<div class="pcard'+(on?' on':'')+'">'+
       '<div class="ph"><b>'+T('Çift')+' '+(i+1)+'</b><span>'+T('ürün')+' '+num(pr.product)+
       ' bp · ΔTm '+pr.dtm.toFixed(1)+'°C'+
       (pr.cross>=5?' · '+T('çapraz dimer')+' '+pr.cross:'')+'</span></div>'+
       oligoRow('F',fF,(loTail?loTail.length+' nt '+T('kuyruk')+' + ':'')+
                pr.f.seq.length+' nt '+T('oturan')+' · Tm '+pr.f.tm.toFixed(1)+' °C · GC '+
                pr.f.gc.toFixed(0)+'%')+
       oligoRow('R',fR,(hiTail?hiTail.length+' nt '+T('kuyruk')+' + ':'')+
                pr.r.seq.length+' nt '+T('oturan')+' · Tm '+pr.r.tm.toFixed(1)+' °C · GC '+
                pr.r.gc.toFixed(0)+'%')+
       '<button class="btn sec" style="margin-top:8px" onclick="gibUsePair(\''+k+'\','+i+')">'+
       (on?'✓ '+T('insertte kullanılıyor'):T('Bu çifti inserte uygula'))+'</button></div>';
  }
  return h;
}
function gibDesign(k){
  var st=prepState(k), d=prepDoc(k);
  if(!d) return;
  var L=d.seq.length;
  var A=Math.max(1,Math.min(L,st.a||1)), B=Math.max(1,Math.min(L,st.b||L));
  if(B<=A){ sheetError(T('Önce geçerli bir aralık girin.')); return; }
  var opts={tmMin:PRIMER_DEF.tmMin,tmOpt:PRIMER_DEF.tmOpt,tmMax:PRIMER_DEF.tmMax,
            lenMin:PRIMER_DEF.lenMin,lenMax:PRIMER_DEF.lenMax,
            gcMin:PRIMER_DEF.gcMin,gcMax:PRIMER_DEF.gcMax,
            na:PRIMER_DEF.na,conc:PRIMER_DEF.conc,gcClamp:true};
  st.des=designPrimers(d.seq,A-1,B,opts);
  st.desF=''; st.desR='';
  showCloning();
}
function gibUsePair(k,i){
  var st=prepState(k);
  if(!st.des||!st.des.pairs[i]) return;
  st.desF=st.des.pairs[i].f.seq;
  st.desR=st.des.pairs[i].r.seq;
  showCloning();
}

/* ---------- Gibson ---------- */
function gibsonUI(){
  var h='';
  /* ---- vektör ---- */
  h+='<h3 class="sub">'+T('Vektör')+'</h3>';
  if(!CL.prep||!CL.prep.gbv||!CL.prep.gbv.from)
    prepState('gbv').from=prepState('gbv').from||('o'+ACTIVE);
  var V=prepPart('gbv',true);
  h+=V.h;
  if(!V.part) return h+'<div class="note">'+T('Vektörü hazırlayın; sonra insert eklenebilir.')+'</div>';
  CL._gbV=V.part;

  /* ---- insertler ---- */
  h+='<h3 class="sub">'+T('İnsertler')+' ('+CL.gib.length+')</h3>';
  for(var i=0;i<CL.gib.length;i++)
    h+='<div class="rec"><div class="rn">'+esc(trunc(CL.gib[i].name,22))+'</div>'+
       '<div class="rm">'+num(CL.gib[i].seq.length)+' bp · '+
       (CL.gib[i].how==='pcr'?T('PCR'):T('olduğu gibi'))+'</div>'+
       '<button class="rx" onclick="CL.gib.splice('+i+',1);showCloning()">✕</button></div>';
  var I=prepPart('gbi',false);
  h+=I.h;
  if(I.part) h+='<button class="btn sec" onclick="addGib()">'+T('İnserti ekle')+'</button>';

  if(!CL.gib.length) return h+'<div class="note">'+T('En az bir insert ekleyin.')+'</div>';

  /* ---- örtüşmeler ---- */
  var parts=[CL._gbV].concat(CL.gib);
  h+='<h3 class="sub">'+T('Birleşme')+'</h3>';
  h+='<div class="seg sm"><button class="'+(CL.gbTails!==false?'on':'')+
     '" onclick="CL.gbTails=true;showCloning()">'+T('kuyrukları primerle ekle')+'</button>'+
     '<button class="'+(CL.gbTails===false?'on':'')+
     '" onclick="CL.gbTails=false;showCloning()">'+T('örtüşme zaten var')+'</button></div>';
  var tails=(CL.gbTails!==false);
  var TL=CL.gbTailLen||25;
  var seqs=parts.map(function(p){return p.seq;});
  var g, plan=null;
  if(tails){
    var tp=gibTails(parts,CL.circular,TL);
    plan=tp.plan;
    tp.warn.forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
    g=gibson(seqs.map(function(sq,n){return plan[n].lo+sq+plan[n].hi;}),15,CL.circular);
    h+='<div class="note sm">'+T('Her birleşmede örtüşmeyi tek taraf taşır:')+' '+TL+' '+
       T('nt kuyruk, PCR\'lanan parçanın primerine eklenir.')+'</div>';
  } else {
    g=gibson(seqs,15,CL.circular);
  }
  h+='<div class="seg sm"><button class="'+(CL.circular?'on':'')+
     '" onclick="CL.circular=true;showCloning()">'+T('dairesel')+'</button>'+
     '<button class="'+(!CL.circular?'on':'')+
     '" onclick="CL.circular=false;showCloning()">'+T('lineer')+'</button></div>';

  h+=asmPreview(parts,CL.circular,tails?TL:0);

  if(!g.ok){
    h+='<div class="err">'+(g.reason==='overlap'
      ? T('Örtüşme bulunamadı')+' ('+g.placed+'/'+g.total+')'
      : T('Halka kapanmıyor — son parça ile ilk parça örtüşmüyor.'))+'</div>';
    if(!tails) h+='<div class="note">'+T('Parçalarda hazır örtüşme yoksa yukarıdan "kuyrukları primerle ekle" seçin.')+'</div>';
    h+='<button class="btn sec" onclick="gibsonPrimers()">'+T('Örtüşme primerleri tasarla')+'</button>';
  } else {
    h+='<div class="okbox"><b>✓ '+T('Birleşir')+'</b><span>'+num(g.len)+' bp '+
       (g.circular?T('dairesel ürün'):T('lineer ürün'))+'</span></div>';
    h+='<div class="kv"><span class="k">'+T('Örtüşmeler')+'</span><span class="v m">'+
       g.overlaps.join(' · ')+' bp</span></div>';
    h+='<div class="kv"><span class="k">'+T('Sıra')+'</span><span class="v">'+
       g.order.map(function(o){return esc(trunc(parts[o.i].name,10))+(o.rev?' ↺':'');}).join(' → ')+'</span></div>';
    window.__GIB=g; window.__GIBP=parts; window.__GIBT=tails?TL:0; window.__GIBTP=plan;
    h+='<button class="btn sec" onclick="gibsonPrimers()">'+T('Primerleri göster')+'</button>';
    h+='<button class="btn" onclick="buildGibson()">'+T('Yapıyı oluştur')+'</button>';
  }
  return h;
}
/* Gibson'da eklenmekte olan insertin komşuları: 5' tarafında zincirin son
   parçası, 3' tarafında (dairesel ürün için) vektör. Kuyruklar buradan gelir. */
function gibNeighbours(){
  var prev=CL.gib.length?CL.gib[CL.gib.length-1]:CL._gbV;
  var next=CL.circular?CL._gbV:null;
  return {prev:prev||null, next:next||null};
}
/* Gibson kuyruk planı: her birleşmede örtüşmeyi TEK taraf taşır.
   Kuyruğu primerle ancak PCR ile çoğaltılan parça taşıyabilir; kesilen ya da
   olduğu gibi kullanılan parça taşıyamaz.                                     */
function gibTails(parts,circular,TL){
  var n=parts.length, plan=[],warn=[],i;
  for(i=0;i<n;i++) plan.push({lo:'',hi:''});
  var can=function(i){ return parts[i].how==='pcr'; };
  for(i=0;i<n;i++){
    var j=(i+1)%n;
    if(j===0&&!circular) break;                 /* lineerde son birleşme yok */
    if(can(j))      plan[j].lo=parts[i].seq.slice(-TL);
    else if(can(i)) plan[i].hi=parts[j].seq.slice(0,TL);
    else warn.push((parts[i].name||('#'+(i+1)))+' → '+(parts[j].name||('#'+(j+1)))+
                   ': '+T('iki taraf da PCR değil — kuyruk eklenemez'));
  }
  return {plan:plan,warn:warn};
}
/* vektör + insertlerin birleşim önizlemesi: omurga yeşil, insertler mavi tonları */
function asmPreview(parts,circular,tail){
  var cols=['#5fcf8a','#6fc3e8','#c99bdc','#e0b06d','#8fd4a8','#8ab6e8'];
  var lens=parts.map(function(p){return p.seq.length;});
  var L=lens.reduce(function(a,b){return a+b;},0)-(tail?0:0);
  var W=340,H=circular?146:86;
  var o='<svg viewBox="0 0 '+W+' '+H+'" class="cutprev" xmlns="http://www.w3.org/2000/svg">';
  var acc=0,i;
  if(circular){
    var cx=W/2,cy=66,r=44;
    var pt=function(p,rr){var a=(p/L)*2*Math.PI-Math.PI/2;return [cx+rr*Math.cos(a),cy+rr*Math.sin(a)];};
    o+='<circle cx="'+cx+'" cy="'+cy+'" r="'+r+'" fill="none" stroke="#2b3440" stroke-width="7"/>';
    for(i=0;i<lens.length;i++){
      var a=acc,b=acc+lens[i],n=((b-a)%L)||L,big=n>L/2?1:0;
      var p1=pt(a,r),p2=pt(b,r);
      o+='<path d="M'+p1[0].toFixed(1)+' '+p1[1].toFixed(1)+' A'+r+' '+r+' 0 '+big+' 1 '+
         p2[0].toFixed(1)+' '+p2[1].toFixed(1)+'" fill="none" stroke="'+cols[i%cols.length]+
         '" stroke-width="7" stroke-linecap="butt"/>';
      var mid=pt((a+b)/2,r+13);
      o+='<text x="'+mid[0].toFixed(1)+'" y="'+mid[1].toFixed(1)+'" fill="'+cols[i%cols.length]+
         '" font-size="7.5" text-anchor="'+(mid[0]<cx-3?'end':mid[0]>cx+3?'start':'middle')+
         '" dominant-baseline="middle">'+esc(trunc(parts[i].name,12))+'</text>';
      /* birleşme noktası */
      var j1=pt(b,r-9),j2=pt(b,r+9);
      o+='<line x1="'+j1[0].toFixed(1)+'" y1="'+j1[1].toFixed(1)+'" x2="'+j2[0].toFixed(1)+
         '" y2="'+j2[1].toFixed(1)+'" stroke="#e0a96d" stroke-width="1.4"/>';
      acc=b;
    }
    o+='<text x="'+cx+'" y="'+(cy-1)+'" fill="#9fb3c8" font-size="9" text-anchor="middle">'+num(L)+' bp</text>';
    o+='<text x="'+cx+'" y="'+(cy+10)+'" fill="#5a6775" font-size="7.5" text-anchor="middle">'+
       (tail?tail+' nt '+T('örtüşme'):T('hazır örtüşme'))+'</text>';
  } else {
    var x0=12,wid=W-24,y=34;
    o+='<rect x="'+x0+'" y="'+y+'" width="'+wid+'" height="12" rx="3" fill="#1b2128"/>';
    for(i=0;i<lens.length;i++){
      var xa=x0+wid*acc/L, xb=x0+wid*(acc+lens[i])/L;
      o+='<rect x="'+xa.toFixed(1)+'" y="'+y+'" width="'+Math.max(1,xb-xa).toFixed(1)+
         '" height="12" rx="2" fill="'+cols[i%cols.length]+'"/>';
      o+='<text x="'+((xa+xb)/2).toFixed(1)+'" y="'+(y-5)+'" fill="'+cols[i%cols.length]+
         '" font-size="7.5" text-anchor="middle">'+esc(trunc(parts[i].name,10))+'</text>';
      o+='<text x="'+((xa+xb)/2).toFixed(1)+'" y="'+(y+24)+'" fill="#7d8894" '+
         'font-size="7" text-anchor="middle">'+num(lens[i])+'</text>';
      acc+=lens[i];
    }
    o+='<text x="'+(W/2)+'" y="'+(H-8)+'" fill="#9fb3c8" font-size="8.5" text-anchor="middle">'+
       num(L)+' bp · '+T('lineer')+'</text>';
  }
  return o+'</svg>';
}
function addGib(){
  var r=prepPart('gbi',false);
  if(!r.part){ sheetError(T('Önce insert kaynağını ve yöntemini seçin.')); return; }
  var p=r.part;
  CL.gib.push({name:p.name||('insert '+(CL.gib.length+1)),seq:p.seq,
               features:p.features||[],how:p.how,start:p.start,end:p.end,
               srcLen:p.srcLen,off:p.off||0,pF:p.pF||'',pR:p.pR||''});
  CL.prep.gbi={from:'',mode:'',enz:[],frag:undefined,pm:'range',a:0,b:0,pF:'',pR:'',pasted:null};
  showCloning();
}
function buildGibson(){
  var g=window.__GIB, parts=window.__GIBP, TL=window.__GIBT||0;
  var plan=window.__GIBTP;
  if(!g||!g.ok||!parts) return;
  var n=parts.length, circ=CL.circular;
  /* her parçanın birleşik dizideki başlangıcı */
  var pos=[0],q;
  for(q=1;q<g.order.length;q++) pos[q]=pos[q-1]+g.seqs[q-1].length-g.overlaps[q-1];
  var feats=[];
  for(q=0;q<g.order.length;q++){
    var i=g.order[q].i, rev=g.order[q].rev, p=parts[i];
    var lo=plan?plan[i].lo.length:0, hi=plan?plan[i].hi.length:0;
    var inExt=rev?hi:lo;                       /* parçanın kuyruklu dizideki yeri */
    var pStart=pos[q]+inExt;
    var pOff=p.off||0, cl=p.clen||p.seq.length;
    var core=pStart+(rev?(p.seq.length-pOff-cl):pOff);
    feats=feats.concat(carryFeatures(p.features,p.srcLen||p.seq.length,
                       p.start||1,cl,rev,core,'g'+q));
  }
  feats=feats.filter(function(f){return f.start>=1&&f.end<=g.len&&f.end>=f.start;});
  var vn=parts[0].name, ins=parts.slice(1).map(function(p){return p.name;});
  load({name:trunc(vn,18)+' + '+trunc(ins.join(' + '),20),
        seq:g.seq,circular:g.circular,
        features:feats,noAuto:feats.length>0,source:'Gibson',
        proto:{method:'gibson', vecName:vn, vecLen:parts[0].seq.length,
               insName:ins.join(', '), parts:n, tail:TL},
        hist:[{t:Date.now(),w:T('Gibson ile oluşturuldu'),
               d:T('vektör')+': '+vn+' ('+num(parts[0].seq.length)+' bp, '+
                 (parts[0].how==='cut'?T('kesilmiş'):parts[0].how==='pcr'?T('PCR'):T('olduğu gibi'))+
                 ') + '+T('insert')+': '+parts.slice(1).map(function(p){
                   return p.name+' '+num(p.seq.length)+' bp';}).join(', ')+
                 ' · '+num(g.len)+' bp'+(TL?' · '+TL+' nt '+T('örtüşme kuyruğu'):'')}]});
  closeSheet();
}
/* Gibson örtüşme primerleri: her bitişik çift için kuyruklu primer */
function gibsonPrimers(){
  var parts=(window.__GIBP&&window.__GIBP.length)?window.__GIBP:
            (CL._gbV?[CL._gbV].concat(CL.gib):CL.gib);
  var n=parts.length;
  if(n<2){ sheetError(T('En az iki parça gerekir.')); return; }
  var TL=CL.gbTailLen||25, circ=CL.circular;
  var tp=gibTails(parts,circ,TL), plan=tp.plan;
  var h='<h2>'+T('Gibson primerleri')+'</h2>';
  h+='<div class="note">'+T('Her birleşmede örtüşmeyi tek taraf taşır; kuyruk komşu parçanın ucundan')+
     ' '+TL+' '+T('nt alır. Tm yalnızca kalıba oturan kısım içindir.')+'</div>';
  tp.warn.forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
  for(var i=0;i<n;i++){
    var cur=parts[i];
    h+='<h3 class="sub">'+(i===0?T('Vektör')+' · ':'')+esc(trunc(cur.name,22))+
       ' <em class="dim">'+num(cur.seq.length)+' bp · '+
       (cur.how==='pcr'?T('PCR'):cur.how==='cut'?T('kesim'):T('olduğu gibi'))+'</em></h3>';
    if(cur.how!=='pcr'){
      h+='<div class="note sm">'+T('Bu parça PCR ile çoğaltılmıyor — primer gerekmez.')+'</div>';
      continue;
    }
    var anneal=cur.pF||cur.seq.slice(0,22);
    var annealR=cur.pR||rc(cur.seq.slice(-22));
    if(cur.pF||cur.pR)
      h+='<div class="note sm">'+T('Oturan kısımlar bu parça için tasarlanan çiftten.')+'</div>';
    h+=gibPrimerRow('F',plan[i].lo+anneal,anneal);
    h+=gibPrimerRow('R',rc(plan[i].hi)+annealR,annealR);
  }
  h+='<div class="note">'+T('PCR sonrası DpnI ile kalıbı sindirin, ürünleri jelde doğrulayın ve eşit molar oranda 2× HiFi/Gibson master mix ile 50 °C\'de 15–60 dk birleştirin.')+'</div>';
  openSheet(h);
}
function gibPrimerRow(tag,full,anneal){
  var tm=tmNN(anneal,{});
  return '<div class="pline"><span class="tag'+(tag==='R'?' r':'')+'">'+tag+'</span>'+
    '<code>'+full+'</code>'+
    '<div class="pmeta">'+full.length+' nt · '+T('oturan')+' '+anneal.length+' nt · Tm '+
    (tm?tm.toFixed(1):'—')+'°C · GC '+gcPct(anneal).toFixed(0)+'%</div></div>';
}

/* ---------- Golden Gate ---------- */
function ggUI(){
  var h='';
  h+='<div class="note">'+T('Her parça, kendi içine bakan enzim bölgeleri taşımalı. Çıkıntılar zincirlenir; bölgeler üründe kalmaz.')+'</div>';
  h+='<label class="fl">'+T('Enzim')+'</label>';
  h+='<div class="seg sm wrap">'+['BsaI','BsmBI','Esp3I','BbsI','SapI','PaqCI'].map(function(e){
      return '<button class="'+(CL.ggEnz===e?'on':'')+
        '" onclick="CL.ggEnz=\''+e+'\';showCloning()">'+e+'</button>';
    }).join('')+'</div>';
  if(CL.ggEnz==='Esp3I') h+='<div class="note sm">'+T('Esp3I ile BsmBI aynı enzimdir (CGTCTC).')+'</div>';
  if(CL.ggEnz==='BbsI') h+='<div class="note sm">'+T('BbsI ile BpiI aynı enzimdir (GAAGAC).')+'</div>';
  if(CL.ggEnz==='SapI'||CL.ggEnz==='PaqCI')
    h+='<div class="note sm">'+T('Bu enzimin çıkıntısı 3 nt; 4 nt kurallı kütüphanelerle karışmasın.')+'</div>';

  /* ---- vektör ---- */
  h+='<h3 class="sub">'+T('Vektör (destinasyon)')+'</h3>';
  prepState('ggv').from=prepState('ggv').from||('o'+ACTIVE);
  var V=prepPart('ggv',true);
  /* Golden Gate'te vektör de bölgeleriyle birlikte girer: yalnız kaynak yeter */
  h+=V.h;
  if(!V.part) return h;
  CL._ggV=V.part;

  h+='<h3 class="sub">'+T('İnsertler')+' ('+CL.gg.length+')</h3>';
  for(var i=0;i<CL.gg.length;i++)
    h+='<div class="rec"><div class="rn">'+esc(trunc(CL.gg[i].name,22))+'</div>'+
       '<div class="rm">'+num(CL.gg[i].seq.length)+' bp</div>'+
       '<button class="rx" onclick="CL.gg.splice('+i+',1);showCloning()">✕</button></div>';
  var I=prepPart('ggi',false);
  h+=I.h;
  if(I.part) h+='<button class="btn sec" onclick="addGG()">'+T('İnserti ekle')+'</button>';
  if(!CL.gg.length) return h+'<div class="note">'+T('En az bir insert ekleyin.')+'</div>';

  var parts=[CL._ggV].concat(CL.gg);
  var G=goldenGate(parts,CL.ggEnz,CL.ggCirc!==false);
  (G.warn||[]).forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
  h+='<div class="seg sm"><button class="'+(CL.ggCirc!==false?'on':'')+
     '" onclick="CL.ggCirc=true;showCloning()">'+T('dairesel')+'</button>'+
     '<button class="'+(CL.ggCirc===false?'on':'')+
     '" onclick="CL.ggCirc=false;showCloning()">'+T('lineer')+'</button></div>';
  if(!G.ok){
    var msg={nocut:T('Bu parçada enzim bölgesi yok'),ends:T('Parçanın iki ucu da kesilmiyor'),
             match:T('Çıkıntılar eşleşmiyor'),circle:T('Halka kapanmıyor')}[G.reason]||G.reason;
    h+='<div class="err">'+msg+(G.name?' — '+esc(G.name):'')+'</div>';
    if(G.need) h+='<div class="note">'+T('Aranan çıkıntı')+': <code>'+G.need+'</code> · '+
       T('mevcut')+': '+(G.have||[]).map(function(x){return '<code>'+(x||'—')+'</code>';}).join(', ')+'</div>';
    if(G.reason==='nocut'||G.reason==='ends')
      h+='<div class="note">'+T('Primer uçlarına içe bakan')+' '+CL.ggEnz+' '+
         T('bölgesi + 4 nt çıkıntı ekleyin.')+'</div>';
    return h;
  }
  h+=asmPreview(G.order.map(function(o,n){
       return {name:o.name+(o.flipped?' ↺':''),seq:{length:o.len}};}),G.circular,0);
  h+='<div class="okbox"><b>✓ '+T('Birleşir')+'</b><span>'+num(G.len)+' bp '+
     (G.circular?T('dairesel ürün'):T('lineer ürün'))+'</span></div>';
  h+='<div class="ggchain">';
  for(i=0;i<G.order.length;i++){
    var o=G.order[i];
    h+='<div class="ggp"><b>'+(i===0&&o.src===0?T('vektör')+' · ':'')+
       esc(trunc(o.name,14))+(o.flipped?' ↺':'')+'</b>'+
       '<span>'+num(o.len)+' bp</span>'+
       '<em><code>'+o.lov+'</code> → <code>'+o.rov+'</code></em></div>';
  }
  h+='</div>';
  window.__GG=G; window.__GGP=parts;
  h+='<button class="btn" onclick="buildGG()">'+T('Yapıyı oluştur')+'</button>';
  return h;
}
function addGG(){
  var r=prepPart('ggi',false);
  if(!r.part){ sheetError(T('Önce insert kaynağını ve yöntemini seçin.')); return; }
  var p=r.part;
  CL.gg.push({name:p.name||('insert '+(CL.gg.length+1)),seq:p.seq,circular:false,
              features:p.features||[],start:p.start,srcLen:p.srcLen,
              off:p.off||0,clen:p.clen||p.seq.length});
  CL.prep.ggi={from:'',mode:'',enz:[],frag:undefined,pm:'range',a:0,b:0,pF:'',pR:'',pasted:null};
  showCloning();
}
function buildGG(){
  var G=window.__GG, parts=window.__GGP||[];
  if(!G||!G.ok) return;
  var feats=[],off=0;
  for(var i=0;i<G.order.length;i++){
    var o=G.order[i], f=G.parts[i], p=parts[o.src];
    if(p&&p.features&&p.features.length){
      /* parça dizisindeki yeri → kaynak belgedeki yeri */
      var inPart=(f.start||1)-1-(p.off||0);
      var docStart=(p.start||1)+Math.max(0,inPart);
      feats=feats.concat(carryFeatures(p.features,p.srcLen||p.seq.length,
                         docStart,o.len,!!o.flipped,off,'gg'+i));
    }
    feats.push({name:o.name,type:'misc_feature',strand:o.flipped?-1:1,
                start:off+1,end:off+o.len,desc:o.lov+'→'+o.rov,src:'ggp'+i});
    off+=o.len;
  }
  feats=feats.filter(function(f){return f.start>=1&&f.end<=G.len&&f.end>=f.start;});
  var vn=(parts[0]&&parts[0].name)||T('vektör');
  load({name:trunc(vn,18)+' + '+(G.order.length-1)+' '+T('parça'),
        seq:G.seq,circular:G.circular,features:feats,noAuto:true,
        source:'Golden Gate · '+CL.ggEnz,
        proto:{method:'gg', ggEnz:CL.ggEnz, vecName:vn, parts:G.order.length},
        hist:[{t:Date.now(),w:T('Golden Gate ile oluşturuldu'),
               d:G.order.length+' '+T('parça')+' · '+CL.ggEnz+' · '+num(G.seq.length)+' bp · '+
                 G.order.map(function(x){return x.name+(x.flipped?' ↺':'');}).join(' → ')}]});
  closeSheet();
}

/* ===================== Primer 5′ kuyruğu oluşturucu =====================
   İleri ve geri primerin 5′ ucuna sırayla parça eklenir: elle yazılan bazlar,
   restriksiyon bölgesi (+ dolgu), kütüphane parçası (etiket/linker/2A…) ya da
   plazmitteki bir feature. Kodlayan bir füzyon kuruyorsanız kuyruğun toplam
   uzunluğu 3'ün katı olmalı — panel bunu sürekli gösterir.                    */
var PTAIL={F:[],R:[],which:'F',pad:'GCGTAC',target:null};
function pieceSeq(p){
  if(!p) return '';
  if(p.k==='man') return (p.s||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(p.k==='enz') return (p.pad||'')+(ENZ[p.e]||'').replace(/[^ACGT]/g,'');
  if(p.k==='part'){ var x=PARTS&&PARTS.p[p.i]; return x?partSeq(x):''; }
  if(p.k==='feat'){ var f=P&&P.features[p.i]; if(!f) return '';
    var s=P.seq.slice(f.start-1,f.end); return f.strand===-1?rc(s):s; }
  return '';
}
function pieceLabel(p){
  if(p.k==='man') return T('elle')+': '+p.s;
  if(p.k==='enz') return p.e+' ('+ENZ[p.e]+')'+(p.pad?' + '+p.pad.length+' '+T('dolgu'):'');
  if(p.k==='part'){ var x=PARTS&&PARTS.p[p.i]; return (x?x.n:'?')+(x&&x.aa?' · '+T('protein'):''); }
  if(p.k==='feat'){ var f=P&&P.features[p.i]; return (f?f.name:'?')+' · '+T('feature'); }
  return '?';
}
function tailSeq(w){ return (PTAIL[w]||[]).map(pieceSeq).join(''); }
function tailIsCoding(w){
  return (PTAIL[w]||[]).some(function(p){
    if(p.k!=='part') return false;
    var x=PARTS&&PARTS.p[p.i];
    return !!(x&&(x.aa||['tag','linker','targeting','signal','protease'].indexOf(x.c)>=0));
  });
}
/* kuyruk kutusu: hangi primer, parçalar, ekleme düğmeleri, çerçeve durumu */
function tailBox(w,back){
  var list=PTAIL[w]||[], s=tailSeq(w), h='';
  h+='<div class="tailbox"><div class="th">'+(w==='F'?T('İleri primer kuyruğu'):T('Geri primer kuyruğu'))+
     '<i>'+s.length+' nt'+(s.length?' · mod 3 = '+(s.length%3):'')+'</i></div>';
  if(!list.length) h+='<div class="note sm">'+T('Kuyruk yok — primer olduğu gibi kalır.')+'</div>';
  for(var i=0;i<list.length;i++){
    h+='<div class="tpiece"><span>'+esc(pieceLabel(list[i]))+'</span>'+
       '<em class="m">'+esc(trunc(pieceSeq(list[i]),22))+'</em>'+
       '<u onclick="PTAIL.'+w+'.splice('+i+',1);'+back+'">✕</u></div>';
  }
  h+='<div class="trow">'+
     '<button class="chip" onclick="PTAIL.which=\''+w+'\';tailAdd(\'man\',\''+back+'\')">+ '+T('bazlar')+'</button>'+
     '<button class="chip" onclick="PTAIL.which=\''+w+'\';tailAdd(\'enz\',\''+back+'\')">+ '+T('enzim')+'</button>'+
     '<button class="chip" onclick="PTAIL.which=\''+w+'\';tailAdd(\'part\',\''+back+'\')">+ '+T('parça')+'</button>'+
     '<button class="chip" onclick="PTAIL.which=\''+w+'\';tailAdd(\'feat\',\''+back+'\')">+ feature</button>'+
     '</div>';
  if(s.length){
    h+='<div class="pcode sm">'+s+'</div>';
    if(tailIsCoding(w)){
      var m=s.length%3;
      if(m) h+='<div class="note warn">'+T('Kodlayan parça var ve kuyruk 3\'ün katı değil')+' ('+s.length+
        ', mod 3 = '+m+') — '+T('çerçeve kayar.')+' <b onclick="tailPad(\''+w+'\',\''+back+'\')" '+
        'style="text-decoration:underline">'+T('3-'+m+' baz ekleyerek tamamla')+'</b></div>';
      else h+='<div class="note sm good">'+T('Kuyruk 3\'ün katı — çerçeve korunur.')+'</div>';
    }
  }
  return h+'</div>';
}
function tailPad(w,back){
  var need=3-(tailSeq(w).length%3);
  if(need===3) return;
  PTAIL[w].push({k:'man',s:'GCA'.slice(0,need)});
  runBack(back);
}
function runBack(back){ try{ eval(back); }catch(e){} }
var TADD={mode:null,back:'',q:''};
function tailAdd(mode,back){
  TADD.mode=mode; TADD.back=back; TADD.q='';
  navTo('showTailAdd',[]);
  showTailAdd();
}
function showTailAdd(){
  if(!TADD.mode) TADD.mode='man';          /* doğrudan çağrılırsa boş panel olmasın */
  var w=PTAIL.which, h='';
  if(TADD.mode==='man'){
    h='<h2>'+T('Kuyruğa baz ekle')+'</h2>';
    h+='<div class="note">'+T('Serbest bazlar — klonlama dolgusu, Kozak, başlangıç kodonu ne gerekiyorsa.')+'</div>';
    h+='<input class="inp m" id="tmBases" placeholder="GCCACC" autocapitalize="characters" autocorrect="off" spellcheck="false">';
    h+='<div class="chips">'+[['GCCACCATG','Kozak + ATG'],['ATG','ATG'],['GCGTAC',T('dolgu 6')],
        ['TAA',T('durdurma')],['GGATCC','BamHI'],['GAATTC','EcoRI']].map(function(x){
        return '<button class="chip" onclick="document.getElementById(\'tmBases\').value=\''+x[0]+'\'">'+
               esc(x[1])+'</button>'; }).join('')+'</div>';
    h+='<button class="btn" onclick="tailPush({k:\'man\',s:document.getElementById(\'tmBases\').value})">'+
       T('Ekle')+'</button>';
  } else if(TADD.mode==='enz'){
    h='<h2>'+T('Kuyruğa enzim bölgesi ekle')+'</h2>';
    h+='<div class="note">'+T('Enzimlerin çoğu bölgeyi kesebilmek için iki yanında birkaç baz ister; dolgu bunun için.')+'</div>';
    h+='<label class="fl">'+T('5′ dolgu bazları')+'</label>'+
       '<input class="inp m" id="tePad" value="'+esc(PTAIL.pad)+'" autocapitalize="characters" autocorrect="off" spellcheck="false">';
    h+=searchBox('teq',TADD.q,T('enzim ara — ad ya da dizi'));
    var names=Object.keys(ENZ).sort(), shown=0;
    h+='<div class="enzpick scrollbox">';
    for(var i=0;i<names.length;i++){
      if(TADD.q&&!enzMatch(names[i],TADD.q)) continue;
      if(++shown>60) break;
      var cuts=P?cutsOn(P.seq,P.circular,names[i]).length:0;
      h+='<button class="chip" onclick="tailPushEnz(\''+names[i]+'\')">'+names[i]+
         '<em>'+ENZ[names[i]]+(cuts?' · '+cuts+'×':'')+'</em></button>';
    }
    h+='</div>';
    h+='<div class="note sm">'+T('Sağdaki sayı o enzimin bu plazmitte kaç kez kestiğidir — sıfır olması iyidir.')+'</div>';
  } else if(TADD.mode==='part'){
    h='<h2>'+T('Kuyruğa kütüphaneden parça ekle')+'</h2>';
    if(!PARTS){
      h+='<div class="note">'+T('Kütüphane indiriliyor…')+'</div>';
      loadParts(function(){ if(NAV_CUR&&NAV_CUR.f==='showTailAdd') showTailAdd(); });
    } else {
      h+='<div class="note sm">'+T('Etiket, linker, 2A, sinyal peptidi gibi parçalar füzyon kurarken çerçeveye dikkat ister.')+'</div>';
      h+=searchBox('tpq',TADD.q,T('parça ara'));
      var good=['tag','linker','targeting','signal','protease','utr','promoter','polya','tfbs','motif','aptamer'];
      var q=(TADD.q||'').toLowerCase(), n=0;
      for(var j=0;j<PARTS.p.length&&n<40;j++){
        var x=PARTS.p[j];
        if(!q&&good.indexOf(x.c)<0) continue;
        if(q&&x._k.indexOf(q)<0) continue;
        if(partLen(x)>400) continue;
        n++;
        h+='<div class="frag" style="cursor:pointer" onclick="tailPush({k:\'part\',i:'+x.i+'})">'+
           '<b>'+num(partLen(x))+'</b><span>'+esc(trunc(x.n,28))+' · '+catName(x.c)+'</span>'+
           '<em class="m">'+esc(trunc(partSeq(x),34))+'</em></div>';
      }
      if(!n) h+='<div class="empty">'+T('Eşleşen parça yok.')+'</div>';
      h+='<div class="note sm">'+T('400 bp üstü parçalar primer kuyruğu için uygun değil, listelenmiyor.')+'</div>';
    }
  } else if(TADD.mode==='feat'){
    h='<h2>'+T('Kuyruğa plazmitten feature ekle')+'</h2>';
    var fs=(P&&P.features)||[], m=0;
    h+=searchBox('tfq',TADD.q,T('feature ara'));
    for(var k=0;k<fs.length&&m<40;k++){
      var f=fs[k], L=f.end-f.start+1;
      if(L>400) continue;
      if(TADD.q&&(f.name||'').toLowerCase().indexOf(TADD.q.toLowerCase())<0) continue;
      m++;
      h+='<div class="frag" style="cursor:pointer" onclick="tailPush({k:\'feat\',i:'+k+'})">'+
         '<b>'+num(L)+'</b><span>'+esc(trunc(f.name,26))+' · '+esc(f.type)+'</span>'+
         '<em class="m">'+esc(trunc(pieceSeq({k:'feat',i:k}),34))+'</em></div>';
    }
    if(!m) h+='<div class="empty">'+T('400 bp altı feature yok.')+'</div>';
  }
  openSheet(h);
}
function tailPush(p){
  var s=pieceSeq(p);
  if(!s){ return; }
  PTAIL[PTAIL.which].push(p);
  navBack();
  runBack(TADD.back);
}
function tailPushEnz(e){
  var pad=(document.getElementById('tePad')||{value:PTAIL.pad}).value;
  PTAIL.pad=String(pad||'').toUpperCase().replace(/[^ACGT]/g,'');
  tailPush({k:'enz',e:e,pad:PTAIL.pad});
}
/* kuyrukları bir primer çiftine uygula */
function withTails(fwd,rev){
  return {f:tailSeq('F')+fwd, r:tailSeq('R')+rev,
          tf:tailSeq('F').length, tr:tailSeq('R').length};
}

/* ===================== Sentez uygunluk raporu =====================
   Ticari gen sentezi sağlayıcılarının yaygın kısıtları. Eşikler sağlayıcıya
   ve zamana göre değişir — burada yaygın değerler var, siparişten önce
   sağlayıcının kendi aracıyla doğrulayın.                                   */
var SYNPRESET={
  twist:{n:'Twist benzeri', gcLo:25, gcHi:65, winGC:50, winLo:25, winHi:65,
         homo:{A:9,T:9,G:5,C:5}, rep:20, dimer:-10, maxLen:5000,
         note:'Twist: genel GC %25–65, 50 bp pencerede de aynı aralık, G/C tekrarı ≤5, A/T ≤9.'},
  idt:{n:'IDT benzeri', gcLo:25, gcHi:68, winGC:100, winLo:28, winHi:72,
       homo:{A:10,T:10,G:6,C:6}, rep:20, dimer:-10, maxLen:3000,
       note:'IDT gBlocks: GC %25–68, 100 bp pencerelerde %28–72, tekrarlar sınırlı.'},
  gen:{n:'Genel / muhafazakâr', gcLo:30, gcHi:65, winGC:50, winLo:30, winHi:65,
       homo:{A:8,T:8,G:5,C:5}, rep:16, dimer:-12, maxLen:5000,
       note:'Her sağlayıcıda geçmesi beklenen muhafazakâr eşikler.'}
};
var SYN={pre:'twist', res:null, src:'sel'};
function synWindows(s,w,lo,hi){
  var bad=[],i;
  if(s.length<w) w=s.length;
  for(i=0;i+w<=s.length;i+=Math.max(1,Math.floor(w/5))){
    var g=gcPct(s.substr(i,w));
    if(g<lo||g>hi) bad.push({a:i+1,b:i+w,gc:g});
  }
  /* bitişikleri birleştir */
  var out=[];
  for(i=0;i<bad.length;i++){
    if(out.length&&bad[i].a<=out[out.length-1].b){
      var L=out[out.length-1];
      L.b=Math.max(L.b,bad[i].b);
      if(Math.abs(bad[i].gc-50)>Math.abs(L.gc-50)) L.gc=bad[i].gc;
    } else out.push({a:bad[i].a,b:bad[i].b,gc:bad[i].gc});
  }
  return out;
}
function synHomopolymers(s,lim){
  var out=[],i=0;
  while(i<s.length){
    var j=i; while(j<s.length&&s[j]===s[i]) j++;
    var run=j-i, cap=lim[s[i]]||8;
    if(run>cap) out.push({a:i+1,b:j,base:s[i],n:run,cap:cap});
    i=j;
  }
  return out;
}
function synRepeats(s,k){
  var seen={}, out=[], i;
  for(i=0;i+k<=s.length;i++){
    var w=s.substr(i,k);
    if(seen[w]!==undefined){ out.push({a:seen[w]+1,b:seen[w]+k,a2:i+1,b2:i+k,k:k,seq:w}); }
    else seen[w]=i;
  }
  /* aynı tekrarın kaymalarını tek kayda indir */
  var m=[],last=-99;
  for(i=0;i<out.length;i++){ if(out[i].a2>last+k){ m.push(out[i]); last=out[i].a2; } }
  return m;
}
function synCheck(s,pre){
  s=String(s||'').toUpperCase().replace(/[^ACGT]/g,'');
  var C=SYNPRESET[pre]||SYNPRESET.twist, issues=[];
  var gc=gcPct(s);
  if(gc<C.gcLo||gc>C.gcHi)
    issues.push({k:'gc',sev:'bad',t:T('Toplam GC')+' %'+gc.toFixed(1),
                 d:T('kabul aralığı')+' %'+C.gcLo+'–'+C.gcHi});
  var w=synWindows(s,C.winGC,C.winLo,C.winHi);
  w.forEach(function(x){
    issues.push({k:'gcwin',sev:'bad',a:x.a,b:x.b,t:C.winGC+' bp '+T('pencerede GC')+' %'+x.gc.toFixed(0),
                 d:num(x.a)+'–'+num(x.b)+' · '+T('kabul')+' %'+C.winLo+'–'+C.winHi});
  });
  synHomopolymers(s,C.homo).forEach(function(x){
    issues.push({k:'homo',sev:'bad',a:x.a,b:x.b,t:x.n+'× '+x.base+' '+T('homopolimer'),
                 d:num(x.a)+'–'+num(x.b)+' · '+T('sınır')+' '+x.cap});
  });
  synRepeats(s,C.rep).forEach(function(x){
    issues.push({k:'rep',sev:'warn',a:x.a2,b:x.b2,t:x.k+' bp '+T('tekrar'),
                 d:num(x.a)+'–'+num(x.b)+' ↔ '+num(x.a2)+'–'+num(x.b2)});
  });
  if(s.length>C.maxLen)
    issues.push({k:'len',sev:'warn',t:T('Uzunluk')+' '+num(s.length)+' bp',
                 d:T('tek parça sınırı')+' ~'+num(C.maxLen)+' bp · '+T('parçalara bölmek gerekebilir')});
  /* Yerel güçlü saç tokası. Bütün dizinin ΔG'si uzunlukla büyüdüğü için
     anlamsız; sentezi zorlaştıran şey dar bir pencerede toplanan yapıdır. */
  if(s.length>=60&&s.length<=20000){
    var worst=0, wa=0;
    for(var wi=0;wi+80<=s.length;wi+=40){
      var fw=foldRNA(s.substr(wi,80),16);
      if(fw.dg<worst){ worst=fw.dg; wa=wi; }
    }
    if(worst<-30) issues.push({k:'fold',sev:'warn',a:wa+1,b:wa+80,
      t:T('Yerel güçlü ikincil yapı')+' ΔG '+worst.toFixed(0),
      d:num(wa+1)+'–'+num(wa+80)+' · '+T('sentez ve PCR\'ı zorlaştırabilir')});
  }
  return {seq:s, cfg:C, gc:gc, issues:issues,
          pass:!issues.some(function(x){return x.sev==='bad';})};
}
/* Sorunlu pencereleri proteini değiştirmeden yeniden optimize et */
function synFix(s,pre,org){
  var r=synCheck(s,pre), C=r.cfg;
  if(r.pass) return {seq:s,changed:0,note:T('Zaten geçiyor.')};
  if(s.length%3!==0) return {err:T('Otomatik düzeltme yalnız kodlayan dizide çalışır (uzunluk 3\'ün katı olmalı).')};
  var prot0=translate(s);
  if(/\*/.test(prot0.slice(0,-1))) return {err:T('Dizi içinde durdurma kodonu var — CDS değil gibi.')};
  var best=s, bestN=r.issues.filter(function(x){return x.sev==='bad';}).length, tries=0;
  /* bütün diziyi, sentez kısıtları açıkken yeniden optimize et */
  for(var pass=0;pass<6&&bestN>0;pass++){
    tries++;
    var cand=optimizeCDS(best,org,'auto',{
      gcLo:C.winLo/100+0.02, gcHi:C.winHi/100-0.02,
      maxRun:Math.min(C.homo.G,C.homo.A)-1,
      repeatK:Math.max(8,C.rep-4),
      avoidSplice:true, avoidPolyA:true, ramp:false, minF:0.08});
    var cs=(typeof cand==='string')?cand:(cand.seq||cand.dna||'');
    if(!cs||translate(cs)!==prot0) break;
    var rc2=synCheck(cs,pre);
    var n2=rc2.issues.filter(function(x){return x.sev==='bad';}).length;
    if(n2<bestN){ best=cs; bestN=n2; } else break;
  }
  var diff=0;
  for(var i=0;i<Math.min(best.length,s.length);i++) if(best[i]!==s[i]) diff++;
  return {seq:best, changed:diff, left:bestN, passes:tries,
          same:translate(best)===prot0};
}
function showSynth(){
  navTo('showSynth',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var reg=(SEL&&SEL.b-SEL.a>=60)?[SEL.a+1,SEL.b]:null;
  var s=reg?P.seq.slice(reg[0]-1,reg[1]):P.seq;
  var h='<h2>'+T('Sentez uygunluk raporu')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Denetlenen')+'</span><span class="v m">'+
     (reg?num(reg[0])+'–'+num(reg[1]):T('tüm dizi'))+' · '+num(s.length)+' bp</span></div>';
  if(!reg) h+='<div class="note sm">'+T('Dizi sekmesinde bir bölge seçerseniz yalnız onu denetler.')+'</div>';
  h+='<div class="seg sm">'+Object.keys(SYNPRESET).map(function(k){
      return '<button class="'+(SYN.pre===k?'on':'')+'" onclick="SYN.pre=\''+k+'\';SYN.res=null;showSynth()">'+
             SYNPRESET[k].n+'</button>'; }).join('')+'</div>';
  h+='<div class="note sm">'+esc(SYNPRESET[SYN.pre].note)+'</div>';
  var r=synCheck(s,SYN.pre);
  if(r.pass)
    h+='<div class="okbox"><b>✓ '+T('Sentez kriterlerini geçiyor')+'</b><span>'+
       T('Toplam GC')+' %'+r.gc.toFixed(1)+' · '+
       (r.issues.length?r.issues.length+' '+T('uyarı (engel değil)'):T('uyarı yok'))+'</span></div>';
  else
    h+='<div class="badbox"><b>✕ '+T('Bu haliyle reddedilebilir')+'</b><span>'+
       r.issues.filter(function(x){return x.sev==='bad';}).length+' '+T('engelleyici sorun')+' · '+
       T('Toplam GC')+' %'+r.gc.toFixed(1)+'</span></div>';
  r.issues.forEach(function(x){
    h+='<div class="frag"><b class="'+(x.sev==='bad'?'bad':'warn')+'">'+(x.sev==='bad'?'✕':'!')+'</b>'+
       '<span>'+esc(x.t)+'</span><em>'+esc(x.d)+'</em></div>';
  });
  if(!r.issues.length) h+='<div class="note">'+T('Hiçbir kriter ihlal edilmiyor.')+'</div>';
  if(!r.pass){
    h+='<h3 class="sub">'+T('Düzeltme')+'</h3>';
    if(s.length%3!==0)
      h+='<div class="note warn">'+T('Otomatik düzeltme yalnız kodlayan dizide çalışır — uzunluk 3\'ün katı değil. Kodlayan bölgeyi seçip tekrar deneyin.')+'</div>';
    else {
      h+='<div class="note">'+T('Sorunlu bölgeler proteini değiştirmeden, seçili organizmanın')+
         ' ('+esc(CUT[ORG]?CUT[ORG].n:ORG)+') '+T('kodon tercihleriyle yeniden yazılır.')+'</div>';
      h+='<button class="btn" onclick="runSynFix('+(reg?reg[0]:1)+','+(reg?reg[1]:P.len)+')">'+
         T('Kriterlere uydurmayı dene')+'</button>';
    }
  }
  if(SYN.res){
    var f=SYN.res;
    if(f.err) h+='<div class="err">'+esc(f.err)+'</div>';
    else {
      var after=synCheck(f.seq,SYN.pre);
      h+='<h3 class="sub">'+T('Sonuç')+'</h3>';
      h+=(after.pass?'<div class="okbox"><b>✓ '+T('Artık geçiyor')+'</b>':
          '<div class="badbox"><b>'+T('Kısmen düzeldi')+'</b>')+
         '<span>'+num(f.changed)+' '+T('baz değişti')+' · '+T('protein')+': '+
         (f.same?'<b class="good">'+T('aynı')+'</b>':'<b class="bad">'+T('DEĞİŞTİ')+'</b>')+
         ' · '+T('kalan engel')+': '+f.left+'</span></div>';
      h+='<div class="kv"><span class="k">'+T('GC')+'</span><span class="v">%'+
         gcPct(f.seq).toFixed(1)+' ('+T('önce')+' %'+r.gc.toFixed(1)+')</span></div>';
      if(f.same&&f.changed)
        h+='<button class="btn" onclick="applySynFix('+(reg?reg[0]:1)+','+(reg?reg[1]:P.len)+')">'+
           T('Diziye uygula')+'</button>';
      h+='<button class="btn sec" onclick="copy(\''+f.seq+'\',this,T(\'Kopyalandı ✓\'))">'+
         T('Düzeltilmiş diziyi kopyala')+'</button>';
    }
  }
  openSheet(h);
}
function runSynFix(a,b){
  var s=P.seq.slice(a-1,b);
  SYN.res=synFix(s,SYN.pre,ORG);
  showSynth();
}
function applySynFix(a,b){
  if(!SYN.res||!SYN.res.seq) return;
  editSeq(a-1,b,SYN.res.seq);
  if(P.hist&&P.hist.length) P.hist[P.hist.length-1].w=T('Sentez kriterlerine uyduruldu');
  SYN.res=null; closeSheet(); setTab('seq');
}

/* ===================== gRNA klonlama (BsmBI/BbsI) =====================
   Klasik akış: iki oligo tavlanır, vektör Type IIS enzimle kesilir, yapışkan
   uçlardan ligasyon. U6 promoteri G ile başlamayı sever; spacer G ile
   başlamıyorsa ya başa G eklenir ya da ilk baz G'ye çevrilir — ikisi de
   kullanımda, uygulama ikisini de gösteriyor.                                */
/* fo/ro: oligoların 5′ çıkıntıları. Üst oligo = fo + spacer[1:], yani fo'nun
   sonundaki G spacer'ın ilk bazıdır. Alt oligo = ro + revcomp(spacer).        */
var GVEC={
  'lentiCRISPRv2':{enz:'BsmBI', fo:'CACCG', ro:'AAAC',
     n:'lentiCRISPRv2 / lentiGuide-Puro', note:'BsmBI (Esp3I) ile kes · 55 °C'},
  'pX330/pX459':{enz:'BbsI', fo:'CACCG', ro:'AAAC',
     n:'pX330 / pX458 / pX459 (SpCas9-2A)', note:'BbsI (BpiI) ile kes · 37 °C'},
  'pLKO5.sgRNA':{enz:'BsmBI', fo:'CACCG', ro:'AAAC',
     n:'pLKO5.sgRNA.EFS', note:'BsmBI ile kes · 55 °C'},
  'pU6-sgRNA (genel)':{enz:'BsmBI', fo:'CACCG', ro:'AAAC',
     n:'Genel U6-sgRNA omurgası', note:'Omurganızın çıkıntılarını doğrulayın'}
};
var GC2={vec:'lentiCRISPRv2', sp:'', from:'type', gi:-1};
function gSpacerFix(sp){
  sp=String(sp||'').toUpperCase().replace(/[^ACGT]/g,'');
  var out={sp:sp, warn:[], g:'ok'};
  if(!sp) return out;
  if(sp.length<17||sp.length>24) out.warn.push(T('Spacer uzunluğu olağandışı')+' ('+sp.length+' nt)');
  if(sp[0]!=='G'){
    out.g='addG'; out.alt='G'+sp;
    out.warn.push(T('Spacer G ile başlamıyor — U6 verimi için başa G eklendi (21 nt olur). Alternatif: ilk bazı G yapmak.'));
    out.altSwap='G'+sp.slice(1);
  }
  var gc=gcPct(sp);
  if(gc<30||gc>80) out.warn.push(T('GC %')+gc.toFixed(0)+' — '+T('30–80 dışında'));
  if(/TTTT/.test(sp)) out.warn.push(T('Spacer içinde TTTT var — Pol III erken sonlanabilir.'));
  return out;
}
function gOligos(sp,vk){
  var V=GVEC[vk]||GVEC['lentiCRISPRv2'];
  var fx=gSpacerFix(sp);
  var use=(fx.g==='addG')?fx.alt:fx.sp;     /* G ile başlayan nihai spacer */
  var fwd=V.fo+use.slice(1);                /* = CACC + spacer */
  var rev=V.ro+rc(use);                     /* = AAAC + revcomp(spacer) */
  return {V:V, fix:fx, use:use, fwd:fwd, rev:rev, len:use.length};
}
function showGRNAClone(){
  navTo('showGRNAClone',[]);
  var h='<h2>'+T('gRNA klonlama')+'</h2>';
  h+='<div class="note">'+T('Oligo tavlama + Type IIS kesim ile sgRNA omurgasına klonlama.')+'</div>';
  h+='<label class="fl">'+T('Omurga')+'</label><select class="inp" onchange="GC2.vec=this.value;showGRNAClone()">';
  for(var k in GVEC) if(GVEC.hasOwnProperty(k))
    h+='<option value="'+k+'"'+(GC2.vec===k?' selected':'')+'>'+esc(GVEC[k].n)+' · '+GVEC[k].enz+'</option>';
  h+='</select>';
  h+='<div class="note sm">'+esc(GVEC[GC2.vec].note)+'</div>';
  /* spacer kaynağı */
  h+='<div class="seg sm">'+
     [['type',T('kendim gireyim')],['design',T('tasarlananlardan seç')]].map(function(x){
       return '<button class="'+(GC2.from===x[0]?'on':'')+
         '" onclick="GC2.from=\''+x[0]+'\';showGRNAClone()">'+x[1]+'</button>';
     }).join('')+'</div>';
  if(GC2.from==='design'){
    var G=window.__CRG||[];
    if(!G.length) h+='<div class="note warn">'+T('Önce sgRNA tasarımı yapın (Araçlar → sgRNA tasarımı), sonra buraya dönün.')+'</div>';
    else {
      h+='<div class="note sm">'+G.length+' '+T('tasarlanmış rehber')+'</div>';
      for(var i=0;i<Math.min(G.length,12);i++){
        var g=G[i];
        h+='<div class="frag'+(GC2.gi===i?' on':'')+'" onclick="GC2.gi='+i+';GC2.sp=\''+g.proto+
           '\';showGRNAClone()"><b>'+g.score+'</b><span>'+num(g.start)+' · '+(g.strand>0?'→':'←')+
           ' · PAM '+g.pam+'</span><em class="m">'+g.proto+'</em></div>';
      }
    }
  } else {
    h+='<label class="fl">'+T('Spacer dizisi (PAM olmadan)')+'</label>'+
       '<textarea class="inp m" id="gcSp" rows="2" autocapitalize="characters" autocorrect="off" '+
       'spellcheck="false" placeholder="GAGCTGGACGGCGACGTAAA">'+esc(GC2.sp)+'</textarea>'+
       '<button class="btn sec" onclick="GC2.sp=document.getElementById(\'gcSp\').value;showGRNAClone()">'+
       T('Oligoları hesapla')+'</button>';
  }
  if(GC2.sp){
    var o=gOligos(GC2.sp,GC2.vec);
    o.fix.warn.forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
    h+='<h3 class="sub">'+T('Sipariş edilecek oligolar')+'</h3>';
    h+=oligoRow('F',o.fwd,T('üst oligo')+' · '+o.fwd.length+' nt');
    h+=oligoRow('R',o.rev,T('alt oligo')+' · '+o.rev.length+' nt');
    h+='<div class="note sm">'+T('Tavlanmış dupleks')+':</div>';
    h+='<pre class="aln">'+esc(duplexArt(o))+'</pre>';
    if(o.fix.altSwap&&o.fix.g==='addG')
      h+='<div class="note">'+T('Başa G eklemek yerine ilk bazı G yapmak isterseniz spacer')+': <b class="m">'+
         o.fix.altSwap+'</b> — '+T('hedefle 1 baz uyumsuz olur ama uzunluk 20 kalır.')+'</div>';
    h+='<h3 class="sub">'+T('Protokol')+'</h3>';
    h+='<ol class="prot"><li>'+T('Oligoları 100 µM\'de sulandırın; 1 µL + 1 µL + 1 µL 10× T4 ligaz tamponu + 6,5 µL su + 0,5 µL T4 PNK.')+'</li>'+
       '<li>'+T('37 °C 30 dk → 95 °C 5 dk → 0,1 °C/sn hızla 25 °C\'ye indir (tavlama).')+'</li>'+
       '<li>'+T('Omurgayı')+' '+o.V.enz+' '+T('ile kesip jelden saflaştırın.')+'</li>'+
       '<li>'+T('Tavlanmış dupleksi 1:200 sulandırıp 50 ng kesilmiş vektörle T4 ligaz ile bağlayın (oda sıcaklığı 1 saat).')+'</li>'+
       '<li>'+T('Dönüşüm, koloni PCR ya da U6 ileri primeriyle dizileme ile doğrulayın.')+'</li></ol>';
    h+='<div class="note">'+T('Dizileme için U6 ileri primeri')+': <b class="m">GAGGGCCTATTTCCCATGATT</b></div>';
    h+='<button class="btn sec" onclick="copy(\''+o.fwd+'\\t'+o.rev+'\',this,T(\'Kopyalandı ✓\'))">'+
       T('İki oligoyu kopyala (TSV)')+'</button>';
    if(P) h+='<button class="btn sec" onclick="addFeature(\''+T('sgRNA spacer')+'\',\'misc_feature\',1,0,'+
       o.use.length+',\''+esc(o.use)+'\')">'+T('Spacer\'ı not olarak ekle')+'</button>';
  }
  openSheet(h);
}
/* Tavlanmış dupleks: üst oligo 5′→3′, altında alt oligo 3′→5′ yazılır.
   Çıkıntılar iki uçta boşlukla gösterilir.                                   */
function duplexArt(o){
  var top=o.fwd, bot=o.rev;
  var botFlip=bot.split('').reverse().join('');   /* alt oligo 3′→5′ okunuşu */
  var lo=o.V.ro.length;                           /* altın 5′ çıkıntısı (sağda kalır) */
  var up=o.V.fo.length-1;                         /* üstün 5′ çıkıntısı (CACC) */
  var l1="5'-"+top+' '.repeat(lo)+"-3'";
  var l2="3'-"+' '.repeat(up)+botFlip+"-5'";
  var pair='   '+' '.repeat(up);
  for(var i=0;i<o.use.length;i++) pair+='|';
  return l1+'\n'+pair+'\n'+l2;
}

/* ===================== Parça kütüphanesi (Parts) =====================
   Veri ayrı bir dosyada (parts.json) duruyor ve yalnız bu bölüm açılınca
   indiriliyor; uygulamanın açılışını etkilemiyor. Protein parçaları
   aminoasit olarak saklanıyor, DNA'ya çevirme seçili organizmanın kodon
   tablosuyla yapılıyor — böylece kodon tercihi uydurma olmuyor.            */
/* Veri tek dosya (parts.json) olarak ya da parts/ altında parçalara bölünmüş
   durabilir; ikincisi dosya boyutu sınırı olan barındırmalar için.          */
function partsFetch(){
  var get=function(u){ return fetch(u).then(function(r){
    if(!r.ok) throw new Error('HTTP '+r.status); return r.json(); }); };
  return get('parts.json').catch(function(){
    return get('parts/index.json').then(function(ix){
      var jobs=[],i;
      for(i=1;i<=ix.n;i++) jobs.push(get('parts/p-'+(i<10?'0':'')+i+'.json'));
      return Promise.all(jobs).then(function(sh){
        var all=[];
        for(i=0;i<sh.length;i++) all=all.concat(sh[i]);
        return {v:ix.v, src:ix.src, cats:ix.cats, p:all};
      });
    });
  });
}
var PARTS=null, PARTSERR=null, PL={q:'',cat:'',sel:null,loading:false};