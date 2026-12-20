

/* ---- Golden Gate: BsaI/BsmBI/BbsI ile kes, 4 nt çıkıntıları eşleştir ---- */
function goldenGate(parts,enzName,circular){
  enzName=enzName||'BsaI';
  var pieces=[],warn=[],i;
  for(i=0;i<parts.length;i++){
    var p=parts[i];
    var d=cutFragments(p.seq,!!p.circular,[enzName]);
    if(!d.frags.length) return {ok:false,reason:'nocut',at:i,name:p.name};
    var inner=d.frags.filter(function(f){return f.left.enz&&f.right.enz;});
    if(!inner.length) return {ok:false,reason:'ends',at:i,name:p.name};
    inner.sort(function(a,b){return b.len-a.len;});
    /* fazladan iç bölge: kullanıcının haberi olmadan parça atılmasın */
    var nCut=countSites(p.seq,!!p.circular,enzName);
    if(nCut>2) warn.push((p.name||('parça '+(i+1)))+': '+nCut+' '+enzName+' '+
                         T('bölgesi var — fazlası ürünü böler'));
    var f=inner[0]; f.name=p.name||('parça '+(i+1)); f.src=i;
    pieces.push(f);
  }
  /* aynı çıkıntı birden çok parçada → birleşme belirsiz */
  var seen={};
  pieces.forEach(function(f){
    [f.left.ov,f.right.ov].forEach(function(o){
      if(!o) return;
      seen[o]=(seen[o]||0)+1;
    });
  });
  var dup=Object.keys(seen).filter(function(o){return seen[o]>2;});
  if(dup.length) warn.push(T('Aynı çıkıntı birden çok yerde')+': '+
    dup.map(function(o){return o+' ×'+seen[o];}).join(', ')+' — '+T('birleşme belirsiz'));
  /* palindromik çıkıntı kendisiyle birleşir */
  var pal=pieces.filter(function(f){
    return f.left.ov&&f.left.ov===rc(f.left.ov);}).map(function(f){return f.name;});
  if(pal.length) warn.push(T('Palindromik çıkıntı')+': '+pal.join(', ')+' — '+
    T('parça kendi kopyasına da bağlanabilir'));

  /* zinciri iki yöne de büyüt: lineer birleştirmede ilk parça ortada olabilir */
  var chain=[pieces[0]], left=pieces.slice(1), grew=true;
  function tryAdd(){
    var last=chain[chain.length-1], first=chain[0], i2;
    for(i2=0;i2<left.length;i2++){
      if(endsFit(last.right,left[i2].left)){ chain.push(left.splice(i2,1)[0]); return 1; }
      var fl=flipFrag(left[i2]);
      if(endsFit(last.right,fl.left)){ left.splice(i2,1); chain.push(fl); return 1; }
    }
    for(i2=0;i2<left.length;i2++){
      if(endsFit(left[i2].right,first.left)){ chain.unshift(left.splice(i2,1)[0]); return 1; }
      var f2=flipFrag(left[i2]);
      if(endsFit(f2.right,first.left)){ left.splice(i2,1); chain.unshift(f2); return 1; }
    }
    return 0;
  }
  while(left.length&&grew) grew=tryAdd();
  if(left.length) return {ok:false,reason:'match',placed:chain.length,total:pieces.length,
                          need:chain[chain.length-1].right.ov,
                          have:left.map(function(x){return x.left.ov;}),warn:warn};
  if(circular&&!endsFit(chain[chain.length-1].right,chain[0].left))
    return {ok:false,reason:'circle',need:chain[chain.length-1].right.ov,
            have:[chain[0].left.ov],warn:warn};
  var lig=ligate(chain,circular);
  return {ok:true,seq:lig.seq,len:lig.len,circular:!!circular,warn:warn,
          parts:chain,
          order:chain.map(function(c){return {name:c.name,len:c.len,flipped:!!c.flipped,
                                              src:c.src,lov:c.left.ov,rov:c.right.ov};})};
}
/* bir dizideki enzim bölgesi sayısı */
function countSites(seq,circular,enzName){
  try{ return cutsOn(seq,circular,enzName).length; }catch(e){ return 0; }
}

/* ===================== Klonlama arayüzü ===================== */
/* ---- enzim listesine arama kutusu (yeniden çizmeden filtreler) ---- */
function enzChips(sel,fn,cutFilter,qid,argPre,doc){
  var cs=cutSites(doc).filter(function(e){return e.n>=1&&e.n<=(cutFilter||4);});
  qid=qid||('eq'+(fn||'').replace(/\W/g,''));
  var h='<div class="enzq"><input class="inp" id="'+qid+'" placeholder="'+
        T('enzim ara — ad ya da dizi')+'" autocapitalize="off" autocorrect="off" spellcheck="false" '+
        'oninput="filtEnz(this,\''+qid+'\')"><button class="eqx" onclick="this.previousSibling.value=\'\';filtEnz(this.previousSibling,\''+qid+'\')">✕</button></div>';
  h+='<div class="enzpick scrollbox sm" data-q="'+qid+'">';
  for(var i=0;i<cs.length;i++){
    var on=sel.indexOf(cs[i].name)>=0;
    h+='<button class="chip'+(on?' on':'')+'" data-n="'+cs[i].name+'" data-s="'+cs[i].site+
       '" onclick="'+fn+'(\''+(argPre||'')+cs[i].name+'\')">'+cs[i].name+'<em>'+cs[i].n+'</em></button>';
  }
  h+='</div><div class="note sm" id="'+qid+'n"></div>';
  return h;
}
function filtEnz(inp,qid){
  var q=(inp.value||'').trim();
  var box=document.querySelector('.enzpick[data-q="'+qid+'"]');
  if(!box) return;
  var bs=box.querySelectorAll('button'), shown=0;
  for(var i=0;i<bs.length;i++){
    var b=bs[i], hit=!q||enzMatch(b.dataset.n,q)||b.classList.contains('on');
    b.style.display=hit?'':'none';
    if(hit) shown++;
  }
  var n=document.getElementById(qid+'n');
  if(n) n.textContent=q?(shown+' '+T('enzim')):'';
}

/* ---- kesim önizlemesi: vektör ve insert üzerinde kesim yerleri ---- */
function cutPreview(opts){
  /* opts: {len, circular, cuts:[{pos,enz}], span:[a,b], label, kind} */
  var W=340, H=opts.circular?118:56, L=opts.len||1;
  var o='<svg viewBox="0 0 '+W+' '+H+'" class="cutprev" xmlns="http://www.w3.org/2000/svg">';
  function esc2(t){ return String(t).replace(/&/g,'&amp;').replace(/</g,'&lt;'); }
  if(opts.circular){
    var cx=W/2, cy=58, r=40;
    var ang=function(p){ return (p/L)*2*Math.PI - Math.PI/2; };
    var pt=function(p,rr){ var a=ang(p); return [cx+rr*Math.cos(a), cy+rr*Math.sin(a)]; };
    o+='<circle cx="'+cx+'" cy="'+cy+'" r="'+r+'" fill="none" stroke="#2b3440" stroke-width="5"/>';
    if(opts.span){
      var a0=opts.span[0], b0=opts.span[1];
      var n=((b0-a0+L)%L)||L, big=n>L/2?1:0;
      var p1=pt(a0-1,r), p2=pt(b0,r);
      o+='<path d="M'+p1[0].toFixed(1)+' '+p1[1].toFixed(1)+' A'+r+' '+r+' 0 '+big+' 1 '+
          p2[0].toFixed(1)+' '+p2[1].toFixed(1)+'" fill="none" stroke="'+(opts.col||'#5fcf8a')+
          '" stroke-width="5" stroke-linecap="round"/>';
    }
    (opts.cuts||[]).forEach(function(c){
      var i1=pt(c.pos,r-9), o1=pt(c.pos,r+9), lb=pt(c.pos,r+17);
      o+='<line x1="'+i1[0].toFixed(1)+'" y1="'+i1[1].toFixed(1)+'" x2="'+o1[0].toFixed(1)+
         '" y2="'+o1[1].toFixed(1)+'" stroke="#e0a96d" stroke-width="1.6"/>';
      o+='<text x="'+lb[0].toFixed(1)+'" y="'+lb[1].toFixed(1)+
         '" fill="#e0a96d" font-size="7.5" text-anchor="'+
         (lb[0]<cx-4?'end':lb[0]>cx+4?'start':'middle')+'" dominant-baseline="middle">'+esc2(c.enz)+'</text>';
    });
    o+='<text x="'+cx+'" y="'+(cy+2)+'" fill="#7d8894" font-size="8.5" text-anchor="middle">'+
       esc2(opts.label||'')+'</text>';
    o+='<text x="'+cx+'" y="'+(cy+12)+'" fill="#5a6775" font-size="7.5" text-anchor="middle">'+
       num(L)+' bp</text>';
  } else {
    var x0=14, x1=W-14, y=28, sc=function(p){ return x0+(p/L)*(x1-x0); };
    o+='<line x1="'+x0+'" y1="'+y+'" x2="'+x1+'" y2="'+y+'" stroke="#2b3440" stroke-width="5" stroke-linecap="round"/>';
    if(opts.span)
      o+='<line x1="'+sc(opts.span[0]-1).toFixed(1)+'" y1="'+y+'" x2="'+sc(opts.span[1]).toFixed(1)+
         '" y2="'+y+'" stroke="'+(opts.col||'#5fcf8a')+'" stroke-width="5" stroke-linecap="round"/>';
    (opts.cuts||[]).forEach(function(c,i){
      var x=sc(c.pos);
      o+='<line x1="'+x.toFixed(1)+'" y1="'+(y-8)+'" x2="'+x.toFixed(1)+'" y2="'+(y+8)+
         '" stroke="#e0a96d" stroke-width="1.6"/>';
      o+='<text x="'+x.toFixed(1)+'" y="'+(i%2?y+18:y-11)+'" fill="#e0a96d" font-size="7.5" '+
         'text-anchor="middle">'+esc2(c.enz)+'</text>';
    });
    o+='<text x="'+x0+'" y="'+(y+21)+'" fill="#5a6775" font-size="7.5">'+esc2(opts.label||'')+
       ' · '+num(L)+' bp</text>';
  }
  return o+'</svg>';
}
function cutsForPreview(seq,circular,names){
  var out=[];
  (names||[]).forEach(function(nm){
    cutsOn(seq,circular,nm).forEach(function(c){ out.push({pos:c.top,enz:nm}); });
  });
  out.sort(function(a,b){return a.pos-b.pos;});
  return out.slice(0,10);
}

/* ---- omurgayı PCR ile çoğaltma (ters PCR) ---- */
function invPcr(seq,circular,delA,delB,addF,addR){
  /* delA..delB çıkarılır; kalan halka dışa bakan primerlerle çoğaltılır */
  var L=seq.length;
  function anneal(s){
    var best=22,bd=1e9;
    for(var n=18;n<=34&&n<=s.length;n++){
      var t=tmNN(s.slice(0,n),{}); if(t===null) continue;
      var d=Math.abs(t-60); if(d<bd){bd=d;best=n;}
      if(t>62) break;
    }
    return best;
  }
  var fStart=(delB%L);                       /* delB'den sonraki baz (0-tabanlı) */
  var fCore=''; for(var i=0;i<40;i++) fCore+=seq[(fStart+i)%L];
  var rStart=delA-1;                         /* delA'nın solundaki 40 baz */
  var rCore=''; for(i=0;i<40;i++) rCore+=seq[((rStart-40+i)%L+L)%L];
  var aF=anneal(fCore), aR=anneal(rc(rCore));
  var fwd=(addF||'')+fCore.slice(0,aF);
  var rev=(addR||'')+rc(rCore).slice(0,aR);
  var keep=L-((delB-delA+1+L)%L||0);
  return {fwd:fwd, rev:rev, annF:aF, annR:aR,
          tmF:tmNN(fCore.slice(0,aF),{}), tmR:tmNN(rc(rCore).slice(0,aR),{}),
          keep:keep, delA:delA, delB:delB};
}

var CL={mode:'re', vecEnz:[], insEnz:[], insSeq:'', insName:'', insFrom:'paste',
        gib:[], gg:[], ggEnz:'BsaI', circular:true};

function showCloning(m){
  navTo('showCloning',[m]);
  if(!P){ sheetError(T('Önce bir vektör açın.')); return; }
  if(m) CL.mode=m;
  var h='<h2>'+T('Klonlama')+'</h2>';
  h+='<div class="seg">'+
     [['re',T('Restriksiyon')],['gib','Gibson'],['gg','Golden Gate']].map(function(x){
       return '<button class="'+(CL.mode===x[0]?'on':'')+'" onclick="showCloning(\''+x[0]+'\')">'+x[1]+'</button>';
     }).join('')+'</div>';
  h+='<div class="clwrap">';
  if(CL.mode==='re') h+=reCloneUI();
  else if(CL.mode==='gib') h+=gibsonUI();
  else h+=ggUI();
  h+='</div>';
  h+='<div class="note rot">'+T('Telefonu yan çevirirseniz panel genişler.')+'</div>';
  openSheet(h);
}

/* ---------- parça kaynağı seçimi ---------- */
function srcPicker(id,cur,opt){
  opt=opt||{};
  var list=getRecent(), i;
  var chosen=(cur!==undefined&&cur!==null&&cur!=='');
  var h='<select class="inp'+(chosen?'':' unset')+'" id="'+id+'"'+
        (opt.onchange?' onchange="'+opt.onchange+'"':'')+'>';
  h+='<option value=""'+(chosen?'':' selected')+'>'+
     (opt.ph||T('— seçiniz —'))+'</option>';
  /* şu an açık olan haritalar — en üstte, etkin olan işaretli */
  if(OPEN.length){
    h+='<optgroup label="'+T('açık haritalar')+'">';
    for(i=0;i<OPEN.length;i++){
      var d=OPEN[i].doc;
      h+='<option value="o'+i+'"'+(cur==='o'+i?' selected':'')+'>'+esc(trunc(d.name,24))+
         ' ('+num(d.seq.length)+' bp)'+(i===ACTIVE?' — '+T('etkin'):'')+'</option>';
    }
    h+='</optgroup>';
  }
  if(list.length){
    h+='<optgroup label="'+T('son açılanlar')+'">';
    for(i=0;i<list.length;i++)
      h+='<option value="r'+i+'"'+(cur==='r'+i?' selected':'')+'>'+esc(trunc(list[i].name,26))+
         ' ('+num(list[i].seq.length)+' bp)</option>';
    h+='</optgroup>';
  }
  h+='<optgroup label="'+T('elle')+'">';
  if(SEL&&SEL.b>SEL.a) h+='<option value="sel"'+(cur==='sel'?' selected':'')+'>'+
     T('seçili bölge')+' ('+num(SEL.b-SEL.a)+' bp)</option>';
  h+='<option value="paste"'+(cur==='paste'?' selected':'')+'>'+
     T('aşağıya yapıştıracağım')+'</option>';
  h+='</optgroup>';
  return h+'</select>';
}
/* klonlamada kullanılacak vektör: seçiliyse o, değilse etkin harita */
function clVec(){
  var d=srcDoc(CL.vecFrom);
  if(d) return {seq:d.seq,name:d.name,circular:!!d.circular,
                features:d.features||[],len:d.seq.length};
  if(P) return {seq:P.seq,name:P.name,circular:!!P.circular,
                features:P.features||[],len:P.len};
  return null;
}
function setVecFrom(v){
  CL.vecFrom=v||''; CL.vecFrag=undefined; CL.vecEnz=[]; CL.vpF=''; CL.vpR='';
  CL.vpA=0; CL.vpB=0; CL._build=null; showCloning();
}
/* seçilen kaynağın belgesi; '' ya da tanınmayan değer için null */
function srcDoc(v){
  if(!v) return null;
  if(v==='sel'&&SEL&&SEL.b>SEL.a&&P)
    return {seq:P.seq.slice(SEL.a,SEL.b),name:T('seçim'),circular:false,features:[]};
  if(v[0]==='o'){ var d=(OPEN[parseInt(v.slice(1),10)]||{}).doc;
    return d?{seq:d.seq,name:d.name,circular:d.circular,features:(d.features||[]).slice()}:null; }
  if(v[0]==='r'){ var r=getRecent()[parseInt(v.slice(1),10)];
    return r?{seq:r.seq,name:r.name,circular:r.circular,features:r.features||[]}:null; }
  return null;
}
function srcSeq(v,boxId){
  if(!v) v='paste';
  if(v==='sel'&&SEL) return {seq:P.seq.slice(SEL.a,SEL.b), name:T('seçim'), circular:false, features:[]};
  if(v&&v[0]==='o'){
    var d=(OPEN[parseInt(v.slice(1),10)]||{}).doc;
    if(d) return {seq:d.seq,name:d.name,circular:d.circular,features:(d.features||[]).slice()};
  }
  if(v&&v[0]==='r'){
    var r=getRecent()[parseInt(v.slice(1),10)];
    if(r) return {seq:r.seq,name:r.name,circular:r.circular,features:r.features||[]};
  }
  var el=boxId?document.getElementById(boxId):null;
  var t=el?(el.value||''):'';
  var o;
  try{ o=/^LOCUS/m.test(t)?parseGenBank(t):(/^>/m.test(t)?parseFasta(t):null); }catch(e){ o=null; }
  if(o) return {seq:o.seq,name:o.name,circular:o.circular,features:o.features||[]};
  return {seq:t.toUpperCase().replace(/[^ACGT]/g,''), name:T('yapıştırılan'), circular:false, features:[]};
}

/* Klonlama ürününün önizlemesi: omurga yeşil, insert mavi, birleşme
   noktalarında hangi enzim uçlarının birleştiği yazılı.                      */
function productPreview(bbLen,insLen,leftEnz,rightEnz,flipped){
  var L=bbLen+insLen, W=340,H=132,cx=W/2,cy=64,r=42;
  function pt(p,rr){ var a=(p/L)*2*Math.PI-Math.PI/2; return [cx+rr*Math.cos(a),cy+rr*Math.sin(a)]; }
  function arc(a,b,col,wd){
    var n=((b-a+L)%L)||L, big=n>L/2?1:0, p1=pt(a,r), p2=pt(b,r);
    return '<path d="M'+p1[0].toFixed(1)+' '+p1[1].toFixed(1)+' A'+r+' '+r+' 0 '+big+' 1 '+
      p2[0].toFixed(1)+' '+p2[1].toFixed(1)+'" fill="none" stroke="'+col+'" stroke-width="'+(wd||6)+
      '" stroke-linecap="butt"/>';
  }
  var o='<svg viewBox="0 0 '+W+' '+H+'" class="cutprev" xmlns="http://www.w3.org/2000/svg">';
  o+='<circle cx="'+cx+'" cy="'+cy+'" r="'+r+'" fill="none" stroke="#2b3440" stroke-width="6"/>';
  o+=arc(0,bbLen,'#5fcf8a');
  o+=arc(bbLen,L,'#6fc3e8');
  /* iki birleşme noktası birbirine yakınsa etiketleri farklı yarıçapa koy */
  var close=(Math.min(insLen,L-insLen)/L)<0.14;
  [[0,rightEnz,0],[bbLen,leftEnz,1]].forEach(function(j){
    var rad=r+15+(close&&j[2]?13:0);
    var i1=pt(j[0],r-8), o1=pt(j[0],r+8), lb=pt(j[0],rad);
    o+='<line x1="'+i1[0].toFixed(1)+'" y1="'+i1[1].toFixed(1)+'" x2="'+o1[0].toFixed(1)+
       '" y2="'+o1[1].toFixed(1)+'" stroke="#e0a96d" stroke-width="1.6"/>';
    o+='<text x="'+lb[0].toFixed(1)+'" y="'+lb[1].toFixed(1)+'" fill="#e0a96d" font-size="7.5" '+
       'text-anchor="'+(lb[0]<cx-3?'end':lb[0]>cx+3?'start':'middle')+
       '" dominant-baseline="middle">'+esc(j[1]||'')+'</text>';
  });
  o+='<text x="'+cx+'" y="'+(cy-2)+'" fill="#9fb3c8" font-size="9" text-anchor="middle">'+num(L)+' bp</text>';
  o+='<text x="'+cx+'" y="'+(cy+9)+'" fill="#5a6775" font-size="7.5" text-anchor="middle">'+
     T('dairesel')+(flipped?' · '+T('insert ters'):'')+'</text>';
  o+='<g font-size="7.5"><rect x="12" y="'+(H-20)+'" width="8" height="4" rx="2" fill="#5fcf8a"/>'+
     '<text x="24" y="'+(H-16)+'" fill="#7d8894">'+T('omurga')+' '+num(bbLen)+' bp</text>'+
     '<rect x="'+(W/2+4)+'" y="'+(H-20)+'" width="8" height="4" rx="2" fill="#6fc3e8"/>'+
     '<text x="'+(W/2+16)+'" y="'+(H-16)+'" fill="#7d8894">'+T('insert')+' '+num(insLen)+' bp</text></g>';
  return o+'</svg>';
}
/* uçların neden uymadığını açıkla */
function whyNoFit(bb,ins){
  var out=[];
  function j(a,b,lbl){
    if(endsFit(a,b)) return;
    if(a.raw||b.raw){ out.push(lbl+': '+T('tanınmayan uç')); return; }
    if(a.type==='blunt'&&b.type!=='blunt')
      out.push(lbl+': '+T('küt uç')+' ↔ '+endLabel(b)+' — '+T('biri yapışkan, biri küt'));
    else if(b.type==='blunt'&&a.type!=='blunt')
      out.push(lbl+': '+endLabel(a)+' ↔ '+T('küt uç')+' — '+T('biri yapışkan, biri küt'));
    else if(a.type!==b.type)
      out.push(lbl+': '+a.type+'′ ↔ '+b.type+'′ — '+T('çıkıntı yönleri ters'));
    else out.push(lbl+': '+endLabel(a)+' ↔ '+endLabel(b)+' — '+T('çıkıntı dizileri tutmuyor'));
  }
  j(bb.right,ins.left,T('omurga sağı → insert solu'));
  j(ins.right,bb.left,T('insert sağı → omurga solu'));
  return out;
}
/* ---------- restriksiyon klonlama ---------- */
function toggleVecEnz(n){
  var i=CL.vecEnz.indexOf(n);
  if(i>=0) CL.vecEnz.splice(i,1); else { if(CL.vecEnz.length>=2) CL.vecEnz.shift(); CL.vecEnz.push(n); }
  if(!CL.insEnzSet&&(!CL.insEnz.length||CL.insEnz.join()!==CL.vecEnz.join())) CL.insEnz=CL.vecEnz.slice();
  showCloning();
}
/* insert dizisinin kendi enzim listesi (vektörden bağımsız seçilebilir) */
/* Kesilmiş üründen klonlanacak parçayı seç: iki ucu da farklı (seçilen) enzim
   olanı tercih et; ürün ikiden fazla yerden kesiliyorsa iç kesim var demektir. */
function pickInsertFrag(frags,enzs){
  var two=frags.filter(function(f){return f.left.enz&&f.right.enz;});
  if(!two.length) return {frag:null, warn:[T('Ürün seçili enzimlerle iki uçtan kesilmiyor.')]};
  var warn=[], cuts=frags.length-1;
  var want=(enzs&&enzs.length>1);
  var pick=two.filter(function(f){return want? f.left.enz!==f.right.enz : true;});
  if(!pick.length) pick=two;
  pick.sort(function(a,b){return b.len-a.len;});
  if(cuts>2){
    var inner={};
    frags.forEach(function(f){ if(f.left.enz) inner[f.left.enz]=(inner[f.left.enz]||0)+1; });
    var names=Object.keys(inner).filter(function(n){return inner[n]>1;});
    warn.push(T('Ürün')+' '+cuts+' '+T('yerden kesiliyor — iç kesim var')+
      (names.length?' ('+names.join(', ')+')':'')+'. '+
      T('Seçilen parça ürünün tamamı değil; başka bir enzim çifti deneyin.'));
  }
  return {frag:pick[0], warn:warn};
}
/* ===================== Verilen primerlerle PCR =====================
   Kullanıcı kendi primerini girdiğinde ya da plazmitteki bir primer_bind
   feature'ını seçtiğinde ürünü buradan hesaplıyoruz: primerin 3′ ucundan
   geriye doğru kalıba oturan en uzun kısım bulunur, kalan 5′ kuyruk üründe
   aynen taşınır.                                                            */
function annealSite(seq,circular,primer,strand){
  primer=String(primer||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(primer.length<12) return null;
  var probe=(strand===1)?primer:rc(primer);
  var hay=circular?seq+seq.slice(0,Math.min(seq.length,primer.length+4)):seq;
  for(var n=probe.length;n>=12;n--){
    /* primerin 3′ ucu: artı iplikte probe'un sağ ucu, eksi iplikte sol ucu */
    var sub=(strand===1)?probe.slice(probe.length-n):probe.slice(0,n);
    var hits=[],i=0;
    while((i=hay.indexOf(sub,i))>=0){ if(i<seq.length&&hits.indexOf(i)<0) hits.push(i); i++; }
    if(hits.length){
      return {n:n, at:hits[0], all:hits, seq:sub, hits:hits.length,
              tail:primer.slice(0,primer.length-n), tm:tmNN(sub,{})};
    }
  }
  return null;
}
function pcrFromPrimers(seq,circular,fwd,rev){
  fwd=String(fwd||'').toUpperCase().replace(/[^ACGT]/g,'');
  rev=String(rev||'').toUpperCase().replace(/[^ACGT]/g,'');
  if(fwd.length<15||rev.length<15) return {err:T('Her iki primer de en az 15 nt olmalı.')};
  var F=annealSite(seq,circular,fwd,1), R=annealSite(seq,circular,rev,-1);
  if(!F) return {err:T('İleri primer kalıba oturmuyor (en az 12 nt eşleşme gerekli).')};
  if(!R) return {err:T('Geri primer kalıba oturmuyor (en az 12 nt eşleşme gerekli).')};
  var L=seq.length, warn=[];
  /* primer birden çok yere oturuyorsa gerçek PCR'da en kısa ürün baskın olur:
     bütün F×R çiftlerini değerlendirip en kısa geçerli ürünü seçiyoruz */
  var best=null, valid=0;
  for(var a=0;a<F.all.length;a++) for(var b=0;b<R.all.length;b++){
    var fAt=F.all[a], rEnd=R.all[b]+R.n, len, wrapped=false;
    if(rEnd>fAt) len=rEnd-fAt;
    else if(circular){ len=L-fAt+rEnd; wrapped=true; }
    else continue;
    if(len<40||len>20000) continue;
    valid++;
    if(!best||len<best.len) best={fAt:fAt,rEnd:rEnd,len:len,wrapped:wrapped};
  }
  if(!best){
    if(!circular&&R.all[0]+R.n<=F.all[0])
      return {err:T('Geri primer ileri primerin solunda — ürün oluşmaz.')};
    return {err:T('Primerlerden geçerli bir ürün çıkmıyor (40 bp – 20 kb aralığında değil).')};
  }
  var core=best.wrapped?(seq.slice(best.fAt)+seq.slice(0,best.rEnd)):seq.slice(best.fAt,best.rEnd);
  var amp=F.tail+core+rc(R.tail);
  if(F.hits>1) warn.push(T('İleri primer kalıpta')+' '+F.hits+' '+T('yere oturuyor.'));
  if(R.hits>1) warn.push(T('Geri primer kalıpta')+' '+R.hits+' '+T('yere oturuyor.'));
  if(valid>1) warn.push(valid+' '+T('olası ürün var; en kısası gösteriliyor.'));
  if(F.tail.length) warn.push(T('İleri primerde')+' '+F.tail.length+' '+T('nt 5′ kuyruk ürüne eklenir.'));
  if(R.tail.length) warn.push(T('Geri primerde')+' '+R.tail.length+' '+T('nt 5′ kuyruk ürüne eklenir.'));
  var dtm=Math.abs((F.tm||0)-(R.tm||0));
  if(dtm>5) warn.push(T('Primer Tm farkı')+' '+dtm.toFixed(1)+' °C — '+T('5 °C üstü PCR\'ı zorlaştırır.'));
  return {amp:amp, core:core, wrapped:best.wrapped, nProducts:valid,
          fwd:fwd, rev:rev, annF:F.n, annR:R.n, tailF:F.tail, tailR:R.tail,
          tmF:F.tm, tmR:R.tm, warn:warn,
          coreOffset:F.tail.length, coreStart:best.fAt+1, coreEnd:best.rEnd};
}

/* bir dizideki primer_bind feature'larını diziyle birlikte döndür */
function primerFeats(doc){
  var out=[];
  (doc.features||[]).forEach(function(f,i){
    if(f.type!=='primer_bind') return;
    var s=doc.seq.slice(f.start-1,f.end);
    if(f.strand===-1) s=rc(s);
    if(f.primerSeq&&f.primerSeq.length>=s.length) s=f.primerSeq;   /* kuyruklu tam dizi */
    out.push({i:i, name:f.name||('primer '+(i+1)), seq:s, strand:f.strand,
              start:f.start, end:f.end, tm:tmNN(s,{}), bound:!f.unbound});
  });
  return out;
}
/* F/R primer seçici: otomatik · plazmitteki · kendi dizim */
function primerSrcUI(o){
  /* o: {doc, mode, fwd, rev, setMode, setF, setR, pickF, pickR, autoLabel} */
  var pf=primerFeats(o.doc), h='';
  h+='<div class="seg sm">'+
     [['auto',o.autoLabel||T('otomatik tasarla')],
      ['feat',T('plazmitteki primerler')+(pf.length?' ('+pf.length+')':'')],
      ['manual',T('kendi primerlerim')]].map(function(x){
       return '<button class="'+((o.mode||'auto')===x[0]?'on':'')+
         '"'+((x[0]==='feat'&&!pf.length)?' disabled':'')+
         ' onclick="'+o.setMode+'(\''+x[0]+'\')">'+x[1]+'</button>';
     }).join('')+'</div>';
  if((o.mode||'auto')==='feat'){
    if(!pf.length) return h+'<div class="note warn">'+T('Bu dizide kayıtlı primer yok. Primer sekmesinden ekleyebilir ya da kendi diziniz girebilirsiniz.')+'</div>';
    ['F','R'].forEach(function(dir){
      var cur=(dir==='F'?o.fwd:o.rev);
      h+='<label class="fl">'+(dir==='F'?T('İleri primer'):T('Geri primer'))+'</label>';
      h+='<select class="inp" onchange="'+(dir==='F'?o.pickF:o.pickR)+'(this.value)">';
      h+='<option value="">'+T('— seçin —')+'</option>';
      pf.forEach(function(p){
        h+='<option value="'+p.seq+'"'+(cur===p.seq?' selected':'')+'>'+
           esc(trunc(p.name,22))+' · '+p.seq.length+' nt · '+(p.strand<0?'←':'→')+
           (p.tm?' · Tm '+p.tm.toFixed(0)+'°':'')+'</option>';
      });
      h+='</select>';
    });
  } else if((o.mode||'auto')==='manual'){
    h+='<label class="fl">'+T('İleri primer (5′→3′)')+'</label>'+
       '<textarea class="inp m" rows="2" placeholder="ATG..." autocapitalize="characters" '+
       'autocorrect="off" spellcheck="false" oninput="'+o.setF+'(this.value)">'+esc(o.fwd||'')+'</textarea>';
    h+='<label class="fl">'+T('Geri primer (5′→3′)')+'</label>'+
       '<textarea class="inp m" rows="2" placeholder="TTA..." autocapitalize="characters" '+
       'autocorrect="off" spellcheck="false" oninput="'+o.setR+'(this.value)">'+esc(o.rev||'')+'</textarea>';
    h+='<button class="btn sec" onclick="showCloning()">'+T('Ürünü hesapla')+'</button>';
  }
  return h;
}
/* hesaplanan PCR ürününü özetle */
function pcrSummary(r,label){
  if(!r) return '';
  if(r.err) return '<div class="err">'+esc(r.err)+'</div>';
  var h='<div class="kv"><span class="k">'+(label||T('Ürün'))+'</span><span class="v"><b>'+
     num(r.amp.length)+' bp</b> · '+T('kalıpta')+' '+num(r.coreStart)+'–'+num(r.coreEnd)+
     (r.wrapped?' ('+T('kökenden geçiyor')+')':'')+'</span></div>';
  h+=oligoRow('F',r.fwd,(r.tailF.length?T('kuyruk')+' '+r.tailF.length+' nt + ':'')+
     r.annF+' nt '+T('oturan')+' · Tm '+(r.tmF?r.tmF.toFixed(1):'—')+'°C');
  h+=oligoRow('R',r.rev,(r.tailR.length?T('kuyruk')+' '+r.tailR.length+' nt + ':'')+
     r.annR+' nt '+T('oturan')+' · Tm '+(r.tmR?r.tmR.toFixed(1):'—')+'°C');
  (r.warn||[]).forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
  return h;
}

function setPMode(m){ CL.pMode=m; showCloning(); }
function setPF(v){ CL.pF=String(v||'').toUpperCase().replace(/[^ACGT]/g,''); if(CL.pMode==='feat') showCloning(); }
function setPR(v){ CL.pR=String(v||'').toUpperCase().replace(/[^ACGT]/g,''); if(CL.pMode==='feat') showCloning(); }
function setVPMode(m){ CL.vpMode=m; showCloning(); }
function setVPF(v){ CL.vpF=String(v||'').toUpperCase().replace(/[^ACGT]/g,''); if(CL.vpMode==='feat') showCloning(); }
function setVPR(v){ CL.vpR=String(v||'').toUpperCase().replace(/[^ACGT]/g,''); if(CL.vpMode==='feat') showCloning(); }

function insEnzChips(){
  var ins=CL.ins; if(!ins||!ins.seq) return '';
  var names=Object.keys(ENZ), cs=[];
  for(var i=0;i<names.length;i++){
    var n=cutsOn(ins.seq,!!ins.circular,names[i]).length;
    if(n>=1&&n<=6) cs.push({name:names[i],site:ENZ[names[i]],n:n});
  }
  cs.sort(function(a,b){return a.name<b.name?-1:1;});
  var h='<div class="enzq"><input class="inp" id="qins" placeholder="'+
        T('enzim ara — ad ya da dizi')+'" autocapitalize="off" autocorrect="off" spellcheck="false" '+
        'oninput="filtEnz(this,\'qins\')"><button class="eqx" onclick="this.previousSibling.value=\'\';filtEnz(this.previousSibling,\'qins\')">✕</button></div>';
  h+='<div class="enzpick scrollbox sm" data-q="qins">';
  for(i=0;i<cs.length;i++){
    var on=CL.insEnz.indexOf(cs[i].name)>=0;
    h+='<button class="chip'+(on?' on':'')+'" data-n="'+cs[i].name+'" data-s="'+cs[i].site+
       '" onclick="toggleInsEnz(\''+cs[i].name+'\')">'+cs[i].name+'<em>'+cs[i].n+'</em></button>';
  }
  return h+'</div><div class="note sm" id="qinsn"></div>';
}
function toggleInsEnz(n){
  var i=CL.insEnz.indexOf(n);
  if(i>=0) CL.insEnz.splice(i,1); else CL.insEnz.push(n);
  CL.insEnzSet=true; CL.insFrag=undefined; showCloning();
}

/* omurgayı ters PCR ile çoğaltma arayüzü */
function vecPcrUI(){
  var P=clVec();
  var h=primerSrcUI({doc:P, mode:CL.vpMode, fwd:CL.vpF, rev:CL.vpR,
    setMode:'setVPMode', setF:'setVPF', setR:'setVPR', pickF:'setVPF', pickR:'setVPR',
    autoLabel:T('aralıktan tasarla')});
  if((CL.vpMode||'auto')!=='auto'){
    var up=pcrFromPrimers(P.seq,P.circular,CL.vpF||'',CL.vpR||'');
    h+=pcrSummary(up,T('Omurga ürünü'));
    if(!up.err){
      h+=cutPreview({len:P.len, circular:P.circular, label:trunc(P.name,22),
                     cuts:[{pos:up.coreStart,enz:'F'},{pos:up.coreEnd,enz:'R'}],
                     span:[up.coreStart,up.coreEnd], col:'#5fcf8a'});
      h+='<div class="note sm">'+T('Yeşil: primerlerin çoğalttığı omurga')+'</div>';
      var gone=P.len-up.core.length;
      h+='<div class="kv"><span class="k">'+T('Kalan omurga')+'</span><span class="v"><b>'+
         num(up.amp.length)+' bp</b>'+(gone>0?' · '+num(gone)+' bp '+T('çıkarıldı'):'')+'</span></div>';
      h+='<div class="note">'+T('PCR sonrası DpnI ile kalıbı sindirin.')+'</div>';
    }
    h+='<label class="fl">'+T('İnsert kaynağı')+'</label>'+srcPicker('clSrc',CL.insFrom);
    h+='<div class="btnrow"><button class="btn sec" onclick="readInsert()">'+T('İnserti oku')+'</button></div>';
    h+='<textarea id="clBox" placeholder="'+T('insert dizisini yapıştırın (FASTA, GenBank ya da düz dizi)')+
       '" autocapitalize="off" autocorrect="off" spellcheck="false">'+esc(CL.insSeq)+'</textarea>';
    return h;
  }
  h+='<div class="note">'+T('Vektör halkası, seçilen aralığın dışına bakan primerlerle çoğaltılır. Aralığı boş bırakırsanız (A=B) hiçbir şey çıkarılmaz, yalnızca halka açılır.')+'</div>';
  var A=Math.max(1,Math.min(P.len,CL.vpA||(SEL?SEL.a+1:1)));
  var B=Math.max(A,Math.min(P.len,CL.vpB||(SEL?SEL.b:A)));
  h+='<label class="fl">'+T('Çıkarılacak aralık (1-tabanlı)')+'</label>';
  h+='<div class="row2"><div><input class="inp" type="number" value="'+A+
     '" oninput="CL.vpA=+this.value"></div><div><input class="inp" type="number" value="'+B+
     '" oninput="CL.vpB=+this.value"></div></div>';
  h+='<button class="btn sec" onclick="showCloning()">'+T('Aralığı uygula')+'</button>';
  h+='<label class="fl">'+T('Primer uçlarına eklenecek')+'</label>';
  h+='<div class="seg sm">'+
     [['none',T('hiçbir şey (kör uç / KLD)')],['enz',T('restriksiyon bölgesi')],
      ['gib',T('insert ile 20 nt örtüşme')]].map(function(x){
       return '<button class="'+((CL.vpAdd||'none')===x[0]?'on':'')+
         '" onclick="CL.vpAdd=\''+x[0]+'\';showCloning()">'+x[1]+'</button>';
     }).join('')+'</div>';
  var addF='', addR='';
  if((CL.vpAdd||'none')==='enz'){
    h+=enzChips(CL.vecEnz,'toggleVecEnz',99,'qvpcr',null,clVec());
    if(CL.vecEnz.length){
      addF='GCGTAC'+ENZ[CL.vecEnz[0]];
      addR='GCGTAC'+ENZ[CL.vecEnz[CL.vecEnz.length>1?1:0]];
    }
  } else if((CL.vpAdd||'none')==='gib'){
    if(CL.ins&&CL.ins.seq&&CL._build&&CL._build.ins){
      var iseq=CL._build.ins.seq;
      addF=rc(iseq.slice(-20)); addR=iseq.slice(0,20);
      addF=iseq.slice(-20); addR=rc(iseq.slice(0,20));
      h+='<div class="note sm">'+T('İnsertin uçlarından 20 nt eklendi — Gibson/HiFi için.')+'</div>';
    } else h+='<div class="note warn">'+T('Önce aşağıdan insert okuyun.')+'</div>';
  }
  var r=invPcr(P.seq,P.circular,A,B,addF,addR);
  h+=cutPreview({len:P.len, circular:P.circular, label:trunc(P.name,22),
                 cuts:[{pos:A,enz:'F'},{pos:B,enz:'R'}],
                 span:[(B%P.len)+1, ((A-2+P.len)%P.len)+1], col:'#5fcf8a'});
  h+='<div class="note sm">'+T('Yeşil: PCR ile çoğaltılacak omurga; F/R primerlerin başladığı yerler')+'</div>';
  h+='<div class="kv"><span class="k">'+T('Kalan omurga')+'</span><span class="v"><b>'+
     num(r.keep)+' bp</b>'+(B>A?' · '+num(B-A+1)+' bp '+T('çıkarıldı'):'')+'</span></div>';
  h+='<h3 class="sub">'+T('Ters PCR primerleri')+'</h3>';
  h+=oligoRow('F',r.fwd,(addF?T('ek')+' '+addF.length+' nt + ':'')+r.annF+' nt '+T('oturan')+
     ' · Tm '+(r.tmF?r.tmF.toFixed(1):'—')+'°C');
  h+=oligoRow('R',r.rev,(addR?T('ek')+' '+addR.length+' nt + ':'')+r.annR+' nt '+T('oturan')+
     ' · Tm '+(r.tmR?r.tmR.toFixed(1):'—')+'°C');
  h+='<div class="note">'+T('PCR sonrası DpnI ile kalıbı sindirin. Kör uçlu ürünü KLD (kinaz-ligaz-DpnI) ile kapatabilir, ya da eklediğiniz bölgelerle kesip ligasyon veya Gibson yapabilirsiniz.')+'</div>';
  h+='<label class="fl">'+T('İnsert kaynağı')+'</label>'+srcPicker('clSrc',CL.insFrom);
  h+='<div class="btnrow"><button class="btn sec" onclick="readInsert()">'+T('İnserti oku')+'</button></div>';
  h+='<textarea id="clBox" placeholder="'+T('insert dizisini yapıştırın (FASTA, GenBank ya da düz dizi)')+
     '" autocapitalize="off" autocorrect="off" spellcheck="false">'+esc(CL.insSeq)+'</textarea>';
  return h;
}

function reCloneUI(){
  var V=clVec();
  if(!V) return '<div class="empty">'+T('Önce bir harita açın.')+'</div>';
  var h='<label class="fl">'+T('Vektör')+'</label>'+
    srcPicker('reVec',CL.vecFrom||('o'+ACTIVE),
      {ph:T('— vektörü seçin —'),onchange:'setVecFrom(this.value)'});
  h+='<div class="kv"><span class="k">'+T('Vektör')+'</span><span class="v">'+
     esc(trunc(V.name,22))+' · '+num(V.len)+' bp · '+
     (V.circular?T('dairesel'):T('lineer'))+'</span></div>';
  h+='<div class="seg sm">'+
     [['cut',T('enzimle kes')],['pcr',T('PCR ile çoğalt')]].map(function(x){
       return '<button class="'+((CL.vecMode||'cut')===x[0]?'on':'')+
         '" onclick="CL.vecMode=\''+x[0]+'\';CL.vecFrag=undefined;showCloning()">'+x[1]+'</button>';
     }).join('')+'</div>';
  var back=null, vpcr=null;
  if((CL.vecMode||'cut')==='pcr') return h+vecPcrUI();
  h+='<div class="note">'+T('Vektörü açacak enzimleri seçin (bir ya da iki).')+'</div>';
  h+=enzChips(CL.vecEnz,'toggleVecEnz',4,'qvec',null,clVec());
  if(!CL.vecEnz.length) return h+'<div class="empty">'+T('Enzim seçin.')+'</div>';

  var VF=cutFragments(V.seq,V.circular,CL.vecEnz);
  if(!VF.frags.length) return h+'<div class="empty">'+T('Bu enzimler vektörü kesmiyor.')+'</div>';
  var vf=VF.frags.slice().sort(function(a,b){return b.len-a.len;});
  h+='<label class="fl">'+T('Omurga parçası')+'</label><div class="fraglist">';
  for(var i=0;i<Math.min(vf.length,6);i++){
    var f=vf[i], on=(CL.vecFrag===undefined?i===0:CL.vecFrag===i);
    h+='<div class="frag'+(on?' on':'')+'" onclick="CL.vecFrag='+i+';showCloning()">'+
       '<b>'+num(f.len)+' bp</b><span>'+num(f.start)+'–'+num(f.end)+'</span>'+
       '<em>'+endLabel(f.left)+' ··· '+endLabel(f.right)+'</em>'+
       (on?'<u>'+T('omurga')+'</u>':'')+'</div>';
  }
  h+='</div>';
  back=vf[CL.vecFrag===undefined?0:Math.min(CL.vecFrag,vf.length-1)];
  h+=cutPreview({len:V.len, circular:V.circular, label:trunc(V.name,22),
                 cuts:cutsForPreview(V.seq,V.circular,CL.vecEnz),
                 span:[back.start,back.end], col:'#5fcf8a'});
  h+='<div class="note sm">'+T('Yeşil: klonlamada kullanılacak omurga')+'</div>';

  h+='<label class="fl">'+T('İnsert kaynağı')+'</label>'+srcPicker('clSrc',CL.insFrom);
  h+='<div class="btnrow"><button class="btn sec" onclick="readInsert()">'+T('İnserti oku')+'</button></div>';
  h+='<textarea id="clBox" placeholder="'+T('insert dizisini yapıştırın (FASTA, GenBank ya da düz dizi)')+
     '" autocapitalize="off" autocorrect="off" spellcheck="false">'+esc(CL.insSeq)+'</textarea>';
  if(CL.ins&&CL.ins.seq){
    var ins=CL.ins;
    h+='<div class="kv"><span class="k">'+T('İnsert kaynağı')+'</span><span class="v">'+
       esc(trunc(ins.name,20))+' · '+num(ins.seq.length)+' bp'+
       (ins.features&&ins.features.length?' · '+ins.features.length+' feature':'')+'</span></div>';
    /* --- insert nasıl alınacak? --- */
    h+='<div class="seg sm">'+
       [['cut',T('enzimle kes')],['reg',T('bölge / feature → PCR')]].map(function(x){
         return '<button class="'+(CL.insMode===x[0]||(!CL.insMode&&x[0]==='cut')?'on':'')+
           '" onclick="CL.insMode=\''+x[0]+'\';CL.insFrag=undefined;showCloning()">'+x[1]+'</button>';
       }).join('')+'</div>';
    var mode=CL.insMode||'cut';
    /* insert enzimleri kullanıcı ayrıca seçmediyse vektörle aynı kalsın */
    if(!CL.insEnzSet&&CL.insEnz.join()!==CL.vecEnz.join()) CL.insEnz=CL.vecEnz.slice();
    var frag=null, pcr=null;

    if(mode==='cut'){
      h+='<label class="fl">'+T('İnserti kesecek enzimler')+'</label>';
      h+='<div class="note sm">'+T('Varsayılan olarak vektörle aynı; farklıysa buradan değiştirin.')+'</div>';
      h+=insEnzChips();
      var I=cutFragments(ins.seq,ins.circular,CL.insEnz);
      var cands=I.frags.filter(function(f){return f.left.enz&&f.right.enz;});
      if(!cands.length&&I.frags.length) cands=I.frags;
      if(!cands.length){
        h+='<div class="err">'+T('İnsert bu enzimlerle kesilmiyor.')+'</div>';
        h+=cutPreview({len:ins.seq.length, circular:!!ins.circular, label:trunc(ins.name,22),
                       cuts:cutsForPreview(ins.seq,!!ins.circular,CL.insEnz), col:'#6fc3e8'});
        h+='<div class="note">'+T('Bölge/feature → PCR sekmesine geçip uçlara siteleri primerle ekleyebilirsiniz.')+'</div>';
      } else {
        /* omurgaya oturan parçalar önce gelsin — varsayılan çalışan olsun */
        cands.forEach(function(g){
          var a={seq:g.seq,left:g.left,right:g.right}, r2=flipFrag(a);
          g._fit=(endsFit(back.right,a.left)&&endsFit(a.right,back.left))||
                 (endsFit(back.right,r2.left)&&endsFit(r2.right,back.left));
        });
        cands.sort(function(a,b){
          if(a._fit!==b._fit) return a._fit?-1:1;
          return b.len-a.len;
        });
        if(I.frags.length>3)
          h+='<div class="note warn">'+T('İnsert dizisi')+' '+(I.frags.length-1)+' '+
             T('yerden kesiliyor — iç kesim var')+'.</div>';
        h+='<label class="fl">'+T('İnsert parçası')+'</label><div class="fraglist">';
        for(i=0;i<Math.min(cands.length,6);i++){
          var g=cands[i], on2=(CL.insFrag===undefined?i===0:CL.insFrag===i);
          h+='<div class="frag'+(on2?' on':'')+(g._fit?' fit':'')+
             '" onclick="CL.insFrag='+i+';showCloning()">'+
             '<b>'+num(g.len)+' bp</b><span>'+num(g.start)+'–'+num(g.end)+
             (g._fit?' · '+T('omurgaya uyar'):'')+'</span>'+
             '<em>'+endLabel(g.left)+' ··· '+endLabel(g.right)+'</em>'+
             (on2?'<u>'+T('insert')+'</u>':'')+'</div>';
        }
        h+='</div>';
        frag=cands[CL.insFrag===undefined?0:Math.min(CL.insFrag,cands.length-1)];
        h+=cutPreview({len:ins.seq.length, circular:!!ins.circular, label:trunc(ins.name,22),
                       cuts:cutsForPreview(ins.seq,!!ins.circular,CL.insEnz),
                       span:[frag.start,frag.end], col:'#6fc3e8'});
        h+='<div class="note sm">'+T('Mavi: klonlanacak insert')+'</div>';
      }
    } else {
      /* bölge ya da feature seç, uçlara enzim bölgesi ekleyen primerlerle çoğalt */
      if(ins.features&&ins.features.length){
        h+='<label class="fl">'+T('Feature seç')+'</label><div class="fraglist">';
        var fl=ins.features.slice().sort(function(x,y){return (y.end-y.start)-(x.end-x.start);});
        for(i=0;i<Math.min(fl.length,8);i++){
          var ff=fl[i], onf=(CL.insFeat===i);
          h+='<div class="frag'+(onf?' on':'')+'" onclick="CL.insFeat='+i+';CL.insA='+ff.start+';CL.insB='+ff.end+';showCloning()">'+
             '<b>'+esc(trunc(ff.name,16))+'</b><span>'+num(ff.start)+'–'+num(ff.end)+'</span>'+
             '<em>'+esc(ff.type||'')+' · '+num(ff.end-ff.start+1)+' bp</em>'+
             (onf?'<u>'+T('seçili')+'</u>':'')+'</div>';
        }
        h+='</div>';
      }
      h+='<label class="fl">'+T('Aralık (1-tabanlı)')+'</label>';
      h+='<div class="row2"><div><input class="inp" id="clA" type="number" value="'+(CL.insA||1)+
         '" oninput="CL.insA=+this.value"></div>'+
         '<div><input class="inp" id="clB" type="number" value="'+(CL.insB||Math.min(ins.seq.length,600))+
         '" oninput="CL.insB=+this.value"></div></div>';
      h+='<button class="btn sec" onclick="showCloning()">'+T('Aralığı uygula')+'</button>';
      h+=primerSrcUI({doc:ins, mode:CL.pMode, fwd:CL.pF, rev:CL.pR,
        setMode:'setPMode', setF:'setPF', setR:'setPR', pickF:'setPF', pickR:'setPR',
        autoLabel:T('bölgeden tasarla')});
      if((CL.pMode||'auto')!=='auto'){
        var up=pcrFromPrimers(ins.seq,!!ins.circular,CL.pF||'',CL.pR||'');
        h+=pcrSummary(up);
        if(!up.err){
          frag={seq:up.amp, start:1, end:up.amp.length,
                left:{type:'blunt',ov:''}, right:{type:'blunt',ov:''},
                srcStart:up.coreStart, srcEnd:up.coreEnd, srcOff:up.coreOffset};
          if(CL.insEnz.length){
            var dg=cutFragments(up.amp,false,CL.insEnz);
            var pk=pickInsertFrag(dg.frags,CL.insEnz);
            pk.warn.forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
            if(pk.frag){
              frag=pk.frag;
              frag.srcStart=up.coreStart+Math.max(0,frag.start-1-up.coreOffset);
              frag.srcEnd=frag.srcStart+frag.seq.length-1;
              h+='<div class="kv"><span class="k">'+T('Kesilince')+'</span><span class="v"><b>'+
                 num(frag.seq.length)+' bp</b> · '+endLabel(frag.left)+' ··· '+endLabel(frag.right)+'</span></div>';
            } else h+='<div class="note">'+T('Kör uçlu/Gibson olarak kullanılacak.')+'</div>';
          }
          h+=cutPreview({len:ins.seq.length, circular:!!ins.circular, label:trunc(ins.name,22),
                         cuts:[{pos:up.coreStart,enz:'F'},{pos:up.coreEnd,enz:'R'}],
                         span:[up.coreStart,up.coreEnd], col:'#6fc3e8'});
          h+='<div class="note sm">'+T('Mavi: primerlerin çoğalttığı bölge')+'</div>';
        }
        pcr=null;
      } else {
      var A=Math.max(1,Math.min(ins.seq.length,CL.insA||1));
      var B=Math.max(A,Math.min(ins.seq.length,CL.insB||Math.min(ins.seq.length,600)));
      pcr=pcrWithSites(ins.seq,A,B,CL.insEnz.length?CL.insEnz:CL.vecEnz);
      if(pcr){
        h+='<div class="kv"><span class="k">'+T('Amplikon')+'</span><span class="v"><b>'+
           num(pcr.amp.length)+' bp</b> · '+T('kesilince')+' '+num(pcr.insert.seq.length)+' bp</span></div>';
        h+='<h3 class="sub">'+T('PCR primerleri')+'</h3>';
        h+=oligoRow('F',pcr.fwd,pcr.eF+' '+T('bölgesi')+' + '+pcr.annF+' nt '+T('oturan')+' · Tm '+pcr.tmF.toFixed(1)+'°C');
        h+=oligoRow('R',pcr.rev,pcr.eR+' '+T('bölgesi')+' + '+pcr.annR+' nt '+T('oturan')+' · Tm '+pcr.tmR.toFixed(1)+'°C');
        h+='<div class="note">'+T('5′ uçlara 6 nt dolgu + restriksiyon bölgesi eklendi; enzimlerin uçtan kesebilmesi için gerekli.')+'</div>';
        frag=pcr.insert;
        h+=cutPreview({len:ins.seq.length, circular:!!ins.circular, label:trunc(ins.name,22),
                       cuts:[{pos:A,enz:pcr.eF},{pos:B,enz:pcr.eR}],
                       span:[A,B], col:'#6fc3e8'});
        h+='<div class="note sm">'+T('Mavi: PCR ile çoğaltılacak bölge; kenarlardaki etiketler primere eklenen bölgelerdir')+'</div>';
        (pcr.warn||[]).forEach(function(w){ h+='<div class="note warn">'+esc(w)+'</div>'; });
      } else {
        h+='<div class="err">'+T('Bu bölge ve enzimlerle primer tasarlanamadı.')+'</div>';
      }
      }
    }

    if(frag){
      var fw={seq:frag.seq,left:frag.left,right:frag.right,name:T('insert'),len:frag.seq.length,src:'ins'};
      var rv=flipFrag(fw); rv.name=T('insert (ters)');
      var bb={seq:back.seq,left:back.left,right:back.right,name:T('omurga'),len:back.len,src:'vec'};
      var okF=endsFit(bb.right,fw.left)&&endsFit(fw.right,bb.left);
      var okR=endsFit(bb.right,rv.left)&&endsFit(rv.right,bb.left);
      if(okF||okR){
        var useRev=(CL.insDir==='rev'&&okR)||!okF;
        CL._build={bb:bb, ins:useRev?rv:fw, back:back, frag:frag, pcr:pcr||null, vecDoc:V,
                   insSrc:ins, flipped:useRev, fragLen:frag.seq.length,
                   fragStart:(mode==='cut'?frag.start:(frag.srcStart||1)),
                   fragEnd:(mode==='cut'?frag.end:(frag.srcEnd||frag.seq.length)),
                   fragOff:(mode==='cut'?0:(frag.ampOff||0))};
        if(okF&&okR)
          h+='<div class="seg sm">'+
             '<button class="'+(!useRev?'on':'')+'" onclick="CL.insDir=\'fwd\';showCloning()">'+T('düz')+'</button>'+
             '<button class="'+(useRev?'on':'')+'" onclick="CL.insDir=\'rev\';showCloning()">'+T('ters')+'</button></div>';
        var usedIns=useRev?rv:fw;
        h+='<div class="okbox"><b>✓ '+T('Klonlanabilir')+'</b><span>'+
           num(bb.len+frag.seq.length)+' bp '+T('dairesel ürün')+' · '+
           (okF&&okR?T('her iki yönde de bağlanır'):useRev?T('yalnız ters yönde bağlanır'):
            T('yalnız düz yönde bağlanır'))+'</span></div>';
        h+=productPreview(bb.len,frag.seq.length,
             endLabel(usedIns.right),endLabel(bb.right),useRev);
        h+='<button class="btn" onclick="buildRE()">'+T('Klonla ve haritayı aç')+'</button>';
      } else {
        var why=whyNoFit(bb,fw);
        var whyR=whyNoFit(bb,rv);
        h+='<div class="badbox"><b>✕ '+T('Bu haliyle bağlanmaz')+'</b><span>'+
           esc((why.length<=whyR.length?why:whyR).join(' · '))+'</span></div>';
        h+='<div class="note">'+T('Omurga uçları')+': '+endLabel(bb.left)+' / '+endLabel(bb.right)+
           ' — '+T('insert uçları')+': '+endLabel(fw.left)+' / '+endLabel(fw.right)+'</div>';
        h+='<div class="note">'+T('Çözüm: insert için vektörle aynı enzim çiftini seçin, ya da PCR sekmesinden primer uçlarına o bölgeleri ekletin. Küt uçlu birleştirme için her iki tarafı da küt bırakan enzimler kullanın.')+'</div>';
      }
    }
  }
  return h;
}
/* seçilen aralığı, uçlarına restriksiyon bölgesi ekleyen primerlerle çoğalt */
function pcrWithSites(seq,A,B,enzs){
  if(!enzs||!enzs.length) return null;
  var eF=enzs[0], eR=enzs.length>1?enzs[1]:enzs[0];
  if(!ENZ[eF]||!ENZ[eR]) return null;
  var core=seq.slice(A-1,B);
  if(core.length<30) return null;
  /* oturan kısım: hedef Tm ~60 */
  function anneal(s){
    var best=24,bd=1e9;
    for(var n=18;n<=36&&n<=s.length;n++){
      var t=tmNN(s.slice(0,n),{});
      if(t===null) continue;
      var d=Math.abs(t-60);
      if(d<bd){ bd=d; best=n; }
      if(t>62) break;
    }
    return best;
  }
  var aF=anneal(core), aR=anneal(rc(core));
  var pad='AAGCTT'.slice(0,0)+'TTAAGC';          /* 6 nt dolgu */
  pad='GCGTAC';
  var fwd=pad+ENZ[eF]+core.slice(0,aF);
  var rev=pad+ENZ[eR]+rc(core).slice(0,aR);
  var amp=pad+ENZ[eF]+core+rc(pad+ENZ[eR]);
  var d=cutFragments(amp,false,[eF,eR]);
  var pk0=pickInsertFrag(d.frags,[eF,eR]);
  if(!pk0.frag) return null;
  var mid=[pk0.frag];
  var coreOff=pad.length+ENZ[eF].length;            /* amplikonda core'un başlangıcı (0-tabanlı) */
  var ms=mid[0];
  ms.srcStart=A+Math.max(0,(ms.start-1)-coreOff);
  ms.srcEnd=Math.min(B,ms.srcStart+ms.seq.length-1);
  return {fwd:fwd,rev:rev,amp:amp,insert:ms,coreOffset:coreOff,warn:pk0.warn,
          eF:eF,eR:eR,annF:aF,annR:aR,
          tmF:tmNN(core.slice(0,aF),{}),tmR:tmNN(rc(core).slice(0,aR),{})};
}
function endLabel(e){
  if(!e||e.raw) return T('ham uç');
  if(e.type==='blunt') return (e.enz||'')+' '+T('küt');
  return (e.enz||'')+' '+e.type+'′ '+trunc(e.ov,10);
}
function readInsert(){
  var sel=document.getElementById('clSrc'), box=document.getElementById('clBox');
  var v=sel?sel.value:(CL.insFrom||'paste');
  CL.insFrom=v;
  if(box) CL.insSeq=box.value||'';
  CL.ins=srcSeq(v,'clBox');
  CL.insFrag=undefined;
  if(!CL.ins.seq||CL.ins.seq.length<10){ sheetError(T('Insert dizisi okunamadı.')); return; }
  showCloning();
}
/* vektör/insert feature'larını ürüne taşı */
/* Kaynak feature'larını klonlama ürününe taşı.
   Tamamı gelen feature adıyla gelir; bir kısmı gelen de gelir, ama adının yanına
   feature'ın KENDİ içindeki aralığı yazılır — "EGFP (1–240)" gibi. Eksi iplikteki
   feature'da 1. konum feature'ın biyolojik başlangıcıdır. Kökenden dolanan
   feature'ın iki parçası ayrı ayrı taşınır.                                      */
function carryFeatures(srcFeats,srcLen,fragStart,fragLen,flipped,destOffset,tag){
  var out=[];
  if(!srcFeats||!srcLen||!fragLen) return out;
  for(var i=0;i<srcFeats.length;i++){
    var f=srcFeats[i];
    var featLen=((f.end-f.start+srcLen)%srcLen)+1;          /* sarmayı da kapsar */
    var ls=(((f.start-fragStart)%srcLen)+srcLen)%srcLen;    /* parça içi 0-tabanlı */
    var b1=ls+featLen-1, pieces=[];
    if(ls<fragLen&&b1>=ls) pieces.push({ls:ls, le:Math.min(b1,fragLen-1), off:0});
    if(b1>=srcLen){                                          /* kökenden dolanan kuyruk */
      var le2=Math.min(b1-srcLen,fragLen-1);
      if(le2>=0) pieces.push({ls:0, le:le2, off:srcLen-ls});
    }
    /* Parça tüm diziyse (yalnızca köken kaydırma) feature bölünmez: tek kayıt
       olarak, başı sonundan büyük biçimde kökeni geçerek taşınır. */
    if(pieces.length===2&&fragLen===srcLen&&!destOffset){
      var a=pieces[0], c2=pieces[1];
      out.push({name:f.name, type:f.type, strand:f.strand, desc:f.desc,
                start:(flipped?fragLen-c2.le:a.ls+1), end:(flipped?fragLen-a.ls:c2.le+1),
                qual:f.qual, origin:f.origin, src:tag});
      continue;
    }
    for(var k=0;k<pieces.length;k++){
      var p=pieces[k];
      if(p.le<p.ls) continue;
      var offS=p.off+(p.ls-(p.off?0:ls)), offE=offS+(p.le-p.ls);   /* feature içi 0-tabanlı */
      if(offE<offS) continue;
      var whole=(offS===0&&offE===featLen-1);
      /* feature'ın kendi koordinatları (1-tabanlı, kendi yönünde) */
      var inFrom,inTo;
      if(f.strand===-1){ inFrom=featLen-offE; inTo=featLen-offS; }
      else { inFrom=offS+1; inTo=offE+1; }
      var ns,ne,nst=f.strand;
      if(flipped){ ns=fragLen-1-p.le; ne=fragLen-1-p.ls; nst=(f.strand===-1?1:-1); }
      else { ns=p.ls; ne=p.le; }
      var nm=f.name||'';
      if(!whole) nm=nm+' ('+inFrom+'–'+inTo+')';
      var rec={name:nm, type:f.type, strand:nst, desc:f.desc,
               start:destOffset+ns+1, end:destOffset+ne+1,
               qual:f.qual, origin:f.origin, src:tag};
      if(!whole){
        rec.partial=true; rec.partFrom=inFrom; rec.partTo=inTo; rec.fullLen=featLen;
        rec.baseName=f.name||'';
        if(f.type==='CDS'&&featLen%3===0){
          var aaF=Math.floor((inFrom-1)/3)+1, aaT=Math.ceil(inTo/3);
          rec.desc=(f.desc?f.desc+' · ':'')+T('kısmi')+': '+T('aa')+' '+aaF+'–'+aaT+
                   '/'+Math.floor(featLen/3)+(inFrom%3!==1?' · '+T('çerçeve kayması riski'):'');
        } else {
          rec.desc=(f.desc?f.desc+' · ':'')+T('kısmi')+': '+inFrom+'–'+inTo+'/'+featLen+' nt';
        }
      }
      out.push(rec);
    }
  }
  return out;
}
function buildRE(){
  var b=CL._build; if(!b) return;
  var parts=[b.bb,b.ins];
  var lig=ligate(parts,true);
  if(lig.bad.length){ sheetError(T('Uçlar uymuyor')+': '+lig.bad.join(', ')); return; }
  var V=b.vecDoc||clVec();
  var feats=carryFeatures(V.features,V.len,b.back.start,b.back.len,false,0,'vec')
    .concat(carryFeatures(b.insSrc.features,b.insSrc.seq.length,b.fragStart||1,b.fragLen||b.ins.len,
                          b.flipped,b.bb.len,'ins'));
  feats.push({name:T('insert'),type:'misc_feature',strand:b.flipped?-1:1,
              start:b.bb.len+1,end:b.bb.len+b.ins.seq.length,desc:CL.vecEnz.join('/')});
  var vecName=V.name, vecLen=V.len;
  load({name:trunc(V.name,20)+' + '+trunc(b.insSrc.name,16),
        seq:lig.seq,circular:true,features:feats,noAuto:true,
        source:T('klonlama')+' · '+CL.vecEnz.join('/'),
        proto:{method:'re', vecName:vecName, vecLen:vecLen, bbLen:b.bb.len,
               insName:b.insSrc.name, insLen:b.ins.seq.length, flipped:!!b.flipped,
               enz:CL.vecEnz.slice(), insFrom:CL.insFrom,
               primers:(b.pcr?{f:b.pcr.fwd,r:b.pcr.rev,tmF:b.pcr.tmF,tmR:b.pcr.tmR,
                               eF:b.pcr.eF,eR:b.pcr.eR}:null),
               insStart:b.bb.len+1, insEnd:b.bb.len+b.ins.seq.length},
        hist:[{t:Date.now(),w:T('Klonlamayla oluşturuldu'),
               d:T('omurga')+': '+vecName+' ('+num(b.bb.len)+' bp, '+num(vecLen)+' bp\'den) + '+
                 T('insert')+': '+b.insSrc.name+' '+num(b.fragStart)+'–'+num(b.fragEnd||0)+
                 ' ('+num(b.ins.seq.length)+' bp'+(b.flipped?', '+T('ters'):'')+') · '+
                 T('enzimler')+': '+CL.vecEnz.join(', ')},
              {t:Date.now(),w:T('Feature aktarıldı'),
               d:feats.filter(function(f){return f.partial;}).length+' '+T('kısmi')+', '+
                 feats.filter(function(f){return !f.partial;}).length+' '+T('tam')}]});
  closeSheet();
}

/* ===================== parça hazırlama (Gibson / Golden Gate) =====================
   Bir parçanın kaynağı + nasıl elde edileceği (kes / PCR / olduğu gibi) + önizleme.
   Vektör ve insert aynı bloğu kullanır; yalnız sunulan seçenekler ve renk değişir. */
function prepState(k){
  if(!CL.prep) CL.prep={};
  if(!CL.prep[k]) CL.prep[k]={from:'',mode:'',enz:[],frag:undefined,
                              pm:'range',a:0,b:0,pF:'',pR:'',pasted:null};
  return CL.prep[k];
}
function prepSet(k,f,v){
  var st=prepState(k);
  if(f==='ab'){ st.a=v[0]; st.b=v[1]; st.des=null; st.desF=''; st.desR=''; }
  else if(f==='from'){ st.from=v||''; st.frag=undefined; st.pasted=null; st.a=0; st.b=0;
                  st.pF=''; st.pR=''; st.enz=[];
                  st.des=null; st.desF=''; st.desR=''; }
  else st[f]=v;
  showCloning();
}
function prepNum(k,f,v){ prepState(k)[f]=+v||0; }
function prepNumS(k,f,v){ prepState(k)[f]=v; }
function prepEnz(s){
  var p=String(s).split('|'), k=p[0], n=p[1];
  var st=prepState(k), i=st.enz.indexOf(n);
  if(i>=0) st.enz.splice(i,1); else { if(st.enz.length>=2) st.enz.shift(); st.enz.push(n); }
  st.frag=undefined; showCloning();
}
function prepPaste(k,boxId){
  var el=document.getElementById(boxId), st=prepState(k);
  var o=srcSeq('paste',boxId);
  if(!o.seq||o.seq.length<20){ sheetError(T('En az 20 baz gerekir.')); return; }
  st.pasted=o; showCloning();
}
function prepDoc(k){
  var st=prepState(k);
  if(st.from==='paste') return st.pasted;
  return srcDoc(st.from);
}