


/* ---------- LİNEER ---------- */
function drawLinear(){
  var L=P.len,W=376,pad=12;
  if(linView.n>L)linView.n=L;
  if(linView.n<30)linView.n=30;
  var n=linView.n, c=linView.c;
  var lo=c-n/2, hi=c+n/2;
  if(!P.circular){ if(lo<0){lo=0;hi=n;} if(hi>L){hi=L;lo=Math.max(0,L-n);} }
  linView.c=(lo+hi)/2;
  var ppb=(W-2*pad)/n;
  function X(bp){ return pad+(bp-lo)*ppb; }
  /* şeritleri sadece görünen feature'lara göre hesapla — yakınlaşınca sıkışmasın */
  var vis=[];
  for(var vi=0;vi<P.features.length;vi++){
    var vf=P.features[vi];
    if(vf.end>=lo&&vf.start<=hi) vis.push(vf);}
  var nl=Math.max(1,lanesOf(vis,L));
  /* Her şeridin üstünde kaç kat dar-etiket gerektiğini önce hesapla,
     şerit yüksekliklerini ona göre ver: etiketler ne çakışır ne de noktaya düşer. */
  function xOf(bp){ return pad+(bp-lo)*ppb; }
  var tiers=[],plan=[],li;
  for(li=0;li<nl;li++) tiers.push([]);
  var pre=vis.slice().sort(function(a,b){return a.start-b.start;});
  for(li=0;li<pre.length;li++){
    var pf=pre[li], ln=Math.min(pf.lane||0,nl-1);
    var px1=Math.max(xOf(pf.start-1),-24), pxe=Math.min(xOf(pf.end),W+24);
    var plw=Math.min(pxe,W-pad)-Math.max(px1,pad);
    if(plw>34) continue;                       /* etiket çubuğun içine sığıyor */
    if(plw<=3) continue;                       /* çizilemeyecek kadar dar */
    var ptx=trunc(pf.name,16), pw=ptx.length*5.2+3;
    var pcx=(Math.max(px1,pad)+Math.min(pxe,W-pad))/2;
    var t=0,fit=false;
    while(t<5){
      var row=tiers[ln][t];
      if(row===undefined||pcx-pw/2>row+5){ tiers[ln][t]=pcx+pw/2; fit=true; break; }
      t++;}
    if(!fit) continue;                         /* beş kat da dolu: bu etiketi atla */
    plan.push({f:pf,lane:ln,tier:t,x:pcx,txt:ptx});}
  var laneTop=[],acc=0,barH=18,gapBelow=7;
  for(li=0;li<nl;li++){
    var nt=0; for(var tt=0;tt<5;tt++) if(tiers[li][tt]!==undefined)nt=tt+1;
    acc+=nt*12+(nt?4:0);
    laneTop.push(acc);
    acc+=barH+gapBelow;}
  var laneH=0, top=(ppb>=5.5?64:48), H=top+acc+8;
  var s=['<svg viewBox="0 0 '+W+' '+H+'" style="width:100%;height:auto" xmlns="http://www.w3.org/2000/svg">'];
  /* cetvel */
  s.push('<line x1="'+pad+'" y1="34" x2="'+(W-pad)+'" y2="34" stroke="#39434e" stroke-width="2"/>');
  var step=niceStep(n*8);
  for(var t=Math.ceil(lo/step)*step;t<=hi;t+=step){
    var x=X(t);
    s.push('<line x1="'+x.toFixed(1)+'" y1="27" x2="'+x.toFixed(1)+'" y2="34" stroke="#4a5663" stroke-width="1"/>');
    s.push('<text x="'+x.toFixed(1)+'" y="21" fill="#5f6d7a" font-size="9" text-anchor="middle">'+
      (t>=1000?(t/1000)+'k':t)+'</text>');}
  /* enzim kesim işaretleri (cetvelin üstünde) */
  var mcs=mapCuts(), lastX=-99, anyEnz=false;
  for(var mi=0;mi<mcs.length;mi++){
    var bp=mcs[mi].pos;
    if(bp-1<lo-2||bp-1>hi+2) continue;
    anyEnz=true;
    var ex=X(bp-1);
    s.push('<line x1="'+ex.toFixed(1)+'" y1="26" x2="'+ex.toFixed(1)+'" y2="38" stroke="#9fb3c8" stroke-width="1.1"/>');
    if(ex-lastX>44){
      var exc=Math.max(pad+14,Math.min(W-pad-14,ex));
      s.push('<text x="'+exc.toFixed(1)+'" y="9.5" fill="#8e9ba8" font-size="8" text-anchor="middle" '+
        'font-family="ui-monospace,Menlo,monospace">'+esc(mcs[mi].name)+'</text>');
      lastX=ex;
    }
  }
  if(!anyEnz){
    s.push('<text x="'+pad+'" y="10" fill="#6b7885" font-size="8.5">'+num(Math.round(lo)+1)+'</text>');
    s.push('<text x="'+(W-pad)+'" y="10" fill="#6b7885" font-size="8.5" text-anchor="end">'+num(Math.round(hi))+'</text>');
  }

  /* baz harfleri */
  if(ppb>=5.5){
    var letters='';
    for(var b=Math.max(0,Math.floor(lo));b<Math.min(L,Math.ceil(hi));b++){
      var x2=X(b+0.5);
      letters+='<text x="'+x2.toFixed(1)+'" y="47" fill="#cfd8e0" font-size="'+Math.min(12,ppb*1.3).toFixed(1)+
        '" text-anchor="middle" font-family="ui-monospace,Menlo,monospace">'+P.seq[b]+'</text>';
      letters+='<text x="'+x2.toFixed(1)+'" y="57" fill="#6b7885" font-size="'+Math.min(12,ppb*1.3).toFixed(1)+
        '" text-anchor="middle" font-family="ui-monospace,Menlo,monospace">'+comp(P.seq[b])+'</text>';}
    s.push(letters);
  }

  var fs=P.features;
  for(var i=0;i<fs.length;i++){
    var f=fs[i];
    if(f.end<lo||f.start>hi)continue;
    var lane=Math.min(f.lane||0,nl-1),y=top+laneTop[lane],h=18;
    /* görünür pencereye kırp: uzun feature'lar ekran dışına taşmasın */
    var x1=X(f.start-1),xe=X(f.end);
    var cx1=Math.max(x1,-24),cxe=Math.min(xe,W+24);
    if(cxe<-24||cx1>W+24)continue;
    var w=Math.max(2.5,cxe-cx1);
    var col=colFor(f),d;
    var endVis=(xe<=W+24), startVis=(x1>=-24);
    var ah=Math.min(6,w*0.4);
    if(f.strand===-1&&startVis)
      d='M'+(cx1+ah)+','+y+' L'+(cx1+w)+','+y+' L'+(cx1+w)+','+(y+h)+' L'+(cx1+ah)+','+(y+h)+' L'+cx1+','+(y+h/2)+' Z';
    else if(f.strand===1&&endVis)
      d='M'+cx1+','+y+' L'+(cx1+w-ah)+','+y+' L'+(cx1+w)+','+(y+h/2)+' L'+(cx1+w-ah)+','+(y+h)+' L'+cx1+','+(y+h)+' Z';
    else
      d='M'+cx1+','+y+' L'+(cx1+w)+','+y+' L'+(cx1+w)+','+(y+h)+' L'+cx1+','+(y+h)+' Z';
    s.push('<path class="farc" data-i="'+i+'" d="'+d+'" fill="'+col+'" fill-opacity="'+
      (selected===i?1:.86)+'" stroke="'+(selected===i?'#fff':'none')+'" stroke-width="1.2"/>');
    /* etiket görünen parçanın ortasında; dar olanlar sonra çakışma kontrolünden geçer */
    var lx=(Math.max(cx1,pad)+Math.min(cxe,W-pad))/2, lw=Math.min(cxe,W-pad)-Math.max(cx1,pad);
    var arrow=f.strand===-1?'◂ ':'', arrow2=f.strand===-1?'':' ▸';
    if(lw>34) s.push('<text class="farc" data-i="'+i+'" x="'+lx.toFixed(1)+'" y="'+(y+h/2+3.6).toFixed(1)+
      '" fill="#10141a" font-size="10" font-weight="600" text-anchor="middle">'+
      esc(trunc(arrow+f.name+arrow2,Math.floor(lw/6)))+'</text>');
  }

  /* dar feature etiketleri: kılavuz çizgisiyle üst katlara yerleşir — nokta yok */
  for(var sm=0;sm<plan.length;sm++){
    var S=plan[sm], sy=top+laneTop[S.lane], ly=sy-6-S.tier*12;
    s.push('<line x1="'+S.x.toFixed(1)+'" y1="'+(sy-1).toFixed(1)+'" x2="'+S.x.toFixed(1)+'" y2="'+
      (ly+2).toFixed(1)+'" stroke="'+colFor(S.f)+'" stroke-width="0.8" opacity=".55"/>');
    s.push('<text class="farc" data-i="'+P.features.indexOf(S.f)+'" x="'+S.x.toFixed(1)+'" y="'+
      ly.toFixed(1)+'" fill="#aab6c2" font-size="8" text-anchor="middle">'+esc(S.txt)+'</text>');
  }

  for(var hh=0;hh<hits.length;hh++){
    var H1=hits[hh];
    if(H1.e<lo||H1.s>hi)continue;
    var hx=X(H1.s),hw=Math.max(2,(H1.e-H1.s)*ppb);
    s.push('<rect x="'+hx.toFixed(1)+'" y="'+(top-7)+'" width="'+hw.toFixed(1)+'" height="5" fill="'+
      (hh===hitIdx?'#ff7043':'#ffd54f')+'" rx="1.5"/>');}
  s.push('</svg>');
  var pct=Math.round(n);
  return '<div id="mapstage">'+s.join('')+'</div>'+
    '<div class="ctrls"><button data-z="out">−</button><button data-z="in">+</button>'+
    '<button data-z="reset">Tümü</button><span>'+num(pct)+' bp görünüyor'+
    (ppb>=5.5?' · dizi seviyesi':'')+' · iki parmakla yakınlaştır, sürükleyerek gez</span></div>';
}

/* ---------- harita jestleri ---------- */
/* Geniş ekranda dairesel haritanın viewBox'ı kare olduğu için üstünde ve
   altında boş şerit kalıyor. Çizimin gerçek sınırlarını ölçüp kutuyu ona
   göre daraltıyoruz; jestler istemci koordinatlarıyla çalıştığı için etkilenmez. */
function trimMapBox(){
  if(innerWidth<860) return;
  var sv=document.querySelector('#mapstage svg'); if(!sv) return;
  var bb; try{ bb=sv.getBBox(); }catch(e){ return; }
  if(!bb||!bb.height||!bb.width) return;
  var vb=(sv.getAttribute('viewBox')||'').split(/\s+/).map(Number);
  if(vb.length!==4) return;
  var m=6, lin=(mapMode!=='circ');
  var y0=Math.max(vb[1],bb.y-m), y1=Math.min(vb[1]+vb[3],bb.y+bb.height+m);
  /* lineer haritada genişlik ölçeği anlamlı: yalnız boş dikey şeridi kırp */
  var x0=lin?vb[0]:Math.max(vb[0],bb.x-m);
  var x1=lin?vb[0]+vb[2]:Math.min(vb[0]+vb[2],bb.x+bb.width+m);
  if(y1-y0<40||x1-x0<40) return;
  sv.setAttribute('viewBox',x0.toFixed(1)+' '+y0.toFixed(1)+' '+
                  (x1-x0).toFixed(1)+' '+(y1-y0).toFixed(1));
}
function bindMapGestures(){
  var st=document.getElementById('mapstage');
  if(!st)return;
  var mode=null,startX=0,startY=0,d0=0,base=null;
  function dist(t){var dx=t[0].clientX-t[1].clientX,dy=t[0].clientY-t[1].clientY;
    return Math.sqrt(dx*dx+dy*dy);}
  st.addEventListener('wheel',function(e){
    if(!P) return;
    e.preventDefault();
    var k=e.deltaY<0?1.18:1/1.18;
    if(mapMode==='lin') linView.n=Math.max(30,Math.min(P.len,linView.n/k));
    else cirView.s=Math.max(1,Math.min(200,cirView.s*k));
    renderMap();
  },{passive:false});
  st.addEventListener('touchstart',function(e){
    if(e.touches.length===2){
      mode='pinch'; d0=dist(e.touches);
      base=mapMode==='lin'?{n:linView.n,c:linView.c}:{s:cirView.s,bp:cirView.bp};
      e.preventDefault();
    } else if(e.touches.length===1){
      mode='pan'; startX=e.touches[0].clientX; startY=e.touches[0].clientY;
      base=mapMode==='lin'?{n:linView.n,c:linView.c}:{s:cirView.s,bp:cirView.bp};
    }
  },{passive:false});
  st.addEventListener('touchmove',function(e){
    if(!mode||!base)return;
    if(mode==='pinch'&&e.touches.length===2){
      e.preventDefault();
      var k=dist(e.touches)/(d0||1);
      if(mapMode==='lin'){ linView.n=Math.max(30,Math.min(P.len,base.n/k)); renderMap(); }
      else { cirView.s=Math.max(1,Math.min(200,base.s*k)); renderMap(); }
    } else if(mode==='pan'&&e.touches.length===1){
      var dx=e.touches[0].clientX-startX, dy=e.touches[0].clientY-startY;
      if(Math.abs(dx)<4&&Math.abs(dy)<4)return;
      e.preventDefault();
      if(mapMode==='lin'){
        var w=st.getBoundingClientRect().width||376;
        linView.c=base.c-dx*(base.n/w);
        if(!P.circular) linView.c=Math.max(0,Math.min(P.len,linView.c));
        renderMap();
      } else {
        if(cirView.s<=1.02)return;
        var k2=400/(st.getBoundingClientRect().width||376), R=112;
        var a=(((base.bp-1)%P.len+P.len)%P.len/P.len)*2*Math.PI;
        /* teğet yönünde kayan yay uzunluğu -> baz */
        var arc=-(dx*Math.cos(a)+dy*Math.sin(a))*k2/base.s;
        cirView.bp=Math.round(base.bp+arc/(2*Math.PI*R)*P.len);
        cirView.bp=((cirView.bp-1)%P.len+P.len)%P.len+1;
        renderMap();}
    }
  },{passive:false});
  st.addEventListener('touchend',function(e){ if(e.touches.length===0){mode=null;base=null;} });
}

/* ==================================================================
   RENDER
   ================================================================== */
function curPane(){
  var b=document.querySelector('#tabs button.on'); return b?b.dataset.p:'map';
}
/* Görünmeyen paneli çizmek boşa iş: işaretleyip sekmeye geçilince çiziyoruz.
   Dizi paneli hariç — rowsMeta'yı o kuruyor ve kodon/aminoasit mantığı ona
   bakıyor, bayatlarsa yanlış kodon okunur. Maliyeti zaten birkaç ms.          */
var PANEDIRTY={feat:1,prim:1,grna:1,enz:1};
function curPane(){
  var ps=document.querySelectorAll('.pane');
  for(var i=0;i<ps.length;i++) if(ps[i].classList.contains('on')) return ps[i].id.slice(2);
  return 'map';
}
function renderPane(p){
  if(p==='feat') renderFeatures();
  else if(p==='seq') renderSeq();
  else if(p==='prim') renderPrimers();
  else if(p==='grna') renderGuides();
  else if(p==='enz') renderEnz();
  PANEDIRTY[p]=0;
}
function renderAll(){
  renderHeader(); renderMap(); renderSeq();
  PANEDIRTY={feat:1,prim:1,grna:1,enz:1};
  var cp=curPane();
  if(cp!=='map'&&cp!=='seq') renderPane(cp);
}

var _uniqT=null;
function uniqLater(doc){
  if(_uniqT) clearTimeout(_uniqT);
  _uniqT=setTimeout(function(){
    _uniqT=null;
    if(P!==doc||P._uniq!==-1) return;
    try{ P._uniq=cutSites().filter(function(e){return e.n===1;}).length; }catch(e){ P._uniq=null; }
    if(P===doc) renderHeader();
  },450);
}
function renderHeader(){
  if(!P)return;
  document.getElementById('hname').textContent=P.name;
  document.getElementById('hsub').innerHTML=
    '<span>'+num(P.len)+' bp</span>'+
    '<span class="badge">'+T(P.circular?'dairesel':'lineer')+'</span>'+
    (P.source?'<span class="badge">'+esc(T(P.source))+'</span>':'')+
    '<span class="badge">'+P.features.length+T(' feature')+(P.autoAnnotated?T(' · oto'):'')+'</span>'+
    (UNDO.length?'<span class="badge">'+UNDO.length+T(' geri alınabilir')+'</span>':'');
}
function emptyMsg(){
  return '<div class="empty">Henüz dosya açılmadı.<br><br>Sağ üstteki <b>+</b> ile GenBank (.gb), '+
    'FASTA ya da SnapGene (.dna) dosyası açın — veya örnek plazmidi yükleyin.</div>';
}
function renderMap(){
  var w=document.getElementById('mapwrap');
  if(!P){w.innerHTML=emptyMsg();return;}
  w.innerHTML=(mapMode==='circ'?drawCircular():drawLinear())+legendHTML();
  document.body.classList.toggle('linmap',mapMode!=='circ');
  trimMapBox();
  bindMapGestures();
}
function legendHTML(){
  var gc=0,i;
  for(i=0;i<P.seq.length;i++){var c=P.seq[i];if(c==='G'||c==='C')gc++;}
  var h='<div class="stats"><span>'+gcL(((gc/P.len)*100).toFixed(1))+'</span>'+
        '<span>'+P.features.length+T(' feature')+'</span>';
  /* 226 enzimin taraması uzun dizilerde onlarca ms sürüyor; her düzenlemede
     başlık için bunu yapmak yazmayı tutuklaştırıyordu. Büyük dizilerde sayım
     boşta hesaplanıp sonra yerine konur.                                      */
  if(P._uniq===undefined){
    if(P.len<=40000){ try{P._uniq=cutSites().filter(function(e){return e.n===1;}).length;}catch(e){P._uniq=null;} }
    else { P._uniq=-1; uniqLater(P); }
  }
  if(P._uniq===-1) h+='<span class="dim">'+T('enzimler sayılıyor…')+'</span>';
  else if(P._uniq!==null) h+='<span>'+P._uniq+' '+T('tek kesen enzim')+'</span>';
  h+='</div>';
  var fs=P.features.slice().sort(function(a,b){return a.start-b.start;});
  h+='<div class="legend">';
  for(i=0;i<fs.length;i++){
    var f=fs[i],idx=P.features.indexOf(f);
    h+='<span class="chip'+(selected===idx?' on':'')+'" data-i="'+idx+'"><i style="background:'+
      colFor(f)+'"></i>'+esc(trunc(f.name,20))+'<b>'+num(f.end-f.start+1)+'</b></span>';}
  return h+'</div>';
}
function renderFeatures(){
  var p=document.getElementById('p-feat');
  if(!P){p.innerHTML=emptyMsg();return;}
  if(!P.features.length){p.innerHTML='<div class="empty">'+T('Bu dizide feature bulunamadı.')+'<br><br>'+
    'Dizi sekmesinde bir bölge seçip <b>Feature ekle</b> diyebilirsiniz.</div>';return;}
  var fs=P.features.slice().sort(function(a,b){return a.start-b.start;});
  var h='<div class="sechead">'+fs.length+T(' feature')+(P.autoAnnotated?T(' · otomatik bulundu'):'')+'</div><div class="list">';
  for(var i=0;i<fs.length;i++){
    var f=fs[i],idx=P.features.indexOf(f),len=f.end-f.start+1;
    h+='<div class="row" data-i="'+idx+'"><div class="swatch" style="background:'+colFor(f)+'"></div>'+
      '<div class="main"><div class="nm">'+esc(f.name)+'</div><div class="meta">'+esc(f.type)+' · '+
      num(f.start)+'–'+num(f.end)+' · '+T(f.strand===-1?'ters':'düz')+'</div></div>'+
      '<div class="rt">'+num(len)+' bp'+(isCoding(f)?'<br>'+Math.floor(len/3)+T(' kodon'):'')+'</div></div>';}
  p.innerHTML=h+'</div>';
}

/* ---------- enzimler ---------- */
var enzFilter='unique';
/* 226 enzimin 120 kb üzerinde taranması ~70 ms sürüyor ve her çizimde iki kez
   çağrılıyordu. Sonuç diziyle birlikte saklanır; dizi değişmediği sürece
   karşılaştırma referans üzerinden olduğu için bedeli yoktur.                  */
/* Belge verilmezse etkin harita taranır. Klonlamada vektör/insert etkin
   dosyadan başkası olabildiği için çağıranlar kendi belgelerini geçer.
   srcDoc() her çağrıda yeni nesne ürettiğinden nesne üstü önbellek tutmaz;
   dizinin kendisine bakan ayrı bir önbellek var.                            */
var CUTCACHE={seq:null,circ:null,res:null};
function cutSites(doc){
  doc=doc||P;
  if(!doc||!doc.seq) return [];
  if(doc._cuts&&doc._cutsSeq===doc.seq&&doc._cutsCirc===doc.circular) return doc._cuts;
  if(CUTCACHE.seq===doc.seq&&CUTCACHE.circ===!!doc.circular) return CUTCACHE.res;
  var res=[],names=ENZNAMES,i;
  var lim=doc.len||doc.seq.length;
  var hay=doc.circular?doc.seq+doc.seq.slice(0,12):doc.seq;
  for(i=0;i<names.length;i++){
    var nm=names[i],M=ENZM[nm],pos=[];
    scanInto(hay,lim,M.a,pos);
    if(M.b) scanInto(hay,lim,M.b,pos);
    if(M.b) pos.sort(function(x,y){return x-y;});
    res.push({name:nm,site:M.site,pos:pos,n:pos.length});}
  if(doc===P){ doc._cuts=res; doc._cutsSeq=doc.seq; doc._cutsCirc=doc.circular; }
  CUTCACHE={seq:doc.seq,circ:!!doc.circular,res:res};
  return res;
}
/* Düz ACGT bölgeler indexOf ile taranır (regex'ten belirgin hızlı); yalnız
   IUPAC içerenler için derlenmiş RegExp kullanılır. Eşleyiciler bir kez
   kurulur — eskiden her taramada 452 RegExp yeniden derleniyordu.            */
function scanInto(hay,lim,m,out){
  var i=0;
  if(m.plain){
    var t=m.plain;
    while((i=hay.indexOf(t,i))>=0){ if(i<lim) out.push(i+1); i++; }
  } else {
    var re=m.re, x; re.lastIndex=0;
    while((x=re.exec(hay))!==null){ if(x.index<lim) out.push(x.index+1); re.lastIndex=x.index+1; }
  }
}
var ENZNAMES=[], ENZM={};
(function(){
  ENZNAMES=Object.keys(ENZ).sort();
  for(var i=0;i<ENZNAMES.length;i++){
    var nm=ENZNAMES[i], site=ENZ[nm], r=rc(site);
    ENZM[nm]={site:site, a:mk(site), b:(site===r?null:mk(r))};
  }
  function mk(t){
    return /^[ACGT]+$/.test(t) ? {plain:t} : {re:new RegExp(iupacRe(t),'g')};
  }
})();
/* ===================== ORF bulucu ===================== */
function findORFs(minAA,circ){
  minAA=minAA||100;
  var L=P.len, seqF=P.seq, out=[];
  var ext=(circ&&P.circular)?P.seq.slice(0,Math.min(L,3*minAA+3000)):'';
  var FULL=seqF+ext, N=FULL.length;
  function scan(s,strand){
    var n=s.length;
    for(var f=0;f<3;f++){
      var i=f;
      while(i+2<n){
        if(s.substr(i,3)==='ATG'){
          var j=i, found=false;
          while(j+2<n){
            var c=s.substr(j,3);
            if(c==='TAA'||c==='TAG'||c==='TGA'){
              found=true;
              var aa=(j-i)/3;
              if(aa>=minAA){
                /* s koordinatları (1-tabanlı) → FULL koordinatları */
                var a,b;
                if(strand===1){ a=i+1; b=j+3; }
                else { a=N-(j+2); b=N-i; }     /* rc(FULL) → FULL */
                if(a<=L) out.push({start:((a-1)%L)+1,end:((b-1)%L)+1,
                                   strand:strand,aa:aa,bp:j+3-i,
                                   wrap:(b>L)});
              }
              i=j+3; break;
            }
            j+=3;
          }
          if(!found) i+=3;         /* stop bulunamadı */
        } else i+=3;
      }
    }
  }
  scan(FULL,1);
  scan(rc(FULL),-1);
  /* aynı stop kodonunu paylaşan iç içe ORF'lerden en uzununu tut */
  var best={};
  for(var k=0;k<out.length;k++){
    var o=out[k], key=o.strand+':'+(o.strand===1?o.end:o.start);
    if(!best[key]||best[key].aa<o.aa) best[key]=o;
  }
  var res=[]; for(var q in best) if(best.hasOwnProperty(q)) res.push(best[q]);
  res.sort(function(a,b){return b.aa-a.aa;});
  return res;
}
var ORF_MIN=100;
function showORFs(){
  navTo('showORFs',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var list=findORFs(ORF_MIN,true);
  var h='<h2>'+T('ORF bulucu')+'</h2>';
  h+='<label class="fl">'+T('En kısa ORF')+'</label>'+
     '<div class="seg" id="orfseg">'+
     [50,100,200,300].map(function(v){
       return '<button data-v="'+v+'" class="'+(ORF_MIN===v?'on':'')+'" onclick="ORF_MIN='+v+';showORFs()">'+v+' aa</button>';
     }).join('')+'</div>';
  h+='<div class="kv"><span class="k">'+T('Bulunan')+'</span><span class="v">'+list.length+'</span></div>';
  if(!list.length) h+='<div class="empty">'+T('Bu eşikte ORF yok.')+'</div>';
  for(var i=0;i<Math.min(list.length,40);i++){
    var o=list[i];
    h+='<div class="frag" onclick="gotoSel('+o.start+','+Math.min(o.bp,600)+')">'+
       '<b>'+num(o.aa)+' aa</b>'+
       '<span>'+(o.strand>0?'→':'←')+' '+num(o.start)+'–'+num(o.end)+' · '+num(o.bp)+' bp</span>'+
       '<em>'+esc(trunc(translate(orfSeq(o)),44))+'</em>'+
       '<i onclick="event.stopPropagation();orfToFeature('+i+')">'+T('ekle')+'</i></div>';
  }
  window.__ORFS=list;
  h+='<div class="note">'+T('Her durdurma kodonu için en uzun ATG başlangıcı gösterilir. Dairesel dizide başlangıcı geçen ORF\'ler de taranır.')+'</div>';
  openSheet(h);
}
function orfSeq(o){
  var s;
  if(o.strand===1){
    s=(o.end>=o.start)?P.seq.slice(o.start-1,o.end):P.seq.slice(o.start-1)+P.seq.slice(0,o.end);
  } else {
    s=(o.end>=o.start)?P.seq.slice(o.start-1,o.end):P.seq.slice(o.start-1)+P.seq.slice(0,o.end);
    s=rc(s);
  }
  return s;
}
function orfToFeature(i){
  var o=window.__ORFS[i]; if(!o)return;
  addFeature('ORF '+o.aa+' aa','CDS',o.strand,o.start,o.end,o.aa+' aa');
  closeSheet(); setTab('feat');
}

/* ===================== Dizi istatistikleri ===================== */
function showStats(){
  navTo('showStats',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  var s=P.seq, n=s.length, c={A:0,C:0,G:0,T:0,N:0}, i;
  for(i=0;i<n;i++){ var b=s[i]; if(c[b]===undefined) c.N++; else c[b]++; }
  var gc=(c.G+c.C)/n*100;
  /* çift iplikli DNA molekül ağırlığı: her baz çifti iki ipliğin dNMP kütlesi toplamı.
     A·T = 313,21+304,20 ; G·C = 329,21+289,18 (Da). Lineer dizide uç fosfat düzeltmesi −61,96. */
  var mwDa=(c.A+c.T)*617.41+(c.G+c.C)*618.39+(P.circular?0:-61.96);
  var h='<h2>'+T('Dizi istatistikleri')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Uzunluk')+'</span><span class="v"><b>'+num(n)+' bp</b> · '+
     T(P.circular?'dairesel':'lineer')+'</span></div>';
  h+='<div class="kv"><span class="k">GC</span><span class="v">'+gc.toFixed(1)+'%</span></div>';
  h+='<div class="kv"><span class="k">A / T / G / C</span><span class="v m">'+
     num(c.A)+' / '+num(c.T)+' / '+num(c.G)+' / '+num(c.C)+'</span></div>';
  if(c.N) h+='<div class="kv"><span class="k">'+T('Belirsiz baz')+'</span><span class="v">'+num(c.N)+'</span></div>';
  h+='<div class="kv"><span class="k">'+T('Molekül ağırlığı')+'</span><span class="v">≈ '+
     (mwDa>=1e6?(mwDa/1e6).toFixed(2)+' MDa':(mwDa/1e3).toFixed(1)+' kDa')+'</span></div>';
  h+='<div class="kv"><span class="k">Feature</span><span class="v">'+P.features.length+'</span></div>';
  /* GC penceresi grafiği */
  var W=320,HH=70,win=Math.max(50,Math.round(n/120)),pts=[];
  for(i=0;i<120;i++){
    var st=Math.round(i*n/120), g=0,t=0;
    for(var k=0;k<win&&st+k<n;k++){ var bb=s[st+k]; if(bb==='G'||bb==='C')g++; t++; }
    pts.push(t?g/t:0.5);
  }
  var mn=Math.min.apply(null,pts), mx=Math.max.apply(null,pts);
  var rng=Math.max(0.12,mx-mn);
  var d='';
  for(i=0;i<pts.length;i++){
    var x=(i/(pts.length-1))*W, y=HH-8-((pts[i]-mn)/rng)*(HH-18);
    d+=(i?'L':'M')+x.toFixed(1)+' '+y.toFixed(1);
  }
  h+='<div class="gcplot"><svg viewBox="0 0 '+W+' '+HH+'" xmlns="http://www.w3.org/2000/svg">'+
     '<path d="'+d+'" fill="none" stroke="#5b8dd9" stroke-width="1.4"/>'+
     '<text x="2" y="9" font-size="8" fill="#7d8894">GC '+(mx*100).toFixed(0)+'%</text>'+
     '<text x="2" y="'+(HH-2)+'" font-size="8" fill="#7d8894">GC '+(mn*100).toFixed(0)+'%</text>'+
     '</svg></div>';
  h+='<div class="note">'+T('GC eğrisi')+': '+num(win)+' bp '+T('kayan pencere')+'.</div>';
  openSheet(h);
}

/* ===================== Bölgeye yönelik mutagenez primerleri =====================
   İki yöntem: QuikChange tipi (örtüşen çift) ve "etrafından" (back-to-back, KLD). */
/* QuikChange protokolünün kendi Tm formülü (Stratagene):
   Tm = 81,5 + 0,41(%GC) − 675/N − %uyumsuzluk.  NN Tm ile aynı ölçekte değildir;
   protokolün "≥78 °C" kuralı bu formüle göredir. */
function quikTm(prim,oldS,newS){
  var N=prim.length, gc=gcPct(prim);
  var mis=0, k=Math.min(oldS.length,newS.length);
  for(var i=0;i<k;i++) if(oldS[i]!==newS[i]) mis++;
  mis+=Math.abs(oldS.length-newS.length);
  var pct=N?(mis/N*100):0;
  return 81.5+0.41*gc-675/N-pct;
}
function mutPrimers(seq,pos,oldS,newS,opts){
  opts=opts||{};
  var flank=opts.flank||0, L=seq.length;
  function at(i){ return seq[((i%L)+L)%L]; }
  function take(a,n){ var s=''; for(var i=0;i<n;i++) s+=at(a+i); return s; }
  /* hedef Tm'e ulaşana kadar kolları uzat */
  function grow(leftStart,core,maxArm){
    var best=null;
    for(var arm=10;arm<=(maxArm||30);arm++){
      var up=take(leftStart-arm,arm), dn=take(leftStart+oldS.length,arm);
      var full=up+core+dn;
      var tm=tmNN(full,{});
      if(tm===null) continue;
      if(!best||Math.abs(tm-(opts.tmOpt||70))<Math.abs(best.tm-(opts.tmOpt||70)))
        best={seq:full,tm:tm,arm:arm,up:up,dn:dn};
    }
    return best;
  }
  var i0=pos-1;
  var qc=grow(i0,newS,25);
  var out={quik:null, bth:null};
  if(qc){
    out.quik={fwd:qc.seq, rev:rc(qc.seq), tm:qc.tm, len:qc.seq.length,
              arm:qc.arm, gc:gcPct(qc.seq),
              tmQC:quikTm(qc.seq,oldS,newS)};
  }
  /* back-to-back (etrafından): F = yeni dizi + aşağı akış, R = yukarı akışın rc'si */
  var fLen=opts.bLen||20, rLen=opts.bLen||20;
  var F=newS+take(i0+oldS.length,fLen);
  var Rr=take(i0-rLen,rLen);
  out.bth={fwd:F, rev:rc(Rr),
           tmF:tmNN(F.slice(newS.length),{}), tmR:tmNN(Rr,{}),
           note:T('Lineer ürün 5′ fosforile edilip kendi üzerine bağlanır (KLD).')};
  return out;
}
function showMutPrimer(){
  navTo('showMutPrimer',[]);
  if(!P){ sheetError(T('Önce bir dizi açın.')); return; }
  if(!SEL||SEL.b<=SEL.a){ sheetError(T('Değiştirilecek bölgeyi dizide seçin.')); return; }
  var oldS=P.seq.slice(SEL.a,SEL.b);
  var h='<h2>'+T('Mutagenez primeri')+'</h2>';
  h+='<div class="kv"><span class="k">'+T('Seçim')+'</span><span class="v m">'+num(SEL.a+1)+'–'+num(SEL.b)+
     ' · '+num(oldS.length)+' bp</span></div>';
  h+='<div class="pcode sm">'+trunc(oldS,60)+'</div>';
  h+='<label class="fl">'+T('Yerine gelecek dizi')+'</label>'+
     '<input class="inp m" id="mpNew" value="'+esc(MUT_NEW!==null?MUT_NEW:oldS)+
     '" autocapitalize="off" autocorrect="off" spellcheck="false">';
  h+='<div class="note">'+T('Boş bırakırsanız delesyon olur. Daha uzun bir dizi yazarsanız insersiyon.')+'</div>';
  h+='<button class="btn" onclick="runMutPrimer()">'+T('Primerleri üret')+'</button>';
  if(MUT_RES){
    var r=MUT_RES;
    h+='<h3 class="sub">'+T('QuikChange tipi (örtüşen çift)')+'</h3>';
    if(r.quik){
      h+=gibPrimerRow('F',r.quik.fwd,r.quik.fwd);
      h+=gibPrimerRow('R',r.quik.rev,r.quik.rev);
      h+='<div class="kv"><span class="k">Tm</span><span class="v"><b>'+r.quik.tm.toFixed(1)+' °C</b> '+
         T('(nearest-neighbour)')+'</span></div>';
      h+='<div class="kv"><span class="k">Tm '+T('(QuikChange formülü)')+'</span><span class="v">'+
         r.quik.tmQC.toFixed(1)+' °C'+(r.quik.tmQC>=78?' <b class="good">✓</b>':' <b class="warn">&lt;78</b>')+'</span></div>';
      h+='<div class="note">'+T('Uzunluk')+' '+r.quik.len+' nt · GC '+r.quik.gc.toFixed(0)+
         '% · '+T('her iki yanda')+' '+r.quik.arm+' nt. '+
         T('Protokolün ≥78 °C kuralı kendi formülüne göredir; NN değeri aynı ölçekte değildir. PCR sonrası DpnI ile kalıbı sindirin.')+'</div>';
    } else h+='<div class="err">'+T('Primer üretilemedi.')+'</div>';
    h+='<h3 class="sub">'+T('Etrafından (back-to-back, KLD)')+'</h3>';
    h+=gibPrimerRow('F',r.bth.fwd,r.bth.fwd);
    h+=gibPrimerRow('R',r.bth.rev,r.bth.rev);
    h+='<div class="note">'+T('Kalıba oturan kısımların Tm')+': '+
       (r.bth.tmF?r.bth.tmF.toFixed(1):'—')+' / '+(r.bth.tmR?r.bth.tmR.toFixed(1):'—')+'°C. '+
       esc(r.bth.note)+'</div>';
    h+='<button class="btn sec" onclick="applyMutEdit()">'+T('Değişikliği diziye uygula')+'</button>';
  }
  openSheet(h);
}
var MUT_NEW=null, MUT_RES=null;
function runMutPrimer(){
  var nv=(document.getElementById('mpNew').value||'').toUpperCase().replace(/[^ACGT]/g,'');
  MUT_NEW=nv;
  var oldS=P.seq.slice(SEL.a,SEL.b);
  MUT_RES=mutPrimers(P.seq,SEL.a+1,oldS,nv,{});
  showMutPrimer();
}
function applyMutEdit(){
  if(MUT_NEW===null) return;
  snapshot();
  var was=P.seq.slice(SEL.a,SEL.b);
  editSeq(SEL.a,SEL.b,MUT_NEW);
  if(P.hist&&P.hist.length) P.hist[P.hist.length-1].w=T('Nokta mutasyon uygulandı');
  hist(T('Mutagenez'), num(SEL.a+1)+': '+was+' → '+MUT_NEW);
  MUT_RES=null; MUT_NEW=null;
  closeSheet(); renderAll();
}

/* ===================== Tezgâh protokolü =====================
   Klonlama ürününün kendi kaydından çalışan bir protokol üretir. Tanısal
   kesim, ürünü insert'ü çıkarılmış hâliyle karşılaştırarak seçilir.        */
function fragLens(seq,circular,names){
  var cuts=[],i,j;
  for(i=0;i<names.length;i++){
    var c=cutsOn(seq,circular,names[i]);
    for(j=0;j<c.length;j++) cuts.push(c[j].top);
  }
  cuts=cuts.filter(function(v,k,a){return a.indexOf(v)===k;}).sort(function(a,b){return a-b;});
  var L=seq.length, out=[];
  if(!cuts.length) return [L];
  if(circular){
    for(i=0;i<cuts.length;i++){
      var len=(cuts[(i+1)%cuts.length]-cuts[i]+L)%L; if(len===0) len=L;
      out.push(len);
    }
  } else {
    var prev=0;
    for(i=0;i<cuts.length;i++){ out.push(cuts[i]-prev); prev=cuts[i]; }
    out.push(L-prev);
  }
  return out.sort(function(a,b){return b-a;});
}
/* iki bant deseni jelde ayırt edilebilir mi */
function bandGap(a,b){
  if(a.length!==b.length) return 1e6;
  var worst=0;
  for(var i=0;i<a.length;i++){
    var d=Math.abs(a[i]-b[i]), rel=d/Math.max(a[i],b[i]);
    if(d>=250&&rel>=0.12) worst=Math.max(worst,d);
  }
  return worst;
}
/* insert'lü ve insert'süz hâli ayıran tek enzim ara */
function diagDigest(prod,insStart,insEnd){
  if(!insStart||!insEnd||insEnd<=insStart) return [];
  var empty=prod.slice(0,insStart-1)+prod.slice(insEnd);
  if(empty.length<100) return [];
  var out=[];
  for(var name in ENZ){
    if(!ENZ.hasOwnProperty(name)) continue;
    var site=ENZ[name];
    if(site.length<6||/[^ACGT]/.test(site)) continue;   /* 6+ bp, dejenere olmayan */
    if(enzOverhang(name).top<0) continue;               /* IIS enzimleri atla */
    var np=cutsOn(prod,true,name).length;
    if(np<1||np>4) continue;                            /* kesmeyen işe yaramaz */
    var ne=cutsOn(empty,true,name).length;
    if(ne<1) continue;                                  /* boş vektör de lineerleşsin */
    var fp=fragLens(prod,true,[name]);
    if(fp.length>1&&fp[fp.length-1]<300) continue;      /* en küçük bant jelde görünsün */
    var fe=fragLens(empty,true,[name]);
    var gap=bandGap(fp,fe);
    if(gap<250) continue;
    out.push({enz:name, prod:fp, empty:fe, gap:gap, n:fp.length,
              diffN:fp.length!==fe.length});
  }
  out.sort(function(a,b){
    return (a.n-b.n) || (b.gap-a.gap);                  /* az bant, net fark */
  });
  return out.slice(0,5);
}
/* klonlama enzimleriyle kesim insert'i geri verir mi */
function releaseDigest(prod,insStart,insEnd,enzs){
  if(!enzs||!enzs.length||!insStart||insEnd<=insStart) return null;
  var e=enzs.filter(function(x,i,a){return ENZ[x]&&a.indexOf(x)===i;});
  if(!e.length) return null;
  var empty=prod.slice(0,insStart-1)+prod.slice(insEnd);
  var fp=fragLens(prod,true,e), fe=fragLens(empty,true,e);
  if(fp.length<2) return null;                       /* insert çıkmıyorsa anlamsız */
  if(JSON.stringify(fp)===JSON.stringify(fe)) return null;
  return {enz:e, prod:fp, empty:fe};
}
/* iki enzim için en iyi ortak NEBuffer */
function sharedBuf(names){
  var best=null;
  for(var i=0;i<NEBUF.length;i++){
    var lo=100;
    for(var j=0;j<names.length;j++){
      var inf=ENZINFO[names[j]]; if(!inf||!inf.act){ lo=0; break; }
      lo=Math.min(lo,inf.act[i]||0);
    }
    if(!best||lo>best.act) best={buf:NEBUF[i],act:lo};
  }
  return best;
}
/* plazmitteki direnç geni */
function resMarker(feats){
  var pat=[[/amp|bla\b/i,'Ampisilin',100],[/kan|neo(?!r?mycin resist.*mamm)/i,'Kanamisin',50],
           [/cam|cat\b|chlor/i,'Kloramfenikol',25],[/tet\b|tetr/i,'Tetrasiklin',10],
           [/spec|aad/i,'Spektinomisin',50],[/zeo/i,'Zeosin',25],[/gent/i,'Gentamisin',10]];
  for(var i=0;i<(feats||[]).length;i++){
    var n=feats[i].name||'';
    for(var j=0;j<pat.length;j++) if(pat[j][0].test(n)) return {ab:pat[j][1],conc:pat[j][2],from:n};
  }
  return null;
}
function protoAvail(){ return !!(P&&P.proto); }
function showProtocol(){
  navTo('showProtocol',[]);
  if(!P){ sheetError(T('Önce bir harita açın.')); return; }
  var md=buildProtocol();
  if(!md){
    sheetError(T('Bu harita bir klonlama ürünü değil. Protokol, uygulamada yapılan bir klonlamanın kaydından üretilir.'));
    return;
  }
  var h='<h2>'+T('Tezgâh protokolü')+'</h2>';
  h+='<div class="note">'+T('Bu plazmidin kendi klonlama kaydından üretildi. Süre ve sıcaklıklar NEB\'in genel önerileridir; kendi enzim lotunuzun broşürüne bakın.')+'</div>';
  h+='<div class="protobox">'+mdToHtml(md)+'</div>';
  h+='<button class="btn" onclick="copy('+JSON.stringify(md).replace(/"/g,'&quot;')+
     ',this,\''+T('kopyalandı')+'\')">'+T('Markdown olarak kopyala')+'</button>';
  h+='<button class="btn sec" onclick="dlText('+JSON.stringify(md).replace(/"/g,'&quot;')+
     ','+JSON.stringify((P.name||'protokol').replace(/[^\w\- ]/g,'')+'.md')+')">'+
     T('Dosya olarak indir')+'</button>';
  openSheet(h);
}
function mdToHtml(md){
  return md.split('\n').map(function(l){
    if(/^### /.test(l)) return '<h4>'+esc(l.slice(4))+'</h4>';
    if(/^## /.test(l)) return '<h3>'+esc(l.slice(3))+'</h3>';
    if(/^# /.test(l)) return '<h3 class="pt">'+esc(l.slice(2))+'</h3>';
    if(/^- /.test(l)) return '<div class="pl">• '+esc(l.slice(2))+'</div>';
    if(/^\s*\|/.test(l)) return '<div class="pl m">'+esc(l)+'</div>';
    if(!l.trim()) return '<div style="height:6px"></div>';
    return '<div class="pp">'+esc(l)+'</div>';
  }).join('');
}
function dlText(txt,fn){
  try{
    var b=new Blob([txt],{type:'text/markdown'}), u=URL.createObjectURL(b);
    var a=document.createElement('a'); a.href=u; a.download=fn; document.body.appendChild(a);
    a.click(); document.body.removeChild(a); setTimeout(function(){URL.revokeObjectURL(u);},2000);
  }catch(e){}
}
function buildProtocol(){
  var pr=P.proto; if(!pr) return '';
  var L=[], enzs=pr.enz||[], vb=pr.bbLen||0, il=pr.insLen||0;
  function add(s){ L.push(s); }
  add('# '+(P.name||T('klonlama'))+' — '+T('tezgâh protokolü'));
  add('');
  add(T('Yöntem')+': '+(pr.method==='gibson'?'Gibson assembly'
      :pr.method==='gg'?'Golden Gate':T('restriksiyon klonlaması')));
  add(T('Omurga')+': '+pr.vecName+' — '+num(vb)+' bp '+T('omurga parçası'));
  add(T('İnsert')+': '+pr.insName+' — '+num(il)+' bp'+(pr.flipped?' ('+T('ters yönde')+')':''));
  if(enzs.length) add(T('Enzimler')+': '+enzs.join(' + '));
  add(T('Ürün')+': '+num(P.len)+' bp');
  add('');

  if(pr.method==='re'&&enzs.length){
    var sb=sharedBuf(enzs), tmp=ENZINFO[enzs[0]]||{};
    add('## 1. '+T('Vektör kesimi'));
    add('- 1 µg '+pr.vecName);
    add('- 5 µL 10× '+(sb?sb.buf:'NEBuffer')+(sb&&sb.act<100?' ('+T('en zayıf enzim')+' %'+sb.act+')':''));
    for(var i=0;i<enzs.length;i++){
      var inf=ENZINFO[enzs[i]]||{};
      add('- 1 µL '+enzs[i]+' (10 U)'+(inf.temp&&inf.temp!==37?' — '+inf.temp+' °C':''));
    }
    add('- '+T('su ile 50 µL\'ye tamamla'));
    add((tmp.temp||37)+' °C, 1 '+T('saat')+'.');
    if(sb&&sb.act<75)
      add(T('Uyarı')+': '+T('bu enzimler tek tamponda iyi çalışmıyor; sıralı kesim yapın ya da ara saflaştırma koyun.'));
    var heats=enzs.map(function(e){return (ENZINFO[e]||{}).heat;})
                  .filter(function(x,i,a){return x&&x!=='No'&&a.indexOf(x)===i;});
    if(heats.length) add(T('Isıyla inaktivasyon')+': '+heats.join(' / ')+' °C, 20 '+T('dakika'));
    else add(T('Bu enzimler ısıyla inaktive olmuyor — kolondan geçirin.'));
    add('');
    if(enzs.length===1||enzs[0]===enzs[1]){
      add('### '+T('Tek enzim — kendi kendine kapanmayı engelleyin'));
      add(T('Kesimin son 30 dakikasında 1 µL rSAP ekleyip 37 °C\'de bekletin, sonra 65 °C 5 dakika.'));
      add('');
    }
    add('## 2. '+T('İnsert hazırlığı'));
    if(pr.insFrom==='pcr'&&pr.primers){
      add(T('PCR')+': '+T('aşağıdaki primerlerle, 5′ uçlarında')+' '+
          (pr.primers.eF||'')+' / '+(pr.primers.eR||'')+' '+T('bölgeleri')+'.');
      if(pr.primers.f) add('- F  5′-'+pr.primers.f+'-3′'+(pr.primers.tmF?'  Tm '+pr.primers.tmF.toFixed(1)+' °C':''));
      if(pr.primers.r) add('- R  5′-'+pr.primers.r+'-3′'+(pr.primers.tmR?'  Tm '+pr.primers.tmR.toFixed(1)+' °C':''));
      var ta=pr.primers.tmF&&pr.primers.tmR?Math.min(pr.primers.tmF,pr.primers.tmR):0;
      if(ta) add(T('Bağlanma sıcaklığı')+': ~'+Math.round(ta)+' °C '+T('(yüksek doğrulukta polimeraz için Tm\'in kendisi; taban-bağlı polimerazda Tm−5 °C)'));
      add(T('Uzama')+': '+Math.max(15,Math.ceil(il/1000*30))+' '+T('saniye')+' ('+T('kb başına 15–30 s')+')');
      add(T('PCR sonrası kolondan geçirin, sonra yukarıdaki enzimlerle kesin.'));
    } else {
      add(T('Kaynak plazmidi')+' ('+pr.insName+') '+T('aynı enzimlerle kesin, jelden')+' '+num(il)+' bp '+T('bandı saflaştırın.'));
    }
    add('');
    add('## 3. '+T('Ligasyon'));
    var vng=50, ing=vng*(il/Math.max(1,vb))*3;
    add('- '+vng+' ng '+T('kesilmiş vektör')+' ('+num(vb)+' bp)');
    add('- '+ing.toFixed(1)+' ng '+T('insert')+' ('+num(il)+' bp) — 3:1 '+T('molar oran'));
    add('- 2 µL 10× T4 DNA ligaz tamponu');
    add('- 1 µL T4 DNA ligaz');
    add('- '+T('su ile 20 µL\'ye tamamla'));
    add(T('Yapışkan uç: oda sıcaklığında 1 saat ya da 16 °C\'de gece boyu. Küt uç: 16 °C gece boyu.'));
    add(T('Kontrol')+': '+T('insert yerine su koyduğunuz bir tüp mutlaka olsun — arka plan kolonileri bundan anlaşılır.'));
    add('');
  } else if(pr.method==='gibson'){
    add('## 1. '+T('Parçalar'));
    add(T('Her parçayı 0,02–0,5 pmol olacak şekilde alın; toplam hacim 10 µL\'yi geçmesin.'));
    add('- 10 µL 2× Gibson master mix');
    add(T('50 °C, 15–60 dakika (2–3 parça için 15 dk yeter).'));
    add('');
  } else if(pr.method==='gg'){
    add('## 1. '+T('Golden Gate reaksiyonu'));
    add('- 75 ng '+T('omurga')+', '+T('her insert için eşit molar miktar'));
    add('- 2 µL 10× T4 ligaz tamponu, 1 µL T4 ligaz, 1 µL '+(pr.ggEnz||'BsaI'));
    add('- '+T('su ile 20 µL\'ye tamamla'));
    add(T('37 °C 5 dk ↔ 16 °C 5 dk, 30 döngü; sonra 60 °C 5 dk.'));
    add('');
  }

  var rm=resMarker(P.features);
  add('## '+(pr.method==='re'?'4':'2')+'. '+T('Dönüşüm ve seçim'));
  add(T('2–5 µL reaksiyonu 50 µL kimyasal yetkin hücreye ekleyin, buzda 30 dk, 42 °C 45 s, buzda 2 dk, 250 µL SOC ile 37 °C 1 saat.'));
  if(rm) add(T('Plak')+': LB + '+T(rm.ab)+' '+rm.conc+' µg/mL  ('+T('haritadaki')+' '+rm.from+' '+T('feature\'ından')+')');
  else add(T('Plak')+': '+T('omurganızın direnç genine uygun antibiyotik — haritada direnç feature\'ı bulamadım.'));
  add('');

  add('## '+(pr.method==='re'?'5':'3')+'. '+T('Doğrulama'));
  var dd=pr.insStart?diagDigest(P.seq,pr.insStart,pr.insEnd):[];
  var rel=pr.insStart?releaseDigest(P.seq,pr.insStart,pr.insEnd,enzs):null;
  if(rel||dd.length){
    add('### '+T('Tanısal kesim'));
    add(T('Doğru klon ile boş vektörü ayıran enzimler (bant boyları bp):'));
    if(rel)
      add('- '+rel.enz.join(' + ')+'  →  '+T('doğru')+': '+rel.prod.join(' / ')+
          '   |   '+T('boş vektör')+': '+rel.empty.join(' / ')+'   ('+T('insert\'i serbest bırakır')+')');
    for(var k=0,shown=0;k<dd.length&&shown<3;k++){
      if(rel&&rel.enz.length===1&&dd[k].enz===rel.enz[0]) continue;
      add('- '+dd[k].enz+'  →  '+T('doğru')+': '+dd[k].prod.join(' / ')+
          '   |   '+T('boş vektör')+': '+dd[k].empty.join(' / '));
      shown++;
    }
    add(T('Bu tahmin, boş vektörü insert\'ün çıkarılıp yeniden halkalanmış hâli sayar.'));
  } else {
    add(T('Ürünü boş vektörden tek bir kesimle ayıran uygun enzim bulunamadı; koloni PCR\'ı kullanın.'));
  }
  add('');
  add('### '+T('Sekanslama'));
  add(T('Ek yerlerini ve insert\'ün tamamını kapsayın. Araçlar → Sekanslama planı bu harita için primer aralıkları önerir.'));
  add('');
  add('_'+T('DNA Studio tarafından')+' '+new Date().toLocaleDateString(LANG==='en'?'en-GB':'tr-TR')+' '+
      T('tarihinde üretildi.')+'_');
  return L.join('\n');
}

/* ===================== Genom geneli kontrol (devir) =====================
   Bu araçların hiçbiri tarayıcıdan doğrudan çağrılabilen bir API sunmuyor,
   o yüzden ayarları burada kurup isteği hazır adresle dışarı açıyoruz.      */
var OFF={db:'hg38', pam:'NGG', size:4000, perfect:15, kind:'', seq:'', f:'', r:'', name:''};
var OFFDB=[['hg38','İnsan GRCh38'],['hg19','İnsan GRCh37'],
           ['mm39','Fare GRCm39'],['mm10','Fare GRCm38'],
           ['danRer11','Zebra balığı'],['rn7','Sıçan'],['dm6','Drosophila'],['ce11','C. elegans']];
function offDefaultDb(){
  if(P&&P.genome&&P.genome.ucsc) return P.genome.ucsc;
  return OFF.db;
}
function offURL(){
  var db=OFF.db;
  if(OFF.kind==='pcr'){
    return 'https://genome.ucsc.edu/cgi-bin/hgPcr?db='+encodeURIComponent(db)+
      '&wp_target=genome&wp_f='+encodeURIComponent(OFF.f)+'&wp_r='+encodeURIComponent(OFF.r)+
      '&wp_size='+(OFF.size||4000)+'&wp_perfect='+(OFF.perfect||15)+
      '&wp_good='+(OFF.perfect||15)+'&Submit=submit';
  }
  if(OFF.kind==='blat'){
    return 'https://genome.ucsc.edu/cgi-bin/hgBlat?db='+encodeURIComponent(db)+
      '&type=DNA&userSeq='+encodeURIComponent(OFF.seq);
  }
  /* crispor */
  return 'https://crispor.gi.ucsc.edu/crispor.py?org='+encodeURIComponent(db)+
    '&pam='+encodeURIComponent(OFF.pam)+'&seq='+encodeURIComponent(OFF.seq);
}
function showOffTarget(kind,a,b,name){
  navTo('showOffTarget',[kind,a,b,name]);
  if(kind){ OFF.kind=kind; OFF.name=name||''; OFF.db=offDefaultDb();
    if(kind==='pcr'){ OFF.f=a||''; OFF.r=b||''; } else { OFF.seq=a||''; } }
  if(!OFF.kind) OFF.kind='crispor';
  var h='<h2>'+T('Genom geneli kontrol')+'</h2>';
  h+='<div class="seg sm">'+[['crispor',T('gRNA off-target')],['pcr',T('in silico PCR')],['blat','BLAT']]
     .map(function(x){return '<button class="'+(OFF.kind===x[0]?'on':'')+
       '" onclick="OFF.kind=\''+x[0]+'\';showOffTarget()">'+x[1]+'</button>';}).join('')+'</div>';
  h+='<div class="note">'+T('Ayarları burada kurun, düğmeye basınca analiz ilgili sitede başlar. Bu siteler tarayıcıdan çağrılabilen bir API sunmadığı için sonuç otomatik geri gelmiyor — sekmeyi açık bırakıp buraya dönebilirsiniz.')+'</div>';
  h+='<label class="fl">'+T('Genom')+'</label><select class="inp" onchange="OFF.db=this.value;showOffTarget()">'+
     OFFDB.map(function(d){return '<option value="'+d[0]+'"'+(OFF.db===d[0]?' selected':'')+
       '>'+T(d[1])+' ('+d[0]+')</option>';}).join('')+'</select>';
  if(P&&P.genome&&P.genome.ucsc)
    h+='<div class="note sm">'+T('Açık harita')+' '+esc(P.genome.asm)+' '+T('bölgesinden geldiği için bu genom seçildi.')+'</div>';
  if(OFF.kind==='pcr'){
    h+='<label class="fl">'+T('İleri primer')+'</label>'+
       '<input class="inp m" id="ofF" value="'+esc(OFF.f)+'" autocapitalize="characters" '+
       'autocorrect="off" spellcheck="false" oninput="OFF.f=this.value.toUpperCase()">';
    h+='<label class="fl">'+T('Geri primer')+'</label>'+
       '<input class="inp m" id="ofR" value="'+esc(OFF.r)+'" autocapitalize="characters" '+
       'autocorrect="off" spellcheck="false" oninput="OFF.r=this.value.toUpperCase()">';
    h+=offPickPrimers();
    h+='<div class="row2"><div><label class="fl">'+T('En büyük ürün (bp)')+'</label>'+
       '<input class="inp" type="number" value="'+OFF.size+'" oninput="OFF.size=+this.value||4000"></div>'+
       '<div><label class="fl">'+T('3′ tam eşleşme')+'</label>'+
       '<input class="inp" type="number" value="'+OFF.perfect+'" oninput="OFF.perfect=+this.value||15"></div></div>';
    h+='<div class="note sm">'+T('UCSC In-Silico PCR, primerin 3′ ucundaki belirtilen sayıda bazın tam eşleşmesini şart koşar; 15 iyi bir varsayılandır.')+'</div>';
  } else {
    h+='<label class="fl">'+(OFF.kind==='blat'?T('Dizi'):T('Hedef bölge dizisi'))+'</label>'+
       '<textarea class="inp m" id="ofS" rows="3" autocapitalize="characters" autocorrect="off" '+
       'spellcheck="false" oninput="OFF.seq=this.value.toUpperCase().replace(/[^ACGTN]/g,\'\')">'+
       esc(OFF.seq)+'</textarea>';
    h+=offPickSeq();
    if(OFF.kind==='crispor'){
      h+='<label class="fl">PAM</label><select class="inp" onchange="OFF.pam=this.value">'+
         [['NGG','SpCas9 · NGG'],['NGA','SpCas9-VQR · NGA'],['NG','SpCas9-NG · NG'],
          ['NNN','SpRY · NNN'],['TTTV','Cas12a · TTTV'],['NNGRRT','SaCas9 · NNGRRT']]
         .map(function(x){return '<option value="'+x[0]+'"'+(OFF.pam===x[0]?' selected':'')+
           '>'+x[1]+'</option>';}).join('')+'</select>';
      var n=OFF.seq.length;
      h+='<div class="note sm">'+T('CRISPOR 23–2000 bp arası bölge alır; her olası gRNA\'yı bulup MIT ve CFD off-target skorlarını hesaplar.')+
         (n?' <b>'+num(n)+' nt</b>'+(n<23?' — '+T('çok kısa'):(n>2000?' — '+T('çok uzun'):'')):'')+'</div>';
    }
  }
  var url=offURL(), okLen=(OFF.kind==='pcr')?(OFF.f.length>=15&&OFF.r.length>=15)
         :(OFF.kind==='crispor'?(OFF.seq.length>=23&&OFF.seq.length<=2000):OFF.seq.length>=20);
  if(okLen){
    h+='<a class="btn" style="display:block;text-align:center;text-decoration:none" href="'+
       esc(url)+'" target="_blank" rel="noopener">'+
       (OFF.kind==='pcr'?T('UCSC In-Silico PCR\'de çalıştır')
        :OFF.kind==='blat'?T('UCSC BLAT\'te çalıştır'):T('CRISPOR\'da çalıştır'))+'</a>';
    h+='<button class="btn sec" onclick="copy('+JSON.stringify(url).replace(/"/g,'&quot;')+
       ',this,\''+T('kopyalandı')+'\')">'+T('Adresi kopyala')+'</button>';
    h+='<div class="pcode sm" style="word-break:break-all">'+esc(url)+'</div>';
    if(OFF.kind!=='crispor')
      h+='<div class="note sm">'+T('UCSC bazen birkaç saniyelik bir bot kontrolü gösterir; kendiliğinden geçer.')+'</div>';
  } else {
    h+='<div class="note">'+T('Devam etmek için yukarıdaki alanları doldurun.')+'</div>';
  }
  if(OFF.kind==='crispor')
    h+='<div class="note sm">'+T('Plazmit içi off-target zaten yerelde hesaplanıyor; buradaki kontrol genom genelidir ve hücreye sokacağınız gRNA için asıl belirleyici olandır.')+'</div>';
  openSheet(h);
}
/* açık haritadaki primerlerden seç */
function offPickPrimers(){
  var ps=P?primerFeats(P):[];
  if(ps.length<1) return '';
  var o='<label class="fl">'+T('Haritadaki primerlerden al')+'</label><div class="chips">';
  for(var i=0;i<ps.length&&i<16;i++){
    o+='<button class="chip" onclick="offSetPrimer('+i+')">'+esc(trunc(ps[i].name,16))+
       '<em>'+(ps[i].strand>0?'→':'←')+'</em></button>';
  }
  return o+'</div>';
}
function offSetPrimer(i){
  var p=primerFeats(P)[i]; if(!p) return;
  if(p.strand>0) OFF.f=p.seq; else OFF.r=p.seq;
  showOffTarget();
}
function offPickSeq(){
  var o='<div class="chips">';
  if(SEL&&P&&SEL.b>SEL.a)
    o+='<button class="chip" onclick="OFF.seq=P.seq.slice(SEL.a,SEL.b);showOffTarget()">'+
       T('seçili bölge')+'<em>'+num(SEL.b-SEL.a)+' nt</em></button>';
  if(P&&P.len<=2000)
    o+='<button class="chip" onclick="OFF.seq=P.seq;showOffTarget()">'+T('tüm harita')+
       '<em>'+num(P.len)+' nt</em></button>';
  return o==='<div class="chips">'?'':o+'</div>';
}

/* ===================== Genom (Ensembl REST) =====================
   Gen adından koordinat, bölgeden dizi. rest.ensembl.org anahtar istemez.
   Eksi iplikteki genler eksi iplikten çekilir, böylece harita 5'→3' okunur.  */
var GEN={sp:'human', q:'', gene:null, tx:null, flank:200, busy:0, err:'', region:''};
var GENSP=[['human','İnsan','GRCh38','hg38','homo_sapiens'],
           ['mouse','Fare','GRCm39','mm39','mus_musculus']];
function genSp(){ for(var i=0;i<GENSP.length;i++) if(GENSP[i][0]===GEN.sp) return GENSP[i];
                  return GENSP[0]; }
var ENS='https://rest.ensembl.org';
function ensGet(path,cb){
  GEN.busy++; GEN.err='';
  var url=ENS+path+(path.indexOf('?')<0?'?':';')+'content-type=application/json';
  fetch(url,{headers:{'Accept':'application/json'}}).then(function(r){
    if(r.status===404) throw new Error('__404__');
    if(r.status===429) throw new Error('__429__');
    if(!r.ok) throw new Error('HTTP '+r.status);
    return r.json();
  }).then(function(j){ GEN.busy--; cb(j,null); })
    .catch(function(e){ GEN.busy--; cb(null,e); });
}
function ensErrText(e,url){
  var m=String(e&&e.message||e);
  if(m==='__404__') return T('Bu adla bir gen bulunamadı. Resmî sembolü deneyin (ör. TP53, Atp7b).');
  if(m==='__429__') return T('Ensembl istek sınırına takıldı; birkaç saniye sonra tekrar deneyin.');
  if(/Failed to fetch|NetworkError|Load failed/i.test(m))
    return T('Ensembl\'e ulaşılamadı. İnternet bağlantınızı kontrol edin; tarayıcı isteği engellediyse adresi Safari\'de açıp deneyebilirsiniz:')+
           (url?' <a href="'+esc(url)+'" target="_blank" rel="noopener">'+T('adresi aç')+'</a>':'');
  return T('Hata')+': '+esc(m);
}
function showGenome(){
  navTo('showGenome',[]);
  var sp=genSp();
  var h='<h2>'+T('Genomdan bölge getir')+'</h2>';
  h+='<div class="seg sm">'+GENSP.map(function(x){
      return '<button class="'+(GEN.sp===x[0]?'on':'')+'" onclick="GEN.sp=\''+x[0]+
        '\';GEN.gene=null;GEN.tx=null;showGenome()">'+T(x[1])+' · '+x[2]+'</button>';}).join('')+'</div>';
  h+='<div class="note">'+T('Gen sembolü ya da koordinat girin. Dizi Ensembl\'den çekilir, ekzonlar feature olarak işlenir ve yeni bir harita açılır.')+'</div>';
  h+='<label class="fl">'+T('Gen sembolü')+'</label>'+
     '<div class="btnrow"><input class="inp" id="gq" value="'+esc(GEN.q)+'" placeholder="'+
     (GEN.sp==='mouse'?'Atp7b':'ATP7B')+'" autocapitalize="characters" autocorrect="off" spellcheck="false" '+
     'onkeydown="if(event.key===\'Enter\'){event.preventDefault();genLookup()}">'+
     '<button class="btn sec" style="margin:0;flex:0 0 auto;width:auto;padding:0 16px" onclick="genLookup()">'+
     T('Ara')+'</button></div>';
  h+='<label class="fl">'+T('…ya da koordinat')+'</label>'+
     '<input class="inp m" id="greg" value="'+esc(GEN.region)+'" placeholder="13:51,932,669-52,012,125" '+
     'autocapitalize="off" autocorrect="off" spellcheck="false">';
  h+='<button class="btn sec" onclick="genByRegion()">'+T('Bu aralığı getir')+'</button>';
  if(GEN.busy) h+='<div class="note">'+T('Ensembl\'den alınıyor…')+'</div>';
  if(GEN.err) h+='<div class="err">'+GEN.err+'</div>';
  if(GEN.gene){
    var g=GEN.gene;
    h+='<h3 class="sub">'+esc(g.display_name||g.id)+'</h3>';
    h+=kvr(T('Konum'),'chr'+esc(g.seq_region_name)+':'+num(g.start)+'–'+num(g.end)+
         ' · '+(g.strand<0?'−':'+')+' '+T('iplik'));
    h+=kvr(T('Uzunluk'),num(g.end-g.start+1)+' bp · '+esc(g.biotype||''));
    h+=kvr('Ensembl',esc(g.id));
    if(g.description) h+='<div class="note sm">'+esc(String(g.description).replace(/\s*\[Source:.*$/,''))+'</div>';
    var txs=(g.Transcript||[]).slice().sort(function(a,b){
      return (b.is_canonical||0)-(a.is_canonical||0) || (b.length||0)-(a.length||0); });
    if(txs.length){
      h+='<label class="fl">'+T('Transkript')+'</label><select class="inp" onchange="GEN.tx=this.value;showGenome()">';
      for(var i=0;i<txs.length&&i<40;i++){
        var t=txs[i];
        h+='<option value="'+esc(t.id)+'"'+((GEN.tx||txs[0].id)===t.id?' selected':'')+'>'+
           esc(t.display_name||t.id)+' · '+(t.Exon||[]).length+' '+T('ekzon')+
           (t.length?' · '+num(t.length)+' nt':'')+(t.is_canonical?' · '+T('kanonik'):'')+'</option>';
      }
      h+='</select>';
      var cur=null;
      for(var j=0;j<txs.length;j++) if(txs[j].id===(GEN.tx||txs[0].id)) cur=txs[j];
      if(cur&&cur.Exon&&cur.Exon.length){
        var ex=cur.Exon.slice().sort(function(a,b){return a.start-b.start;});
        if(g.strand<0) ex.reverse();
        h+='<label class="fl">'+T('Ekzonlar')+' ('+ex.length+')</label>';
        h+='<div class="scrollbox">';
        for(var k=0;k<ex.length;k++){
          var e=ex[k], L=e.end-e.start+1;
          h+='<div class="frag" style="cursor:pointer" onclick="genFetch('+e.start+','+e.end+',\''+
             esc(g.seq_region_name)+'\','+g.strand+',\''+esc((g.display_name||g.id)+' ekzon '+(k+1))+'\')">'+
             '<b>'+num(L)+'</b><span>'+T('ekzon')+' '+(k+1)+'</span>'+
             '<em>'+num(e.start)+'–'+num(e.end)+'</em></div>';
        }
        h+='</div>';
      }
      h+='<label class="fl">'+T('Her iki yana eklenecek (bp)')+'</label>'+
         '<input class="inp" id="gfl" type="number" value="'+GEN.flank+
         '" oninput="GEN.flank=Math.max(0,+this.value||0)">';
      h+='<button class="btn" onclick="genFetch('+g.start+','+g.end+',\''+esc(g.seq_region_name)+
         '\','+g.strand+',\''+esc(g.display_name||g.id)+'\',1)">'+
         T('Geni tümüyle haritaya getir')+'</button>';
      if(cur) h+='<button class="btn sec" onclick="genFetchTx()">'+
         T('Seçili transkriptin bölgesini getir')+'</button>';
    }
  }
  openSheet(h);
}
function genLookup(){
  var e=document.getElementById('gq');
  GEN.q=((e&&e.value)||'').trim();
  if(!GEN.q){ return; }
  GEN.gene=null; GEN.tx=null; GEN.err='';
  var sp=genSp(), path='/lookup/symbol/'+sp[4]+'/'+encodeURIComponent(GEN.q)+'?expand=1';
  showGenome();
  ensGet(path,function(j,err){
    if(err) GEN.err=ensErrText(err,ENS+path+';content-type=application/json');
    else GEN.gene=j;
    showGenome();
  });
}
/* "13:51,932,669-52,012,125" ya da "chr13:51932669-52012125" */
function parseRegion(s){
  s=String(s||'').replace(/[,\s]/g,'').replace(/^chr/i,'');
  var m=s.match(/^([0-9XYMTxymt]+):(\d+)[-.]+(\d+)$/);
  if(!m) return null;
  var a=+m[2], b=+m[3];
  return {chr:m[1].toUpperCase().replace('MT','MT'), start:Math.min(a,b), end:Math.max(a,b)};
}
function genByRegion(){
  var e=document.getElementById('greg');
  GEN.region=(e&&e.value)||'';
  var r=parseRegion(GEN.region);
  if(!r){ GEN.err=T('Aralığı chr13:51932669-52012125 biçiminde yazın.'); showGenome(); return; }
  if(r.end-r.start+1>300000){ GEN.err=T('Tek seferde en çok 300 kb getirilebilir.'); showGenome(); return; }
  genFetch(r.start,r.end,r.chr,1,'chr'+r.chr+':'+num(r.start)+'-'+num(r.end));
}
function genFetchTx(){
  var g=GEN.gene; if(!g) return;
  var txs=g.Transcript||[], cur=txs[0];
  for(var i=0;i<txs.length;i++) if(txs[i].id===GEN.tx) cur=txs[i];
  if(!cur) return;
  genFetch(cur.start,cur.end,g.seq_region_name,g.strand,cur.display_name||cur.id,1);
}
/* bölgeyi çek, ekzonları işle, harita olarak aç */
function genFetch(s,e,chr,strand,name,withFlank){
  var sp=genSp();
  var fl=GEN.flank||0;
  var a=Math.max(1,s-fl), b=e+fl;
  if(b-a+1>300000){ GEN.err=T('Tek seferde en çok 300 kb getirilebilir.'); showGenome(); return; }
  var str=strand<0?-1:1;
  var path='/sequence/region/'+sp[4]+'/'+chr+':'+a+'..'+b+':'+str;
  GEN.err=''; showGenome();
  ensGet(path,function(j,err){
    if(err){ GEN.err=ensErrText(err,ENS+path+';content-type=application/json'); showGenome(); return; }
    var seq=String((j&&(j.seq||j.sequence))||'').toUpperCase().replace(/[^ACGTN]/g,'');
    if(!seq){ GEN.err=T('Ensembl dizi döndürmedi.'); showGenome(); return; }
    genBuild(seq,a,b,chr,str,name,sp);
  });
}
/* genomik koordinatı yerel 1-tabanlı konuma çevir */
function gLocal(g,a,b,str){ return str<0 ? (b-g+1) : (g-a+1); }