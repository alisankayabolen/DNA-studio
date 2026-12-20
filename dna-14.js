
(function(){
  var restored=false;
  try{ restored=loadOpen(); }catch(e){}            /* önce açık sekmeleri dene */
  if(!restored) try{ var raw=localStorage.getItem('plazmit:last');
    if(raw){ var o=JSON.parse(raw);
      if(o&&o.seq&&o.seq.length>10){load(o);restored=true;}}}catch(e){}
  if(!restored){
    if(SAMPLE_SEQ&&SAMPLE_SEQ.length>100)load(sampleObj());
    else{document.getElementById('mapwrap').innerHTML=emptyMsg();
      renderFeatures();renderSeq();renderEnz();}}
})();

/* Kendi sunucusunda (GitHub Pages gibi) servis işçisini kaydet: çevrimdışı
   çalışsın ve PWA olarak kurulabilsin. Artifact olarak açıldığında sw.js
   bulunamaz, kayıt sessizce başarısız olur — sorun değil.               */
if('serviceWorker' in navigator && location.protocol==='https:'){
  window.addEventListener('load',function(){
    navigator.serviceWorker.register('sw.js').catch(function(){});
  });
}
