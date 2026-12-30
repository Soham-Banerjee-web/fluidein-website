'use strict';
const $ = selector => document.querySelector(selector);
const $$ = selector => [...document.querySelectorAll(selector)];
const element = (type, text, cls='') => {
  const e=document.createElement(type);e.textContent=text;e.className=cls;return e;
};
const menu=$('.menu'), links=$('#links'), about=$('#about');
function setMenu(open){
  links.classList.toggle('open',open);
  menu.setAttribute('aria-expanded', String(open));
}
menu.addEventListener('click',()=>setMenu(!links.classList.contains('open')));
document.addEventListener('click', e=>{if(!e.target.closest('.menu')) setMenu(false);});
document.addEventListener('keydown', e=>{
  if(e.key==='Escape'&&links.classList.contains('open')){setMenu(false);menu.focus();}
});
$$('[data-about]').forEach(b=>b.onclick=()=>about.showModal());
$('.dismiss').onclick=()=>about.close();
about.onclick=e=>{if(e.target===about)about.close()};
$('#toDemo').onclick=()=>{about.close();location.hash='demo';$('#demo').scrollIntoView()};

const scenes=$$('.scene'),buttons=$$('.scenes button');
function scene(i){
  $('.hero').dataset.frame=i;
  scenes.forEach((s,n)=>{s.classList.toggle('active',n===i);buttons[n].setAttribute('aria-pressed',String(i===n));});
}
buttons.forEach((b,i)=>b.onclick=()=>scene(i));
let start;
$('.hero').addEventListener('touchstart',e=>{start=e.touches[0]},{passive:true});
$('.hero').addEventListener('touchend',e=>{
  if(!start)return;
  const dx=e.changedTouches[0].screenX-start.screenX,dy=e.changedTouches[0].screenY-start.screenY;
  if(Math.abs(dx)>78&&Math.abs(dx)>Math.abs(dy)*2)scene((Number($('.hero').dataset.frame||0)+(dx<0?1:2))%3);
  start=null;
},{passive:true});

// Filtered surf noise. The oscillator modulates only gain below the audible band.
let sound;
const audioBtn=$('#sound');
function toggleSound(play){
  if(!play&&sound){const {ctx,gain}=sound;gain.gain.setTargetAtTime(0,ctx.currentTime,.09);setTimeout(()=>ctx.close(),600);sound=null;}
  if(play&&!sound){
    const ctx=new (window.AudioContext||window.webkitAudioContext)(),gain=ctx.createGain();
    sound={ctx,gain};gain.gain.value=0;gain.connect(ctx.destination);
    const buffer=ctx.createBuffer(2,ctx.sampleRate*12,ctx.sampleRate);
    for(let ch=0;ch<2;ch++){
      const a=buffer.getChannelData(ch);
      for(let i=0;i<a.length;i++)a[i]=Math.random()*2-1;
    }
    for(const [freq,rate,level] of [[420,.086,1],[1550,.127,.14],[2700,.19,.06]]){
      const src=ctx.createBufferSource(),filter=ctx.createBiquadFilter(),swell=ctx.createGain(),mod=ctx.createOscillator(),depth=ctx.createGain();
      src.buffer=buffer;src.loop=true;filter.type='lowpass';filter.frequency.value=freq;
      mod.frequency.value=rate;depth.gain.value=level*.55;swell.gain.value=level;
      mod.connect(depth).connect(swell.gain);src.connect(filter).connect(swell).connect(gain);
      src.start(0,Math.random()*10);mod.start();
    }
    gain.gain.setTargetAtTime(.26,ctx.currentTime,.55);ctx.resume().catch(()=>toggleSound(false));
  }
  audioBtn.setAttribute('aria-pressed',String(play));
  audioBtn.lastElementChild.textContent=play?'Sound on':'Sound off';
}
audioBtn.onclick=()=>{try{toggleSound(!sound)}catch{audioBtn.lastElementChild.textContent='Audio unavailable';audioBtn.disabled=true;}};
window.addEventListener('pagehide',()=>toggleSound(false));

const names={auv:'AUV',adcp:'ADCP',time_sync:'Clock synchronization',max_depth:'Maximum depth',communications_loss:'Communications loss',reserve:'Battery reserve',duration:'Duration',sample_interval:'Sample interval',sidescan:'Side-scan sonar',multibeam:'Multibeam sonar',protect_wildlife:'Wildlife protection',avoid_zones:'Avoid restricted zones',marine_ecology:'Marine ecology',human_review:'Operator approval',objectives:'Objective',observations:'Observation',deliverables:'Deliverable'};
function label(k){return names[k]||k.replaceAll('_',' ').replace(/^./,s=>s.toUpperCase())}
const roles={required:'Required',optional:'Optional',conditional:'Conditional',background:'Background',superseded:'Superseded',excluded:'Excluded'};
const select=$('#brief'), lines=$('#sentences'), output=$('#output'), match=$('#match'), note=$('#assessment');
let current=reviews[11],focusLine=-1;
for(const r of reviews)select.add(new Option(r.title,r.id));
function displayLimit(l){
  return (l.op==='>='?'≥':l.op==='<='?'≤':l.op)+' '+l.value+(l.unit==='%'?'':' ')+l.unit;
}
function render(){
  $('#reset').hidden=focusLine===-1;
  const children=[...lines.children];
  children.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===focusLine)));
  const rows=current.evidence.filter(t=>focusLine===-1||t.line===focusLine);
  output.replaceChildren();
  for(const item of rows){
    const lim=current.limits.filter(l=>l.field===item.label&&l.line===item.line);
    let value=lim.length?lim.map(displayLimit).join(' and '):roles[item.stance];
    if(item.stance==='superseded')value+=' · Old';
    if(item.effect==='exclude')value='Conditional exclusion';
    if(item.effect==='trigger')value='Trigger';
    if(item.effect==='include')value='Conditional action';
    const row=element('div','','item'+(item.stance==='superseded'?' old':''));
    row.append(element('span',label(item.label)),element('small',value));output.append(row);
  }
  if(!rows.length)output.append(element('p','The model extracted no requirements from this sentence.'));
  if(focusLine<0&&current.missing.length)output.append(element('p','M13 flags '+current.missing.map(k=>label(k).toLowerCase()).join(', ')+' for clarification.'));
  if(focusLine>=0)output.append(element('p','Showing sentence '+(focusLine+1)+' of '+current.lines.length+'. Select the sentence again to return to the full review.'));
}
function choose(id,line=-1){
  current=reviews.find(r=>r.id===id)||reviews[11];focusLine=line;
  select.value=String(current.id);lines.replaceChildren();
  for(const [i,text] of current.lines.entries()){
    const b=element('button','',''+(current.flagLine===i?'flag':''));
    b.append(element('span',String(i+1).padStart(2,'0')),element('span',text));
    b.onclick=()=>{focusLine=focusLine===i?-1:i;render()};
    lines.append(b);
  }
  match.textContent=current.exact?'Matches annotation':'Mismatch';
  match.classList.toggle('warn',!current.exact);note.classList.toggle('warn',!current.exact);
  note.replaceChildren(element('strong',current.exact?'Annotation check. ':'Review finding. '),document.createTextNode(current.reviewFlag||'M13 matched the internal annotation. The brief still needs clarification before it could be used for planning.'));
  render();
}
select.onchange=()=>choose(Number(select.value));
$('#reset').onclick=()=>{focusLine=-1;render();lines.firstChild.focus({preventScroll:true})};
$('#show-miss').onclick=()=>{choose(8,3);$('.toolbar').scrollIntoView({block:'start'});lines.children[3].focus({preventScroll:true})};
$('#save').onclick=()=>{
  const file={release:'Flunav M13 0.2.0a13',type:'Precomputed synthetic example',humanReviewRequired:true,lineIndexOrigin:0,...current};
  const a=element('a','');a.download='Flunav-M13-'+current.title.toLowerCase().replaceAll(' ','-')+'.json';
  const url=URL.createObjectURL(new Blob([JSON.stringify(file,null,2)],{type:'application/json'}));a.href=url;
  document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),3000);
};
choose(12);
