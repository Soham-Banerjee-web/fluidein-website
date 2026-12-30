/* Progressive enhancement. All 3 landscapes use the same 1672 × 941 camera frame. */
(() => {
  'use strict';
  const W=1672, H=941, X=100/W, Y=100/H;
  const root=document.documentElement;
  const hero=document.querySelector('.hero'), art=hero.querySelector('.art');
  const hint=hero.querySelector('.scroll');
  const intro=hero.querySelector('.intro'), control=hero.querySelector('#motion');
  const view=document.querySelector('#validation'), deep=view.querySelector('.deep');
  const reduced=matchMedia('(prefers-reduced-motion: reduce)');
  const pointer=matchMedia('(any-hover: hover) and (any-pointer: fine)');
  const svgNS='http://www.w3.org/2000/svg';
  // Closed silhouettes are defined in original image space, including the two openings.
  const lake=`M614 634 Q608 617 619 602 Q600 568 629 562 Q605 526 641 530
    Q617 485 670 498 Q639 449 687 463 Q677 417 715 420 Q718 388 748 392
    Q762 370 784 373 Q793 360 806 364 Q826 355 844 358 Q855 355 866 359
    Q885 355 902 365 Q921 362 934 376 Q952 377 966 395 Q987 399 996 424
    Q1017 434 1023 463 Q1042 480 1038 505 Q1053 528 1042 553 Q1056 581 1037 599
    Q1050 627 1021 638 Q1034 664 1000 673 Q1018 699 985 701 Q990 716 979 719
    Q975 729 963 726 Q964 753 938 743 Q929 775 903 765 Q897 791 866 780
    Q848 799 826 788 Q807 799 787 787 Q767 794 744 779 Q722 778 704 759
    Q696 760 684 747 Q665 735 661 718 Q640 707 639 683 Q616 668 625 643 Z
    M793 596 C781 560 828 522 861 540 Q886 555 865 589 Q833 622 799 606 Z`;
  const lab=`M649 628 Q630 601 654 594 Q635 559 666 567 Q643 523 690 543
    Q660 495 705 511 Q693 470 728 477 Q729 451 756 453 Q768 434 789 438
    Q796 426 822 429 Q837 423 855 428 Q873 425 888 433 Q903 431 914 442
    Q932 442 944 458 Q961 462 968 481 Q984 490 990 514 Q1004 527 1001 550
    Q1014 571 1005 589 Q1016 612 1000 626 Q1011 647 988 660 Q998 681 973 689
    Q981 706 960 710 Q960 734 944 731 Q939 751 923 745 Q916 766 895 763
    Q884 783 862 775 Q852 788 834 782 Q812 789 795 779 Q774 785 757 770
    Q731 768 723 756 Q689 738 687 723 Q666 711 667 693 Q648 682 654 660 Q637 647 649 628 Z
    M795 615 C790 583 833 560 856 580 C881 606 836 646 803 630 Q796 625 795 615 Z`;
  const vehicle=`M905 561 C912 512 996 489 1127 483 Q1136 471 1171 474 L1171 462
    Q1171 451 1187 452 Q1204 451 1204 465 L1204 474 L1256 477 Q1256 464 1270 467
    Q1280 466 1280 480 Q1387 484 1473 499 L1479 496 L1519 442 L1542 444 L1519 505
    Q1539 507 1541 521 L1594 521 L1594 523 L1541 525 Q1538 539 1524 545 L1564 591
    L1543 594 L1491 550 L1471 555 L1442 582 L1420 584 L1436 562
    C1350 581 1177 612 1066 614 C984 618 919 598 907 571 Q897 572 899 564 Z`;
  const drops=[[446.5,407.5,5],[502.2,380.9,17.4],[536.9,413.1,8.6],[586.6,388.5,8],
    [586,434,4],[620.3,474.5,12.4],[532,505.7,10.7],[568.4,555.8,8.3]];
  const clamp=(x,a=0,b=1)=>Math.max(a,Math.min(x,b));
  const px=x=>x.toFixed(2)+'px';
  const plane=(parent,name,x,y,w,h)=>{
    const e=document.createElement('div');
    e.className=name;
    Object.assign(e.style,{left:x*X+'%',top:y*Y+'%',width:w*X+'%',height:h*Y+'%'});
    parent.append(e);
    return e;
  };
  function svg(parent,tag,attrs){
    const e=document.createElementNS(svgNS,tag);
    for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);
    parent.append(e);
    return e;
  }
  function slice(stage,src,name,rect,mask){
    const wrap=plane(stage,name,...rect);
    const canvas=svg(wrap,'svg',{viewBox:rect.join(' '),focusable:'false'});
    const attrs={href:src,width:W,height:H};
    if(mask){
      const id='silhouette-'+name+'-'+stage.dataset.landscape;
      const clip=svg(svg(canvas,'defs',{}),'clipPath',{id});
      svg(clip,'path',{d:mask,'clip-rule':'evenodd'});
      attrs['clip-path']='url(#'+id+')';
    }
    svg(canvas,'image',attrs);
    return wrap;
  }
  const shots=[...art.querySelectorAll('.scene')].map((frame,i)=>({
    frame,i,photo:frame.querySelector('.still'),drops:[],waves:[]
  }));
  function build(s){
    const {i,photo,frame}=s;
    const stage=document.createElement('div');stage.className='stage';stage.dataset.landscape=i;
    s.stage=stage;
    const src=photo.getAttribute('src');
    stage.append(s.back);
    if(i!==1){
      const isLab=i===2;
      const box=isLab?[630,412,394,383]:[595,343,469,460];
      s.reflection=slice(stage,src,'mirror',isLab?[584,805,469,134]:[556,793,540,148]);
      const cy=isLab?806:794;
      for(let n=0;n<2;n++){
        const group=plane(stage,'ring-group',526,cy-29,600,58);
        plane(group,n?'ripple second':'ripple',0,0,W,H);
        s.waves.push(group);
      }
      s.halo=plane(stage,'solar',isLab?587:551,isLab?369:278,285,285);
      s.body=slice(stage,src,'subject',box,isLab?lab:lake);
      if(!isLab)for(const [n,[x,y,r]] of drops.entries()){
        const d=slice(stage,src,'droplet',[x-r,y-r,2*r,2*r]);
        d.firstChild.style.borderRadius='50%';
        d.style.setProperty('--time',(3.7+n*.47)+'s');
        d.style.setProperty('--lag',(-n*1.9)+'s');
        s.drops.push({d,x,y,r});
      }
    }else{
      plane(stage,'shaft',1110,-50,580,950);
      s.body=plane(stage,'submersible',890,430,712,200);
      const mount=plane(s.body,'mount',0,0,W,H);
      const vehicleShell=slice(mount,src,'subject',[890,430,712,200],vehicle);
      Object.assign(vehicleShell.style,{left:0,top:0,width:'100%',height:'100%'});
      for(const x of [903,992]){
        const beam=plane(mount,'beam',(x-890-238)/712*W,(567-430-55)/200*H,280/712*W,110/200*H);
        beam.style.position='absolute';
      }
    }
    if(i){
      s.motes=plane(stage,'motes',0,0,W,H);
      for(let k=0;k<46;k++){
        const speck=document.createElement('i');
        speck.style.cssText='left:'+(i===2?33+(k*13.47)%35:(k*27.87)%100)+'%;top:'+
          (i===2?41+(k*12.53)%46:20+(k*9.73)%78)+'%;--time:'+(9+k%9)+'s;--lag:-'+
          (k*2.43)+'s;--diameter:'+(1+(k%4)*.54)+'px';
        s.motes.append(speck);
      }
    }
    frame.append(stage);
    size(s);
  }
  async function prepare(s){
    if(s.back||reduced.matches)return;
    s.back=new Image();s.back.className='backdrop';s.back.alt='';
    s.back.src=s.photo.getAttribute('src').replace('.webp','-back.webp');
    try{
      await Promise.all([s.photo.decode(),s.back.decode()]);
      build(s);
      if(enabled())s.frame.classList.add('layered');
      schedule();
    }catch{ s.frame.classList.remove('layered'); }
  }
  function size(s){
    if(!s.stage)return;
    const w=art.clientWidth,h=art.clientHeight;
    const scale=Math.max(w/W,h/H);
    const x=(w-W*scale)*(s.i===1?.76:.5);
    const y=(h-H*scale)*(s.i===1?.41:.38);
    Object.assign(s.stage.style,{width:px(W*scale),height:px(H*scale),left:px(x),top:px(y)});
    s.zoom=scale;
    s.widthFactor=clamp((w-360)/560);
    s.framing=Math.min(1,1.78*h/w);
    s.vehicleScale=Math.min(1,w*.91/(704*scale));
    s.centerBias=(1-s.widthFactor)*(.5*w-(x+1246*scale));
  }
  function move(el,x,y,z=1){
    el.style.transform='translate3d('+px(x)+','+px(y)+',0) scale('+z.toFixed(5)+')';
  }
  // Distant terrain travels less in screen space. Foreground motion is damped for touch widths.
  function paint(s,d,p,u,v){
    const {i,zoom}=s;
    const mobile=s.widthFactor;
    const near=(.62+.38*mobile);
    const mx=u*near*zoom, my=v*zoom;
    const bgY=d*.36+my*6;
    move(s.back,mx*12,bgY,1.026+p*.09);
    if(i===1){
      const dx=s.centerBias-mx*34-d*(.085+.265*mobile);
      const dy=d*.22-my*13;
      const z=(1+p*.42)*s.vehicleScale;
      move(s.body,dx,dy,z);
    }else{
      const dx=-mx*24;
      const dy=d*.17-my*6-(1-s.framing)*195*zoom;
      const z=(.945+p*(i===2?.92:.81)*near)*s.framing;
      move(s.body,dx,dy,z);
      move(s.halo,dx-124*zoom*(z-1),dy-155*zoom*(z-1),z);
      const surface=d*.36+my*6+zoom*(6-(1-s.framing)*342);
      move(s.reflection,dx,surface,z);
      for(const wave of s.waves)move(wave,dx,surface,1+p*.18);
      for(const {d:drop,x,r} of s.drops){
        const depth=.4+r/14;
        move(drop,-mx*45*depth+(x-832)*zoom*p*.65*depth,
          -my*25*depth+d*(.22-.32*depth),1+p*depth*.88);
      }
    }
    if(s.motes)move(s.motes,-mx*45,-my*28-d*.07,1+p*.36);
  }
  let paused=false,raf=0,last=0,tx=0,ty=0,x=0,y=0;
  const enabled=()=>!reduced.matches&&!paused;
  function schedule(){
    if(!raf&&enabled()&&!document.hidden)raf=requestAnimationFrame(update);
  }
  function update(time){
    raf=0;
    if(!enabled())return;
    const ease=1-Math.exp(-clamp(time-last,1,64)/128);
    last=time;
    x+=(tx-x)*ease;y+=(ty-y)*ease;
    const box=hero.getBoundingClientRect(), lower=view.getBoundingClientRect();
    const vh=window.innerHeight;
    const visible=box.bottom>0&&box.top<vh;
    hero.classList.toggle('away',!visible);
    if(visible){
      const d=clamp(-box.top,0,box.height),p=d/box.height;
      for(const shot of shots)if(shot.stage&&shot.frame.classList.contains('active'))paint(shot,d,p,x,y);
      move(intro,-x*3,-d*.12-y*2);
      hint.style.opacity=clamp(1-(p-.05)*7).toFixed(2);
      hint.style.visibility=p>.205?'hidden':'';
      if(Math.abs(tx-x)+Math.abs(ty-y)>.001)schedule();
    }
    if(lower.top<vh&&lower.bottom>0){
      const offset=clamp((vh-lower.top)/(vh+lower.height))*2-1;
      move(deep,0,offset*lower.height*.115,1.25);
    }
  }
  function resetPointer(){tx=ty=0;schedule()}
  function resize(){for(const s of shots)size(s);schedule()}
  function refresh(){
    const play=enabled();
    root.classList.toggle('paused',!play);
    control.hidden=reduced.matches;
    control.title=play?'Pause motion':'Resume motion';
    control.setAttribute('aria-label',control.title);
    if(!play){
      cancelAnimationFrame(raf);raf=0;
      intro.style.transform=deep.style.transform='';
      hint.style.opacity=hint.style.visibility='';
      tx=ty=x=y=0;
      for(const s of shots)s.frame.classList.remove('layered');
      return;
    }
    for(const s of shots){
      if(s.stage)s.frame.classList.add('layered');
      if(s.frame.classList.contains('active'))prepare(s);
    }
    resize();
  }
  hero.addEventListener('pointermove',e=>{
    if(!enabled()||e.pointerType==='touch'||!pointer.matches)return;
    const r=hero.getBoundingClientRect();
    tx=clamp(2*(e.clientX-r.left)/r.width-1,-1,1);
    ty=clamp(2*(e.clientY-r.top)/r.height-1,-1,1);
    schedule();
  },{passive:true});
  hero.addEventListener('pointerleave',resetPointer);
  window.addEventListener('blur',resetPointer);
  window.addEventListener('scroll',schedule,{passive:true});
  window.addEventListener('resize',resize,{passive:true});
  window.addEventListener('pageshow',resize);
  document.addEventListener('visibilitychange',()=>{
    if(document.hidden){cancelAnimationFrame(raf);raf=0}else resetPointer();
  });
  new MutationObserver(refresh).observe(hero,{attributes:true,attributeFilter:['data-frame']});
  if('ResizeObserver' in window){
    const observer=new ResizeObserver(resize);
    observer.observe(art);observer.observe(view);observer.observe(document.querySelector('#demo'));
  }
  control.addEventListener('click',()=>{paused=!paused;refresh()});
  reduced.addEventListener('change',refresh);
  refresh();
})();
