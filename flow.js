const pages=[['home','Independent research & technology','Science. Computation. Exploration.','An ecosystem for understanding fluid motion and turning scientific knowledge into useful engineering tools.','UNDERSTANDING\nFLOW.','Explore products','#fluidmec'],['fluidmec','01 / Scientific computing','From theory to computation.','An open-source Python library for fluid mechanics, waves, hydrodynamics and numerical modelling.','FLUID\nMEC.','Explore Fluidmec ↗','./fluidmec/'],['academy','02 / Education','Learn the science of flow.','An independent learning platform for engineering mathematics, fluid mechanics and computational methods.','EFM\nACADEMY.','Visit Academy ↗','./academy/'],['flunav','03 / Marine intelligence','Underwater mission review.','See how Flunav M13 reads survey briefs, identifies operating limits and flags safety instructions in 12 interactive examples.','FLU\nNAV.','Explore Flunav','https://flunav.fluidein.com/'],['flusim','04 / In development','A virtual marine environment.','A planned modular simulation platform for marine vehicles and engineering research.','FLU\nSIM.','Explore Flusim','./flusim/'],['about','Our purpose','Built around curiosity.','Fluidein is an independent engineering and scientific software initiative founded by Soham Banerjee.','SCIENCE\nIN MOTION.','Founder portfolio ↗','https://soham.fluidein.com/']];let index=0;const $=id=>document.getElementById(id);pages.forEach((p,i)=>{let b=document.createElement('button');b.setAttribute('aria-label',p[0]);b.onclick=()=>go(i);$('dots').append(b)});function go(i){location.hash=pages[(i+pages.length)%pages.length][0]}function show(){index=Math.max(0,pages.findIndex(p=>p[0]===location.hash.slice(1)));let p=pages[index];
['category','subtitle','description'].forEach(
    (id,i) => $(id).textContent = p[i+1]
);

$('cta').textContent = p[5];

const headline = $('headline');

headline.replaceChildren();
headline.dataset.scene = p[0];

p[4].split('\n').forEach((line, i) => {
    const span = document.createElement('span');

    span.className = 'hero-line line-' + (i + 1);
    span.textContent = line;

    headline.appendChild(span);
});

fitHeadline();
$('cta').href=p[6];$('number').textContent=String(index+1).padStart(2,'0');[...$('dots').children].forEach((b,i)=>{b.classList.toggle('active',i===index);b.setAttribute('aria-current',i===index?'true':'false')});let s=document.querySelector('.stage');s.classList.remove('enter');void s.offsetWidth;s.classList.add('enter')}window.addEventListener('hashchange',show);$('prev').onclick=()=>go(index-1);$('next').onclick=()=>go(index+1);show();
// Procedural abstract shoreline fallback; not photographic footage.
const canvas=$('ocean'),ctx=canvas.getContext('2d');let w,h,paused=matchMedia('(prefers-reduced-motion: reduce)').matches,frame=0;function resize(){w=canvas.width=Math.min(innerWidth,1000);h=canvas.height=Math.round(w*innerHeight/innerWidth);draw(frame)}window.addEventListener('resize',resize);function draw(t){let g=ctx.createLinearGradient(0,0,w,h*.2);g.addColorStop(0,'#397e85');g.addColorStop(.35,'#086478');g.addColorStop(1,'#042d3d');ctx.fillStyle=g;ctx.fillRect(0,0,w,h);for(let j=0;j<90;j++){ctx.beginPath();for(let y=0;y<=h+5;y+=5){let edge=w*(.08+j*.003)+Math.sin(y*.012+t*.5+j*.07)*w*.035+Math.sin(y*.037-j*.12+t*.35)*w*.012+Math.sin(y*.085+j*.6)*w*.005; y===0?ctx.moveTo(edge,y):ctx.lineTo(edge,y)}ctx.strokeStyle=`rgba(218,250,246,${.035+.23*Math.pow(Math.sin(j*.15),8)})`;ctx.lineWidth=1.5+2*Math.sin(j*.3)**2;ctx.stroke()}for(let j=0;j<60;j++){ctx.beginPath();for(let x=0;x<=w;x+=12){let y=j*h/60+Math.sin(x*.018+j*.8+t*.3)*5;x===0?ctx.moveTo(x,y):ctx.lineTo(x,y)}ctx.strokeStyle='#a4e4e509';ctx.stroke()}}let last=0;function tick(ms){if(!paused&&ms-last>40){frame+=.045;draw(frame);last=ms}requestAnimationFrame(tick)}resize();requestAnimationFrame(tick);
const film = $('film');

film.muted = true;
film.defaultMuted = true;
film.playsInline = true;
film.loop = true;
film.preload = 'auto';

function showVideo() {
    film.style.display = 'block';
    canvas.style.visibility = 'hidden';
    console.log('Ocean video loaded successfully');
}

film.addEventListener('playing', showVideo);

film.addEventListener('loadeddata', () => {
    if (paused) {
        showVideo();
        film.pause();
    } else {
        film.play().catch(error => {
            console.warn('Playback blocked:', error);
        });
    }
});

film.addEventListener('error', () => {
    console.error('Ocean video error:', film.error);
    film.style.display = 'none';
    canvas.style.visibility = 'visible';
});

document.addEventListener('pointerdown', () => {
    if (!paused && film.paused) {
        film.play().catch(console.error);
    }
}, { once: true });

film.load();

if (!paused) {
    film.play().catch(console.warn);
}

function pauseUI(){$('pause').textContent=paused?'▶':'Ⅱ';$('pause').setAttribute('aria-label',paused?'Resume background motion':'Pause background motion')} $('pause').onclick=()=>{paused=!paused;if(paused)film.pause();else if(film.readyState>=2)film.play().catch(()=>{});pauseUI()};pauseUI();


/* Responsive cinematic headline */

function fitHeadline() {
    const heading = document.getElementById('headline');

    if (!heading || !heading.clientWidth) return;

    heading.querySelectorAll('.hero-line').forEach(line => {
        line.style.fontSize = '';

        const base = parseFloat(
            getComputedStyle(line).fontSize
        );

        const available = heading.clientWidth;
        const required = line.scrollWidth;

        if (required > available) {
            line.style.fontSize =
                (base * available / required * 0.98) + 'px';
        }
    });
}

window.addEventListener('resize', fitHeadline);

if (document.fonts) {
    document.fonts.ready.then(fitHeadline);
}

/* Product navigation */

const productMenu = document.getElementById('main-products');

document.addEventListener('click', event => {
    if (productMenu && !productMenu.contains(event.target)) {
        productMenu.removeAttribute('open');
    }
});

document.addEventListener('keydown', event => {
    if (event.key === 'Escape') {
        productMenu?.removeAttribute('open');
    }
});

fitHeadline();

