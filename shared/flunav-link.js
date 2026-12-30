// Serve the same demo on the Fluidein domain during DNS and TLS transitions.
(() => {
  const primary = 'https://flunav.fluidein.com/';
  const fallback = 'https://fluidein.com/flunav/';
  const here = new URL(location.href);
  const landing = here.pathname === '/flunav/' || here.pathname === '/flunav/index.html';
  if (landing && ['#about', '#capabilities', '#documentation'].includes(here.hash)) {
    location.replace('./research.html' + here.search + here.hash);
    return;
  }
  let ready = false;
  const sync = () => {
    for (const link of document.links) {
      const url = link.href;
      if (url === primary || url === primary + '#demo' || url === fallback || url === fallback + '#demo') {
        const next = (ready ? primary : fallback) + (link.hash || '');
        if (url !== next) link.href = next;
      }
    }
  };
  const badge = new Image();
  const start = performance.now();
  badge.onload = () => {
    ready = true;
    if (landing && performance.now() - start < 1200 && location.href === here.href && !scrollY) {
      location.replace(primary + here.search + here.hash);
    } else sync();
  };
  window.addEventListener('hashchange', sync);
  sync();
  badge.src = primary + 'media/mark.svg';
})();
