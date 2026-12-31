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
  window.addEventListener('hashchange', sync);
  sync();

  // A previously cached image is not evidence that this visitor can reach the new host.
  // The original path always serves the full demo, even while DNS caches disagree.
  if (landing) return;
  fetch(primary, {cache: 'no-store', credentials: 'omit', redirect: 'error', referrerPolicy: 'no-referrer'})
    .then(response => response.ok && response.headers.get('content-type')?.includes('text/html')
        ? response.text() : '')
    .then(html => {
      if (html.includes('src="./motion.js"') && html.includes('src="./reviews.js"') &&
          (html.includes('href="https://fluidein.com/">Fluidein</a>') ||
           html.includes('class="return-fluidein" href="https://fluidein.com/"'))) {
        ready = true;
        sync();
      }
    })
    .catch(() => { /* Keep the same-origin HTTPS links. */ });
})();
