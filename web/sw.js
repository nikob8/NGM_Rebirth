/* sw.js - lets the model use several processor cores
 *
 * A browser gives threads memory in common only on a page that comes with two headers, which GitHub Pages cannot
 * send.  This service worker stands between the page and the server and adds them.  It stores nothing. */
'use strict';

self.addEventListener('install', () => self.skipWaiting());
self.addEventListener('activate', (e) => e.waitUntil(self.clients.claim()));
self.addEventListener('fetch', (e) => {
  if (e.request.mode !== 'navigate' && e.request.destination !== 'worker') return;      /* the rest needs none */
  e.respondWith(fetch(e.request).then((r) => {
    if (!r.status) return r;
    const headers = new Headers(r.headers);
    headers.set('Cross-Origin-Opener-Policy', 'same-origin');
    headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
    return new Response(r.body, { status: r.status, statusText: r.statusText, headers });
  }));
});
