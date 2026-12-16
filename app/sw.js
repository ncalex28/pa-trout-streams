/* Offline cache for the PA trout app. Bump VERSION whenever any file below changes,
   so phones fetch the new copy the next time they have signal. */
const VERSION = "trout-v2";
const FILES = [
  "./", "index.html", "manifest.webmanifest",
  "base.json", "data.json", "lands.json", "lines.json", "zips.json",
  "vendor/leaflet.js", "vendor/leaflet.css", "vendor/fonts.css",
  "vendor/fonts/Barlow-400.woff2", "vendor/fonts/Barlow-500.woff2", "vendor/fonts/Barlow-600.woff2",
  "vendor/fonts/BarlowCondensed-600.woff2", "vendor/fonts/BarlowCondensed-700.woff2",
  "icon-192.png", "icon-512.png", "apple-touch-icon.png", "favicon.png"
];

self.addEventListener("install", e => {
  e.waitUntil(caches.open(VERSION).then(c => c.addAll(FILES.map(f => new Request(f, {cache: "reload"})))).then(() => self.skipWaiting()));
});

self.addEventListener("activate", e => {
  e.waitUntil(caches.keys().then(keys => Promise.all(keys.filter(k => k !== VERSION).map(k => caches.delete(k)))).then(() => self.clients.claim()));
});

/* Cache first: the app never waits on the network once it is saved. */
self.addEventListener("fetch", e => {
  const req = e.request;
  if (req.method !== "GET" || new URL(req.url).origin !== location.origin) return;
  e.respondWith(
    caches.match(req, {ignoreSearch: true}).then(hit => hit ||
      fetch(req).catch(() => req.mode === "navigate" ? caches.match("index.html") : Response.error()))
  );
});
