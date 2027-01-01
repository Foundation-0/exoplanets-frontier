// Renders docs/assets/og.png (1200x630) from showcase/og.html and the published catalogue.
// Needs Playwright with Chromium:  node showcase/render_og.cjs
const http = require("http"), fs = require("fs"), path = require("path"), { chromium } = require("playwright");
const root = path.resolve(__dirname, ".."), types = { ".html": "text/html", ".css": "text/css", ".js": "text/javascript", ".json": "application/json", ".woff2": "font/woff2" };
const server = http.createServer((q, r) => {
  const u = q.url.split("?")[0], f = u === "/og" ? path.join(__dirname, "og.html") : path.join(root, "docs", path.normalize(u.replace(/^\/exoplanets-frontier/, "")));
  if (!f.startsWith(root) || !fs.existsSync(f)) { r.writeHead(404); return r.end(); }
  r.writeHead(200, { "content-type": types[path.extname(f)] || "application/octet-stream" }); fs.createReadStream(f).pipe(r);
});
server.listen(0, "127.0.0.1", async () => {
  const b = await chromium.launch(), p = await b.newPage({ viewport: { width: 1200, height: 630 } });
  await p.goto(`http://127.0.0.1:${server.address().port}/og`); await p.waitForSelector("body[data-ready]");
  await p.screenshot({ path: path.join(root, "docs/assets/og.png") }); await b.close(); server.close();
});
