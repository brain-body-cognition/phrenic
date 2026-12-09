/* Run with: node --test tests/pwa.test.cjs */
const { test } = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const dir = path.join(__dirname, '../simulator');
const scope = 'https://brain-body-cognition.github.io/phrenic/';
function worker() {
  const events = {}, deleted = [], requested = [], installed = [];
  const stored = new Map();
  const caches = {
    open: async () => ({
      addAll: async requests => { for (const r of requests) { installed.push(r); stored.set(r.url, new Response(r.url)); } },
      match: async url => stored.get(url),
    }),
    keys: async () => ['phrenic-v16', `phrenic-web-old-${scope}`, 'phrenic-web-old-https://brain-body-cognition.github.io/another/', 'another-pwa-cache'],
    delete: async key => { deleted.push(key); },
  };
  const w = vm.createContext({ URL, Request, Response, Set, Promise, caches,
    fetch: async r => { requested.push(r.url); throw new Error('offline'); },
    self: { registration: {scope}, clients: { claim: async () => {} }, addEventListener: (name, fn) => { events[name] = fn; } },
  });
  vm.runInContext(fs.readFileSync(path.join(dir, 'sw.js'), 'utf8'), w);
  const fire = (name, request) => {
    let result; events[name]({request, waitUntil: p => {result = p;}, respondWith: p => {result = p;}}); return result;
  };
  return {w, fire, deleted, requested, installed};
}
test('manifest and offline shell cover all local simulator scripts, styles, models and icons', () => {
  const {w} = worker();
  const shell = new Set(w.SHELL);
  for (const item of shell) assert.ok(fs.existsSync(path.join(dir, item)), `missing ${item}`);
  const manifest = JSON.parse(fs.readFileSync(path.join(dir, 'manifest.webmanifest')));
  assert.equal(manifest.display, 'standalone');
  assert.equal(new URL(manifest.scope, scope).href, scope);
  assert.ok(new URL(manifest.start_url, scope).href.startsWith(scope));
  for (const icon of manifest.icons) {
    assert.ok(shell.has(icon.src));
    const bytes = fs.readFileSync(path.join(dir, icon.src));
    assert.equal(bytes.toString('hex', 0, 8), '89504e470d0a1a0a');
    assert.equal(`${bytes.readUInt32BE(16)}x${bytes.readUInt32BE(20)}`, icon.sizes);
  }
  for (const file of ['index.html','companions/index.html']) {
    const html = fs.readFileSync(path.join(dir,file), 'utf8');
    const base = new URL(file, scope);
    for(const match of html.matchAll(/(?:src|href)="([^"#]+\.(?:js|css|png|webmanifest))(?:\?[^"#]*)?"/g)) {
      const url = new URL(match[1], base);
      if(url.href.startsWith(scope)) assert.ok(shell.has(url.href.slice(scope.length)), `uncached: ${url.href}`);
    }
  }
  for(const asset of ['assets/thorax_v2.glb','assets/draco/draco_decoder.js','assets/draco/draco_decoder.wasm','assets/draco/draco_wasm_wrapper.js']) assert.ok(shell.has(asset));
});
test('offline install saves a complete release and resolves hash routes and cache-busted assets', async () => {
  const {fire,installed,requested,w} = worker();
  await fire('install');
  assert.equal(installed.length, w.SHELL.length);
  assert.ok(installed.every(r=>r.cache==='reload'));
  for (const url of [scope+'#mode=explore&story=bedside&disp=monitors',scope+'styles.css?v=123',scope+'assets/thorax_v2.glb',scope+'companions/#vitaldb-sedation']) {
    const r = await fire('fetch',{method:'GET',url,mode:'navigate'}); assert.equal(r.status,200); assert.ok(await r.text());
  }
  assert.deepEqual(requested,[]);
});
test('cache cleanup leaves other applications alone and non-simulator pages show an offline fallback', async () => {
  const {fire,deleted} = worker(); await fire('activate');
  assert.deepEqual(deleted,['phrenic-v16',`phrenic-web-old-${scope}`]);
  assert.equal(fire('fetch',{method:'GET',url:'https://brain-body-cognition.github.io/another/',mode:'navigate'}),undefined);
  const docs = await fire('fetch',{method:'GET',url:scope+'docs/model/',mode:'navigate'});
  assert.match(await docs.text(),/needs an internet connection/);
});
