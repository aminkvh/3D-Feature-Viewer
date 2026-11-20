// The viewer iframe runs under the manifest's sandbox CSP (`script-src 'self' 'unsafe-eval'`): inline <script> bodies are
// blocked (Chrome logs an error and skips them). Regression: the navigator.xr stub sat inline and never ran.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const root = path.join(__dirname, '..', '..');
const html = fs.readFileSync(path.join(root, 'viewer-frame.html'), 'utf8');

const scripts = [...html.matchAll(/<script\b([^>]*)>([\s\S]*?)<\/script>/g)];
assert.ok(scripts.length > 0);
for (const [, attrs, body] of scripts) {
    assert.ok(/\bsrc=/.test(attrs), 'every <script> loads a file');
    assert.strictEqual(body.trim(), '', 'no inline script body');
}
const srcs = scripts.map(m => m[1].match(/src="([^"]+)"/)[1]);
assert.ok(srcs.indexOf('xr-stub.js') >= 0 && srcs.indexOf('xr-stub.js') < srcs.indexOf('lib/molstar.js'), 'XR stub runs before Mol*');
assert.ok(/'xr-stub\.js'/.test(fs.readFileSync(path.join(root, 'build-all.ps1'), 'utf8')), 'build packages xr-stub.js');
assert.ok(!/\son[a-z]+="/i.test(html), 'no inline event handlers');
console.log('csp.test.js OK');
