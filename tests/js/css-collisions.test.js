// content.css is injected into uniprot.org, so every rule is global: a panel's layout rule must not reuse a class name
// that another part of the modal already styles. Regression: the AlphaMissense map's `.ufv-am-body { display: flex;
// height: 216px }` turned every collapsible residue-panel section (also `.ufv-am-body`) into a fixed-height flex row.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const css = fs.readFileSync(path.join(__dirname, '..', '..', 'content.css'), 'utf8').replace(/\/\*[\s\S]*?\*\//g, '');
const modal = fs.readFileSync(path.join(__dirname, '..', '..', 'modal.js'), 'utf8');

// every top-level rule whose selector is exactly `.ufv-am-body` (unscoped)
const bare = [...css.matchAll(/(^|\})\s*\.ufv-am-body\s*\{([^}]*)\}/g)].map(m => m[2]);
assert.strictEqual(bare.length, 1, 'only the collapsible-section rule may style bare .ufv-am-body');
assert.ok(/display:\s*none/.test(bare[0]), 'collapsible sections start hidden');
assert.ok(!/class="ufv-am-body"/.test(modal), 'the AlphaMissense map body uses its own class');
assert.ok(/\.ufv-amap-body\s*\{[^}]*display:\s*flex/.test(css), 'the map body keeps its flex layout under its own class');
console.log('css-collisions.test.js OK');
