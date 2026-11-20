// Header menus: opening one closes the others (their buttons stop propagation, so the outside-click handler never
// sees those clicks), closing the viewer resets them, and Escape closes an open menu before it closes the viewer.
// Regression: the colour menu stayed open next to Tractability, and reappeared open on the next opening.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const src = fs.readFileSync(path.join(__dirname, '..', '..', 'modal.js'), 'utf8');

const fn = src.match(/function _closeMenus\(keep\) \{[\s\S]*?\n    \}/);
assert.ok(fn, 'modal.js defines _closeMenus(keep)');

// fake overlay: elements with classList; querySelectorAll returns those whose class set has "open"
const mk = id => { const c = new Set(['open']); return { id, classList: { contains: k => c.has(k), remove: k => c.delete(k), add: k => c.add(k) } }; };
const els = ['ufv-dl-menu', 'ufv-cs', 'ufv-cm', 'ufv-tract-wrap'].map(mk);
const overlayEl = { querySelectorAll: () => els.filter(e => e.classList.contains('open')) };
const closeMenus = new Function('overlayEl', `${fn[0]}\nreturn _closeMenus;`)(overlayEl);
assert.strictEqual(closeMenus(els[2]), true);
assert.deepStrictEqual(els.map(e => e.classList.contains('open')), [false, false, true, false], 'keeps only the one being opened');
assert.strictEqual(closeMenus(), true);
assert.strictEqual(closeMenus(), false, 'reports whether anything was open');

// wiring: every opener closes the others; close() resets; Escape closes a menu first
for (const id of ['ufv-cs-btn', 'ufv-cm-btn']) {
    assert.ok(new RegExp(`byId\\('${id}'\\)\\.addEventListener\\('click', e => \\{ e\\.stopPropagation\\(\\); _closeMenus\\(`).test(src), id + ' closes the other menus');
}
assert.ok(/_closeMenus\(byId\('ufv-dl-menu'\)\);\s*\r?\n\s*byId\('ufv-dl-menu'\)\.classList\.toggle\('open'\)/.test(src), 'download menu closes the others');
assert.ok(/_closeMenus\(host\);/.test(src), 'shared dropdowns close the others');
assert.ok(/function close\(\) \{[\s\S]{0,200}_closeMenus\(\);/.test(src), 'close() resets the menus');
assert.ok(/e\.key === 'Escape'\) \{ if \(!_closeMenus\(\)\) close\(\);/.test(src), 'Escape closes a menu before the viewer');
console.log('menus.test.js OK');
