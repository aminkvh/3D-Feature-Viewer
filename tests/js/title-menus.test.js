// The header's Tractability / Overlay / Partners menus load asynchronously; they must land in one fixed order
// (not in whichever order their data arrived), or the header reshuffles between openings.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const src = fs.readFileSync(path.join(__dirname, '..', '..', 'modal.js'), 'utf8');

const order = src.match(/const TITLE_MENU_ORDER = [^;]+;/);
const fn = src.match(/function _mountTitleMenu\(host, wrap\) \{[\s\S]*?\n    \}/);
assert.ok(order && fn, 'modal.js defines TITLE_MENU_ORDER and _mountTitleMenu');
const mount = new Function(`${order[0]}\n${fn[0]}\nreturn _mountTitleMenu;`)();

// minimal host: children array + insertBefore
const mkHost = () => {
    const children = [{ id: 'ufv-id-badge' }, { id: 'ufv-modal-heading' }];
    return { children, insertBefore(el, ref) { const i = ref ? children.indexOf(ref) : children.length; children.splice(i, 0, el); } };
};
const ids = h => h.children.map(c => c.id).slice(2);
const perms = [['ufv-overlay-wrap', 'ufv-partner-toggle-wrap', 'ufv-tract-wrap'], ['ufv-partner-toggle-wrap', 'ufv-tract-wrap', 'ufv-overlay-wrap'],
    ['ufv-tract-wrap', 'ufv-overlay-wrap', 'ufv-partner-toggle-wrap'], ['ufv-overlay-wrap', 'ufv-tract-wrap', 'ufv-partner-toggle-wrap']];
for (const p of perms) {
    const h = mkHost();
    p.forEach(id => mount(h, { id }));
    assert.deepStrictEqual(ids(h), ['ufv-tract-wrap', 'ufv-overlay-wrap', 'ufv-partner-toggle-wrap'], 'arrival order ' + p.join(','));
}
// every header menu goes through the helper
assert.ok(!/host\.appendChild\(wrap\)/.test(src), 'no header menu is appended directly');
// the heading stays on one line in the fixed-width left column (it wrapped to 3 lines in the Variant window)
const css = fs.readFileSync(path.join(__dirname, '..', '..', 'content.css'), 'utf8');
assert.ok(/\.ufv-modal-title h2 \{[^}]*white-space: nowrap/.test(css), 'header heading does not wrap');
assert.ok(/\.ufv-modal-title \{[^}]*min-width: 0/.test(css), 'title column can shrink');
console.log('title-menus.test.js OK');
