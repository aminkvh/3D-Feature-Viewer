// Constraint basis of the constraint-pocket overlay ('burial' default | 'raw'): the share state key, the Web Worker
// hand-off to computePockets, and the modal wiring (select next to the q slider, per-basis cache, recompute on change).
// Python twin: tests/py/test_pocket_basis_ui.py; tests/parity compares the share-state outputs.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadShare, loadExport } = require('./load');

const ROOT = path.join(__dirname, '..', '..');
const S = loadShare();

// ---- share state: optional, written only when 'raw'; old links (no key) load as burial
const base = { v: 1, acc: 'P04637' };
assert.deepStrictEqual(S.POCKET_BASES, ['burial', 'raw']);
assert.ok(!('pocketBasis' in S.decode(S.encode(base))));
assert.strictEqual(S.decode(S.encode({ ...base, pocketBasis: 'raw' })).pocketBasis, 'raw');
assert.strictEqual(S.encode({ ...base, pocketBasis: 'burial' }), S.encode(base));     // default: same link text
assert.strictEqual(S.encode({ ...base, pocketBasis: null }), S.encode(base));
for (const bad of ['RAW', 'loess', '', 1, true, ['raw']]) {
    assert.throws(() => S.encode({ ...base, pocketBasis: bad }), /pocketBasis/, JSON.stringify(bad));
}
// a pre-basis link (fixture from share.test.js) still decodes, as burial
const old = S.decode('ufv=' + Buffer.from('{"acc":"P04637","nearby":5,"pocketQ":0.2,"v":1}').toString('base64url'));
assert.strictEqual(old.pocketQ, 0.2);
assert.ok(!('pocketBasis' in old));

// ---- worker: forwards the basis to computePockets (anything but 'raw' -> 'burial') and returns it
function runWorker(msg) {
    const calls = [];
    const posted = [];
    const self = {
        UFVPocket: { computePockets: (g, am, seq, pae, opts) => { calls.push(opts); return { byPos: new Map([[5, { q: 0.01, cat: 'pocket' }]]), reason: null, hasPae: false, n: 3, basis: opts.basis }; } },
        postMessage: m => posted.push(m),
    };
    const importScripts = () => {};
    eval(fs.readFileSync(path.join(ROOT, 'pocket-worker.js'), 'utf8')); // eslint-disable-line no-eval
    self.onmessage({ data: msg });
    return { calls, posted };
}
const msg = { geometry: [], amEntries: [], sequence: 'ACD', pae: null };
let r = runWorker({ ...msg, basis: 'raw' });
assert.strictEqual(r.calls[0].basis, 'raw');
assert.strictEqual(r.calls[0].maxN, 3000);
assert.strictEqual(r.posted[0].result.basis, 'raw');
r = runWorker(msg);
assert.strictEqual(r.calls[0].basis, 'burial');
r = runWorker({ ...msg, basis: 'bogus' });
assert.strictEqual(r.calls[0].basis, 'burial');

// ---- modal wiring (static: modal.js needs a page)
const modal = fs.readFileSync(path.join(ROOT, 'modal.js'), 'utf8');
assert.ok(/<select id="ufv-pocket-basis"[^>]*>\s*<option value="burial">Burial-adjusted<\/option>\s*<option value="raw">Raw AlphaMissense<\/option>/.test(modal),
    'basis select with the two options');
const sensWrap = modal.slice(modal.indexOf('id="ufv-sens-wrap"'), modal.indexOf('id="ufv-hotpred-wrap"'));
assert.ok(sensWrap.includes('ufv-sens-slider') && sensWrap.includes('ufv-pocket-basis'), 'select sits with the q slider');
assert.ok(/postMessage\(\{[^}]*\bbasis \}\)/.test(modal.replace(/\{ n: pae\.n, data: pae\.data \}/, 'P')), 'worker gets the basis');
assert.ok(modal.includes('UFVPocket.computePockets(geometry, amMap, sequence, pae, { basis })'), 'sync fallback gets the basis');
assert.ok(/prismByBasis/.test(modal) && /\.basis \|\| 'burial'\) === basis/.test(modal), 'results cached per basis');
// q change re-thresholds only (no ensurePocketAnalysis in the slider handlers); basis change recomputes
const sliderBlock = modal.slice(modal.indexOf("byId('ufv-sens-slider').addEventListener('input'"), modal.indexOf("byId('ufv-pocket-basis').addEventListener"));
assert.ok(!sliderBlock.includes('ensurePocketAnalysis'), 'q slider does not recompute');
const basisBlock = modal.slice(modal.indexOf("byId('ufv-pocket-basis').addEventListener"), modal.indexOf("byId('ufv-structure-prev')"));
assert.ok(basisBlock.includes('setPocketBasis(e.target.value)') && basisBlock.includes('ensurePocketAnalysis()'), 'basis change recomputes');
assert.ok(modal.includes("...(pocketBasis === 'raw' ? { pocketBasis: 'raw' } : {})"), 'share capture writes raw only');
assert.ok(modal.includes("setPocketBasis(st.pocketBasis || 'burial')"), 'share apply restores the basis');

// ---- the worker file and the CSS class exist where the modal expects them
const css = fs.readFileSync(path.join(ROOT, 'content.css'), 'utf8');
assert.ok(/\.ufv-sens-basis\s*\{/.test(css));
// the basis select uses the themed .ufv-select (the host page restyles bare <select>s)
assert.ok(/<select id="ufv-pocket-basis" class="ufv-select ufv-sens-basis">/.test(modalSrcForCsv()));

// ---- per-residue CSV: constraint_pocket_basis after constraint_pocket_class, filled on candidate rows only
// (same column and values as ufv_core._residue_csv_text: tests/py/test_pocket_basis_ui.py BasisInCsvAndLabels)
function modalSrcForCsv() { return fs.readFileSync(path.join(ROOT, 'modal.js'), 'utf8'); }
{
    const Ex = loadExport();
    const byPos = new Map([[2, { q: 0.05, cat: 'pocket' }]]);
    for (const [basis, want] of [[undefined, 'burial'], ['burial', 'burial'], ['raw', 'raw']]) {
        const rows = Ex.buildResidueMatrix('MEEPQ', [], {}, [], null, { prism: { byPos, basis } }).split('\n')
            .filter(l => !l.startsWith('#'));
        const head = rows[0].split(',');
        const iq = head.indexOf('constraint_pocket_q'), ib = head.indexOf('constraint_pocket_basis');
        assert.strictEqual(head[iq + 1], 'constraint_pocket_class');
        assert.strictEqual(ib, iq + 2);
        const r2 = rows[2].split(','), r1 = rows[1].split(',');
        assert.strictEqual(r2.length, head.length);
        assert.deepStrictEqual([r2[iq], r2[iq + 1], r2[ib]], ['0.0500', 'pocket', want]);
        assert.strictEqual(r1[ib], '');
    }
}

console.log('pocket-basis.test.js OK');
