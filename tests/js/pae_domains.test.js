// PAE-derived predicted domains: paeDomains (exact average linkage, NN-chain), windowing, ranges, legend, colours.
// Core side and the JS-vs-core identity (runs tests/js/pae_domains_dump.js): tests/py/test_pae_domains.py.
const assert = require('assert');
const { loadDataProcessor } = require('./load');
const DP = loadDataProcessor();

// constants (one definition, mirrored by ufv_core.py and pinned by tests/parity)
assert.strictEqual(DP.PAE_DOMAIN_CUTOFF, 5);
assert.strictEqual(DP.PAE_DOMAIN_MIN_SIZE, 10);
assert.strictEqual(DP.PAE_DOMAIN_WINDOW_THRESHOLD, 1500);
assert.strictEqual(DP.PAE_DOMAIN_WINDOW, 2);
assert.strictEqual(DP.PAE_DOMAIN_UNASSIGNED, '#b9c2cf');
assert.ok(DP.PAE_DOMAIN_PALETTE.length >= 8 && new Set(DP.PAE_DOMAIN_PALETTE).size === DP.PAE_DOMAIN_PALETTE.length);

// the brief's fixture: two 25-residue blocks (PAE 2 inside, 25 between) and a 10-residue linker (PAE 20 to everything)
function fixture60() {
    const n = 60, data = new Float64Array(n * n);
    const blk = i => (i < 25 ? 1 : i < 50 ? 2 : 3);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) data[i * n + j] = blk(i) === 3 || blk(j) === 3 ? 20 : blk(i) === blk(j) ? 2 : 25;
    return { n, data };
}
const fx = fixture60();
const lab = DP.paeDomains(fx);
assert.ok(lab instanceof Int32Array && lab.length === 60);
for (let i = 0; i < 25; i++) assert.strictEqual(lab[i], 1, 'residue ' + (i + 1));
for (let i = 25; i < 50; i++) assert.strictEqual(lab[i], 2, 'residue ' + (i + 1));
for (let i = 50; i < 60; i++) assert.strictEqual(lab[i], 0, 'residue ' + (i + 1));
assert.deepStrictEqual(Array.from(DP.paeDomains(fx, { cutoff: 5, minSize: 10 })), Array.from(lab));
// cutoff 26 merges everything (blocks 25, linker 20); cutoff 1 merges nothing (inside a block PAE is 2)
assert.ok(DP.paeDomains(fx, { cutoff: 26 }).every(v => v === 1));
assert.ok(DP.paeDomains(fx, { cutoff: 1 }).every(v => v === 0));
// minSize 30 leaves both blocks (25 residues) unassigned
assert.ok(DP.paeDomains(fx, { minSize: 30 }).every(v => v === 0));
// the PAE is symmetrised: an upper-triangle-only matrix (doubled) gives the same domains
{
    const half = { n: 60, data: new Float64Array(3600) };
    for (let i = 0; i < 60; i++) for (let j = i + 1; j < 60; j++) half.data[i * 60 + j] = fx.data[i * 60 + j] * 2;
    assert.deepStrictEqual(Array.from(DP.paeDomains(half)), Array.from(lab));
}
// float32 input (what getPaeMatrix returns), nothing to cluster
assert.deepStrictEqual(Array.from(DP.paeDomains({ n: 60, data: Float32Array.from(fx.data) })), Array.from(lab));
assert.strictEqual(DP.paeDomains(null).length, 0);
assert.strictEqual(DP.paeDomains({ n: 0, data: [] }).length, 0);

// ---- exact average linkage: the NN-chain result equals a naive O(n^3) reference on tie-free random matrices ----
function naive(pae, cutoff, minSize) {
    const n = pae.n;
    const D = (i, j) => (pae.data[i * n + j] + pae.data[j * n + i]) / 2;
    const cl = Array.from({ length: n }, (_, i) => [i]);
    for (;;) {
        let best = Infinity, bi = -1, bj = -1;
        for (let a = 0; a < cl.length; a++) for (let b = a + 1; b < cl.length; b++) {
            let s = 0; for (const i of cl[a]) for (const j of cl[b]) s += D(i, j);
            const m = s / (cl[a].length * cl[b].length);
            if (m < best) { best = m; bi = a; bj = b; }
        }
        if (bi < 0 || best > cutoff) break;
        cl[bi] = cl[bi].concat(cl[bj]); cl.splice(bj, 1);
    }
    const out = new Int32Array(n);
    const big = cl.filter(c => c.length >= minSize).sort((x, y) => Math.min(...x) - Math.min(...y));
    big.forEach((c, k) => c.forEach(i => { out[i] = k + 1; }));
    return out;
}
let seed = 12345;
const rnd = () => { seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; };
for (let trial = 0; trial < 12; trial++) {
    const n = 40 + trial * 3, data = new Float64Array(n * n);
    const blocks = 2 + (trial % 3), size = Math.ceil(n / blocks);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++)
        data[i * n + j] = (Math.floor(i / size) === Math.floor(j / size) ? 1 + 6 * rnd() : 4 + 24 * rnd());
    for (const cutoff of [3, 5, 8, 12]) {
        const got = DP.paeDomains({ n, data }, { cutoff, minSize: 5 });
        assert.deepStrictEqual(Array.from(got), Array.from(naive({ n, data }, cutoff, 5)), `trial ${trial} cutoff ${cutoff}`);
    }
}

// ---- windowing above 1500 residues: 2-residue windows, expanded back to residues ----
{
    const n = 1601, data = new Float64Array(n * n);           // odd length: the last window has one residue
    const blk = i => (i < 800 ? 1 : 2);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) data[i * n + j] = blk(i) === blk(j) ? 2 : 25;
    const big = DP.paeDomains({ n, data });
    assert.strictEqual(big.length, n);
    assert.ok(big.slice(0, 800).every(v => v === 1) && big.slice(800).every(v => v === 2));
    assert.strictEqual(DP.paeDomainWindowed(n), true);
    assert.strictEqual(DP.paeDomainWindowed(1500), false);
    assert.strictEqual(DP.paeDomainWindowed(1501), true);
}
assert.ok(/1500/.test(DP.PAE_DOMAIN_NOTE) && /2-residue/.test(DP.PAE_DOMAIN_NOTE));

// ---- async driver gives the same labels (yields to the event loop between chunks) ----
(async () => {
    let yields = 0;
    const got = await DP.paeDomainsAsync(fx, {}, () => { yields++; });
    assert.deepStrictEqual(Array.from(got), Array.from(lab));

    // ---- ranges, colours, legend ----
    const L = Int32Array.from([0, 0, 1, 1, 1, 0, 2, 2, 1, 1, 0]);
    assert.deepStrictEqual(DP.paeDomainRanges(L), [
        { id: 1, ranges: [[3, 5], [9, 10]], size: 5 }, { id: 2, ranges: [[7, 8]], size: 2 }]);
    assert.strictEqual(DP.paeDomainRangeText([[3, 5], [9, 10]]), '3-5, 9-10');
    assert.strictEqual(DP.paeDomainRangeText([[7, 7]]), '7');
    const cols = DP.paeDomainColours(L);
    assert.ok(cols instanceof Map && cols.size === 7);
    assert.strictEqual(cols.get(3), DP.PAE_DOMAIN_PALETTE[0]);
    assert.strictEqual(cols.get(7), DP.PAE_DOMAIN_PALETTE[1]);
    assert.strictEqual(cols.get(1), undefined);                       // unassigned -> the caller's grey base
    assert.strictEqual(DP.paeDomainColour(DP.PAE_DOMAIN_PALETTE.length + 1), DP.PAE_DOMAIN_PALETTE[0]);   // ids cycle
    const feats = [{ position: 1, endPosition: 4, type: 'Domain', description: 'Alpha (domain)' },
        { position: 7, endPosition: 7, type: 'Domain', description: 'Beta (domain)' },
        { position: 20, endPosition: 30, type: 'Domain', description: 'Far (domain)' },
        { position: 3, endPosition: 9, type: 'Region', description: 'Not a domain feature' },
        { position: 5, endPosition: 5, type: 'Domain', description: 'Domain' }];
    const leg = DP.paeDomainLegend(L, feats);
    assert.deepStrictEqual(leg.map(r => r.id), [1, 2]);
    assert.strictEqual(leg[0].ranges, '3-5, 9-10');
    assert.deepStrictEqual(leg[0].names, ['Alpha', 'Domain']);
    assert.deepStrictEqual(leg[1].names, ['Beta']);
    assert.strictEqual(leg[0].colour, DP.PAE_DOMAIN_PALETTE[0]);
    assert.strictEqual(leg[0].text, '3-5, 9-10 · Alpha; Domain');
    assert.strictEqual(leg[1].text, '7-8 · Beta');
    assert.strictEqual(DP.paeDomainLegend(Int32Array.from([0, 0, 0]), feats).length, 0);
    console.log('pae_domains.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
