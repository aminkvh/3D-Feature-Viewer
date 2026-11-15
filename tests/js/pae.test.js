// PAE-aware proximity: paeBetween, uncertain-pair flags, ramp, heatmap rasteriser. Core side: tests/py/test_pae.py.
const assert = require('assert');
const fs = require('fs');
const path = require('path');
const { loadDataProcessor, loadApi, loadAnalysis, loadHeatmap } = require('./load');
const DP = loadDataProcessor();
const Api = loadApi();
const An = loadAnalysis();
const HM = loadHeatmap();
const fx = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'P04637_pae_50.json'), 'utf8'));
const at = (i, j) => fx.data[(i - 1) * fx.n + (j - 1)];

assert.strictEqual(DP.PAE_UNCERTAIN_DEFAULT, 15);
assert.strictEqual(Api.paeBetween(fx, 3, 40), Math.max(at(3, 40), at(40, 3)));
assert.strictEqual(Api.paeBetween(fx, 40, 3), Api.paeBetween(fx, 3, 40));
assert.strictEqual(Api.paeBetween(fx, 0, 5), null);
assert.strictEqual(Api.paeBetween(fx, 5, 51), null);
assert.strictEqual(Api.paeBetween(null, 1, 2), null);
assert.strictEqual(Api.paeBetween(fx, 1.5, 2), null);

// synthetic geometry: S15 PTM, R248-like variant 4 A away, a second variant 30 A away is out of radius
const n = 250, data = new Float32Array(n * n);
data[14 * n + 247] = 25;                     // PAE[15,248] = 25 (only one direction set: symmetric max)
const pae = { n, data };
const geom = [
    { uniPos: 15, ca: { x: 0, y: 0, z: 0 } },
    { uniPos: 248, ca: { x: 4, y: 0, z: 0 } },
    { uniPos: 100, ca: { x: 0, y: 5, z: 0 } },
];
const ptms = [{ position: 15, category: 'Phosphorylation' }];
const variants = [{ position: 248, wildType: 'R', mutant: 'W', consequence: 'Pathogenic' },
                  { position: 100, wildType: 'K', mutant: 'E', consequence: 'Pathogenic' }];
const withPae = An.computePtmVariantProximity(ptms, variants, geom, 8, 12, pae).get(15);
assert.strictEqual(withPae.tier2.find(e => e.variant.position === 248).paeUncertain, true);
assert.strictEqual(withPae.tier2.find(e => e.variant.position === 100).paeUncertain, false);
const noPae = An.computePtmVariantProximity(ptms, variants, geom, 8, 12).get(15);
assert.ok(noPae.tier2.every(e => !('paeUncertain' in e)));            // Ruling R4: default = no PAE
const rp = An.computeResidueProximity(15, ptms.concat([{ position: 248 }]), variants, geom, 8, 12, pae);
assert.strictEqual(rp.nearbyVariants.find(e => e.variant.position === 248).paeUncertain, true);
assert.strictEqual(rp.nearbyPtms.find(e => e.ptm.position === 248).paeUncertain, true);
assert.ok(rp.nearbyVariants.every(e => 'paeUncertain' in e));
assert.ok(An.computeResidueProximity(15, ptms, variants, geom, 8, 12).nearbyVariants.every(e => !('paeUncertain' in e)));
assert.deepStrictEqual(An.annotateNearbyPae(15, [248, 100], pae), [{ pos: 248, paeUncertain: true }, { pos: 100, paeUncertain: false }]);
assert.deepStrictEqual(An.annotateNearbyPae(15, [248], null), [{ pos: 248, paeUncertain: false }]);

// ramp -> RGB (pure; mirrored by ufv_core.ramp_rgb)
assert.deepStrictEqual(HM.rampRgb(DP.PAE_RAMP, 0), [0x44, 0x01, 0x54]);
assert.deepStrictEqual(HM.rampRgb(DP.PAE_RAMP, 1), [0xfd, 0xe7, 0x25]);
assert.deepStrictEqual(HM.rampRgb(DP.PAE_RAMP, 2), HM.rampRgb(DP.PAE_RAMP, 1));
assert.strictEqual(DP.paeUnit(15), 0.5);
assert.strictEqual(DP.paeUnit(45), 1);
assert.strictEqual(DP.paeUnit(null), null);
// rasteriser: 2x2 matrix at 4x4 -> each cell is a 2x2 block; null -> nan colour
const px = HM.rasterize({ rows: 2, cols: 2, value: (i, j) => (i === 1 && j === 1 ? null : (i + j) / 2), ramp: ['#000000', '#ffffff'], nanColor: '#ff0000' }, 4, 4);
const rgb = (x, y) => Array.from(px.slice((y * 4 + x) * 4, (y * 4 + x) * 4 + 3));
assert.deepStrictEqual(rgb(0, 0), [0, 0, 0]);
assert.deepStrictEqual(rgb(3, 0), [128, 128, 128]);
assert.deepStrictEqual(rgb(3, 3), [255, 0, 0]);

// a NETWORK failure while fetching the PAE is not cached (one hiccup must not disable PAE for the session); a definitive 404 is
(async () => {
    const good = [{ predicted_aligned_error: [[0, 4], [5, 0]], max_predicted_aligned_error: 31.75 }];
    let calls = 0, reply, t = 1000;
    global.fetch = async () => { calls++; return reply(); };
    Api._paeHooks.now = () => t;
    const ok = body => ({ ok: true, status: 200, json: async () => body });
    reply = () => ({ ok: false, status: 503 });
    assert.strictEqual(await Api.getPaeMatrix('P11111', 6), null);
    assert.strictEqual(calls, 1, 'a server error stops at the first version (no fallback to older files)');
    assert.strictEqual(Api.paeFailedRecently('P11111'), true);
    assert.strictEqual(await Api.getPaeMatrix('P11111', 6), null);
    assert.strictEqual(calls, 1, 'inside the 60 s window nothing is asked');
    t += 61000;
    reply = () => ok(good);
    const m = await Api.getPaeMatrix('P11111', 6);
    assert.deepStrictEqual([m.n, m.data[1], m.data[2]], [2, 4, 5], 'after the window the retry works and is not stuck on the old null');
    assert.strictEqual(Api.paeFailedRecently('P11111'), false);
    calls = 0;
    assert.strictEqual(await Api.getPaeMatrix('P11111', 6), m);
    assert.strictEqual(calls, 0, 'a success is cached');
    // 404 on every version: definitive, cached as "no PAE file"
    reply = () => ({ ok: false, status: 404 });
    calls = 0;
    assert.strictEqual(await Api.getPaeMatrix('P22222', 6), null);
    assert.strictEqual(calls, 3, 'versions 6, 4 and 3 were tried');
    assert.strictEqual(Api.paeFailedRecently('P22222'), false);
    await Api.getPaeMatrix('P22222', 6);
    assert.strictEqual(calls, 3, 'a definitive miss is cached');
    console.log('pae.test.js OK');
})().catch(e => { console.error(e); process.exit(1); });
